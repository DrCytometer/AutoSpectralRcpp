# writeFCS.R  (AutoSpectralRcpp)
#
# Drop-in replacement for AutoSpectral::writeFCS using fcs_rcpp_write_data().
#
# The R side handles everything the pure-R version does: keyword enforcement,
# TEXT segment construction, and the offset self-resolution loop.  The C++
# function takes over for the binary write, eliminating the transient
# allocations that R's writeBin path requires.
#
# Memory comparison for 500k events x 183 channels (~732 MB matrix):
#   R writeBin path:   t(mat) ~732 MB + as.vector ~732 MB + float buf ~366 MB
#                      = ~1.8 GB transient on top of the input matrix
#   C++ path:          one CHUNK_ROWS * n_col * 4-byte float buffer (~4-96 MB)
#                      = essentially zero transient relative to the matrix

#' @title Write FCS File (Rcpp-accelerated)
#'
#' @description
#' A drop-in replacement for \code{AutoSpectral::writeFCS} that uses a compiled
#' C++ writer for the binary data segment.  Eliminates the large transient
#' allocations made by R's \code{writeBin(as.vector(t(mat)), ...)} path,
#' substantially reducing peak memory for large high-channel-count files.
#' Automatically replaces \code{AutoSpectral::writeFCS} in the
#' \code{AutoSpectral} namespace when \code{AutoSpectralRcpp} is loaded
#' (see \code{AutoSpectralRcpp::::.onLoad}).
#'
#' @param mat The expression data matrix (events x channels).
#' @param keys Named list of FCS TEXT segment keywords.
#' @param file.name The output filename (not including directory).
#' @param output.dir Directory in which to write the file.
#'
#' @export
#'
#' @seealso \code{AutoSpectral::writeFCS}

writeFCS <- function(mat, keys, file.name, output.dir) {

  output.dir <- path.expand(output.dir)

  # --- 1. Enforce mandatory keywords ----------------------------------------
  keys[["$TOT"]]      <- as.character(nrow(mat))
  keys[["$PAR"]]      <- as.character(ncol(mat))
  keys[["$DATATYPE"]] <- "F"
  keys[["$BYTEORD"]]  <- "1,2,3,4"
  keys[["$MODE"]]     <- "L"

  # The DATA segment is always 32-bit float, so every parameter is 32 bits
  # wide and, for float data, linear: $PnE must be 0,0 (FCS 3.1).
  for (i in seq_len(ncol(mat))) {
    keys[[paste0("$P", i, "B")]] <- "32"
    keys[[paste0("$P", i, "E")]] <- "0,0"
  }
  keys[["$NEXTDATA"]] <- "0"

  # Segment offsets: placeholders updated after layout is calculated.
  keys[['$BEGINDATA']]     <- "0"
  keys[['$ENDDATA']]       <- "0"
  keys[['$BEGINSTEXT']]    <- "0"
  keys[['$ENDSTEXT']]      <- "0"
  keys[['$BEGINANALYSIS']] <- "0"
  keys[['$ENDANALYSIS']]   <- "0"

  # Each keyword needs a non-blank name and a single non-blank value: an empty
  # value would read as an escaped delimiter and shift every following
  # key/value pair.
  keys <- lapply(keys, function(v) paste(as.character(v), collapse = ","))
  keys <- keys[nzchar(trimws(names(keys))) & nzchar(trimws(unlist(keys, use.names = FALSE)))]

  # Use a delimiter that occurs in no keyword name or value, so nothing needs
  # escaping: readers disagree on doubled delimiters (flowCore reads them as
  # empty values by default). If every candidate occurs, escape by doubling
  # (FCS 3.1 3.2.4).
  all.text <- paste(c(names(keys), unlist(keys, use.names = FALSE)), collapse = "")
  candidates <- c("|", "\f", "~", "^", "!")
  unused <- candidates[!vapply(candidates, grepl, logical(1), x = all.text, fixed = TRUE)]
  delim <- if (length(unused) > 0) unused[1] else "|"
  keys <- lapply(keys, function(v) gsub(delim, paste0(delim, delim), v, fixed = TRUE))
  names(keys) <- gsub(delim, paste0(delim, delim), names(keys), fixed = TRUE)

  # --- 2. Build initial TEXT segment ----------------------------------------
  text.segment <- paste0(
    delim,
    paste0(names(keys), delim, unlist(keys), delim, collapse = "")
  )

  # Offsets are written in full, never in scientific notation (as.character()
  # writes a round number such as 120000000 as "1.2e+08").
  fmt <- function(x) format(x, scientific = FALSE, trim = TRUE)
  TEXT.start       <- 58L
  TEXT.end         <- nchar(text.segment, "bytes") + TEXT.start - 1L
  # nrow(mat)/ncol(mat) are R integers (32-bit); force double arithmetic
  # explicitly rather than relying on literal-suffix promotion
  data.stream.bytes <- as.double(nrow(mat)) * as.double(ncol(mat)) * 4  # float32

  # --- 3. Resolve self-referential $BEGINDATA / $ENDDATA --------------------
  # TEXT.end grows as the offset strings get longer; iterate to convergence.
  kw.len.old <- 2L
  repeat {
    DATA.start  <- TEXT.end + 1L
    DATA.end    <- DATA.start + data.stream.bytes - 1L
    kw.len.new  <- nchar(fmt(DATA.start)) + nchar(fmt(DATA.end))
    if (kw.len.new > kw.len.old) {
      TEXT.end   <- TEXT.end + kw.len.new - kw.len.old
      kw.len.old <- kw.len.new
    } else break
  }

  # Stamp resolved offsets into TEXT segment
  text.segment <- sub(
    paste0(delim, "$BEGINDATA", delim, "0", delim),
    paste0(delim, "$BEGINDATA", delim, fmt(DATA.start), delim),
    text.segment, fixed = TRUE
  )
  text.segment <- sub(
    paste0(delim, "$ENDDATA", delim, "0", delim),
    paste0(delim, "$ENDDATA", delim, fmt(DATA.end), delim),
    text.segment, fixed = TRUE
  )

  # --- 4. Build 58-byte header ----------------------------------------------
  # Per FCS 3.1 spec: if any offset exceeds 8 characters, write 0 in the
  # header field and rely on the TEXT segment keywords instead.
  h_t <- if (nchar(fmt(TEXT.start)) > 8 || nchar(fmt(TEXT.end)) > 8) c(0L, 0L) else c(TEXT.start, TEXT.end)
  h_d <- if (nchar(fmt(DATA.start)) > 8 || nchar(fmt(DATA.end)) > 8) c(0L, 0L) else c(DATA.start, DATA.end)

  header <- paste0(
    sprintf("%-10s", "FCS3.1"),
    sprintf("%8d%8d", h_t[1], h_t[2]),
    sprintf("%8d%8d", h_d[1], h_d[2]),
    sprintf("%8d%8d", 0L, 0L)   # analysis segment offsets
  )

  # Validate: header must be exactly 58 bytes (ASCII only, so chars == bytes)
  if (nchar(header, "bytes") != 58L)
    stop("Internal error: FCS header is ", nchar(header, "bytes"),
         " bytes, expected 58. Please report this as a bug.")

  # --- 5. Hand off binary write to C++ -------------------------------------
  # fcs_rcpp_write_data() writes header + text_segment + data (transposed,
  # cast to float32, chunked) + footer.  swap=FALSE since $BYTEORD is
  # always "1,2,3,4" (little-endian) for files written by this package.
  fcs_rcpp_write_data(
    file_path    = file.path(output.dir, file.name),
    header       = header,
    text_segment = text.segment,
    data_mat     = mat,
    swap         = FALSE
  )

  invisible(NULL)
}


#' @title Append Events to an FCS File
#'
#' @description
#' Appends events to an FCS file whose header and TEXT segment are already
#' written, as little-endian 32-bit floats, and the closing 8-byte footer when
#' `footer = TRUE`. Lets `AutoSpectral::unmix.fcs()` write a file one chunk of
#' events at a time instead of holding the whole file in memory. The caller
#' writes the header and TEXT segment (with the final event count) and is
#' responsible for appending exactly that many events.
#'
#' @param file.path Character, path of the FCS file.
#' @param mat Numeric matrix, events x channels, in the file's channel order.
#' @param footer Logical, append the footer after the events. Default `FALSE`.
#'
#' @return `NULL`, invisibly.
#'
#' @export

fcs.append.data <- function( file.path, mat, footer = FALSE ) {
  mat <- as.matrix( mat )
  storage.mode( mat ) <- "double"
  fcs_rcpp_append_data( path.expand( file.path ), mat, isTRUE( footer ), FALSE )
  invisible( NULL )
}
