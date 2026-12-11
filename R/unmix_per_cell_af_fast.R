# unmix_per_cell_af_fast.R

#' @title Per-Cell AF Unmixing With the Noise Model, Fast
#'
#' @description
#' Compiled counterpart of the per-cell AF step of AutoSpectral's `"noise"`
#' pipeline (`AutoSpectral::unmix.per.cell.af()`), parallelised over events
#' with OpenMP. AutoSpectral calls it when `use.rcpp = TRUE`; it is exported
#' so that AutoSpectral can reach it, not for direct use.
#'
#' In plain terms: each cell gets the AF spectrum from the AF profile that
#' best explains the part of its signal the fluorophores do not, judged
#' without the fluorophores the cell is clearly positive for (when the
#' profile has a negative envelope). The AF abundance is either clamped at 0
#' or the noise-aware estimate, which pulls noisy AF readings on bright cells
#' towards the AF typical of cells of that size in the sample. The chosen AF
#' is then removed from the fluorophore abundances.
#'
#' The maths is that of `AutoSpectral::unmix.per.cell.af()`: the joint L2
#' score or the positivity-weighted score, the posterior mean under the
#' sample's two-component prior truncated at 0, and Frisch-Waugh-Lovell
#' removal of the AF's in-span projection. Results equal the R code to
#' rounding; a variant whose score ties another's to within rounding may be
#' chosen differently.
#'
#' @param raw.data Numeric matrix, events x detectors, in the order of
#'   `af.library$spectra`.
#' @param af.library List of precomputed library terms, as built by
#'   AutoSpectral: `spectra` (fluorophores x detectors), `af` (variants x
#'   detectors), `U` (OLS unmixing matrix), `v` (fluorophores x variants),
#'   `r` (detectors x variants), `r.dots`, `k.denom`, `w`, `c.fluor`, and
#'   `envelope` (`NULL`, or a list with `null.var` (3 rows per AF profile x
#'   fluorophores), `spread` (fluorophores x fluorophores or `NULL`) and
#'   `mean.row` (the library row of each profile's mean AF spectrum)).
#' @param posterior Optional list for the noise-aware abundance: `prior`
#'   (with `intercept`, `slope`, `tau2`, `delta`, `tau2.broad`, `pi.broad`,
#'   `choice.shrinkage`, `k.typical`, `log.ssc.median`), and per detector
#'   `sigma0.sq`, `g` and `c`. `NULL` clamps the AF abundance at 0.
#' @param log.ssc Optional numeric vector, log SSC per event. `NULL` uses the
#'   prior's median for every event.
#' @param threads Integer, OpenMP threads. Default `1`.
#' @param return.variance Logical, with the positivity score (an envelope in
#'   `af.library`) also return `null.var`: per event and fluorophore, the
#'   variance of the negative at the mean AF (the envelope at the mean-row AF
#'   abundance plus the spread at the mean-row position; with several
#'   profiles, the first profile's), which M2pg uses for its positivity
#'   ridge. Default `FALSE`.
#'
#' @return A list: `fluorophores` (events x fluorophores), `af` and
#'   `af.index` (1-based row of the AF profile), and `null.var` (events x
#'   fluorophores) when `return.variance` applies.
#'
#' @export

unmix.per.cell.af.fast <- function( raw.data, af.library, posterior = NULL, log.ssc = NULL,
                                    threads = 1L, return.variance = FALSE ) {
  lib <- af.library
  env <- lib$envelope
  positivity <- !is.null( env )
  n.fluor <- nrow( lib$spectra )
  n.det <- ncol( lib$spectra )

  null.var <- if ( positivity ) unname( as.matrix( env$null.var ) ) else matrix( 0, 0, 0 )
  spread <- if ( positivity && !is.null( env$spread ) ) unname( as.matrix( env$spread ) ) else
    matrix( 0, 0, 0 )
  mean.row <- if ( positivity ) as.integer( env$mean.row ) else integer( 0 )

  use.posterior <- !is.null( posterior )
  if ( use.posterior ) {
    p <- posterior$prior
    prior <- as.numeric( c( p$intercept, p$slope, p$tau2, p$delta, p$tau2.broad, p$pi.broad,
                            p$choice.shrinkage, p$k.typical, p$log.ssc.median ) )
    if ( length( prior ) != 9L || any( !is.finite( prior ) ) )
      stop( "The AF prior is incomplete or not finite.", call. = FALSE )
    sigma0.sq <- as.numeric( posterior$sigma0.sq )
    g <- as.numeric( posterior$g )
    cc <- as.numeric( posterior$c )
    if ( length( cc ) == 1L ) cc <- rep( cc, n.det )
  } else {
    prior <- numeric( 0 )
    sigma0.sq <- g <- cc <- numeric( 0 )
  }
  ssc <- if ( is.null( log.ssc ) ) numeric( 0 ) else as.numeric( log.ssc )
  if ( length( ssc ) && length( ssc ) != nrow( raw.data ) )
    stop( "log.ssc must have one value per event.", call. = FALSE )

  raw <- as.matrix( raw.data )
  storage.mode( raw ) <- "double"

  res <- unmix_per_cell_af_cpp(
    raw, unname( as.matrix( lib$spectra ) ), unname( as.matrix( lib$af ) ),
    unname( as.matrix( lib$U ) ), unname( as.matrix( lib$v ) ), unname( as.matrix( lib$r ) ),
    as.numeric( lib$r.dots ), as.numeric( lib$k.denom ), as.numeric( lib$w ),
    as.numeric( lib$c.fluor ),
    positivity, null.var, spread, mean.row,
    use.posterior, sigma0.sq, g, cc, prior, ssc,
    n_threads = as.integer( max( threads, 1L ) ),
    return_variance = isTRUE( return.variance )
  )
  res$af <- as.vector( res$af )
  colnames( res$fluorophores ) <- rownames( lib$spectra )
  if ( !is.null( res$null.var ) ) colnames( res$null.var ) <- rownames( lib$spectra )
  res
}
