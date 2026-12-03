#' @useDynLib AutoSpectralRcpp, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# The BLAS the compiled code is linked to (OpenBLAS on Windows) runs each call
# on the calling thread: the kernels already run cells in parallel with OpenMP,
# and a multithreaded BLAS inside those threads would oversubscribe the cores.
.onLoad <- function( libname, pkgname ) {
  blas_single_thread_cpp()
  invisible( NULL )
}
