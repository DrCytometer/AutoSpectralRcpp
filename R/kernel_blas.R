# kernel_blas.R

#' @title BLAS Used by the Compiled Code
#'
#' @description
#' Reports which BLAS the package's compiled code uses, as chosen when the
#' package was built: Apple's Accelerate framework on macOS, the static
#' OpenBLAS shipped with Rtools on Windows, otherwise the BLAS R itself uses.
#' It serves the blocked kernels of the `"noise"` pipeline and every Armadillo
#' matrix operation in the package (the 1.9.x pipelines included); R's own
#' matrix operations keep R's BLAS. OpenBLAS runs each call on the calling
#' thread, since the kernels run cells in parallel. Install with the
#' environment variable `AUTOSPECTRALRCPP_R_BLAS=1` to use R's BLAS instead.
#'
#' @return Character, `"Accelerate"`, `"OpenBLAS"` or `"R"`.
#'
#' @export

kernel.blas <- function() kernel_blas_cpp()
