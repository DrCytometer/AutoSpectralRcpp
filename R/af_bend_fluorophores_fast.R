# af_bend_fluorophores_fast.R

#' @title AF Shape Bend of Per-Cell AF, Fast
#'
#' @description
#' Compiled counterpart of the AF shape bend in AutoSpectral's per-cell AF
#' (`AutoSpectral::unmix.per.cell.af()` with a bend from
#' `AutoSpectral::set.model.af.bend()`), parallelised over events with
#' OpenMP. AutoSpectral calls it when `use.rcpp = TRUE`; it is exported so
#' that AutoSpectral can reach it, not for direct use.
#'
#' In plain terms: in a high-AF cell the AF spectrum may differ a little from
#' the profile spectrum the cell was given, along a few learnt shapes. The
#' bend along those shapes is estimated from the detectors the panel cannot
#' explain and from the fluorophores that should be near zero, held to about
#' as much as AF of that brightness varies, and each fluorophore is corrected
#' by the bend estimated without its own value, so a real dim signal for a
#' dye is not taken for AF.
#'
#' The maths is that of AutoSpectral's bend: a noise-weighted, robust outside
#' term, a fluorophore term weighted by how likely each fluorophore is to be
#' near 0, the prior Normal(0, T), and a rank-one downdate per fluorophore.
#' Results equal the R code to rounding.
#'
#' @param leftover Numeric matrix, events x detectors, y - k a_j.
#' @param u Numeric matrix, events x fluorophores, the per-cell AF
#'   fluorophores.
#' @param mu Numeric matrix, events x detectors, the fitted signal.
#' @param t2 Numeric matrix, events x shapes, the bend's prior variance.
#' @param spectra Fluorophore spectra, fluorophores x detectors.
#' @param unmixing.matrix OLS unmixing matrix, fluorophores x detectors.
#' @param shapes Numeric matrix, shapes x detectors.
#' @param noise List with `sigma0.sq`, `g` and `c`, one value per detector.
#' @param spread Optional spillover spread, fluorophores x fluorophores.
#' @param robust.z Numeric, the Huber threshold in noise SDs.
#' @param robust.passes Integer, robust reweighting passes.
#' @param offset.sd Numeric, SDs above 0 within which a fluorophore counts as
#'   near 0.
#' @param threads Integer, OpenMP threads. Default `1`.
#'
#' @return Numeric matrix, events x fluorophores: the bent fluorophores.
#'
#' @export

af.bend.fluorophores.fast <- function( leftover, u, mu, t2, spectra, unmixing.matrix, shapes, noise,
                                       spread, robust.z, robust.passes, offset.sd, threads = 1L ) {
  dbl <- function( m ) { m <- unname( as.matrix( m ) ); storage.mode( m ) <- "double"; m }
  n.det <- ncol( spectra )
  cc <- as.numeric( noise$c )
  if ( length( cc ) == 1L ) cc <- rep( cc, n.det )
  out <- af_bend_fluorophores_cpp(
    dbl( leftover ), dbl( u ), dbl( mu ), dbl( t2 ), dbl( spectra ), dbl( unmixing.matrix ), dbl( shapes ),
    as.numeric( noise$sigma0.sq ), as.numeric( noise$g ), cc,
    if ( is.null( spread ) ) matrix( 0, 0, 0 ) else dbl( spread ),
    as.numeric( robust.z ), as.integer( robust.passes ), as.numeric( offset.sd ),
    n_threads = as.integer( max( threads, 1L ) ) )
  colnames( out ) <- colnames( u )
  out
}
