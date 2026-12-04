# unmix_m2pg_fast.R

#' @title Penalised GLS Rounds of M2pg, Fast
#'
#' @description
#' Compiled counterpart of the penalised GLS rounds of AutoSpectral's
#' `"noise"` pipeline (`AutoSpectral::unmix.m2pg()`), parallelised over
#' events with OpenMP. AutoSpectral calls it when `use.rcpp = TRUE`; it is
#' exported so that AutoSpectral can reach it, not for direct use.
#'
#' In plain terms: each cell is unmixed again with every detector counting
#' according to how noisy it is expected to be at that cell's signal, and
#' with a mild pull towards zero for fluorophores inside their negative's
#' spread, which is removed again from what is reported. Two rounds, each
#' using the previous round's signal for the weights.
#'
#' The maths is that of `AutoSpectral::unmix.m2pg()`: weights 1 / V(mu) from
#' the noise model, the positivity ridge lambda erfc(max(x, 0) /
#' sqrt(2 tau2)) / tau2, each fluorophore reported with its own ridge
#' removed, the AF solved with the fluorophores or kept fixed, and optional
#' shape terms integrated out by the Woodbury identity. Results equal the R
#' code to rounding.
#'
#' @param raw.data Numeric matrix, events x detectors, in the order of
#'   `spectra`.
#' @param spectra Fluorophore spectra, fluorophores x detectors.
#' @param x.start Numeric matrix, events x fluorophores, the start.
#' @param alpha Numeric vector, AF abundance per event, or `NULL` without AF.
#' @param af.index Integer vector, 1-based row of `af.spectra` per event, or
#'   `NULL` without AF.
#' @param af.spectra AF spectra, variants x detectors, or `NULL`.
#' @param noise List with `sigma0.sq`, `g` and `c`, one value per detector.
#' @param tau2 Numeric matrix, events x fluorophores, the variance of the
#'   negative, or `NULL` for no prior.
#' @param prior.lambda Numeric, strength of the positivity prior.
#' @param ceiling Numeric, the detector ceiling (`Inf` for none).
#' @param fixed.af Logical, keep the AF fixed and solve only the
#'   fluorophores.
#' @param n.iter Integer, number of rounds.
#' @param shapes Optional numeric matrix, shapes x detectors.
#' @param shape.var Optional numeric matrix, events x shapes, the prior
#'   variance of each shape term.
#' @param threads Integer, OpenMP threads. Default `1`.
#' @param lanes Integer, events solved together in the per-event solves: 8
#'   (default) or 4, or 0 for one event at a time. Same results to rounding.
#'
#' @return A list: `x` (events x fluorophores) and `alpha`.
#'
#' @export

unmix.m2pg.fast <- function( raw.data, spectra, x.start, alpha, af.index, af.spectra, noise, tau2,
                             prior.lambda, ceiling, fixed.af, n.iter = 2L, shapes = NULL,
                             shape.var = NULL, threads = 1L, lanes = 8L ) {
  dbl <- function( m ) { m <- unname( as.matrix( m ) ); storage.mode( m ) <- "double"; m }
  empty <- matrix( 0, 0, 0 )
  has.af <- !is.null( af.spectra ) && !is.null( af.index )
  n.det <- ncol( spectra )
  cc <- as.numeric( noise$c )
  if ( length( cc ) == 1L ) cc <- rep( cc, n.det )

  res <- unmix_m2pg_cpp(
    dbl( raw.data ), dbl( spectra ), dbl( x.start ),
    if ( has.af ) as.numeric( alpha ) else numeric( 0 ),
    if ( has.af ) as.integer( af.index ) else integer( 0 ),
    if ( has.af ) dbl( af.spectra ) else empty,
    as.numeric( noise$sigma0.sq ), as.numeric( noise$g ), cc,
    if ( is.null( tau2 ) ) empty else dbl( tau2 ),
    as.numeric( prior.lambda ), as.numeric( ceiling ), isTRUE( fixed.af ), as.integer( n.iter ),
    if ( is.null( shapes ) ) empty else dbl( shapes ),
    if ( is.null( shapes ) ) empty else dbl( shape.var ),
    n_threads = as.integer( max( threads, 1L ) ),
    lanes = as.integer( lanes )
  )
  res$alpha <- as.vector( res$alpha )
  res
}
