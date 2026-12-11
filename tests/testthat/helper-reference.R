# Synthetic spectra: Gaussian peaks over the detectors, each row peak 1.
make.spectra <- function( n.fluor = 6L, n.det = 24L, width = 2.5 ) {
  peaks <- seq( 3, n.det - 2, length.out = n.fluor )
  s <- t( vapply( peaks, function( p ) exp( -0.5 * ( ( seq_len( n.det ) - p ) / width )^2 ), numeric( n.det ) ) )
  s <- s / apply( s, 1, max )
  dimnames( s ) <- list( paste0( "F", seq_len( n.fluor ) ), paste0( "D", seq_len( n.det ), "-A" ) )
  s
}

# A copy of an AutoSpectral function that cannot see AutoSpectralRcpp, so it
# runs its pure R code.
without.compiled <- function( f ) {
  env <- new.env( parent = environment( f ) )
  env$requireNamespace <- function( package, lib.loc = NULL, quietly = FALSE ) {
    if ( identical( package, "AutoSpectralRcpp" ) ) FALSE
    else base::requireNamespace( package, lib.loc = lib.loc, quietly = quietly )
  }
  environment( f ) <- env
  f
}
