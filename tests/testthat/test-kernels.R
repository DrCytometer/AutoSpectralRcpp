test_that( "kernel.blas() names the BLAS the compiled code uses", {
  expect_true( kernel.blas() %in% c( "Accelerate", "OpenBLAS", "R" ) )
} )

test_that( "unmix.wls.fast() matches AutoSpectral::unmix.wls()", {
  s <- make.spectra()
  set.seed( 1 )
  raw <- matrix( stats::rexp( 400 * nrow( s ), 1 / 2000 ), 400 ) %*% s +
    matrix( stats::rnorm( 400 * ncol( s ), 0, 50 ), 400 )
  colnames( raw ) <- colnames( s )
  expect_equal( unname( unmix.wls.fast( raw, s ) ), unname( AutoSpectral::unmix.wls( raw, s ) ), tolerance = 1e-8 )
} )

test_that( "knn.fast() finds the same neighbours as FNN", {
  skip_if_not_installed( "FNN" )
  set.seed( 2 )
  data <- matrix( stats::rnorm( 3000 ), ncol = 3 )
  query <- matrix( stats::rnorm( 300 ), ncol = 3 )
  a <- knn.fast( data, query, k = 5L, threads = 2L )
  b <- FNN::get.knnx( data, query, k = 5L )
  expect_equal( a$nn.index, b$nn.index )
  expect_equal( a$nn.dist, b$nn.dist, tolerance = 1e-10 )
} )

test_that( "writeFCS() and readFCS() round-trip, and AutoSpectral's reader agrees", {
  mat <- matrix( ( 1:900 ) / 4, ncol = 9, dimnames = list( NULL, paste0( "C", 1:9 ) ) )
  dir <- tempfile( "fcs_" )
  dir.create( dir )
  keys <- list()
  for ( i in seq_len( ncol( mat ) ) ) {
    keys[[ paste0( "$P", i, "N" ) ]] <- colnames( mat )[ i ]
    keys[[ paste0( "$P", i, "R" ) ]] <- "262144"
  }
  writeFCS( mat, keys, "test.fcs", dir )
  path <- file.path( dir, "test.fcs" )
  a <- readFCS( path )
  expect_equal( unname( a ), unname( mat ) )
  expect_equal( colnames( a ), colnames( mat ) )
  expect_equal( unname( AutoSpectral::readFCS( path ) ), unname( mat ) )
  expect_equal( unname( readFCS( path, start.row = 5, end.row = 12 ) ), unname( mat[ 5:12, ] ) )
} )

test_that( "Spectral Correction's anchored slopes: compiled equals the R code", {
  anchored <- AutoSpectral:::.fix.anchored.slopes
  set.seed( 3 )
  n <- 20000
  m <- 6
  x <- c( stats::rnorm( 0.7 * n, 0, 300 ), stats::rlnorm( 0.3 * n, log( 2e4 ), 1 ) )
  slopes <- c( 0.01, 0.05, -0.02, 0, 0.2, 0.003 )
  Y <- outer( x, slopes ) + matrix( stats::rnorm( n * m, 0, 400 ), n )
  upper <- matrix( 1200, n, m )
  lower <- matrix( -1200, n, m )
  a <- anchored( x, Y, upper, rep( 1500, n ), rep( 0, m ), Threshold.lower = lower )
  b <- without.compiled( anchored )( x, Y, upper, rep( 1500, n ), rep( 0, m ), Threshold.lower = lower )
  expect_equal( a$slope, b$slope, tolerance = 1e-6 )
  expect_equal( a$se, b$se, tolerance = 1e-6 )
  expect_equal( a$n, b$n )
} )
