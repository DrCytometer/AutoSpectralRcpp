#include <Rcpp.h>
#include <algorithm>
#include <cmath>

using namespace Rcpp;

//' Lasso Path by Coordinate Descent on the Gram Matrix (C++)
//'
//' @description
//' Compiled form of AutoSpectral's `.lasso.cd.path()`, with the same
//' numbers: for each `lambda` in turn, warm-started from the previous one,
//' each coefficient is set to the soft-threshold of its partial gradient,
//' `beta_k = S( grad_k + d_k beta_k, lambda ) / d_k`, and the gradient is
//' updated by the Gram column, until no coefficient moves by `tol` in a
//' sweep or `max_iter` sweeps have run.
//'
//' @param G Numeric matrix, the Gram matrix of the standardised predictors
//'   divided by the event count.
//' @param grad0 Numeric vector, the predictors' cross-product with the
//'   centred response, divided by the event count.
//' @param d Numeric vector, the diagonal used in the update (no zeros).
//' @param lambdas Numeric vector, the path, largest first.
//' @param tol double, largest coefficient change that ends a lambda.
//' @param max_iter int, most sweeps per lambda.
//'
//' @return Numeric matrix, predictors x lambdas.
//'
//' @export
// [[Rcpp::export]]
NumericMatrix fix_lasso_path_rcpp( NumericMatrix G, NumericVector grad0, NumericVector d, NumericVector lambdas,
                                   double tol = 1e-7, int max_iter = 1000 ) {
  const int p = G.ncol();
  const int L = lambdas.size();
  NumericMatrix out( p, L );
  std::vector<double> beta( p, 0.0 ), grad( grad0.begin(), grad0.end() );
  const double* g = G.begin();
  for ( int li = 0; li < L; ++li ) {
    const double lam = lambdas[ li ];
    for ( int sweep = 0; sweep < max_iter; ++sweep ) {
      double max_change = 0.0;
      for ( int k = 0; k < p; ++k ) {
        const double old = beta[ k ];
        const double z = grad[ k ] + d[ k ] * old;
        const double shrunk = std::max( std::fabs( z ) - lam, 0.0 );
        const double sgn = ( z > 0.0 ) - ( z < 0.0 );
        const double now = sgn * shrunk / d[ k ];
        if ( now != old ) {
          const double delta = now - old;
          const double* col = g + static_cast<std::size_t>( k ) * p;
          for ( int i = 0; i < p; ++i ) grad[ i ] -= col[ i ] * delta;
          beta[ k ] = now;
        }
        max_change = std::max( max_change, std::fabs( now - old ) );
      }
      if ( max_change < tol ) break;
    }
    for ( int k = 0; k < p; ++k ) out( k, li ) = beta[ k ];
  }
  return out;
}
