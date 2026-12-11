// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// Exact selection-based median (stats::median() convention for even n),
// through a caller-owned scratch buffer.
static double anchored_median( std::vector<double>& scratch, const double* src, int n ) {

  std::copy( src, src + n, scratch.begin() );

  std::size_t half = static_cast<std::size_t>( n ) / 2;
  std::nth_element( scratch.begin(), scratch.begin() + half, scratch.begin() + n );

  if ( n % 2 == 1 ) return scratch[ half ];

  double upper = scratch[ half ];
  double lower = *std::max_element( scratch.begin(), scratch.begin() + half );
  return ( lower + upper ) / 2.0;
}

static double anchored_scale( const std::vector<double>& r, int n,
                              std::vector<double>& absdev, std::vector<double>& scratch ) {

  const double meps = std::numeric_limits<double>::epsilon();
  double med = anchored_median( scratch, r.data(), n );
  for ( int i = 0; i < n; ++i ) absdev[ i ] = std::fabs( r[ i ] - med );
  return std::max( anchored_median( scratch, absdev.data(), n ) / 0.6745, meps );
}

// Huber IRLS slope of a line through the origin, warm-started at `start`.
// Returns false (slope 0, se NA) when it does not converge.
static bool huber_origin( const double* xs, const double* ys, int n, double start,
                          double k, int max_iter, double tol, double& slope, double& se,
                          std::vector<double>& r, std::vector<double>& absdev,
                          std::vector<double>& scratch ) {

  const double meps = std::numeric_limits<double>::epsilon();
  double b = start;

  for ( int it = 0; it < max_iter; ++it ) {

    for ( int i = 0; i < n; ++i ) r[ i ] = ys[ i ] - b * xs[ i ];
    double scale = anchored_scale( r, n, absdev, scratch );

    double sxx = 0.0, sxy = 0.0;
    for ( int i = 0; i < n; ++i ) {
      double w = std::min( 1.0, k / std::max( std::fabs( r[ i ] / scale ), meps ) );
      sxx += w * xs[ i ] * xs[ i ];
      sxy += w * xs[ i ] * ys[ i ];
    }
    if ( !( sxx > 0.0 ) ) break;

    double b_new = sxy / sxx;
    bool settled = std::fabs( b_new - b ) < tol * std::max( std::fabs( b_new ), 1.0 );
    b = b_new;

    if ( settled ) {
      for ( int i = 0; i < n; ++i ) r[ i ] = ys[ i ] - b * xs[ i ];
      double s2 = anchored_scale( r, n, absdev, scratch );
      double wxx = 0.0;
      for ( int i = 0; i < n; ++i ) {
        double w = std::min( 1.0, k / std::max( std::fabs( r[ i ] / s2 ), meps ) );
        wxx += w * xs[ i ] * xs[ i ];
      }
      slope = b;
      se = s2 / std::sqrt( std::max( wxx, meps ) );
      return true;
    }
  }

  slope = 0.0;
  se = NA_REAL;
  return false;
}

// The anchored slope of one target: negativity decided with the current
// slope removed (a band about it from the second pass when lb is given), the
// anchor the median source and target values of the negative bulk events, a
// Huber line through it over the negative positive events; repeated up to
// max_mask_passes times. Scratch vectors hold at least max( nb, nk ) values.
static void anchored_target( const double* xbp, const double* yb, const double* tb, const double* lb, int nb,
                             const double* xkp, const double* yk, const double* tk, int nk,
                             double start, double max_coefficient, int max_mask_passes,
                             double mask_tolerance, int min_count, double k, int max_iter, double tol,
                             double& slope_out, int& n_out, double& se_out,
                             std::vector<double>& xs, std::vector<double>& ys, std::vector<double>& r,
                             std::vector<double>& absdev, std::vector<double>& scratch ) {

  const bool band = lb != nullptr;
  double slope_curr = start;
  if ( !std::isfinite( slope_curr ) || std::fabs( slope_curr ) > max_coefficient ) slope_curr = 0.0;

  double slope_res = NA_REAL, se_res = NA_REAL;
  int n_res = 0;

  for ( int pass = 0; pass <= max_mask_passes; ++pass ) {

    int nkn = 0;
    for ( int i = 0; i < nk; ++i ) {
      if ( yk[ i ] - slope_curr * xkp[ i ] < tk[ i ] ) { xs[ nkn ] = xkp[ i ]; ys[ nkn ] = yk[ i ]; ++nkn; }
    }

    int nbn = 0;
    for ( int i = 0; i < nb; ++i ) {
      double resid = yb[ i ] - slope_curr * xbp[ i ];
      bool keep = resid < tb[ i ];
      if ( keep && band && pass > 0 ) keep = resid > lb[ i ];
      if ( keep ) ++nbn;
    }

    if ( nkn < min_count || nbn < min_count ) break;

    double x0 = anchored_median( scratch, xs.data(), nkn );
    double y0 = anchored_median( scratch, ys.data(), nkn );

    int t = 0;
    for ( int i = 0; i < nb; ++i ) {
      double resid = yb[ i ] - slope_curr * xbp[ i ];
      bool keep = resid < tb[ i ];
      if ( keep && band && pass > 0 ) keep = resid > lb[ i ];
      if ( keep ) { xs[ t ] = xbp[ i ] - x0; ys[ t ] = yb[ i ] - y0; ++t; }
    }

    double slope_next = 0.0, se = NA_REAL;
    huber_origin( xs.data(), ys.data(), t, slope_curr, k, max_iter, tol, slope_next, se,
                  r, absdev, scratch );

    n_res = t;
    slope_res = slope_next;
    se_res = se;

    bool valid = std::fabs( slope_next ) <= max_coefficient;
    bool settled = std::fabs( slope_next - slope_curr ) <= mask_tolerance * std::fabs( slope_next );
    slope_curr = slope_next;

    if ( !valid || settled ) break;
  }

  slope_out = slope_res;
  se_out    = se_res;
  n_out     = n_res;
}


//' Anchored Spillover Slopes, One Source Against Every Target (C++)
//'
//' @description
//' Compiled form of AutoSpectral's `.fix.anchored.r()` (the anchored pair
//' estimator of `fix.my.unmix()`), with the same results. For each target:
//' the source-negative bulk events that are negative for the target, with
//' the current slope removed, give the anchor (their median source and
//' target values); a Huber line through the anchor is fitted to the clearly
//' positive source events that are negative for the target (upper
//' boundary), and after the first pass also above the target's lower
//' boundary (band); negativity is re-decided with the new slope up to
//' `max_mask_passes` times, stopping once the slope moves by less than
//' `mask_tolerance` of itself or leaves `max_coefficient`.
//'
//' The caller selects and subsamples the positive (`xb`, `Yb`, ...) and bulk
//' (`xk`, `Yk`, ...) events, so this draws no random numbers and gives the
//' same result for any `n_threads`.
//'
//' @param xb Numeric vector, the clearly positive events' source abundance.
//' @param Yb,Tb Numeric matrices (positive events x targets), their target
//'   abundance and the target's upper boundary.
//' @param Lb Numeric matrix of the same shape, the target's lower boundary,
//'   or `NULL` for a one-sided cut.
//' @param xk Numeric vector, the bulk events' source abundance.
//' @param Yk,Tk Numeric matrices (bulk events x targets), as `Yb`, `Tb`.
//' @param start_slope Numeric vector (targets), warm starts.
//' @param max_coefficient double, largest accepted coefficient.
//' @param max_mask_passes int, negativity re-decisions after the first fit.
//' @param mask_tolerance double, relative slope change that ends them.
//' @param min_count int, fewest target-negative positive and bulk events.
//' @param k,max_iter,tol Huber tuning constant, IRLS iterations and
//'   tolerance.
//' @param n_threads int, OpenMP threads across targets. Default `1`.
//'
//' @return A list with `slope`, `n` and `se` per target; `slope` and `se`
//'   are `NA` where fewer than `min_count` events were target-negative on
//'   the first pass.
//'
//' @export
// [[Rcpp::export]]
List fix_anchored_batch_rcpp(
    NumericVector xb, NumericMatrix Yb, NumericMatrix Tb, Nullable<NumericMatrix> Lb,
    NumericVector xk, NumericMatrix Yk, NumericMatrix Tk,
    NumericVector start_slope,
    double max_coefficient = 0.5,
    int max_mask_passes    = 3,
    double mask_tolerance  = 0.05,
    int min_count          = 25,
    double k               = 1.345,
    int max_iter           = 100,
    double tol             = 1e-4,
    int n_threads          = 1 ) {

  const int nb = xb.size();
  const int nk = xk.size();
  const int m  = Yb.ncol();

  const bool band = Lb.isNotNull();
  NumericMatrix Lmat;
  if ( band ) Lmat = as<NumericMatrix>( Lb.get() );

  const double* xbp = xb.begin();
  const double* xkp = xk.begin();
  const double* ybp = Yb.begin();
  const double* tbp = Tb.begin();
  const double* lbp = band ? Lmat.begin() : nullptr;
  const double* ykp = Yk.begin();
  const double* tkp = Tk.begin();
  const double* stp = start_slope.begin();

  NumericVector slope_out( m, NA_REAL );
  NumericVector se_out( m, NA_REAL );
  IntegerVector n_out( m, 0 );
  double* slope_ptr = slope_out.begin();
  double* se_ptr    = se_out.begin();
  int*    n_ptr     = n_out.begin();

#ifdef _OPENMP
  omp_set_num_threads( std::max( n_threads, 1 ) );
#endif

#pragma omp parallel
{
  const int cap = std::max( nb, nk );
  std::vector<double> xs( cap ), ys( cap ), r( cap ), absdev( cap ), scratch( cap );

#pragma omp for schedule(dynamic)
  for ( int j = 0; j < m; ++j ) {

    // R matrices are column-major: each target's column is contiguous.
    const std::size_t ob = static_cast<std::size_t>( j ) * nb;
    const std::size_t ok = static_cast<std::size_t>( j ) * nk;
    anchored_target( xbp, ybp + ob, tbp + ob, band ? lbp + ob : nullptr, nb,
                     xkp, ykp + ok, tkp + ok, nk, stp[ j ], max_coefficient, max_mask_passes,
                     mask_tolerance, min_count, k, max_iter, tol,
                     slope_ptr[ j ], n_ptr[ j ], se_ptr[ j ], xs, ys, r, absdev, scratch );
  }
} // omp parallel

  return List::create( _[ "slope" ] = slope_out, _[ "n" ] = n_out, _[ "se" ] = se_out );
}


// stats::quantile( type = 7 ) of v[0..n) (v is reordered), as R computes it:
// x[lo] + h ( x[hi] - x[lo] ) written as ( 1 - h ) x[lo] + h x[hi].
static double type7_quantile( std::vector<double>& v, int n, double q ) {
  if ( n <= 0 ) return NA_REAL;
  double index = static_cast<double>( n - 1 ) * q;
  int lo = static_cast<int>( std::floor( index ) );
  int hi = static_cast<int>( std::ceil( index ) );
  lo = std::min( std::max( lo, 0 ), n - 1 );
  hi = std::min( std::max( hi, 0 ), n - 1 );
  std::nth_element( v.begin(), v.begin() + lo, v.begin() + n );
  double a = v[ lo ];
  if ( hi == lo ) return a;
  double b = *std::min_element( v.begin() + lo + 1, v.begin() + n );
  double h = index - lo;
  if ( !( h > 0.0 ) || b == a ) return a;
  return ( 1.0 - h ) * a + h * b;
}

//' Pair Slopes of One Source With Their Diagnostics (C++)
//'
//' @description
//' Compiled form of AutoSpectral's `.sc.envelope.slopes()` per-target work
//' for Spectral Correction (`fix.my.unmix()`), with the same results. The
//' events are read in place: `u`, `tm` and `ntm` are the events x
//' fluorophores abundances and upper and lower per-event boundaries, and
//' every event list holds 0-based row numbers chosen by the caller (which
//' draws the random subsamples, so this draws none).
//'
//' For each target channel: the anchored Huber slope (as
//' `fix_anchored_batch_rcpp()`, from the `bright` and `bulk` events, with a
//' band when `ntm` is given); with that slope as the current one (0 where
//' not finite or above `max_coefficient`), an event is negative for the
//' target when its value less the slope's share of the source is below the
//' upper boundary; `coverage`, the negative share of the `top` events (1
//' when there are none); `span`, the source's range over the negative
//' events among `span_events` (0 when there are none); and per bin `b`
//' (events `bin_events[ bin_offsets[ b ] .. bin_offsets[ b + 1 ] )`) the
//' number of negative events, the `compare_q` quantile of all the bin's
//' values, and the `envelope_q` (and with `want_scale` the `scale_q`)
//' quantile of the negative ones, `NA` under `min_bin_negative`.
//' Quantiles are `stats::quantile( type = 7 )`.
//'
//' @param u,tm Numeric matrices, events x fluorophores.
//' @param ntm Numeric matrix of the same shape or `NULL`.
//' @param src int, the source's column (0-based).
//' @param chans Integer vector, the target columns (0-based).
//' @param bright,bulk Integer vectors, rows of the clearly positive and the
//'   bulk events used for the anchored slopes (empty: slopes `NA`).
//' @param start_slope Numeric vector (targets), warm starts.
//' @param max_coefficient,max_mask_passes,mask_tolerance,min_count,k,max_iter,tol
//'   As in `fix_anchored_batch_rcpp()`.
//' @param top Integer vector, rows of the brightest third of the source.
//' @param bin_events,bin_offsets Integer vectors, the bins' rows and where
//'   each bin starts (length bins + 1).
//' @param compare_q,envelope_q,scale_q Quantiles.
//' @param want_scale bool, compute the `scale_q` quantile.
//' @param min_bin_negative int, fewest negative events for a bin quantile.
//' @param span_events Integer vector, rows over which `span` is read.
//' @param n_threads int, OpenMP threads across targets.
//'
//' @return A list: `slope`, `n`, `se`, `coverage`, `span` (per target) and
//'   `neg_n`, `med`, `env`, `scale` (bins x targets).
//'
//' @export
// [[Rcpp::export]]
List fix_envelope_source_rcpp(
    NumericMatrix u, NumericMatrix tm, Nullable<NumericMatrix> ntm, int src, IntegerVector chans,
    IntegerVector bright, IntegerVector bulk, NumericVector start_slope,
    double max_coefficient, int max_mask_passes, double mask_tolerance, int min_count,
    double k, int max_iter, double tol,
    IntegerVector top, IntegerVector bin_events, IntegerVector bin_offsets,
    double compare_q, double envelope_q, double scale_q, bool want_scale, int min_bin_negative,
    IntegerVector span_events, int n_threads = 1 ) {

  const std::size_t n_all = static_cast<std::size_t>( u.nrow() );
  const int m = chans.size();
  const int nb = bright.size();
  const int nk = bulk.size();
  const int n_bins = std::max( static_cast<int>( bin_offsets.size() ) - 1, 0 );
  const int ntop = top.size();
  const int nspan = span_events.size();

  const bool band = ntm.isNotNull();
  NumericMatrix L;
  if ( band ) L = as<NumericMatrix>( ntm.get() );
  const double* up = u.begin();
  const double* tp = tm.begin();
  const double* lp = band ? L.begin() : nullptr;
  const double* x = up + static_cast<std::size_t>( src ) * n_all;
  const int* ch = chans.begin();

  NumericVector slope_out( m, NA_REAL ), se_out( m, NA_REAL ), coverage_out( m, 1.0 ), span_out( m, 0.0 );
  IntegerVector n_out( m, 0 );
  NumericMatrix neg_n( n_bins, m ), med( n_bins, m ), env( n_bins, m ), scale( n_bins, m );
  std::fill( scale.begin(), scale.end(), NA_REAL );
  double* slope_ptr = slope_out.begin();
  double* se_ptr = se_out.begin();
  int* n_ptr = n_out.begin();
  double* cov_ptr = coverage_out.begin();
  double* span_ptr = span_out.begin();
  double* negn_ptr = neg_n.begin();
  double* med_ptr = med.begin();
  double* env_ptr = env.begin();
  double* scale_ptr = scale.begin();
  const int* brp = bright.begin();
  const int* bkp = bulk.begin();
  const int* topp = top.begin();
  const int* binp = bin_events.begin();
  const int* offp = bin_offsets.begin();
  const int* spp = span_events.begin();
  const double* stp = start_slope.begin();

  std::vector<double> xb( nb ), xk( nk );
  for ( int i = 0; i < nb; ++i ) xb[ i ] = x[ brp[ i ] ];
  for ( int i = 0; i < nk; ++i ) xk[ i ] = x[ bkp[ i ] ];

  int cap_bin = 0;
  for ( int b = 0; b < n_bins; ++b ) cap_bin = std::max( cap_bin, offp[ b + 1 ] - offp[ b ] );

#ifdef _OPENMP
  omp_set_num_threads( std::max( n_threads, 1 ) );
#endif

#pragma omp parallel
{
  const int cap = std::max( std::max( nb, nk ), 1 );
  std::vector<double> xs( cap ), ys( cap ), r( cap ), absdev( cap ), scratch( cap );
  std::vector<double> yb( nb ), tb( nb ), lb( band ? nb : 0 ), yk( nk ), tk( nk );
  std::vector<double> all( cap_bin ), neg( cap_bin ), neg_copy( cap_bin );

#pragma omp for schedule(dynamic)
  for ( int j = 0; j < m; ++j ) {

    const std::size_t col = static_cast<std::size_t>( ch[ j ] ) * n_all;
    const double* y = up + col;
    const double* t = tp + col;

    if ( nb > 0 && nk > 0 ) {
      for ( int i = 0; i < nb; ++i ) {
        yb[ i ] = y[ brp[ i ] ];
        tb[ i ] = t[ brp[ i ] ];
        if ( band ) lb[ i ] = lp[ col + brp[ i ] ];
      }
      for ( int i = 0; i < nk; ++i ) {
        yk[ i ] = y[ bkp[ i ] ];
        tk[ i ] = t[ bkp[ i ] ];
      }
      anchored_target( xb.data(), yb.data(), tb.data(), band ? lb.data() : nullptr, nb,
                       xk.data(), yk.data(), tk.data(), nk, stp[ j ], max_coefficient, max_mask_passes,
                       mask_tolerance, min_count, k, max_iter, tol,
                       slope_ptr[ j ], n_ptr[ j ], se_ptr[ j ], xs, ys, r, absdev, scratch );
    }

    double v = slope_ptr[ j ];
    const double sm = ( std::isfinite( v ) && std::fabs( v ) <= max_coefficient ) ? v : 0.0;
    auto negative = [ & ]( int i ) { return y[ i ] - sm * x[ i ] < t[ i ]; };

    if ( ntop > 0 ) {
      int count = 0;
      for ( int i = 0; i < ntop; ++i ) count += negative( topp[ i ] ) ? 1 : 0;
      cov_ptr[ j ] = static_cast<double>( count ) / ntop;
    }
    if ( nspan > 0 ) {
      double lo = R_PosInf, hi = R_NegInf;
      int count = 0;
      for ( int i = 0; i < nspan; ++i ) {
        int ev = spp[ i ];
        if ( negative( ev ) ) {
          lo = std::min( lo, x[ ev ] );
          hi = std::max( hi, x[ ev ] );
          ++count;
        }
      }
      span_ptr[ j ] = count > 1 ? hi - lo : 0.0;
    }
    for ( int b = 0; b < n_bins; ++b ) {
      int na = 0, nn = 0;
      for ( int q = offp[ b ]; q < offp[ b + 1 ]; ++q ) {
        int ev = binp[ q ];
        all[ na++ ] = y[ ev ];
        if ( negative( ev ) ) neg[ nn++ ] = y[ ev ];
      }
      const std::size_t at = static_cast<std::size_t>( j ) * n_bins + b;
      negn_ptr[ at ] = nn;
      med_ptr[ at ] = type7_quantile( all, na, compare_q );
      if ( want_scale ) std::copy( neg.begin(), neg.begin() + nn, neg_copy.begin() );
      env_ptr[ at ] = nn >= std::max( min_bin_negative, 1 ) ? type7_quantile( neg, nn, envelope_q ) : NA_REAL;
      if ( want_scale )
        scale_ptr[ at ] = nn >= std::max( min_bin_negative, 1 ) ? type7_quantile( neg_copy, nn, scale_q ) : NA_REAL;
    }
  }
} // omp parallel

  return List::create( _[ "slope" ] = slope_out, _[ "n" ] = n_out, _[ "se" ] = se_out,
                       _[ "coverage" ] = coverage_out, _[ "span" ] = span_out, _[ "neg_n" ] = neg_n,
                       _[ "med" ] = med, _[ "env" ] = env, _[ "scale" ] = scale );
}
