// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// Every product below is rounded before it is added or subtracted, so the
// numbers are R's whatever the compiler would otherwise fuse.
#if defined( __clang__ )
#pragma STDC FP_CONTRACT OFF
#endif

using namespace Rcpp;

namespace {

struct CheckJob {
  const double* u; const double* t_clear; R_xlen_t n_all;
  const int* dominant;                                 // per event (1-based, 0 for none), or null
  int n_pairs; const int* src; const int* ch;
  const double* marker; const double* floor_var; const double* line; const double* square;
  const double* base_in;
  int proportion; double line_min_slope; double line_band;
  int min_events; double k; double low; double high; double floor_share; double normal_tail;
  double* on_line_out; int* n_out; double* base_out; double* weight_out; double* after_out;
  double* part_out; double* after_part_out;
};

// The tail weight of z - part * lean, and the share more than k below zero
// through share_out.
double tail_weight_of( const std::vector<double>& z, const std::vector<double>& lean, int n, double part,
                       double start, const CheckJob& c, double* share_out ) {
  long below_k = 0, below_zero = 0;
  for ( int i = 0; i < n; ++i ) {
    double taken = part * lean[ i ];
    double v = z[ i ] - taken;
    below_k += v < -c.k;
    below_zero += v < 0.0;
  }
  double count = static_cast<double>( n );
  double share = static_cast<double>( below_k ) / count;
  double reference = std::max( start, std::min( 1.0, 2.0 * ( static_cast<double>( below_zero ) / count ) ) * c.normal_tail );
  double unit = std::max( std::sqrt( std::max( reference * ( 1.0 - reference ), 1.0 / count ) / count ), c.floor_share );
  double width = std::max( c.high - c.low, std::numeric_limits<double>::epsilon() );
  double t = std::min( std::max( ( ( share - reference ) / unit - c.low ) / width, 0.0 ), 1.0 );
  double curve = ( t * t ) * ( 3.0 - 2.0 * t );
  *share_out = share;
  return 1.0 - curve;
}

// Pairs are taken one at a time from `next` until none is left.
void run_checks( const CheckJob& c, std::atomic<int>& next ) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double eps = std::numeric_limits<double>::epsilon();
  std::vector<double> x, y, z, lean;
  for ( ;; ) {
    int p = next.fetch_add( 1 );
    if ( p >= c.n_pairs ) break;
    const int s = c.src[ p ];
    const double* xs = c.u + static_cast<std::size_t>( s ) * c.n_all;
    const double* ys = c.u + static_cast<std::size_t>( c.ch[ p ] ) * c.n_all;
    const double* clear = c.t_clear + static_cast<std::size_t>( s ) * c.n_all;
    x.clear();
    y.clear();
    for ( R_xlen_t i = 0; i < c.n_all; ++i ) {
      if ( xs[ i ] > clear[ i ] && ( c.dominant == nullptr || c.dominant[ i ] == s + 1 ) ) {
        x.push_back( xs[ i ] );
        y.push_back( ys[ i ] );
      }
    }
    int n = static_cast<int>( x.size() );
    c.n_out[ p ] = n;
    c.on_line_out[ p ] = nan;
    c.base_out[ p ] = c.base_in[ p ];
    c.weight_out[ p ] = nan;
    c.after_out[ p ] = nan;
    c.part_out[ p ] = 1.0;
    c.after_part_out[ p ] = nan;
    const double slope = c.marker[ p ];
    if ( c.proportion && std::fabs( slope ) >= c.line_min_slope && n >= c.min_events ) {
      long on_line = 0;
      for ( int i = 0; i < n; ++i ) {
        double lifted = slope * x[ i ];
        double off = std::fabs( y[ i ] - lifted );
        double xp = std::max( x[ i ], 0.0 );
        double linear = c.line[ p ] * xp;
        double curved = c.square[ p ] * xp;
        curved = curved * xp;
        double var = c.floor_var[ p ] + linear;
        var = var + curved;
        double band = c.line_band * std::sqrt( std::max( var, eps ) );
        on_line += off <= band;
      }
      c.on_line_out[ p ] = static_cast<double>( on_line ) / static_cast<double>( n );
    }
    if ( n < c.min_events || n < 1 ) continue;
    z.resize( n );
    lean.resize( n );
    long below_k = 0;
    for ( int i = 0; i < n; ++i ) {
      double xp = std::max( x[ i ], 0.0 );
      double linear = c.line[ p ] * xp;
      double curved = c.square[ p ] * xp;
      curved = curved * xp;
      double var = c.floor_var[ p ] + linear;
      var = var + curved;
      double sd = std::sqrt( std::max( var, eps ) );
      z[ i ] = y[ i ] / sd;
      double lifted = slope * xp;
      lean[ i ] = lifted / sd;
      below_k += z[ i ] < -c.k;
    }
    double base = c.base_in[ p ];
    if ( std::isnan( base ) ) base = static_cast<double>( below_k ) / static_cast<double>( n );
    c.base_out[ p ] = base;
    double after = 0.0;
    double weight = tail_weight_of( z, lean, n, 1.0, base, c, &after );
    c.weight_out[ p ] = weight;
    c.after_out[ p ] = after;
    if ( weight < 1.0 ) {
      // the largest part of the coefficient that keeps the whole weight
      double part = 0.0, top = 1.0, unused = 0.0;
      for ( int step = 0; step < 12; ++step ) {
        double middle = 0.5 * ( part + top );
        if ( tail_weight_of( z, lean, n, middle, base, c, &unused ) >= 1.0 ) part = middle;
        else top = middle;
      }
      c.part_out[ p ] = part;
      if ( part > 0.0 ) {
        double after_part = 0.0;
        tail_weight_of( z, lean, n, part, base, c, &after_part );
        c.after_part_out[ p ] = after_part;
      }
    }
  }
}

}  // namespace

//' Proportion Check and Hypernegative Weight of Candidate Coefficients (C++)
//'
//' @description
//' Compiled form of the checks AutoSpectral's Spectral Correction makes on
//' every candidate coefficient of phase one (`hypernegative.rule` "weight",
//' `hypernegative.scope` "pair"), with the same numbers. Each pair (a source
//' fluorophore into a target channel) is read on the source's clearly
//' positive events in place: the share of them within `line_band` noise SDs
//' of the coefficient's line (proportion check), and the tail weight, which
//' compares the share of them more than `k` noise SDs below zero once the
//' coefficient is taken out with the share before. Where the whole
//' coefficient loses weight, the largest part of it that keeps the whole
//' weight is found by bisection. An event's noise SD in the channel is
//' `sqrt( floor_var + line * x + square * x^2 )` at source brightness `x`.
//' Pairs are independent and are split across `n_threads` OpenMP threads,
//' with the same result for any `n_threads`.
//'
//' @param u Numeric matrix, events x fluorophores, the compensated
//'   abundances.
//' @param t_clear Numeric matrix, events x fluorophores, each event's
//'   clearly-positive boundary per fluorophore.
//' @param dominant Integer vector, the winning fluorophore per event
//'   (1-based, 0 for none), or NULL to judge every clearly positive event.
//' @param src,ch Integer vectors (0-based), the source and target of each
//'   pair.
//' @param marker Numeric vector, each pair's coefficient.
//' @param floor_var,line,square Numeric vectors, each pair's noise terms.
//' @param base_in Numeric vector, each pair's share more than `k` SDs below
//'   zero before any coefficient is taken out, NA to measure it here.
//' @param proportion bool, make the proportion check.
//' @param line_min_slope double, smallest coefficient the proportion check
//'   reads.
//' @param line_band double, half-width of the line in noise SDs.
//' @param min_events int, fewest events a pair is read on.
//' @param k,low,high,floor_share double, the tail weight's settings
//'   (`hypernegative.k`, `.low`, `.high`, `.floor`).
//' @param normal_tail double, `pnorm( -k )`.
//' @param n_threads int, OpenMP threads.
//'
//' @return A list of per-pair vectors: `n` the events read, `on_line` the
//'   proportion check's share (NaN when not read), `base`, `weight` and
//'   `after` the tail weight and the share below with the whole coefficient
//'   taken out, `part` the largest part that keeps the whole weight (1 when
//'   the whole does) and `after_part` the share below with that part taken
//'   out (NaN when no part passes). Pairs under `min_events` keep NaN.
//'
//' @export
// [[Rcpp::export]]
List fix_pair_checks_rcpp(
    NumericMatrix u, NumericMatrix t_clear, Nullable<IntegerVector> dominant, IntegerVector src, IntegerVector ch,
    NumericVector marker, NumericVector floor_var, NumericVector line, NumericVector square, NumericVector base_in,
    bool proportion, double line_min_slope, double line_band, int min_events, double k, double low, double high,
    double floor_share, double normal_tail, int n_threads = 1 ) {

  const int n_pairs = src.size();
  if ( ch.size() != n_pairs || marker.size() != n_pairs || floor_var.size() != n_pairs || line.size() != n_pairs ||
       square.size() != n_pairs || base_in.size() != n_pairs )
    stop( "The per-pair vectors must have one entry per pair." );
  if ( t_clear.nrow() != u.nrow() || t_clear.ncol() != u.ncol() )
    stop( "u and t_clear must have the same dimensions." );
  for ( int p = 0; p < n_pairs; ++p )
    if ( src[ p ] < 0 || src[ p ] >= u.ncol() || ch[ p ] < 0 || ch[ p ] >= u.ncol() )
      stop( "A pair names a fluorophore outside u." );

  const int* owner = nullptr;
  IntegerVector owner_vec;
  if ( dominant.isNotNull() ) {
    owner_vec = as<IntegerVector>( dominant.get() );
    if ( owner_vec.size() != u.nrow() ) stop( "dominant must have one entry per event." );
    owner = owner_vec.begin();
  }

  NumericVector on_line( n_pairs ), base( n_pairs ), weight( n_pairs ), after( n_pairs ), part( n_pairs ),
    after_part( n_pairs );
  IntegerVector n_out( n_pairs );

  CheckJob c{ u.begin(), t_clear.begin(), u.nrow(), owner, n_pairs, src.begin(), ch.begin(), marker.begin(),
              floor_var.begin(), line.begin(), square.begin(), base_in.begin(), proportion ? 1 : 0, line_min_slope,
              line_band, min_events, k, low, high, floor_share, normal_tail, on_line.begin(), n_out.begin(),
              base.begin(), weight.begin(), after.begin(), part.begin(), after_part.begin() };

  // The workers touch no R API: they read the inputs and write distinct
  // elements of the outputs through raw pointers.
  std::atomic<int> next( 0 );
#ifdef _OPENMP
  omp_set_num_threads( std::max( 1, std::min( n_threads, std::max( n_pairs, 1 ) ) ) );
#endif
#pragma omp parallel
{
  run_checks( c, next );
}

  return List::create( _["n"] = n_out, _["on_line"] = on_line, _["base"] = base, _["weight"] = weight,
                       _["after"] = after, _["part"] = part, _["after_part"] = after_part );
}
