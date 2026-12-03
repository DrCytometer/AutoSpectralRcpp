#include <RcppArmadillo.h>
#include <Rmath.h>
#include <cmath>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using namespace arma;

// Per-cell AF unmixing of the AutoSpectral "noise" pipeline: compiled
// counterpart of AutoSpectral's .per.cell.af() (unmix_per_cell_af.R and
// af_prior.R). The AF library terms (U, v, r, the floored denominators, the
// covariance weights), the negative envelope and the noise arrays are
// computed once per library in R and passed in; this file does the per-cell
// work in an OpenMP loop.
//
// For each cell y (raw detector values):
//   u      = U y, the AF-free OLS unmix;
//   resid  = y - S' max(u, 0);
//   k_j    = max(y . r_j / D_j, 0) for every AF variant j;
//   e_res  = proportional raw-space residual after removing k_j r_j.
// The AF variant is chosen by one of two scores.
//   Joint L2 (no envelope): e_fluor * e_res, with e_fluor the proportional
//   covariance-weighted fluorophore error; strict minimum, first wins.
//   Positivity-weighted (envelope): log(e_fluor + 1e-12) + log(e_res + 1e-12)
//   where every fluorophore's weight w_f is multiplied by (1 - p_f),
//   p_f = erf(max(x_f, 0) / sqrt(2 var_f)), x = u - k_m v_m (mean AF row m
//   removed), var_f = c0 + c1 k_m + c2 k_m^2 + sum_a SS[a, f] max(x_a, 0);
//   the first variant within 1e-9 of the minimum wins.
// The AF abundance is either the clamped reading max(y . r_b / D_b, 0) or the
// posterior mean of the unclamped reading under the sample's two-component
// normal prior truncated at 0, with the reading's sampling variance from the
// noise model times the choice shrinkage. The fluorophores are u - k v_b.

namespace {

const double kTiny     = 1e-300;
const double kVarFloor = 1e-24;
const double kLog2Pi   = std::log(2.0 * M_PI);

// Mean of one prior component's posterior truncated at 0, and its log mass
// (prior weight x likelihood of k_hat x posterior mass above 0).
inline void posterior_component(double k_hat, double s2, double m, double var,
                                double weight, double& log_mass,
                                double& cond_mean) {
  double tot  = var + s2;
  double w    = var / tot;
  double mu_p = m + w * (k_hat - m);
  double sd_p = std::sqrt(std::max(w * s2, kTiny));
  double a    = -mu_p / sd_p;
  double above = R::pnorm(a, 0.0, 1.0, 0, 1);
  double d = k_hat - m;
  log_mass = std::log(std::max(weight, kTiny)) - 0.5 * (kLog2Pi + std::log(tot)) -
             0.5 * d * d / tot + above;
  double a_c = std::max(a, -26.0 * M_SQRT2);
  double mills = std::exp(R::dnorm(a_c, 0.0, 1.0, 1) - R::pnorm(a_c, 0.0, 1.0, 0, 1));
  cond_mean = mu_p + sd_p * mills;
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List unmix_per_cell_af_cpp(const arma::mat& raw_data,
                                 const arma::mat& spectra,
                                 const arma::mat& af_spectra,
                                 const arma::mat& unmixing_matrix,
                                 const arma::mat& v_library,
                                 const arma::mat& r_library,
                                 const arma::vec& r_dots,
                                 const arma::vec& k_denom,
                                 const arma::vec& fluor_weights,
                                 const arma::vec& c_fluor,
                                 bool positivity,
                                 const arma::mat& null_var,
                                 const arma::mat& spread,
                                 int mean_row,
                                 bool posterior,
                                 const arma::vec& sigma0_sq,
                                 const arma::vec& noise_g,
                                 const arma::vec& noise_c,
                                 const arma::vec& prior,
                                 const arma::vec& log_ssc,
                                 int n_threads = 1) {

  const int n_cells    = raw_data.n_rows;
  const int n_channels = raw_data.n_cols;
  const int n_fluors   = spectra.n_rows;
  const int n_af       = af_spectra.n_rows;

  if (spectra.n_cols != (uword)n_channels || af_spectra.n_cols != (uword)n_channels ||
      unmixing_matrix.n_rows != (uword)n_fluors || unmixing_matrix.n_cols != (uword)n_channels ||
      v_library.n_rows != (uword)n_fluors || v_library.n_cols != (uword)n_af ||
      r_library.n_rows != (uword)n_channels || r_library.n_cols != (uword)n_af ||
      r_dots.n_elem != (uword)n_af || k_denom.n_elem != (uword)n_af ||
      fluor_weights.n_elem != (uword)n_fluors || c_fluor.n_elem != (uword)n_af)
    Rcpp::stop("unmix_per_cell_af_cpp: the AF library terms do not match the data dimensions.");

  const bool has_spread = positivity && spread.n_rows == (uword)n_fluors &&
                          spread.n_cols == (uword)n_fluors;
  const int m = mean_row - 1;
  if (positivity) {
    if (null_var.n_rows != 3 || null_var.n_cols != (uword)n_fluors)
      Rcpp::stop("unmix_per_cell_af_cpp: null_var must be 3 x fluorophores.");
    if (m < 0 || m >= n_af)
      Rcpp::stop("unmix_per_cell_af_cpp: mean_row is outside the AF library.");
  }

  // Prior: intercept, slope, tau2, delta, tau2 broad, pi broad, choice
  // shrinkage, typical k, median log SSC.
  bool use_c = false;
  vec var_a, var_bk;
  mat var_W, r2;
  double p_int = 0, p_slope = 0, p_tau2 = 0, p_delta = 0, p_tau2b = 0, p_pib = 0,
         p_shrink = 1, k_typ = 0, p_lssc_med = 0;
  const bool has_lssc = log_ssc.n_elem == (uword)n_cells;
  if (posterior) {
    if (prior.n_elem != 9)
      Rcpp::stop("unmix_per_cell_af_cpp: prior must hold 9 values.");
    if (sigma0_sq.n_elem != (uword)n_channels || noise_g.n_elem != (uword)n_channels ||
        noise_c.n_elem != (uword)n_channels)
      Rcpp::stop("unmix_per_cell_af_cpp: the noise arrays must have one value per detector.");
    p_int = prior[0]; p_slope = prior[1]; p_tau2 = prior[2]; p_delta = prior[3];
    p_tau2b = prior[4]; p_pib = prior[5]; p_shrink = prior[6];
    k_typ = std::max(prior[7], 0.0); p_lssc_med = prior[8];
    use_c = any(noise_c != 0.0);
    r2 = square(r_library);                              // channels x variants
    if (!use_c) {
      // sum_d r2_dj V_d(mu) splits into a per-variant constant plus u+ . W_j.
      var_a = r2.t() * sigma0_sq;
      var_bk = (r2 % af_spectra.t()).t() * noise_g;
      var_a += k_typ * var_bk;
      var_W = spectra * (r2.each_col() % noise_g);       // fluors x variants
    }
  }

  const mat Y_t  = raw_data.t();          // channels x cells
  const mat S_t  = spectra.t();           // channels x fluors
  const mat AF_t = af_spectra.t();        // channels x variants
  const mat v_sq = square(v_library);     // fluors x variants

  mat fluor_out(n_cells, n_fluors);
  vec af_out(n_cells);
  Rcpp::IntegerVector idx_out(n_cells);
  double* f_ptr = fluor_out.memptr();
  double* a_ptr = af_out.memptr();
  int* i_ptr = idx_out.begin();

#ifdef _OPENMP
  omp_set_num_threads(std::max(n_threads, 1));
#endif

#pragma omp parallel
{
  vec u(n_fluors), u_pos(n_fluors), wt(n_fluors), xpos(n_fluors), var(n_fluors);
  vec resid(n_channels), signal(n_channels);
  vec num(n_af), kk(n_af), score(n_af);

#pragma omp for schedule(static)
  for (int i = 0; i < n_cells; ++i) {
    const double* y = Y_t.colptr(i);

    for (int f = 0; f < n_fluors; ++f) {
      double s = 0.0;
      for (int c = 0; c < n_channels; ++c) s += unmixing_matrix(f, c) * y[c];
      u[f] = s;
      u_pos[f] = s > 0.0 ? s : 0.0;
    }
    double base_res = 1e-6;
    for (int c = 0; c < n_channels; ++c) {
      double p = 0.0;
      const double* s_row = S_t.memptr() + c;
      for (int f = 0; f < n_fluors; ++f) p += s_row[(size_t)f * n_channels] * u_pos[f];
      resid[c] = y[c] - p;
      base_res += resid[c] * resid[c];
    }

    for (int j = 0; j < n_af; ++j) {
      const double* r = r_library.colptr(j);
      double nm = 0.0;
      for (int c = 0; c < n_channels; ++c) nm += y[c] * r[c];
      num[j] = nm;
      kk[j] = std::max(nm / k_denom[j], 0.0);
    }

    int best = 0;
    if (positivity) {
      double k_m = kk[m];
      const double* v_m = v_library.colptr(m);
      for (int f = 0; f < n_fluors; ++f) {
        xpos[f] = u[f] - k_m * v_m[f];
        var[f] = null_var(0, f) + k_m * (null_var(1, f) + k_m * null_var(2, f));
      }
      if (has_spread) {
        for (int a = 0; a < n_fluors; ++a) {
          double xa = xpos[a];
          if (xa <= 0.0) continue;
          for (int f = 0; f < n_fluors; ++f) var[f] += xa * spread(a, f);
        }
      }
      double base_fl = 1e-6;
      for (int f = 0; f < n_fluors; ++f) {
        double z = -std::max(xpos[f], 0.0) / std::sqrt(std::max(var[f], kVarFloor));
        wt[f] = 2.0 * R::pnorm(z, 0.0, 1.0, 1, 0) * fluor_weights[f];
        base_fl += wt[f] * u[f] * u[f];
      }
      double min_score = std::numeric_limits<double>::infinity();
      for (int j = 0; j < n_af; ++j) {
        const double* v = v_library.colptr(j);
        const double* vs = v_sq.colptr(j);
        const double* r = r_library.colptr(j);
        double cross_fl = 0.0, curv_fl = 0.0, cross_res = 0.0;
        for (int f = 0; f < n_fluors; ++f) {
          cross_fl += wt[f] * u[f] * v[f];
          curv_fl  += wt[f] * vs[f];
        }
        for (int c = 0; c < n_channels; ++c) cross_res += resid[c] * r[c];
        double k = kk[j];
        double e_fl  = std::max(-2.0 * k * cross_fl + k * k * curv_fl + base_fl, 0.0) / base_fl;
        double e_res = std::max(-2.0 * k * cross_res + k * k * r_dots[j] + base_res, 0.0) / base_res;
        score[j] = std::log(e_fl + 1e-12) + std::log(e_res + 1e-12);
        if (score[j] < min_score) min_score = score[j];
      }
      for (int j = 0; j < n_af; ++j) {
        if (score[j] <= min_score + 1e-9) { best = j; break; }
      }
    } else {
      double base_fl = 1e-6;
      for (int f = 0; f < n_fluors; ++f) base_fl += u[f] * u[f] * fluor_weights[f];
      double min_score = std::numeric_limits<double>::infinity();
      for (int j = 0; j < n_af; ++j) {
        const double* v = v_library.colptr(j);
        const double* r = r_library.colptr(j);
        double cross_fl = 0.0, cross_res = 0.0;
        for (int f = 0; f < n_fluors; ++f) cross_fl += u[f] * fluor_weights[f] * v[f];
        for (int c = 0; c < n_channels; ++c) cross_res += resid[c] * r[c];
        double k = kk[j];
        double e_fl  = std::max(-2.0 * k * cross_fl + k * k * c_fluor[j] + base_fl, 0.0) / base_fl;
        double e_res = std::max(-2.0 * k * cross_res + k * k * r_dots[j] + base_res, 0.0) / base_res;
        double sc = e_fl * e_res;
        if (sc < min_score) { min_score = sc; best = j; }
      }
    }

    double k_raw = num[best] / k_denom[best];
    double k_out;
    if (!posterior) {
      k_out = std::max(k_raw, 0.0);
    } else {
      double total;
      if (!use_c) {
        total = var_a[best];
        const double* w_col = var_W.colptr(best);
        for (int f = 0; f < n_fluors; ++f) total += u_pos[f] * w_col[f];
      } else {
        total = 0.0;
        const double* af_col = AF_t.colptr(best);
        const double* r2_col = r2.colptr(best);
        for (int c = 0; c < n_channels; ++c) {
          double p = 0.0;
          const double* s_row = S_t.memptr() + c;
          for (int f = 0; f < n_fluors; ++f) p += s_row[(size_t)f * n_channels] * u_pos[f];
          double sg = std::max(p + k_typ * af_col[c], 0.0);
          total += (sigma0_sq[c] + sg * (noise_g[c] + noise_c[c] * sg)) * r2_col[c];
        }
      }
      double s2 = std::max(total, kTiny) / (k_denom[best] * k_denom[best]) * p_shrink;
      double lssc = has_lssc ? log_ssc[i] : p_lssc_med;
      double m1 = p_int + p_slope * lssc;
      double lm1, cm1, lm2, cm2;
      posterior_component(k_raw, s2, m1, p_tau2, 1.0 - p_pib, lm1, cm1);
      posterior_component(k_raw, s2, m1 + p_delta, p_tau2b, p_pib, lm2, cm2);
      double top = std::max(lm1, lm2);
      if (!std::isfinite(top)) top = 0.0;
      double e1 = std::exp(lm1 - top), e2 = std::exp(lm2 - top);
      double tot = e1 + e2;
      if (tot > 0.0) k_out = (e1 * cm1 + e2 * cm2) / tot;
      else k_out = 0.5 * (cm1 + cm2);
    }

    const double* v_b = v_library.colptr(best);
    for (int f = 0; f < n_fluors; ++f)
      f_ptr[(size_t)f * n_cells + i] = u[f] - k_out * v_b[f];
    a_ptr[i] = k_out;
    i_ptr[i] = best + 1;
  }
}

  return Rcpp::List::create(Rcpp::Named("fluorophores") = fluor_out,
                            Rcpp::Named("af") = af_out,
                            Rcpp::Named("af.index") = idx_out);
}
