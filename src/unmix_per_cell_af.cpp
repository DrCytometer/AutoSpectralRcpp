#include <RcppArmadillo.h>
#include <Rmath.h>
#include <cmath>
#include <algorithm>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "blas_gemm.h"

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
//   removed), var_f = c0 + c1 k_m + c2 k_m^2 + sum_a SS[a, f] max(x_a, 0).
//   A library of several AF profiles has one mean row per profile; each
//   event is judged at the mean row with the smallest e_res (first wins),
//   with that profile's c0, c1, c2 (null_var holds three rows per profile);
//   the first variant within 1e-9 of the minimum wins (compared as the
//   product (e_fluor + 1e-12)(e_res + 1e-12) against the minimum times
//   exp(1e-9), the same order without the logs).
// The AF abundance is either the clamped reading max(y . r_b / D_b, 0) or the
// posterior mean of the unclamped reading under the sample's two-component
// normal prior truncated at 0, with the reading's sampling variance from the
// noise model times the choice shrinkage. The fluorophores are u - k v_b.
//
// Events are processed in blocks of 128: u, the AF numerators y . r_j, the
// fitted signal S' max(u, 0), the spread term and the fluorophore cross-terms
// are one matrix product each per block (blas_gemm.h), and the per-event work
// is the scoring. Each r_j is orthogonal to every fluorophore spectrum (U is
// the unweighted OLS unmix), so resid . r_j equals y . r_j and is not computed
// again. With return_variance (positivity score only), the variance var_f of
// every event is returned too: the variance of the negative at the mean AF,
// which M2pg uses for its positivity ridge; with several profiles, at the
// first profile's mean row with its c0, c1, c2, as M2pg's prior takes it.

namespace {

const double kTiny     = 1e-300;
const double kVarFloor = 1e-24;
const double kLog2Pi   = std::log(2.0 * M_PI);
const int    kBlock    = 128;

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
                                 const Rcpp::IntegerVector& mean_rows,
                                 bool posterior,
                                 const arma::vec& sigma0_sq,
                                 const arma::vec& noise_g,
                                 const arma::vec& noise_c,
                                 const arma::vec& prior,
                                 const arma::vec& log_ssc,
                                 int n_threads = 1,
                                 bool return_variance = false) {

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
  const int n_means = positivity ? (int)mean_rows.size() : 0;
  std::vector<int> means(n_means);
  if (positivity) {
    if (n_means < 1)
      Rcpp::stop("unmix_per_cell_af_cpp: mean_rows is empty.");
    if (null_var.n_rows != (uword)(3 * n_means) || null_var.n_cols != (uword)n_fluors)
      Rcpp::stop("unmix_per_cell_af_cpp: null_var must be 3 rows per mean row x fluorophores.");
    for (int i = 0; i < n_means; ++i) {
      means[i] = mean_rows[i] - 1;
      if (means[i] < 0 || means[i] >= n_af)
        Rcpp::stop("unmix_per_cell_af_cpp: mean_rows is outside the AF library.");
    }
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

  const mat S_t  = spectra.t();           // channels x fluors
  const mat AF_t = af_spectra.t();        // channels x variants
  const mat v_sq = square(v_library);     // fluors x variants

  // Row-major right operands of the block products: column-major matrices
  // whose memory is the row-major operand.
  const mat R_rm   = r_library.t();       // row-major channels x variants
  const mat V_rm   = v_library.t();       // row-major fluors x variants
  const mat Vsq_rm = v_sq.t();            // row-major fluors x variants
  const mat SP_rm  = has_spread ? mat(spread.t()) : mat();  // row-major spread(a, f)
  // unmixing_matrix (fluors x channels) is the row-major channels x fluors
  // operand; S_t (channels x fluors) the row-major fluors x channels one.

  const bool out_var = return_variance && positivity;
  const bool var_apart = out_var && n_means > 1;
  mat fluor_out(n_cells, n_fluors);
  vec af_out(n_cells);
  mat var_out(out_var ? n_cells : 0, out_var ? n_fluors : 0);
  Rcpp::IntegerVector idx_out(n_cells);
  double* f_ptr = fluor_out.memptr();
  double* a_ptr = af_out.memptr();
  double* vo_ptr = var_out.memptr();
  int* i_ptr = idx_out.begin();

  const double tol = std::exp(1e-9);
  const int nf = n_fluors, nc = n_channels;
  const int n_blocks = (n_cells + kBlock - 1) / kBlock;

  as_blas_single_thread();
#ifdef _OPENMP
  omp_set_num_threads(std::max(n_threads, 1));
#endif

#pragma omp parallel
{
  std::vector<double> U((size_t)kBlock * nf), UP((size_t)kBlock * nf), FIT((size_t)kBlock * nc),
      NUM((size_t)kBlock * n_af), VAR((size_t)kBlock * nf), XP((size_t)kBlock * nf),
      WT((size_t)kBlock * nf), WU((size_t)kBlock * nf), CF((size_t)kBlock * n_af),
      CV((size_t)kBlock * n_af), base_res(kBlock), base_fl(kBlock), YB((size_t)kBlock * nc),
      VAR0(var_apart ? (size_t)kBlock * nf : 0), XP0(var_apart ? (size_t)kBlock * nf : 0);
  vec kk(n_af), score(n_af);

#pragma omp for schedule(dynamic, 1)
  for (int b = 0; b < n_blocks; ++b) {
    const int i0 = b * kBlock;
    const int bn = std::min(kBlock, n_cells - i0);
    for (int c = 0; c < nc; ++c) {
      const double* col = raw_data.colptr(c) + i0;
      for (int r = 0; r < bn; ++r) YB[(size_t)r * nc + c] = col[r];
    }
    const double* Yb = YB.data();

    as_gemm_rm(bn, nf, nc, Yb, nc, unmixing_matrix.memptr(), nf, U.data(), nf, 0.0);
    as_gemm_rm(bn, n_af, nc, Yb, nc, R_rm.memptr(), n_af, NUM.data(), n_af, 0.0);
    for (size_t t = 0; t < (size_t)bn * nf; ++t) UP[t] = U[t] > 0.0 ? U[t] : 0.0;
    as_gemm_rm(bn, nc, nf, UP.data(), nf, S_t.memptr(), nc, FIT.data(), nc, 0.0);
    for (int r = 0; r < bn; ++r) {
      const double* y = Yb + (size_t)r * nc;
      const double* fit = &FIT[(size_t)r * nc];
      double s = 1e-6;
      for (int c = 0; c < nc; ++c) {
        const double e = y[c] - fit[c];
        s += e * e;
      }
      base_res[r] = s;
    }

    if (positivity) {
      for (int r = 0; r < bn; ++r) {
        const double* num = &NUM[(size_t)r * n_af];
        int pick = 0;
        if (n_means > 1) {
          const double br = base_res[r];
          double lowest = std::numeric_limits<double>::infinity();
          for (int i = 0; i < n_means; ++i) {
            const int j = means[i];
            const double k = std::max(num[j] / k_denom[j], 0.0);
            const double e = std::max(-2.0 * k * num[j] + k * k * r_dots[j] + br, 0.0) / br;
            if (e < lowest) { lowest = e; pick = i; }
          }
        }
        const int m = means[pick];
        const double* v_m = v_library.colptr(m);
        const double k_m = std::max(num[m] / k_denom[m], 0.0);
        const double* u = &U[(size_t)r * nf];
        for (int f = 0; f < nf; ++f) {
          const double x = u[f] - k_m * v_m[f];
          XP[(size_t)r * nf + f] = x > 0.0 ? x : 0.0;
          VAR[(size_t)r * nf + f] = null_var(3 * pick, f) +
            k_m * (null_var(3 * pick + 1, f) + k_m * null_var(3 * pick + 2, f));
        }
        if (var_apart) {
          const int m0 = means[0];
          const double* v_0 = v_library.colptr(m0);
          const double k_0 = std::max(num[m0] / k_denom[m0], 0.0);
          for (int f = 0; f < nf; ++f) {
            const double x = u[f] - k_0 * v_0[f];
            XP0[(size_t)r * nf + f] = x > 0.0 ? x : 0.0;
            VAR0[(size_t)r * nf + f] = null_var(0, f) + k_0 * (null_var(1, f) + k_0 * null_var(2, f));
          }
        }
      }
      if (has_spread) as_gemm_rm(bn, nf, nf, XP.data(), nf, SP_rm.memptr(), nf, VAR.data(), nf, 1.0);
      if (var_apart && has_spread) as_gemm_rm(bn, nf, nf, XP0.data(), nf, SP_rm.memptr(), nf, VAR0.data(), nf, 1.0);
      for (int r = 0; r < bn; ++r) {
        const double* u = &U[(size_t)r * nf];
        double s = 1e-6;
        for (int f = 0; f < nf; ++f) {
          const size_t t = (size_t)r * nf + f;
          const double w = std::erfc(XP[t] / std::sqrt(2.0 * std::max(VAR[t], kVarFloor))) * fluor_weights[f];
          WT[t] = w;
          WU[t] = w * u[f];
          s += w * u[f] * u[f];
        }
        base_fl[r] = s;
      }
      as_gemm_rm(bn, n_af, nf, WU.data(), nf, V_rm.memptr(), n_af, CF.data(), n_af, 0.0);
      as_gemm_rm(bn, n_af, nf, WT.data(), nf, Vsq_rm.memptr(), n_af, CV.data(), n_af, 0.0);
      if (out_var) {
        const std::vector<double>& src = var_apart ? VAR0 : VAR;
        for (int r = 0; r < bn; ++r)
          for (int f = 0; f < nf; ++f) vo_ptr[(size_t)f * n_cells + i0 + r] = src[(size_t)r * nf + f];
      }
    } else {
      for (int r = 0; r < bn; ++r) {
        const double* u = &U[(size_t)r * nf];
        double s = 1e-6;
        for (int f = 0; f < nf; ++f) {
          WU[(size_t)r * nf + f] = u[f] * fluor_weights[f];
          s += u[f] * u[f] * fluor_weights[f];
        }
        base_fl[r] = s;
      }
      as_gemm_rm(bn, n_af, nf, WU.data(), nf, V_rm.memptr(), n_af, CF.data(), n_af, 0.0);
    }

    for (int r = 0; r < bn; ++r) {
      const int i = i0 + r;
      const double* u = &U[(size_t)r * nf];
      const double* u_pos = &UP[(size_t)r * nf];
      const double* num = &NUM[(size_t)r * n_af];
      const double* cf = &CF[(size_t)r * n_af];
      const double br = base_res[r], bf = base_fl[r];
      for (int j = 0; j < n_af; ++j) kk[j] = std::max(num[j] / k_denom[j], 0.0);

      int best = 0;
      if (positivity) {
        const double* cv = &CV[(size_t)r * n_af];
        double min_score = std::numeric_limits<double>::infinity();
        for (int j = 0; j < n_af; ++j) {
          const double k = kk[j];
          const double e_fl  = std::max(-2.0 * k * cf[j] + k * k * cv[j] + bf, 0.0) / bf;
          const double e_res = std::max(-2.0 * k * num[j] + k * k * r_dots[j] + br, 0.0) / br;
          score[j] = (e_fl + 1e-12) * (e_res + 1e-12);
          if (score[j] < min_score) min_score = score[j];
        }
        const double limit = min_score * tol;
        for (int j = 0; j < n_af; ++j) {
          if (score[j] <= limit) { best = j; break; }
        }
      } else {
        double min_score = std::numeric_limits<double>::infinity();
        for (int j = 0; j < n_af; ++j) {
          const double k = kk[j];
          const double e_fl  = std::max(-2.0 * k * cf[j] + k * k * c_fluor[j] + bf, 0.0) / bf;
          const double e_res = std::max(-2.0 * k * num[j] + k * k * r_dots[j] + br, 0.0) / br;
          const double sc = e_fl * e_res;
          if (sc < min_score) { min_score = sc; best = j; }
        }
      }

      const double k_raw = num[best] / k_denom[best];
      double k_out;
      if (!posterior) {
        k_out = std::max(k_raw, 0.0);
      } else {
        double total;
        if (!use_c) {
          total = var_a[best];
          const double* w_col = var_W.colptr(best);
          for (int f = 0; f < nf; ++f) total += u_pos[f] * w_col[f];
        } else {
          total = 0.0;
          const double* af_col = AF_t.colptr(best);
          const double* r2_col = r2.colptr(best);
          const double* fit = &FIT[(size_t)r * nc];
          for (int c = 0; c < nc; ++c) {
            const double sg = std::max(fit[c] + k_typ * af_col[c], 0.0);
            total += (sigma0_sq[c] + sg * (noise_g[c] + noise_c[c] * sg)) * r2_col[c];
          }
        }
        const double s2 = std::max(total, kTiny) / (k_denom[best] * k_denom[best]) * p_shrink;
        const double lssc = has_lssc ? log_ssc[i] : p_lssc_med;
        const double m1 = p_int + p_slope * lssc;
        double lm1, cm1, lm2, cm2;
        posterior_component(k_raw, s2, m1, p_tau2, 1.0 - p_pib, lm1, cm1);
        posterior_component(k_raw, s2, m1 + p_delta, p_tau2b, p_pib, lm2, cm2);
        double top = std::max(lm1, lm2);
        if (!std::isfinite(top)) top = 0.0;
        const double e1 = std::exp(lm1 - top), e2 = std::exp(lm2 - top);
        const double tot = e1 + e2;
        if (tot > 0.0) k_out = (e1 * cm1 + e2 * cm2) / tot;
        else k_out = 0.5 * (cm1 + cm2);
      }

      const double* v_b = v_library.colptr(best);
      for (int f = 0; f < nf; ++f)
        f_ptr[(size_t)f * n_cells + i] = u[f] - k_out * v_b[f];
      a_ptr[i] = k_out;
      i_ptr[i] = best + 1;
    }
  }
}

  Rcpp::List out = Rcpp::List::create(Rcpp::Named("fluorophores") = fluor_out,
                                      Rcpp::Named("af") = af_out,
                                      Rcpp::Named("af.index") = idx_out);
  if (out_var) out["null.var"] = var_out;
  return out;
}
