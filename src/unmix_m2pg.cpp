#include <RcppArmadillo.h>
#include <Rmath.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "blas_gemm.h"

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using namespace arma;

// The penalised GLS rounds of M2pg, the unmixing of the AutoSpectral "noise"
// pipeline: compiled counterpart of AutoSpectral's .m2pg.rounds()
// (unmix_m2pg.R). The start (fluorophores, AF row and abundance) and the
// variance of the negative per event come from R.
//
// Each round, for each event y:
//   mu  = max(x, 0) S + max(k, 0) a        (the current fitted signal)
//   W   = diag(1 / V(mu)), V_d = sigma0_d^2 + mu_d g_d + c_d mu_d^2, floored at
//         1e-12; detectors at 0.999 x the ceiling get 1e-6 of the event's
//         median weight;
//   R_f = lambda erfc(max(x_f, 0) / sqrt(2 tau2_f)) / tau2_f, the positivity
//         ridge (none without tau2 or with lambda 0);
//   solve (S W S' + R + eps) x = S W y, with the AF column when the AF is
//         solved (an event whose AF comes out negative is solved without it),
//         or on y - k a with the AF fixed;
//   report x_f / max(1 - R_f [N^-1]_ff, 1e-3), each fluorophore with its own
//         ridge removed.
// With the AF fixed, or without AF, shape terms (shapes E, L x D, with prior
// variances per event) are integrated out through the Woodbury identity:
// S W S' - (S W E') M^-1 (E W S') and S W y - (S W E') M^-1 E W y, with
// M = E W E' + T^-1 over the shapes whose variance is positive for the event.
// An event whose normal matrix is not positive definite keeps its previous
// estimate.
//
// Events are processed in blocks: the products every event needs (the fitted
// signal, S W S' through the packed outer products of the spectra, S W y and
// S W a) are one matrix product per block (blas_gemm.h), and the per-event
// work is the small Cholesky solve. OpenMP runs blocks in parallel, each
// matrix product on its own thread.

namespace {

const double kTiny     = 1e-12;
const double kVarFloor = 1e-24;
const double kT2Floor  = 1e-12;
const int    kBlock    = 128;

inline int tri0(int i) { return i * (i + 1) / 2; }

inline double flushed(double v) { return std::abs(v) < 1e-150 ? 0.0 : v; }

// Dot product, vectorised (the order of the additions may change).
inline double dot(const double* a, const double* b, int n) {
  double s = 0.0;
#pragma omp simd reduction(+ : s)
  for (int i = 0; i < n; ++i) s += a[i] * b[i];
  return s;
}

// In-place lower Cholesky of a p x p row-major matrix; false if not SPD.
bool cholesky(double* a, int p) {
  for (int j = 0; j < p; ++j) {
    const double* aj = &a[j * p];
    const double s = a[j * p + j] - dot(aj, aj, j);
    if (!(s > 0.0) || !std::isfinite(s)) return false;
    const double l = std::sqrt(s);
    a[j * p + j] = l;
    const double inv = 1.0 / l;
    for (int i = j + 1; i < p; ++i) a[i * p + j] = (a[i * p + j] - dot(&a[i * p], aj, j)) * inv;
  }
  return true;
}

// Solves L L' z = b in place.
void chol_solve(const double* l, int p, double* b) {
  for (int i = 0; i < p; ++i) b[i] = (b[i] - dot(&l[i * p], b, i)) / l[i * p + i];
  for (int i = p - 1; i >= 0; --i) {
    double t = b[i];
    for (int k = i + 1; k < p; ++k) t -= l[k * p + i] * b[k];
    b[i] = t / l[i * p + i];
  }
}

// diag((L L')^-1)[0:m] as the squared column norms of L^-1 (work: p).
void chol_inv_diag(const double* l, int p, int m, double* out, double* work) {
  for (int c = 0; c < m; ++c) {
    work[c] = 1.0 / l[c * p + c];
    double acc = work[c] * work[c];
    for (int i = c + 1; i < p; ++i) {
      work[i] = -dot(&l[i * p + c], &work[c], i - c) / l[i * p + i];
      acc += work[i] * work[i];
    }
    out[c] = acc;
  }
}

double median_of(std::vector<double>& v) {
  const size_t n = v.size();
  const size_t h = n / 2;
  std::nth_element(v.begin(), v.begin() + h, v.end());
  const double hi = v[h];
  if (n % 2 == 1) return hi;
  const double lo = *std::max_element(v.begin(), v.begin() + h);
  return 0.5 * (lo + hi);
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List unmix_m2pg_cpp(const arma::mat& raw_data,
                          const arma::mat& spectra,
                          const arma::mat& x_start,
                          const arma::vec& alpha_start,
                          const Rcpp::IntegerVector& af_idx,
                          const arma::mat& af_spectra,
                          const arma::vec& sigma0_sq,
                          const arma::vec& noise_g,
                          const arma::vec& noise_c,
                          const arma::mat& tau2,
                          double prior_lambda,
                          double ceiling,
                          bool fixed_af,
                          int n_iter,
                          const arma::mat& shapes,
                          const arma::mat& shape_var,
                          int n_threads = 1) {

  const int n = raw_data.n_rows;
  const int D = raw_data.n_cols;
  const int F = spectra.n_rows;
  const int T = tri0(F);

  if ((int)spectra.n_cols != D || (int)x_start.n_rows != n || (int)x_start.n_cols != F ||
      (int)sigma0_sq.n_elem != D || (int)noise_g.n_elem != D || (int)noise_c.n_elem != D)
    Rcpp::stop("unmix_m2pg_cpp: the start, spectra or noise arrays do not match the data dimensions.");

  const bool has_af = af_spectra.n_rows > 0 && af_idx.size() == n;
  if (has_af && ((int)af_spectra.n_cols != D || (int)alpha_start.n_elem != n))
    Rcpp::stop("unmix_m2pg_cpp: the AF spectra or abundances do not match the data dimensions.");
  if (has_af) {
    for (int i = 0; i < n; ++i)
      if (af_idx[i] < 1 || af_idx[i] > (int)af_spectra.n_rows)
        Rcpp::stop("unmix_m2pg_cpp: an AF index is outside the AF spectra.");
  }
  const bool fixed = has_af && fixed_af;
  const bool solve_af = has_af && !fixed;
  const bool prior = prior_lambda > 0.0 && (int)tau2.n_rows == n && (int)tau2.n_cols == F;
  const bool quad = any(noise_c != 0.0);
  const bool use_ceiling = std::isfinite(ceiling) && ceiling > 0.0;
  const int L = shapes.n_rows;
  const bool with_shapes = L > 0 && !solve_af;
  if (with_shapes && ((int)shapes.n_cols != D || (int)shape_var.n_rows != n || (int)shape_var.n_cols != L))
    Rcpp::stop("unmix_m2pg_cpp: the shapes or their variances do not match the data dimensions.");
  const int iters = std::max(1, n_iter);

  // Row-major views: events x detectors and events x fluorophores (the
  // transposed column-major matrices), the spectra as fluorophores x detectors
  // (S_rm) and as detectors x fluorophores (St_rm, spectra's own memory).
  const mat Y_t = raw_data.t();
  const mat X0_t = x_start.t();
  const mat S_t = spectra.t();
  const double* S_rm = S_t.memptr();
  const double* St_rm = spectra.memptr();
  const mat A_t = has_af ? mat(af_spectra.t()) : mat();
  const mat T2_t = prior ? mat(tau2.t()) : mat();
  const mat SV_t = with_shapes ? mat(shape_var.t()) : mat();

  // Packed outer products of the spectra, detectors x T: O(d, tri0(f) + g) =
  // S_fd S_gd, so that the packed S W S' of a block is W O. Products below
  // 1e-150 in magnitude are set to 0: such values would only turn into
  // subnormal numbers in the products, which are many times slower.
  std::vector<double> O(static_cast<size_t>(D) * T);
  for (int d = 0; d < D; ++d)
    for (int f = 0; f < F; ++f)
      for (int g = 0; g <= f; ++g) O[static_cast<size_t>(d) * T + tri0(f) + g] = flushed(spectra(f, d) * spectra(g, d));

  mat x_out(F, n);
  vec a_out(n, fill::zeros);
  const int n_blocks = (n + kBlock - 1) / kBlock;

#ifdef _OPENMP
  omp_set_num_threads(std::max(n_threads, 1));
#endif
  as_blas_single_thread();

#pragma omp parallel
{
  const size_t BD = static_cast<size_t>(kBlock) * D, BF = static_cast<size_t>(kBlock) * F;
  std::vector<double> X(BF), XP(BF), ALPHA(kBlock), MU(BD), W(BD), YE(BD), WY(BD),
      NSS(static_cast<size_t>(kBlock) * T), RHS(BF), WA(BD), NSA(BF), PEN(BF);
  std::vector<double> wsort(D), N((F + 1) * (F + 1)), nss(F * F), rf(F), rhs(F + 1), inv_diag(F), work(F + 1);
  std::vector<int> act(std::max(L, 1));
  std::vector<double> M(std::max(L * L, 1)), swe(std::max(F * L, 1)), z(std::max(F * L, 1)),
      ewr(std::max(L, 1)), ew(std::max(L * D, 1));

#pragma omp for schedule(dynamic, 1)
  for (int blk = 0; blk < n_blocks; ++blk) {
    const int i0 = blk * kBlock;
    const int B = std::min(kBlock, n - i0);
    const double* Y = Y_t.colptr(i0);
    std::copy(X0_t.colptr(i0), X0_t.colptr(i0) + static_cast<size_t>(B) * F, X.begin());
    for (int b = 0; b < B; ++b) ALPHA[b] = has_af ? alpha_start[i0 + b] : 0.0;

    for (int it = 0; it < iters; ++it) {
      for (size_t q = 0; q < static_cast<size_t>(B) * F; ++q) XP[q] = std::max(X[q], 0.0);
      as_gemm_rm(B, D, F, XP.data(), F, S_rm, D, MU.data(), D, 0.0);

      for (int b = 0; b < B; ++b) {
        const double* y = Y + static_cast<size_t>(b) * D;
        double* mu = &MU[static_cast<size_t>(b) * D];
        double* w = &W[static_cast<size_t>(b) * D];
        double* ye = &YE[static_cast<size_t>(b) * D];
        double* wy = &WY[static_cast<size_t>(b) * D];
        const double* arow = has_af ? A_t.colptr(af_idx[i0 + b] - 1) : nullptr;
        if (arow) {
          const double ap = std::max(ALPHA[b], 0.0);
          for (int d = 0; d < D; ++d) mu[d] += ap * arow[d];
        }
        for (int d = 0; d < D; ++d) {
          const double mp = std::max(mu[d], 0.0);
          double v = mp * noise_g[d] + sigma0_sq[d];
          if (quad) v += mp * mp * noise_c[d];
          w[d] = 1.0 / std::max(v, kTiny);
        }
        if (use_ceiling) {
          bool any = false;
          for (int d = 0; d < D; ++d) any |= y[d] >= 0.999 * ceiling;
          if (any) {
            for (int d = 0; d < D; ++d) wsort[d] = w[d];
            const double small = 1e-6 * median_of(wsort);
            for (int d = 0; d < D; ++d) if (y[d] >= 0.999 * ceiling) w[d] = small;
          }
        }
        for (int d = 0; d < D; ++d) {
          ye[d] = fixed ? y[d] - ALPHA[b] * arow[d] : y[d];
          wy[d] = w[d] * ye[d];
        }
        if (solve_af) {
          double* wa = &WA[static_cast<size_t>(b) * D];
          for (int d = 0; d < D; ++d) wa[d] = w[d] * arow[d];
        }
        if (prior) {
          const double* t2c = T2_t.colptr(i0 + b);
          const double* x = &X[static_cast<size_t>(b) * F];
          double* pen = &PEN[static_cast<size_t>(b) * F];
          for (int f = 0; f < F; ++f) {
            const double t2 = std::max(t2c[f], kT2Floor);
            const double zz = -std::max(x[f], 0.0) / std::sqrt(std::max(t2, kVarFloor));
            pen[f] = prior_lambda * (2.0 * R::pnorm(zz, 0.0, 1.0, 1, 0)) / t2;
          }
        }
      }
      as_gemm_rm(B, T, D, W.data(), D, O.data(), T, NSS.data(), T, 0.0);
      as_gemm_rm(B, F, D, WY.data(), D, St_rm, F, RHS.data(), F, 0.0);
      if (solve_af) as_gemm_rm(B, F, D, WA.data(), D, St_rm, F, NSA.data(), F, 0.0);

      for (int b = 0; b < B; ++b) {
        const double* y = Y + static_cast<size_t>(b) * D;
        const double* w = &W[static_cast<size_t>(b) * D];
        const double* ye = &YE[static_cast<size_t>(b) * D];
        const double* arow = has_af ? A_t.colptr(af_idx[i0 + b] - 1) : nullptr;
        const double* packed = &NSS[static_cast<size_t>(b) * T];
        for (int f = 0; f < F; ++f) {
          for (int g = 0; g <= f; ++g) {
            nss[f * F + g] = packed[tri0(f) + g];
            nss[g * F + f] = packed[tri0(f) + g];
          }
          rf[f] = RHS[static_cast<size_t>(b) * F + f];
        }

        if (with_shapes) {
          const double* sv = SV_t.colptr(i0 + b);
          int La = 0;
          for (int l = 0; l < L; ++l)
            if (sv[l] > 0.0 && std::isfinite(sv[l])) act[La++] = l;
          if (La > 0) {
            for (int q = 0; q < La; ++q)
              for (int d = 0; d < D; ++d) ew[q * D + d] = shapes(act[q], d) * w[d];
            for (int q = 0; q < La; ++q) {
              for (int m = 0; m <= q; ++m) {
                double s = 0.0;
                for (int d = 0; d < D; ++d) s += ew[q * D + d] * shapes(act[m], d);
                M[q * La + m] = s;
                M[m * La + q] = s;
              }
              M[q * La + q] += 1.0 / sv[act[q]];
              double s = 0.0;
              for (int d = 0; d < D; ++d) s += ew[q * D + d] * ye[d];
              ewr[q] = s;
              for (int f = 0; f < F; ++f) {
                double t = 0.0;
                for (int d = 0; d < D; ++d) t += spectra(f, d) * ew[q * D + d];
                swe[f * La + q] = t;
              }
            }
            if (cholesky(M.data(), La)) {
              for (int f = 0; f < F; ++f) {
                for (int q = 0; q < La; ++q) z[f * La + q] = swe[f * La + q];
                chol_solve(M.data(), La, &z[f * La]);
              }
              chol_solve(M.data(), La, ewr.data());
              for (int f = 0; f < F; ++f) {
                for (int g = 0; g < F; ++g) {
                  double s = 0.0;
                  for (int q = 0; q < La; ++q) s += swe[f * La + q] * z[g * La + q];
                  nss[f * F + g] -= s;
                }
                double s = 0.0;
                for (int q = 0; q < La; ++q) s += swe[f * La + q] * ewr[q];
                rf[f] -= s;
              }
            }
          }
        }

        const double* pen = prior ? &PEN[static_cast<size_t>(b) * F] : nullptr;
        auto solve = [&](bool with_af) -> bool {
          const int p = F + (with_af ? 1 : 0);
          double trace = 0.0;
          for (int f = 0; f < F; ++f) {
            for (int g = 0; g < F; ++g) N[f * p + g] = nss[f * F + g];
            if (pen) N[f * p + f] += pen[f];
            trace += N[f * p + f];
            rhs[f] = rf[f];
          }
          const double eps = 1e-12 * trace / F;
          for (int f = 0; f < F; ++f) N[f * p + f] += eps;
          if (with_af) {
            const double* wa = &WA[static_cast<size_t>(b) * D];
            double naa = 0.0, ra = 0.0;
            for (int d = 0; d < D; ++d) {
              naa += wa[d] * arow[d];
              ra += wa[d] * y[d];
            }
            for (int f = 0; f < F; ++f) {
              const double v = NSA[static_cast<size_t>(b) * F + f];
              N[f * p + F] = v;
              N[F * p + f] = v;
            }
            N[F * p + F] = naa;
            rhs[F] = ra;
          }
          if (!cholesky(N.data(), p)) return false;
          chol_solve(N.data(), p, rhs.data());
          chol_inv_diag(N.data(), p, F, inv_diag.data(), work.data());
          return true;
        };

        bool ok;
        double a_new = ALPHA[b];
        if (solve_af) {
          ok = solve(true);
          if (ok) a_new = rhs[F];
          if (ok && a_new < 0.0) {
            ok = solve(false);
            a_new = 0.0;
          }
        } else {
          ok = solve(false);
        }
        if (!ok) continue;
        if (solve_af) ALPHA[b] = a_new;
        double* x = &X[static_cast<size_t>(b) * F];
        for (int f = 0; f < F; ++f) {
          double v = rhs[f];
          if (pen) v /= std::max(1.0 - pen[f] * inv_diag[f], 1e-3);
          x[f] = v;
        }
      }
    }
    for (int b = 0; b < B; ++b) {
      for (int f = 0; f < F; ++f) x_out(f, i0 + b) = X[static_cast<size_t>(b) * F + f];
      a_out[i0 + b] = ALPHA[b];
    }
  }
}

  return Rcpp::List::create(Rcpp::Named("x") = mat(x_out.t()),
                            Rcpp::Named("alpha") = a_out);
}

// [[Rcpp::export]]
std::string kernel_blas_cpp() { return as_blas_name(); }

// [[Rcpp::export]]
void blas_single_thread_cpp() { as_blas_single_thread(); }
