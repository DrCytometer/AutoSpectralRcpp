#include <RcppArmadillo.h>
#include <Rmath.h>
#include <algorithm>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "blas_gemm.h"

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using namespace arma;

// The AF shape bend of per-cell AF in the AutoSpectral "noise" pipeline:
// compiled counterpart of AutoSpectral's .bend.fluorophores()
// (af_shape_bend.R).
//
// For each high-AF event with leftover d = y - k a_j, per-cell AF
// fluorophores u and fitted signal mu, with shapes E (L x D), the OLS
// unmixing matrix P and spectra S (F x D), and the bend's prior variance T:
//   W     = 1 / V(mu), V = sigma0^2 + mu (g + c mu);
//   outside term, from the detectors the panel cannot explain, with the
//         fluorophores refitted around the bend: A = E W E' - X' M^-1 X,
//         b = E W d - X' M^-1 z (M = S W S', X = S W E', z = S W d); passes
//         times, detectors whose leftover after the bend is beyond robust_z
//         noise SDs are down-weighted (Huber);
//   fluorophore term: g = E P', omega_f = erfc(max(u_f - offset_sd sd_f, 0) /
//         (sqrt(2) sd_f)) / var_f, var_f = V through P^2 plus the spillover
//         spread at u;
//   c     = (A + g Omega g' + T^-1)^-1 (b + g Omega u);
//   each fluorophore corrected by the bend estimated without its own term:
//         u_f - (g_f' c - omega_f u_f q_f) / (1 - omega_f q_f),
//         q_f = g_f' (A + g Omega g' + T^-1)^-1 g_f.
// A shape with prior variance 0 is held fixed (precision 1e30). An event whose
// systems are not positive definite keeps u.
//
// Events are processed in blocks: the weighted products of a block (S W S'
// through the packed outer products of the spectra, S W E', S W d, E W E'
// through the packed outer products of the shapes, E W d) are matrix products
// (blas_gemm.h), and the per-event work is one F x F and a few L x L solves.
// An event whose weights a robust pass leaves unchanged is finished without
// the remaining passes, which would repeat the same terms. OpenMP runs blocks
// in parallel, each matrix product on its own thread.

namespace {

const double kTiny  = 1e-300;
const double kFixed = 1e30;
const int    kBlock = 128;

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

}  // namespace

// [[Rcpp::export]]
arma::mat af_bend_fluorophores_cpp(const arma::mat& leftover,
                                   const arma::mat& u_in,
                                   const arma::mat& mu_in,
                                   const arma::mat& t2_in,
                                   const arma::mat& spectra,
                                   const arma::mat& unmixing_matrix,
                                   const arma::mat& shapes,
                                   const arma::vec& sigma0_sq,
                                   const arma::vec& noise_g,
                                   const arma::vec& noise_c,
                                   const arma::mat& spread,
                                   double robust_z,
                                   int robust_passes,
                                   double offset_sd,
                                   int n_threads = 1) {

  const int n = leftover.n_rows;
  const int D = leftover.n_cols;
  const int F = spectra.n_rows;
  const int L = shapes.n_rows;
  const int T = tri0(F);
  const int TL = tri0(L);
  const int FL = F * L;
  if ((int)spectra.n_cols != D || (int)unmixing_matrix.n_rows != F || (int)unmixing_matrix.n_cols != D ||
      (int)shapes.n_cols != D || (int)u_in.n_rows != n || (int)u_in.n_cols != F || (int)mu_in.n_rows != n ||
      (int)mu_in.n_cols != D || (int)t2_in.n_rows != n || (int)t2_in.n_cols != L ||
      (int)sigma0_sq.n_elem != D || (int)noise_g.n_elem != D || (int)noise_c.n_elem != D)
    Rcpp::stop("af_bend_fluorophores_cpp: the inputs do not match in size.");
  const bool has_spread = spread.n_rows == (uword)F && spread.n_cols == (uword)F;
  const int passes = std::max(robust_passes, 0);

  // g = E P' (L x F): each shape's effect on the fluorophores
  const mat G = shapes * unmixing_matrix.t();
  const mat P2 = square(unmixing_matrix);
  const mat dT = leftover.t(), uT = u_in.t(), muT = mu_in.t(), t2T = t2_in.t();
  const double* St_rm = spectra.memptr();   // detectors x fluorophores, row-major
  const double* Et_rm = shapes.memptr();    // detectors x shapes, row-major

  // Products of each detector's column, so that a block's weighted products
  // are W times these: S S' packed (D x T), S E' (D x F L, f-major), E E'
  // packed (D x TL). Products below 1e-150 in magnitude are set to 0: such
  // values would only turn into subnormal numbers, which are many times slower.
  std::vector<double> OSS(static_cast<size_t>(D) * T), OSE(static_cast<size_t>(D) * FL),
      OEE(static_cast<size_t>(D) * std::max(TL, 1));
  for (int d = 0; d < D; ++d) {
    for (int f = 0; f < F; ++f) {
      for (int g = 0; g <= f; ++g) OSS[static_cast<size_t>(d) * T + tri0(f) + g] = flushed(spectra(f, d) * spectra(g, d));
      for (int l = 0; l < L; ++l) OSE[static_cast<size_t>(d) * FL + f * L + l] = flushed(spectra(f, d) * shapes(l, d));
    }
    for (int l = 0; l < L; ++l)
      for (int m = 0; m <= l; ++m) OEE[static_cast<size_t>(d) * TL + tri0(l) + m] = flushed(shapes(l, d) * shapes(m, d));
  }

  mat out_t = uT;
  const int n_blocks = (n + kBlock - 1) / kBlock;

#ifdef _OPENMP
  omp_set_num_threads(std::max(n_threads, 1));
#endif
  as_blas_single_thread();

#pragma omp parallel
{
  const size_t BD = static_cast<size_t>(kBlock) * D;
  // per event of the block
  std::vector<double> W0(BD), W(BD), OM(static_cast<size_t>(kBlock) * F), PREC(static_cast<size_t>(kBlock) * L),
      A(static_cast<size_t>(kBlock) * L * L), Bv(static_cast<size_t>(kBlock) * L);
  std::vector<int> ok(kBlock), active(kBlock), next(kBlock);
  // compacted products of the active events
  std::vector<double> WC(BD), WDC(BD), NSS(static_cast<size_t>(kBlock) * T), XS(static_cast<size_t>(kBlock) * FL),
      Z(static_cast<size_t>(kBlock) * F), NEE(static_cast<size_t>(kBlock) * std::max(TL, 1)),
      EWD(static_cast<size_t>(kBlock) * L);
  std::vector<double> M(F * F), mx(F * L), mz(F), col(F), Ab(L * L), cc(L), AF(L * L), rhs(L), c(L), h(L),
      var_d(D);

#pragma omp for schedule(dynamic, 1)
  for (int blk = 0; blk < n_blocks; ++blk) {
    const int i0 = blk * kBlock;
    const int B = std::min(kBlock, n - i0);

    for (int b = 0; b < B; ++b) {
      const int i = i0 + b;
      const double* u = uT.colptr(i);
      const double* mu = muT.colptr(i);
      const double* t2 = t2T.colptr(i);
      double* w0 = &W0[static_cast<size_t>(b) * D];
      double* w = &W[static_cast<size_t>(b) * D];
      for (int dd = 0; dd < D; ++dd) {
        const double m = std::max(mu[dd], 0.0);
        var_d[dd] = sigma0_sq[dd] + m * (noise_g[dd] + noise_c[dd] * m);
        w0[dd] = 1.0 / std::max(var_d[dd], kTiny);
        w[dd] = w0[dd];
      }
      for (int f = 0; f < F; ++f) {
        double v = 0.0;
        for (int dd = 0; dd < D; ++dd) v += var_d[dd] * P2(f, dd);
        if (has_spread)
          for (int a = 0; a < F; ++a) v += std::max(u[a], 0.0) * spread(a, f);
        v = std::max(v, 1e-12);
        const double sd = std::sqrt(v);
        OM[static_cast<size_t>(b) * F + f] =
          2.0 * R::pnorm(-std::max(u[f] - offset_sd * sd, 0.0) / sd, 0.0, 1.0, 1, 0) / v;
      }
      for (int l = 0; l < L; ++l)
        PREC[static_cast<size_t>(b) * L + l] = t2[l] > 0.0 ? 1.0 / std::max(t2[l], kTiny) : kFixed;
      ok[b] = 1;
      active[b] = b;
    }

    // outside terms: robust passes, then the final terms with the last weights
    int n_active = B;
    for (int pass = 0; pass <= passes && n_active > 0; ++pass) {
      for (int q = 0; q < n_active; ++q) {
        const int b = active[q];
        const double* w = &W[static_cast<size_t>(b) * D];
        const double* d = dT.colptr(i0 + b);
        double* wc = &WC[static_cast<size_t>(q) * D];
        double* wdc = &WDC[static_cast<size_t>(q) * D];
        for (int dd = 0; dd < D; ++dd) {
          wc[dd] = w[dd];
          wdc[dd] = w[dd] * d[dd];
        }
      }
      as_gemm_rm(n_active, T, D, WC.data(), D, OSS.data(), T, NSS.data(), T, 0.0);
      as_gemm_rm(n_active, FL, D, WC.data(), D, OSE.data(), FL, XS.data(), FL, 0.0);
      as_gemm_rm(n_active, F, D, WDC.data(), D, St_rm, F, Z.data(), F, 0.0);
      as_gemm_rm(n_active, TL, D, WC.data(), D, OEE.data(), TL, NEE.data(), TL, 0.0);
      as_gemm_rm(n_active, L, D, WDC.data(), D, Et_rm, L, EWD.data(), L, 0.0);

      int n_next = 0;
      for (int q = 0; q < n_active; ++q) {
        const int b = active[q];
        const double* packed = &NSS[static_cast<size_t>(q) * T];
        for (int f = 0; f < F; ++f)
          for (int g = 0; g <= f; ++g) {
            M[f * F + g] = packed[tri0(f) + g];
            M[g * F + f] = packed[tri0(f) + g];
          }
        if (!cholesky(M.data(), F)) { ok[b] = 0; continue; }
        const double* xs = &XS[static_cast<size_t>(q) * FL];
        for (int l = 0; l < L; ++l) {
          for (int f = 0; f < F; ++f) col[f] = xs[f * L + l];
          chol_solve(M.data(), F, col.data());
          for (int f = 0; f < F; ++f) mx[f * L + l] = col[f];
        }
        for (int f = 0; f < F; ++f) mz[f] = Z[static_cast<size_t>(q) * F + f];
        chol_solve(M.data(), F, mz.data());
        double* a = &A[static_cast<size_t>(b) * L * L];
        double* bv = &Bv[static_cast<size_t>(b) * L];
        const double* nee = &NEE[static_cast<size_t>(q) * std::max(TL, 1)];
        for (int l = 0; l < L; ++l) {
          for (int m = 0; m < L; ++m) {
            double s = l >= m ? nee[tri0(l) + m] : nee[tri0(m) + l];
            for (int f = 0; f < F; ++f) s -= xs[f * L + l] * mx[f * L + m];
            a[l * L + m] = s;
          }
          double s = EWD[static_cast<size_t>(q) * L + l];
          for (int f = 0; f < F; ++f) s -= xs[f * L + l] * mz[f];
          bv[l] = s;
        }
        if (pass == passes) continue;

        // robust reweighting from the bend these terms give
        const double* prec = &PREC[static_cast<size_t>(b) * L];
        for (int l = 0; l < L; ++l) {
          for (int m = 0; m < L; ++m) Ab[l * L + m] = a[l * L + m];
          Ab[l * L + l] += prec[l];
          cc[l] = bv[l];
        }
        if (!cholesky(Ab.data(), L)) { ok[b] = 0; continue; }
        chol_solve(Ab.data(), L, cc.data());
        const double* d = dT.colptr(i0 + b);
        const double* w0 = &W0[static_cast<size_t>(b) * D];
        double* w = &W[static_cast<size_t>(b) * D];
        bool changed = false;
        for (int dd = 0; dd < D; ++dd) {
          double v = d[dd];
          for (int l = 0; l < L; ++l) v -= cc[l] * shapes(l, dd);
          for (int f = 0; f < F; ++f) {
            double r = mz[f];
            for (int l = 0; l < L; ++l) r -= mx[f * L + l] * cc[l];
            v -= r * spectra(f, dd);
          }
          const double nw = w0[dd] * std::min(1.0, robust_z / std::max(std::abs(v) * std::sqrt(w0[dd]), kTiny));
          if (nw != w[dd]) changed = true;
          w[dd] = nw;
        }
        if (changed) next[n_next++] = b;
      }
      std::copy(next.begin(), next.begin() + n_next, active.begin());
      n_active = n_next;
    }

    // the bend and each fluorophore's leave-own-out correction
    for (int b = 0; b < B; ++b) {
      if (!ok[b]) continue;
      const int i = i0 + b;
      const double* u = uT.colptr(i);
      const double* om = &OM[static_cast<size_t>(b) * F];
      const double* prec = &PREC[static_cast<size_t>(b) * L];
      const double* a = &A[static_cast<size_t>(b) * L * L];
      const double* bv = &Bv[static_cast<size_t>(b) * L];
      for (int l = 0; l < L; ++l) {
        for (int m = 0; m < L; ++m) {
          double s = a[l * L + m];
          for (int f = 0; f < F; ++f) s += G(l, f) * om[f] * G(m, f);
          AF[l * L + m] = s;
        }
        AF[l * L + l] += prec[l];
        double r = bv[l];
        for (int f = 0; f < F; ++f) r += G(l, f) * om[f] * u[f];
        rhs[l] = r;
      }
      if (!cholesky(AF.data(), L)) continue;
      for (int l = 0; l < L; ++l) c[l] = rhs[l];
      chol_solve(AF.data(), L, c.data());
      double* o = out_t.colptr(i);
      for (int f = 0; f < F; ++f) {
        for (int l = 0; l < L; ++l) h[l] = G(l, f);
        chol_solve(AF.data(), L, h.data());
        double q = 0.0, gc = 0.0;
        for (int l = 0; l < L; ++l) { q += G(l, f) * h[l]; gc += G(l, f) * c[l]; }
        o[f] = u[f] - (gc - om[f] * u[f] * q) / std::max(1.0 - om[f] * q, 1e-12);
      }
    }
  }
}

  return out_t.t();
}
