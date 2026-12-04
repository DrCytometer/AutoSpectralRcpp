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
// The per-event solves (Cholesky, the two triangular solves and, with the
// positivity ridge, the fluorophore diagonal of the inverse) run on `lanes`
// events at once (4 or 8; structure of arrays, batch_solve), or one event at a
// time with lanes = 0. The shape terms change only the packed lower triangle
// of S W S', which is all the solves read.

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

// Several events at once (structure of arrays). The penalised normal matrices
// of L events are stored interleaved, element (i, j) of the packed lower
// triangle at [(i (i + 1) / 2 + j) L + lane], so every step of the Cholesky,
// the two triangular solves and the inverse diagonal is one vector operation
// over the L events instead of a scalar reduction over the matrix. Per event
// the arithmetic is that of the single-event solve (to rounding; 1 / l_ii is
// applied as a product). ev lists the n events (rows of the block) to solve;
// NSS is packed (T per event), RHS, NSA and PEN F per event, NAA and RHSA one
// per event; BOUT receives F + 1 values per event (the AF last, 0 without
// it), INVD the fluorophore diagonal of the inverse, OK whether the matrix
// was positive definite.
template <int L>
void batch_solve(int F, bool with_af, int T, const int* ev, int n, const double* NSS, const double* RHS,
                 const double* NSA, const double* NAA, const double* RHSA, const double* PEN, double* BOUT,
                 double* INVD, unsigned char* OK, std::vector<double>& buf) {
  const int p = F + (with_af ? 1 : 0);
  const int P = tri0(p);
  buf.resize(static_cast<size_t>(P + 4 * p) * L);
  double* Nb = buf.data();
  double* bb = Nb + static_cast<size_t>(P) * L;
  double* rd = bb + static_cast<size_t>(p) * L;
  double* wk = rd + static_cast<size_t>(p) * L;
  double* wk2 = wk + static_cast<size_t>(p) * L;
  alignas(64) double acc[L], acc2[L], tr[L], tr2[L];
  alignas(64) unsigned char okl[L];
  for (int g = 0; g < n; g += L) {
    const int m = std::min(L, n - g);
    for (int l = 0; l < L; ++l) {
      okl[l] = 1;
      if (l < m) {
        const int e = ev[g + l];
        const double* nss = NSS + static_cast<size_t>(e) * T;
        for (int t = 0; t < T; ++t) Nb[t * L + l] = nss[t];
        for (int f = 0; f < F; ++f) bb[f * L + l] = RHS[static_cast<size_t>(e) * F + f];
        if (with_af) {
          for (int f = 0; f < F; ++f) Nb[(T + f) * L + l] = NSA[static_cast<size_t>(e) * F + f];
          Nb[(T + F) * L + l] = NAA[e];
          bb[F * L + l] = RHSA[e];
        }
        double trace_f = 0.0;
        for (int f = 0; f < F; ++f) {
          double& d = Nb[(tri0(f) + f) * L + l];
          if (PEN) d += PEN[static_cast<size_t>(e) * F + f];
          trace_f += d;
        }
        const double eps = 1e-12 * trace_f / F;
        for (int f = 0; f < F; ++f) Nb[(tri0(f) + f) * L + l] += eps;
      } else {
        for (int i = 0; i < p; ++i) {
          for (int j = 0; j < i; ++j) Nb[(tri0(i) + j) * L + l] = 0.0;
          Nb[(tri0(i) + i) * L + l] = 1.0;
          bb[i * L + l] = 0.0;
        }
      }
    }
    // Cholesky, left-looking by columns, row-major packed lower
    for (int j = 0; j < p; ++j) {
      const double* rj = Nb + static_cast<size_t>(tri0(j)) * L;
#pragma omp simd
      for (int l = 0; l < L; ++l) tr[l] = rj[j * L + l];
      for (int k = 0; k < j; ++k) {
        const double* a = rj + k * L;
#pragma omp simd
        for (int l = 0; l < L; ++l) tr[l] -= a[l] * a[l];
      }
      double* djj = Nb + static_cast<size_t>(tri0(j) + j) * L;
      for (int l = 0; l < L; ++l) {
        double d2 = tr[l];
        if (!(d2 > 0.0) || !std::isfinite(d2)) { okl[l] = 0; d2 = 1.0; }
        const double d = std::sqrt(d2);
        djj[l] = d;
        rd[j * L + l] = 1.0 / d;
      }
      const double* inv = rd + j * L;
      int i = j + 1;
      for (; i + 1 < p; i += 2) {   // two rows at a time share the loads of row j
        double* ri = Nb + static_cast<size_t>(tri0(i)) * L;
        double* rk = Nb + static_cast<size_t>(tri0(i + 1)) * L;
#pragma omp simd
        for (int l = 0; l < L; ++l) { acc[l] = ri[j * L + l]; acc2[l] = rk[j * L + l]; }
        for (int k = 0; k < j; ++k) {
          const double* a = ri + k * L;
          const double* a2 = rk + k * L;
          const double* b = rj + k * L;
#pragma omp simd
          for (int l = 0; l < L; ++l) { acc[l] -= a[l] * b[l]; acc2[l] -= a2[l] * b[l]; }
        }
#pragma omp simd
        for (int l = 0; l < L; ++l) { ri[j * L + l] = acc[l] * inv[l]; rk[j * L + l] = acc2[l] * inv[l]; }
      }
      for (; i < p; ++i) {
        double* ri = Nb + static_cast<size_t>(tri0(i)) * L;
#pragma omp simd
        for (int l = 0; l < L; ++l) acc[l] = ri[j * L + l];
        for (int k = 0; k < j; ++k) {
          const double* a = ri + k * L;
          const double* b = rj + k * L;
#pragma omp simd
          for (int l = 0; l < L; ++l) acc[l] -= a[l] * b[l];
        }
#pragma omp simd
        for (int l = 0; l < L; ++l) ri[j * L + l] = acc[l] * inv[l];
      }
    }
    // forward and back substitution
    for (int i = 0; i < p; ++i) {
      const double* ri = Nb + static_cast<size_t>(tri0(i)) * L;
#pragma omp simd
      for (int l = 0; l < L; ++l) acc[l] = bb[i * L + l];
      for (int k = 0; k < i; ++k) {
        const double* a = ri + k * L;
        const double* x = bb + k * L;
#pragma omp simd
        for (int l = 0; l < L; ++l) acc[l] -= a[l] * x[l];
      }
#pragma omp simd
      for (int l = 0; l < L; ++l) bb[i * L + l] = acc[l] * rd[i * L + l];
    }
    for (int i = p - 1; i >= 0; --i) {
#pragma omp simd
      for (int l = 0; l < L; ++l) acc[l] = bb[i * L + l];
      for (int k = i + 1; k < p; ++k) {
        const double* a = Nb + static_cast<size_t>(tri0(k) + i) * L;
        const double* x = bb + k * L;
#pragma omp simd
        for (int l = 0; l < L; ++l) acc[l] -= a[l] * x[l];
      }
#pragma omp simd
      for (int l = 0; l < L; ++l) bb[i * L + l] = acc[l] * rd[i * L + l];
    }
    for (int l = 0; l < m; ++l) {
      const int e = ev[g + l];
      OK[e] = okl[l];
      double* bo = BOUT + static_cast<size_t>(e) * (F + 1);
      for (int i = 0; i < p; ++i) bo[i] = bb[i * L + l];
      if (!with_af) bo[F] = 0.0;
    }
    if (!INVD) continue;
    // fluorophore diagonal of the inverse: squared column norms of L^-1, two
    // columns (c and c + 1) at a time sharing the loads of L
    int c = 0;
    for (; c + 1 < F; c += 2) {
#pragma omp simd
      for (int l = 0; l < L; ++l) {
        const double r0 = rd[c * L + l], r1 = rd[(c + 1) * L + l];
        wk[c * L + l] = r0;
        tr[l] = r0 * r0;
        const double v = -Nb[(tri0(c + 1) + c) * L + l] * r0 * r1;
        wk[(c + 1) * L + l] = v;
        tr[l] += v * v;
        wk2[(c + 1) * L + l] = r1;
        tr2[l] = r1 * r1;
      }
      for (int i = c + 2; i < p; ++i) {
        const double* ri = Nb + static_cast<size_t>(tri0(i)) * L;
#pragma omp simd
        for (int l = 0; l < L; ++l) { acc[l] = ri[c * L + l] * wk[c * L + l]; acc2[l] = 0.0; }
        for (int k = c + 1; k < i; ++k) {
          const double* a = ri + k * L;
          const double* x = wk + k * L;
          const double* x2 = wk2 + k * L;
#pragma omp simd
          for (int l = 0; l < L; ++l) { acc[l] += a[l] * x[l]; acc2[l] += a[l] * x2[l]; }
        }
#pragma omp simd
        for (int l = 0; l < L; ++l) {
          const double v = -acc[l] * rd[i * L + l];
          const double v2 = -acc2[l] * rd[i * L + l];
          wk[i * L + l] = v;
          wk2[i * L + l] = v2;
          tr[l] += v * v;
          tr2[l] += v2 * v2;
        }
      }
      for (int l = 0; l < m; ++l) {
        INVD[static_cast<size_t>(ev[g + l]) * F + c] = tr[l];
        INVD[static_cast<size_t>(ev[g + l]) * F + c + 1] = tr2[l];
      }
    }
    for (; c < F; ++c) {
#pragma omp simd
      for (int l = 0; l < L; ++l) {
        wk[c * L + l] = rd[c * L + l];
        tr[l] = rd[c * L + l] * rd[c * L + l];
      }
      for (int i = c + 1; i < p; ++i) {
        const double* ri = Nb + static_cast<size_t>(tri0(i)) * L;
#pragma omp simd
        for (int l = 0; l < L; ++l) acc[l] = 0.0;
        for (int k = c; k < i; ++k) {
          const double* a = ri + k * L;
          const double* x = wk + k * L;
#pragma omp simd
          for (int l = 0; l < L; ++l) acc[l] += a[l] * x[l];
        }
#pragma omp simd
        for (int l = 0; l < L; ++l) {
          const double v = -acc[l] * rd[i * L + l];
          wk[i * L + l] = v;
          tr[l] += v * v;
        }
      }
      for (int l = 0; l < m; ++l) INVD[static_cast<size_t>(ev[g + l]) * F + c] = tr[l];
    }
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
                          int n_threads = 1,
                          int lanes = 8) {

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
  if (lanes != 0 && lanes != 4 && lanes != 8) Rcpp::stop("unmix_m2pg_cpp: lanes must be 0, 4 or 8.");

  // Row-major views: events x detectors and events x fluorophores (the
  // transposed column-major matrices), the spectra as fluorophores x detectors
  // (S_rm) and as detectors x fluorophores (St_rm, spectra's own memory).
  const mat S_t = spectra.t();
  const double* S_rm = S_t.memptr();
  const double* St_rm = spectra.memptr();
  const mat A_t = has_af ? mat(af_spectra.t()) : mat();
  const mat E_t = with_shapes ? mat(shapes.t()) : mat();   // shape l is column l, contiguous

  // Packed outer products of the spectra, detectors x T: O(d, tri0(f) + g) =
  // S_fd S_gd, so that the packed S W S' of a block is W O. Products below
  // 1e-150 in magnitude are set to 0: such values would only turn into
  // subnormal numbers in the products, which are many times slower.
  std::vector<double> O(static_cast<size_t>(D) * T);
  for (int d = 0; d < D; ++d)
    for (int f = 0; f < F; ++f)
      for (int g = 0; g <= f; ++g) O[static_cast<size_t>(d) * T + tri0(f) + g] = flushed(spectra(f, d) * spectra(g, d));

  mat x_out(n, F);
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
      NSS(static_cast<size_t>(kBlock) * T), RHS(BF), WA(BD), NSA(BF), PEN(BF), YB(BD), T2B(BF),
      SVB(static_cast<size_t>(kBlock) * std::max(L, 1));
  std::vector<double> wsort(D), N((F + 1) * (F + 1)), nss(F * F), rf(F), rhs(F + 1), inv_diag(F), work(F + 1);
  std::vector<int> act(std::max(L, 1));
  std::vector<double> M(std::max(L * L, 1)), swe(std::max(F * L, 1)), ewr(std::max(L, 1)),
      ew(std::max(L * D, 1));
  std::vector<double> NAA(kBlock), RHSA(kBlock), BOUT(static_cast<size_t>(kBlock) * (F + 1)), INVD(BF), sbuf;
  std::vector<int> EV(kBlock);
  std::vector<unsigned char> OKV(kBlock);

#pragma omp for schedule(dynamic, 1)
  for (int blk = 0; blk < n_blocks; ++blk) {
    const int i0 = blk * kBlock;
    const int B = std::min(kBlock, n - i0);
    // the block's events, start, ridge variances and shape variances, event-major
    for (int d = 0; d < D; ++d) {
      const double* col = raw_data.colptr(d) + i0;
      for (int b = 0; b < B; ++b) YB[static_cast<size_t>(b) * D + d] = col[b];
    }
    for (int f = 0; f < F; ++f) {
      const double* col = x_start.colptr(f) + i0;
      for (int b = 0; b < B; ++b) X[static_cast<size_t>(b) * F + f] = col[b];
    }
    if (prior) {
      for (int f = 0; f < F; ++f) {
        const double* col = tau2.colptr(f) + i0;
        for (int b = 0; b < B; ++b) T2B[static_cast<size_t>(b) * F + f] = col[b];
      }
    }
    if (with_shapes) {
      for (int l = 0; l < L; ++l) {
        const double* col = shape_var.colptr(l) + i0;
        for (int b = 0; b < B; ++b) SVB[static_cast<size_t>(b) * L + l] = col[b];
      }
    }
    const double* Y = YB.data();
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
          const double* t2c = &T2B[static_cast<size_t>(b) * F];
          const double* x = &X[static_cast<size_t>(b) * F];
          double* pen = &PEN[static_cast<size_t>(b) * F];
          for (int f = 0; f < F; ++f) {
            const double t2 = std::max(t2c[f], kT2Floor);
            const double zz = std::max(x[f], 0.0) / std::sqrt(2.0 * std::max(t2, kVarFloor));
            pen[f] = prior_lambda * std::erfc(zz) / t2;
          }
        }
      }
      as_gemm_rm(B, T, D, W.data(), D, O.data(), T, NSS.data(), T, 0.0);
      as_gemm_rm(B, F, D, WY.data(), D, St_rm, F, RHS.data(), F, 0.0);
      if (solve_af) as_gemm_rm(B, F, D, WA.data(), D, St_rm, F, NSA.data(), F, 0.0);

      // Shape terms integrated out (Woodbury): S W S' - (S W E') M^-1 (E W S') on
      // the packed lower triangle (all the solves read) and S W r - (S W E')
      // M^-1 E W r, through the La shapes whose variance is positive for the
      // event. With M = L L', (S W E') M^-1 (E W S') = V' V for V = L^-1 E W S'
      // (La x F, one forward solve for every fluorophore at once), so the
      // change is La rank-one updates. An event whose M is not positive
      // definite keeps its normal equations without the terms.
      if (with_shapes) {
        for (int b = 0; b < B; ++b) {
          const double* w = &W[static_cast<size_t>(b) * D];
          const double* ye = &YE[static_cast<size_t>(b) * D];
          const double* sv = &SVB[static_cast<size_t>(b) * L];
          int La = 0;
          for (int l = 0; l < L; ++l)
            if (sv[l] > 0.0 && std::isfinite(sv[l])) act[La++] = l;
          if (La == 0) continue;
          for (int q = 0; q < La; ++q) {
            const double* el = E_t.colptr(act[q]);
            double* ewq = &ew[static_cast<size_t>(q) * D];
            for (int d = 0; d < D; ++d) ewq[d] = el[d] * w[d];
            for (int m2 = 0; m2 <= q; ++m2) M[q * La + m2] = dot(ewq, E_t.colptr(act[m2]), D);
            M[q * La + q] += 1.0 / sv[act[q]];
            ewr[q] = dot(ewq, ye, D);
          }
          if (!cholesky(M.data(), La)) continue;
          // V = L^-1 (E W S'), row q of V in swe[q * F .. q * F + F)
          as_gemm_rm(La, F, D, ew.data(), D, St_rm, F, swe.data(), F, 0.0);
          for (int q = 0; q < La; ++q) {
            double* vq = &swe[static_cast<size_t>(q) * F];
            for (int k = 0; k < q; ++k) {
              const double lqk = M[q * La + k];
              const double* vk = &swe[static_cast<size_t>(k) * F];
#pragma omp simd
              for (int f = 0; f < F; ++f) vq[f] -= lqk * vk[f];
            }
            const double inv = 1.0 / M[q * La + q];
#pragma omp simd
            for (int f = 0; f < F; ++f) vq[f] *= inv;
            ewr[q] = (ewr[q] - dot(&M[q * La], ewr.data(), q)) * inv;
          }
          double* packed = &NSS[static_cast<size_t>(b) * T];
          double* rf_b = &RHS[static_cast<size_t>(b) * F];
          for (int q = 0; q < La; ++q) {
            const double* vq = &swe[static_cast<size_t>(q) * F];
            const double uq = ewr[q];
            for (int f = 0; f < F; ++f) {
              const double vf = vq[f];
              double* row = packed + tri0(f);
#pragma omp simd
              for (int g = 0; g <= f; ++g) row[g] -= vf * vq[g];
              rf_b[f] -= vf * uq;
            }
          }
        }
      }

      if (lanes > 0) {
        if (solve_af) {
          for (int b = 0; b < B; ++b) {
            const double* y = Y + static_cast<size_t>(b) * D;
            const double* wa = &WA[static_cast<size_t>(b) * D];
            const double* arow = A_t.colptr(af_idx[i0 + b] - 1);
            double naa = 0.0, ra = 0.0;
            for (int d = 0; d < D; ++d) {
              naa += wa[d] * arow[d];
              ra += wa[d] * y[d];
            }
            NAA[b] = naa;
            RHSA[b] = ra;
          }
        }
        for (int b = 0; b < B; ++b) EV[b] = b;
        const double* PE = prior ? PEN.data() : nullptr;
        double* IV = prior ? INVD.data() : nullptr;
        auto run = [&](bool with_af, int nn) {
          if (lanes == 8)
            batch_solve<8>(F, with_af, T, EV.data(), nn, NSS.data(), RHS.data(), NSA.data(), NAA.data(),
                           RHSA.data(), PE, BOUT.data(), IV, OKV.data(), sbuf);
          else
            batch_solve<4>(F, with_af, T, EV.data(), nn, NSS.data(), RHS.data(), NSA.data(), NAA.data(),
                           RHSA.data(), PE, BOUT.data(), IV, OKV.data(), sbuf);
        };
        run(solve_af, B);
        if (solve_af) {   // a negative AF abundance: solved again without the AF column
          int n2 = 0;
          for (int b = 0; b < B; ++b)
            if (OKV[b] && BOUT[static_cast<size_t>(b) * (F + 1) + F] < 0.0) EV[n2++] = b;
          if (n2 > 0) run(false, n2);
        }
        for (int b = 0; b < B; ++b) {
          if (!OKV[b]) continue;   // keeps the previous estimate
          const double* bo = &BOUT[static_cast<size_t>(b) * (F + 1)];
          const double* pen = prior ? &PEN[static_cast<size_t>(b) * F] : nullptr;
          const double* inv = &INVD[static_cast<size_t>(b) * F];
          if (solve_af) ALPHA[b] = bo[F];
          double* x = &X[static_cast<size_t>(b) * F];
          for (int f = 0; f < F; ++f) {
            double v = bo[f];
            if (pen) v /= std::max(1.0 - pen[f] * inv[f], 1e-3);
            x[f] = v;
          }
        }
        continue;
      }

      for (int b = 0; b < B; ++b) {
        const double* y = Y + static_cast<size_t>(b) * D;
        const double* arow = has_af ? A_t.colptr(af_idx[i0 + b] - 1) : nullptr;
        const double* packed = &NSS[static_cast<size_t>(b) * T];
        for (int f = 0; f < F; ++f) {
          for (int g = 0; g <= f; ++g) {
            nss[f * F + g] = packed[tri0(f) + g];
            nss[g * F + f] = packed[tri0(f) + g];
          }
          rf[f] = RHS[static_cast<size_t>(b) * F + f];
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
          if (pen) chol_inv_diag(N.data(), p, F, inv_diag.data(), work.data());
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
      for (int f = 0; f < F; ++f) x_out(i0 + b, f) = X[static_cast<size_t>(b) * F + f];
      a_out[i0 + b] = ALPHA[b];
    }
  }
}

  return Rcpp::List::create(Rcpp::Named("x") = x_out,
                            Rcpp::Named("alpha") = a_out);
}

// [[Rcpp::export]]
std::string kernel_blas_cpp() { return as_blas_name(); }

// [[Rcpp::export]]
void blas_single_thread_cpp() { as_blas_single_thread(); }
