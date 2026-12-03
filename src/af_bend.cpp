#include <RcppArmadillo.h>
#include <Rmath.h>
#include <algorithm>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]

using namespace arma;

// The AF shape bend of per-cell AF in the AutoSpectral "noise" pipeline:
// compiled counterpart of AutoSpectral's .bend.fluorophores()
// (af_shape_bend.R), one event per OpenMP iteration.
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

namespace {

const double kTiny  = 1e-300;
const double kFixed = 1e30;

// In-place lower Cholesky of a p x p row-major matrix; false if not SPD.
bool cholesky(double* a, int p) {
  for (int j = 0; j < p; ++j) {
    double s = a[j * p + j];
    for (int k = 0; k < j; ++k) s -= a[j * p + k] * a[j * p + k];
    if (!(s > 0.0) || !std::isfinite(s)) return false;
    const double l = std::sqrt(s);
    a[j * p + j] = l;
    for (int i = j + 1; i < p; ++i) {
      double t = a[i * p + j];
      for (int k = 0; k < j; ++k) t -= a[i * p + k] * a[j * p + k];
      a[i * p + j] = t / l;
    }
  }
  return true;
}

// Solves L L' z = b in place.
void chol_solve(const double* l, int p, double* b) {
  for (int i = 0; i < p; ++i) {
    double t = b[i];
    for (int k = 0; k < i; ++k) t -= l[i * p + k] * b[k];
    b[i] = t / l[i * p + i];
  }
  for (int i = p - 1; i >= 0; --i) {
    double t = b[i];
    for (int k = i + 1; k < p; ++k) t -= l[k * p + i] * b[k];
    b[i] = t / l[i * p + i];
  }
}

struct Work {
  std::vector<double> M, x, z, mx, mz, a, b, sol;
  Work(int F, int L) : M(F * F), x(F * L), z(F), mx(F * L), mz(F), a(L * L), b(L), sol(F) {}
};

// Outside term of one event with weights w: a (L x L), b (L), and M^-1 X,
// M^-1 z. False when S W S' is not positive definite.
bool weighted_terms(const double* d, const mat& S, const mat& E, const double* w, int F, int L, int D,
                    Work& k) {
  for (int f = 0; f < F; ++f) {
    double zz = 0.0;
    for (int dd = 0; dd < D; ++dd) zz += S(f, dd) * w[dd] * d[dd];
    k.z[f] = zz;
    for (int l = 0; l < L; ++l) {
      double s = 0.0;
      for (int dd = 0; dd < D; ++dd) s += S(f, dd) * w[dd] * E(l, dd);
      k.x[f * L + l] = s;
    }
    for (int g = 0; g <= f; ++g) {
      double s = 0.0;
      for (int dd = 0; dd < D; ++dd) s += S(f, dd) * w[dd] * S(g, dd);
      k.M[f * F + g] = s;
      k.M[g * F + f] = s;
    }
  }
  if (!cholesky(k.M.data(), F)) return false;
  for (int l = 0; l < L; ++l) {
    for (int f = 0; f < F; ++f) k.sol[f] = k.x[f * L + l];
    chol_solve(k.M.data(), F, k.sol.data());
    for (int f = 0; f < F; ++f) k.mx[f * L + l] = k.sol[f];
  }
  for (int f = 0; f < F; ++f) k.mz[f] = k.z[f];
  chol_solve(k.M.data(), F, k.mz.data());
  for (int l = 0; l < L; ++l) {
    for (int m = 0; m < L; ++m) {
      double s = 0.0;
      for (int dd = 0; dd < D; ++dd) s += E(l, dd) * w[dd] * E(m, dd);
      for (int f = 0; f < F; ++f) s -= k.x[f * L + l] * k.mx[f * L + m];
      k.a[l * L + m] = s;
    }
    double s = 0.0;
    for (int dd = 0; dd < D; ++dd) s += E(l, dd) * w[dd] * d[dd];
    for (int f = 0; f < F; ++f) s -= k.x[f * L + l] * k.mz[f];
    k.b[l] = s;
  }
  return true;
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
  if ((int)spectra.n_cols != D || (int)unmixing_matrix.n_rows != F || (int)unmixing_matrix.n_cols != D ||
      (int)shapes.n_cols != D || (int)u_in.n_rows != n || (int)u_in.n_cols != F || (int)mu_in.n_rows != n ||
      (int)mu_in.n_cols != D || (int)t2_in.n_rows != n || (int)t2_in.n_cols != L ||
      (int)sigma0_sq.n_elem != D || (int)noise_g.n_elem != D || (int)noise_c.n_elem != D)
    Rcpp::stop("af_bend_fluorophores_cpp: the inputs do not match in size.");
  const bool has_spread = spread.n_rows == (uword)F && spread.n_cols == (uword)F;

  // g = E P' (L x F): each shape's effect on the fluorophores
  const mat G = shapes * unmixing_matrix.t();
  const mat P2 = square(unmixing_matrix);
  const mat dT = leftover.t(), uT = u_in.t(), muT = mu_in.t(), t2T = t2_in.t();
  mat out_t = uT;

#ifdef _OPENMP
  omp_set_num_threads(std::max(n_threads, 1));
#endif

#pragma omp parallel
{
  Work k(F, L);
  std::vector<double> var_d(D), w0(D), w(D), left(D), om(F), prec(L), A(L * L), rhs(L), c(L), h(L), cc(L),
      Ab(L * L);

#pragma omp for schedule(dynamic, 64)
  for (int i = 0; i < n; ++i) {
    const double* d = dT.colptr(i);
    const double* u = uT.colptr(i);
    const double* mu = muT.colptr(i);
    const double* t2 = t2T.colptr(i);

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
      om[f] = 2.0 * R::pnorm(-std::max(u[f] - offset_sd * sd, 0.0) / sd, 0.0, 1.0, 1, 0) / v;
    }
    for (int l = 0; l < L; ++l) prec[l] = t2[l] > 0.0 ? 1.0 / std::max(t2[l], kTiny) : kFixed;

    bool ok = true;
    for (int pass = 0; pass < robust_passes && ok; ++pass) {
      ok = weighted_terms(d, spectra, shapes, w.data(), F, L, D, k);
      if (!ok) break;
      for (int l = 0; l < L; ++l) {
        for (int m = 0; m < L; ++m) Ab[l * L + m] = k.a[l * L + m];
        Ab[l * L + l] += prec[l];
        cc[l] = k.b[l];
      }
      ok = cholesky(Ab.data(), L);
      if (!ok) break;
      chol_solve(Ab.data(), L, cc.data());
      for (int dd = 0; dd < D; ++dd) {
        double v = d[dd];
        for (int l = 0; l < L; ++l) v -= cc[l] * shapes(l, dd);
        for (int f = 0; f < F; ++f) {
          double r = k.mz[f];
          for (int l = 0; l < L; ++l) r -= k.mx[f * L + l] * cc[l];
          v -= r * spectra(f, dd);
        }
        w[dd] = w0[dd] * std::min(1.0, robust_z / std::max(std::abs(v) * std::sqrt(w0[dd]), kTiny));
      }
    }
    if (ok) ok = weighted_terms(d, spectra, shapes, w.data(), F, L, D, k);
    if (!ok) continue;

    for (int l = 0; l < L; ++l) {
      for (int m = 0; m < L; ++m) {
        double s = k.a[l * L + m];
        for (int f = 0; f < F; ++f) s += G(l, f) * om[f] * G(m, f);
        A[l * L + m] = s;
      }
      A[l * L + l] += prec[l];
      double r = k.b[l];
      for (int f = 0; f < F; ++f) r += G(l, f) * om[f] * u[f];
      rhs[l] = r;
    }
    if (!cholesky(A.data(), L)) continue;
    for (int l = 0; l < L; ++l) c[l] = rhs[l];
    chol_solve(A.data(), L, c.data());
    double* o = out_t.colptr(i);
    for (int f = 0; f < F; ++f) {
      for (int l = 0; l < L; ++l) h[l] = G(l, f);
      chol_solve(A.data(), L, h.data());
      double q = 0.0, gc = 0.0;
      for (int l = 0; l < L; ++l) { q += G(l, f) * h[l]; gc += G(l, f) * c[l]; }
      o[f] = u[f] - (gc - om[f] * u[f] * q) / std::max(1.0 - om[f] * q, 1e-12);
    }
  }
}

  return out_t.t();
}
