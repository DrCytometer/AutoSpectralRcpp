// knn_fast.cpp
//
// Exact k nearest neighbours (Euclidean distance) of the query rows among the
// data rows, by brute force. The squared distance is |q|^2 + |p|^2 - 2 q.p,
// and the dot products come from one matrix product per tile of queries and
// data rows (blas_gemm.h). For spectra (tens of detectors) a tree search does
// no better than brute force, and the matrix products are much faster than
// one distance at a time. Each query keeps its k smallest distances; on equal
// distances the lower data row comes first.

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "blas_gemm.h"

// [[Rcpp::plugins(openmp)]]

namespace {

const int kQueryBlock = 256;
const int kDataBlock  = 2048;

}  // namespace

// [[Rcpp::export]]
Rcpp::List knn_fast_cpp(Rcpp::NumericMatrix data, Rcpp::NumericMatrix query, int k, int n_threads = 1) {
  const int n = data.nrow();
  const int m = query.nrow();
  const int d = data.ncol();
  if (query.ncol() != d) Rcpp::stop("knn_fast_cpp: data and query must have the same number of columns.");
  if (k < 1 || k > n) Rcpp::stop("knn_fast_cpp: k must be between 1 and the number of data rows.");

  // data stays column-major: as a row-major matrix it is detectors x rows, the
  // right operand of the product. The queries are copied row-major.
  const double* dp = data.begin();
  std::vector<double> q_rm((size_t)m * d), p_norm(n, 0.0), q_norm(m, 0.0);
  for (int j = 0; j < d; ++j) {
    const double* col = dp + (size_t)j * n;
    for (int i = 0; i < n; ++i) p_norm[i] += col[i] * col[i];
    const double* qcol = query.begin() + (size_t)j * m;
    for (int i = 0; i < m; ++i) {
      q_rm[(size_t)i * d + j] = qcol[i];
      q_norm[i] += qcol[i] * qcol[i];
    }
  }

  Rcpp::IntegerMatrix nn_index(m, k);
  Rcpp::NumericMatrix nn_dist(m, k);
  int* idx_out = nn_index.begin();
  double* dist_out = nn_dist.begin();

  as_blas_single_thread();
#ifdef _OPENMP
  omp_set_num_threads(std::max(n_threads, 1));
#endif

  const int n_blocks = (m + kQueryBlock - 1) / kQueryBlock;

#pragma omp parallel
{
  std::vector<double> dots((size_t)kQueryBlock * kDataBlock);
  std::vector<double> best_d((size_t)kQueryBlock * k);
  std::vector<int> best_i((size_t)kQueryBlock * k);

#pragma omp for schedule(dynamic, 1)
  for (int b = 0; b < n_blocks; ++b) {
    const int q0 = b * kQueryBlock;
    const int bq = std::min(kQueryBlock, m - q0);
    std::fill(best_d.begin(), best_d.end(), std::numeric_limits<double>::infinity());
    std::fill(best_i.begin(), best_i.end(), -1);

    for (int p0 = 0; p0 < n; p0 += kDataBlock) {
      const int bp = std::min(kDataBlock, n - p0);
      as_gemm_rm(bq, bp, d, &q_rm[(size_t)q0 * d], d, dp + p0, n, dots.data(), bp, 0.0);

      for (int r = 0; r < bq; ++r) {
        double* bd = &best_d[(size_t)r * k];
        int* bi = &best_i[(size_t)r * k];
        const double* g = &dots[(size_t)r * bp];
        const double qn = q_norm[q0 + r];
        for (int c = 0; c < bp; ++c) {
          const double dd = qn + p_norm[p0 + c] - 2.0 * g[c];
          if (!(dd < bd[k - 1])) continue;
          int pos = k - 1;
          while (pos > 0 && bd[pos - 1] > dd) {
            bd[pos] = bd[pos - 1];
            bi[pos] = bi[pos - 1];
            --pos;
          }
          bd[pos] = dd;
          bi[pos] = p0 + c;
        }
      }
    }

    for (int r = 0; r < bq; ++r) {
      for (int c = 0; c < k; ++c) {
        idx_out[(size_t)c * m + q0 + r] = best_i[(size_t)r * k + c] + 1;
        dist_out[(size_t)c * m + q0 + r] = std::sqrt(std::max(best_d[(size_t)r * k + c], 0.0));
      }
    }
  }
}

  return Rcpp::List::create(Rcpp::Named("nn.index") = nn_index, Rcpp::Named("nn.dist") = nn_dist);
}
