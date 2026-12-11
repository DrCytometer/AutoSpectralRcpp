// blas_gemm.cpp
//
// The matrix product of the blocked kernels, from the fastest BLAS available
// when the package was built:
//   AS_USE_ACCELERATE  Apple's Accelerate framework (macOS; set by configure);
//   AS_USE_OPENBLAS    the static OpenBLAS shipped with Rtools (Windows; set by
//                      Makevars.win when Rtools has it), linked into the
//                      package's own library;
//   otherwise          the BLAS R itself uses.
// The same library is linked before R's BLAS and LAPACK, so Armadillo's
// matrix operations in the package use it too; R itself keeps its own BLAS.

#include "blas_gemm.h"

#if defined(AS_USE_ACCELERATE)

#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>

void as_gemm_rm(int m, int n, int k, const double* A, int lda, const double* B, int ldb, double* C, int ldc,
                double beta) {
  if (m == 0 || n == 0) return;
  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, m, n, k, 1.0, A, lda, B, ldb, beta, C, ldc);
}

void as_blas_single_thread() {}

const char* as_blas_name() { return "Accelerate"; }

#elif defined(AS_USE_OPENBLAS)

#include <cblas.h>

void as_gemm_rm(int m, int n, int k, const double* A, int lda, const double* B, int ldb, double* C, int ldc,
                double beta) {
  if (m == 0 || n == 0) return;
  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, m, n, k, 1.0, A, lda, B, ldb, beta, C, ldc);
}

void as_blas_single_thread() { openblas_set_num_threads(1); }

const char* as_blas_name() { return "OpenBLAS"; }

#else

#define USE_FC_LEN_T
#include <R_ext/BLAS.h>
#ifndef FCONE
#define FCONE
#endif

// Row-major A B is column-major B' A', so dgemm is called with the operands
// swapped.
void as_gemm_rm(int m, int n, int k, const double* A, int lda, const double* B, int ldb, double* C, int ldc,
                double beta) {
  if (m == 0 || n == 0) return;
  const char t = 'N';
  const double one = 1.0;
  F77_CALL(dgemm)(&t, &t, &n, &m, &k, &one, B, &ldb, A, &lda, &beta, C, &ldc FCONE FCONE);
}

void as_blas_single_thread() {}

const char* as_blas_name() { return "R"; }

#endif
