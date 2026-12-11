// blas_gemm.h
//
// Row-major matrix product C = A B + beta C for the blocked kernels
// (unmix_m2pg.cpp, af_bend.cpp). Implemented in blas_gemm.cpp, which holds no
// R headers so that the BLAS headers it includes cannot clash with R's.

#ifndef AUTOSPECTRALRCPP_BLAS_GEMM_H
#define AUTOSPECTRALRCPP_BLAS_GEMM_H

// C (m x n) = A (m x k) B (k x n) + beta C, all row-major with leading
// dimensions lda, ldb, ldc.
void as_gemm_rm(int m, int n, int k, const double* A, int lda, const double* B, int ldb, double* C, int ldc,
                double beta);

// Asks the BLAS to run each call on the calling thread (the kernels run
// events in parallel with OpenMP). Called when the package loads and by the
// blocked kernels. No effect where the BLAS has no such switch.
void as_blas_single_thread();

// Which BLAS the kernels call: "Accelerate", "OpenBLAS" or "R".
const char* as_blas_name();

#endif
