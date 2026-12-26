// Suite-owned matrix storage, sparse traversal and iterative decomposition,
// using the pinned OpenBLAS/LAPACK backend for dense numerical kernels.
#pragma once
#include "msa/sparse.hpp"
#include "msa/value.hpp"
#include <functional>

namespace msa::numerics {

// Requested workers, bounded by an explicit backend environment limit. Dense
// calls scope and restore the process-wide OpenBLAS setting. Concurrent scoped
// calls are serialized while general BLAS calls may use their allotted workers.
// Iterative decompositions use fixed output blocks across suite workers, with
// one-worker SIMD BLAS reductions inside each block.
int blas_thread_limit(int requested);
Value backend_record(int requested);
double dot(const double* a, const double* b, int64_t n);
DenseMatrix product(const DenseMatrix& a, const DenseMatrix& b,
                    bool transpose_a = false, bool transpose_b = false, int threads = 1);
DenseMatrix crossproduct(const DenseMatrix& a, bool transpose_a, int threads = 1);
std::vector<double> column_means(const DenseMatrix& a);
DenseMatrix centered(const DenseMatrix& a, const std::vector<double>& mean);
DenseMatrix thin_q(const DenseMatrix& a);
DenseMatrix least_squares(const DenseMatrix& a, const DenseMatrix& b);
DenseMatrix solve(DenseMatrix a, DenseMatrix b);
DenseMatrix whiten_two_columns(const DenseMatrix& a, double regularization);

// LAPACK is already part of the pinned numerical backend. These interfaces own
// storage conversion and error checks; they add no new library dependency.
struct SymmetricResult { std::vector<double> values; DenseMatrix vectors; };
SymmetricResult symmetric_eigen(const DenseMatrix& a, int threads = 1);
struct Svd { DenseMatrix U, V; std::vector<double> D; };
Svd svd(const DenseMatrix& a, int threads = 1);

struct Operator {
  int64_t rows = 0, cols = 0;
  std::function<void(const double*, double*)> apply, transpose;
};
Operator dense_operator(const DenseMatrix& a, int threads = 1);
// Pointers and optional scaling/centering arrays must outlive the operator.
Operator sparse_operator(int64_t rows, int64_t cols, const int64_t* indptr,
                         const int32_t* index, const float* value,
                         const double* double_value = nullptr,
                         const std::vector<double>* scale = nullptr,
                         const std::vector<double>* center = nullptr);
struct SvdOptions {
  uint64_t seed = 5489;  // std::mt19937_64's documented default
  int extra_work = 0, max_restarts = 1000;
  double tolerance = 1e-5;
  int threads = 1;
  std::vector<double> initial;
};
struct IterativeSvd : Svd { int iterations = 0; bool converged = false; };
IterativeSvd truncated_svd(const Operator& a, int number, const SvdOptions& options);

}  // namespace msa::numerics
