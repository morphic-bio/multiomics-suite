// Independently written from matrix/Householder/Golub--Kahan definitions.
// Eigen and irlba implementation sources were not consulted.
#include "msa/numerics.hpp"
#include "msa/common.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <cstdlib>
#include <mutex>
#include <lapacke.h>
#include <cblas.h>
#include "msa/random.hpp"

namespace msa::numerics {
namespace {
std::recursive_mutex blas_setting_mutex;

class BlasThreads {
  std::unique_lock<std::recursive_mutex> lock_{blas_setting_mutex};
  int previous_ = openblas_get_num_threads();
  bool changed_;
 public:
  explicit BlasThreads(int requested) : changed_(previous_ != blas_thread_limit(requested)) {
    if (changed_) openblas_set_num_threads(blas_thread_limit(requested));
  }
  ~BlasThreads() { if (changed_) openblas_set_num_threads(previous_); }
  BlasThreads(const BlasThreads&) = delete;
  BlasThreads& operator=(const BlasThreads&) = delete;
};

lapack_int dimension(int64_t n) {
  if (n < 0 || n > std::numeric_limits<lapack_int>::max()) fail("numerics: LAPACK dimension out of range");
  return static_cast<lapack_int>(n);
}
// Parallelism is over fixed output blocks, never over a reduction's inputs.
// Each block uses the same one-worker SIMD kernel at every requested worker
// count. The caller's BLAS setting is restored by the enclosing scope.
void ordered_axpy(int64_t n, double alpha, const double* x, double* y, int requested) {
  const BlasThreads budget(1);
  const int workers = blas_thread_limit(requested);
  constexpr int64_t block = 4096;
  const int64_t blocks = (n + block - 1) / block;
#pragma omp parallel for num_threads(workers) schedule(static) if(workers > 1 && blocks > 1)
  for (int64_t b = 0; b < blocks; ++b) {
    const int64_t start = b * block;
    cblas_daxpy(dimension(std::min(block, n - start)), alpha, x + start, 1, y + start, 1);
  }
}
void ordered_gemm(CBLAS_ORDER order, CBLAS_TRANSPOSE ta, CBLAS_TRANSPOSE tb,
    int64_t m, int64_t n, int64_t k, const double* a, int64_t lda,
    const double* b, int64_t ldb, double* c, int64_t ldc, int requested) {
  const BlasThreads budget(1);
  const int workers = blas_thread_limit(requested);
  constexpr int64_t block = 128;
  const int64_t blocks = (m + block - 1) / block;
#pragma omp parallel for num_threads(workers) schedule(static) if(workers > 1 && blocks > 1)
  for (int64_t part = 0; part < blocks; ++part) {
    const int64_t start = part * block;
    const int64_t offset_a = order == CblasRowMajor ?
        (ta == CblasNoTrans ? start * lda : start) :
        (ta == CblasNoTrans ? start : start * lda);
    const int64_t offset_c = order == CblasRowMajor ? start * ldc : start;
    cblas_dgemm(order, ta, tb, dimension(std::min(block, m - start)), dimension(n), dimension(k),
        1, a + offset_a, dimension(lda), b, dimension(ldb), 0, c + offset_c, dimension(ldc));
  }
}
void ordered_dense_apply(const DenseMatrix& a, bool transpose, const double* x, double* y, int requested) {
  const BlasThreads budget(1);
  const int workers = blas_thread_limit(requested);
  const int64_t outputs = transpose ? a.cols : a.rows;
  constexpr int64_t block = 128;
  const int64_t blocks = (outputs + block - 1) / block;
#pragma omp parallel for num_threads(workers) schedule(static) if(workers > 1 && blocks > 1)
  for (int64_t part = 0; part < blocks; ++part) {
    const int64_t start = part * block;
    const int64_t length = std::min(block, outputs - start);
    cblas_dgemv(CblasRowMajor, transpose ? CblasTrans : CblasNoTrans,
        dimension(transpose ? a.rows : length), dimension(transpose ? length : a.cols),
        1, a.values.data() + (transpose ? start : start * a.cols), dimension(a.cols), x, 1, 0, y + start, 1);
  }
}
std::vector<double> column_storage(const DenseMatrix& a) {
  std::vector<double> out(a.values.size());
  for (int64_t j = 0; j < a.cols; ++j)
    for (int64_t i = 0; i < a.rows; ++i) out[j * a.rows + i] = a.at(i, j);
  return out;
}
DenseMatrix from_columns(const std::vector<double>& a, int64_t rows, int64_t cols) {
  DenseMatrix out(rows, cols);
  for (int64_t j = 0; j < cols; ++j)
    for (int64_t i = 0; i < rows; ++i) out.at(i, j) = a[j * rows + i];
  return out;
}
}

int blas_thread_limit(int requested) {
  if (openblas_get_parallel() == 0) return 1;
  int count = std::max(1, requested);
  const char* text = std::getenv(openblas_get_parallel() == 2 ? "OMP_NUM_THREADS" : "OPENBLAS_NUM_THREADS");
  if (text) {
    char* end = nullptr;
    const long limit = std::strtol(text, &end, 10);
    if (end != text && *end == '\0' && limit > 0 && limit <= std::numeric_limits<int>::max())
      count = std::min(count, static_cast<int>(limit));
  }
  return count;
}

Value backend_record(int requested) {
  std::lock_guard<std::recursive_mutex> lock(blas_setting_mutex);
  Value out = Value::dict();
  out["provider"] = "OpenBLAS";
  out["configuration"] = openblas_get_config();
  out["kernel"] = openblas_get_corename();
  out["worker_limit"] = blas_thread_limit(requested);
  out["threading_backend"] = openblas_get_parallel() == 2 ? "OpenMP" :
      (openblas_get_parallel() == 1 ? "pthread" : "sequential");
  return out;
}

double dot(const double* a, const double* b, int64_t n) {
  if (!n) return 0;
  const BlasThreads budget(1);
  return cblas_ddot(dimension(n), a, 1, b, 1);
}

DenseMatrix product(const DenseMatrix& a, const DenseMatrix& b, bool ta, bool tb, int threads) {
  const int64_t n = ta ? a.cols : a.rows, common = ta ? a.rows : a.cols;
  const int64_t m = tb ? b.rows : b.cols;
  if (common != (tb ? b.cols : b.rows)) fail("numerics product: incompatible dimensions");
  DenseMatrix out(n, m);
  if (!n || !m || !common) return out;
  const BlasThreads budget(threads);
  // BLAS reads the original row-major matrices, including transposed operands.
  cblas_dgemm(CblasRowMajor, ta ? CblasTrans : CblasNoTrans, tb ? CblasTrans : CblasNoTrans,
      dimension(n), dimension(m), dimension(common), 1, a.values.data(), dimension(a.cols),
      b.values.data(), dimension(b.cols), 0, out.values.data(), dimension(m));
  return out;
}

DenseMatrix crossproduct(const DenseMatrix& a, bool ta, int threads) {
  const int64_t n = ta ? a.cols : a.rows, common = ta ? a.rows : a.cols;
  DenseMatrix out(n, n);
  if (!n || !common) return out;
  const BlasThreads budget(threads);
  cblas_dsyrk(CblasRowMajor, CblasLower, ta ? CblasTrans : CblasNoTrans,
      dimension(n), dimension(common), 1, a.values.data(), dimension(a.cols),
      0, out.values.data(), dimension(n));
  for (int64_t i = 0; i < n; ++i) for (int64_t j = 0; j < i; ++j) out.at(j, i) = out.at(i, j);
  return out;
}

std::vector<double> column_means(const DenseMatrix& a) {
  std::vector<double> mean(a.cols, 0.0);
  for (int64_t i = 0; i < a.rows; ++i) for (int64_t j = 0; j < a.cols; ++j) mean[j] += a.at(i, j);
  if (a.rows) for (double& x : mean) x /= a.rows;
  return mean;
}
DenseMatrix centered(const DenseMatrix& a, const std::vector<double>& mean) {
  if (static_cast<int64_t>(mean.size()) != a.cols) fail("numerics centered: incompatible mean");
  DenseMatrix out = a;
  for (int64_t i = 0; i < a.rows; ++i) for (int64_t j = 0; j < a.cols; ++j) out.at(i, j) -= mean[j];
  return out;
}

// Pivoted Householder QR. Reflectors are applied in column order and each dot
// product is accumulated in row order. Rank-deficient columns yield zero in a
// basic least-squares solution rather than dividing by zero.
DenseMatrix least_squares(const DenseMatrix& input, const DenseMatrix& rhs) {
  if (input.rows != rhs.rows) fail("numerics least_squares: incompatible rows");
  DenseMatrix a = input, b = rhs;
  const int64_t n = a.rows, p = a.cols, rank_max = std::min(n, p);
  std::vector<int64_t> perm(p); std::iota(perm.begin(), perm.end(), 0);
  double scale = 0;
  int64_t rank = 0;
  for (int64_t j = 0; j < rank_max; ++j) {
    int64_t pivot = j; double best = -1;
    for (int64_t c = j; c < p; ++c) {
      double ss = 0; for (int64_t i = j; i < n; ++i) ss += a.at(i, c) * a.at(i, c);
      if (ss > best) { best = ss; pivot = c; }
    }
    const double norm = std::sqrt(std::max(0.0, best));
    if (j == 0) scale = norm;
    if (!(norm > std::numeric_limits<double>::epsilon() * std::max(n, p) * scale)) break;
    if (pivot != j) {
      for (int64_t i = 0; i < n; ++i) std::swap(a.at(i, j), a.at(i, pivot));
      std::swap(perm[j], perm[pivot]);
    }
    const double alpha = -std::copysign(norm, a.at(j, j));
    std::vector<double> v(n - j);
    for (int64_t i = j; i < n; ++i) v[i - j] = a.at(i, j);
    v[0] -= alpha;
    const double vv = dot(v.data(), v.data(), v.size());
    auto reflect = [&](DenseMatrix& target, int64_t first) {
      for (int64_t c = first; c < target.cols; ++c) {
        double sum = 0; for (int64_t i = j; i < n; ++i) sum += v[i - j] * target.at(i, c);
        const double factor = 2 * sum / vv;
        for (int64_t i = j; i < n; ++i) target.at(i, c) -= factor * v[i - j];
      }
    };
    reflect(a, j + 1); reflect(b, 0);
    a.at(j, j) = alpha;
    for (int64_t i = j + 1; i < n; ++i) a.at(i, j) = 0;
    ++rank;
  }
  DenseMatrix out(p, b.cols);
  for (int64_t c = 0; c < b.cols; ++c) for (int64_t i = rank; i-- > 0;) {
    double value = b.at(i, c);
    for (int64_t j = i + 1; j < rank; ++j) value -= a.at(i, j) * out.at(perm[j], c);
    out.at(perm[i], c) = value / a.at(i, i);
  }
  return out;
}

DenseMatrix thin_q(const DenseMatrix& input) {
  if (input.cols > input.rows) fail("numerics thin_q: more columns than rows");
  DenseMatrix a = input;
  const int64_t n = a.rows, p = a.cols;
  std::vector<std::vector<double>> reflectors(p);
  for (int64_t j = 0; j < p; ++j) {
    auto& v = reflectors[j]; v.resize(n - j);
    for (int64_t i = j; i < n; ++i) v[i - j] = a.at(i, j);
    const double norm = std::sqrt(dot(v.data(), v.data(), v.size()));
    if (norm == 0) { v.clear(); continue; }
    v[0] += std::copysign(norm, v[0]);
    const double vv = dot(v.data(), v.data(), v.size());
    for (int64_t c = j + 1; c < p; ++c) {
      double sum = 0; for (int64_t i = j; i < n; ++i) sum += v[i - j] * a.at(i, c);
      for (int64_t i = j; i < n; ++i) a.at(i, c) -= (2 * sum / vv) * v[i - j];
    }
  }
  DenseMatrix q(n, p); for (int64_t i = 0; i < p; ++i) q.at(i, i) = 1;
  for (int64_t j = p; j-- > 0;) {
    const auto& v = reflectors[j]; if (v.empty()) continue;
    const double vv = dot(v.data(), v.data(), v.size());
    for (int64_t c = 0; c < p; ++c) {
      double sum = 0; for (int64_t i = j; i < n; ++i) sum += v[i - j] * q.at(i, c);
      for (int64_t i = j; i < n; ++i) q.at(i, c) -= (2 * sum / vv) * v[i - j];
    }
  }
  return q;
}

DenseMatrix solve(DenseMatrix a, DenseMatrix b) {
  if (a.rows != a.cols || b.rows != a.rows) fail("numerics solve: incompatible dimensions");
  const int64_t n = a.rows;
  for (int64_t j = 0; j < n; ++j) {
    int64_t pivot = j;
    for (int64_t i = j + 1; i < n; ++i) if (std::fabs(a.at(i, j)) > std::fabs(a.at(pivot, j))) pivot = i;
    if (a.at(pivot, j) == 0 || !std::isfinite(a.at(pivot, j))) fail("numerics solve: singular matrix");
    if (pivot != j) {
      for (int64_t k = j; k < n; ++k) std::swap(a.at(j, k), a.at(pivot, k));
      for (int64_t k = 0; k < b.cols; ++k) std::swap(b.at(j, k), b.at(pivot, k));
    }
    for (int64_t i = j + 1; i < n; ++i) {
      const double ratio = a.at(i, j) / a.at(j, j);
      for (int64_t k = j + 1; k < n; ++k) a.at(i, k) -= ratio * a.at(j, k);
      for (int64_t k = 0; k < b.cols; ++k) b.at(i, k) -= ratio * b.at(j, k);
    }
  }
  for (int64_t i = n; i-- > 0;) for (int64_t c = 0; c < b.cols; ++c) {
    for (int64_t j = i + 1; j < n; ++j) b.at(i, c) -= a.at(i, j) * b.at(j, c);
    b.at(i, c) /= a.at(i, i);
  }
  return b;
}

DenseMatrix whiten_two_columns(const DenseMatrix& a, double regularization) {
  if (a.cols != 2 || a.rows < 2) fail("numerics whitening: needs two columns and at least two rows");
  const auto mean = column_means(a);
  auto cov = crossproduct(centered(a, mean), true);
  for (double& x : cov.values) x /= a.rows - 1;
  const double ridge = regularization > 0 ? std::max(1e-12, (cov.at(0, 0) + cov.at(1, 1)) * regularization) : 0;
  const double l00 = std::sqrt(cov.at(0, 0) + ridge);
  const double l10 = cov.at(1, 0) / l00;
  const double l11 = std::sqrt(cov.at(1, 1) + ridge - l10 * l10);
  if (!(l00 > 0 && l11 > 0)) fail("chromVAR background covariance is not positive definite");
  DenseMatrix out(a.rows, 2);
  for (int64_t i = 0; i < a.rows; ++i) {
    out.at(i, 0) = a.at(i, 0) / l00;
    out.at(i, 1) = (a.at(i, 1) - l10 * out.at(i, 0)) / l11;
  }
  return out;
}

SymmetricResult symmetric_eigen(const DenseMatrix& a, int threads) {
  if (a.rows != a.cols || !a.rows) fail("numerics symmetric_eigen: needs a nonempty square matrix");
  const BlasThreads budget(threads);
  const auto n = dimension(a.rows);
  auto storage = column_storage(a);
  SymmetricResult out; out.values.resize(n);
  const auto status = LAPACKE_dsyevd(LAPACK_COL_MAJOR, 'V', 'L', n, storage.data(), n, out.values.data());
  if (status) fail("numerics symmetric eigendecomposition failed: " + std::to_string(status));
  out.vectors = from_columns(storage, n, n);
  return out;
}

Svd svd(const DenseMatrix& a, int threads) {
  const auto n = dimension(a.rows), p = dimension(a.cols), k = std::min(n, p);
  if (!k) fail("numerics svd: empty matrix");
  const BlasThreads budget(threads);
  auto storage = column_storage(a);
  std::vector<double> u(static_cast<size_t>(n) * k), vt(static_cast<size_t>(k) * p), superb(std::max(1, k - 1));
  Svd out; out.D.resize(k);
  const auto status = LAPACKE_dgesvd(LAPACK_COL_MAJOR, 'S', 'S', n, p, storage.data(), n,
      out.D.data(), u.data(), n, vt.data(), k, superb.data());
  if (status) fail("numerics SVD failed: " + std::to_string(status));
  out.U = from_columns(u, n, k); out.V = DenseMatrix(p, k);
  for (int64_t j = 0; j < k; ++j) for (int64_t i = 0; i < p; ++i) out.V.at(i, j) = vt[i * k + j];
  return out;
}

Operator dense_operator(const DenseMatrix& a, int threads) {
  Operator out; out.rows = a.rows; out.cols = a.cols;
  out.apply = [&a, threads](const double* x, double* y) {
    if (!a.rows || !a.cols) { std::fill(y, y + a.rows, 0); return; }
    ordered_dense_apply(a, false, x, y, threads);
  };
  out.transpose = [&a, threads](const double* x, double* y) {
    if (!a.rows || !a.cols) { std::fill(y, y + a.cols, 0); return; }
    ordered_dense_apply(a, true, x, y, threads);
  };
  return out;
}

Operator sparse_operator(int64_t n, int64_t p, const int64_t* ptr, const int32_t* index,
    const float* value, const double* dv, const std::vector<double>* scale, const std::vector<double>* center) {
  if (n < 0 || p < 0 || !ptr || (scale && static_cast<int64_t>(scale->size()) != p) ||
      (center && static_cast<int64_t>(center->size()) != p)) fail("numerics sparse operator: incompatible dimensions");
  Operator out; out.rows = n; out.cols = p;
  out.apply = [=](const double* x, double* y) {
    double offset = 0;
    if (center) for (int64_t j = 0; j < p; ++j) offset += (*center)[j] * x[j];
    for (int64_t i = 0; i < n; ++i) {
      double sum = 0;
      for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k) {
        const int32_t j = index[k]; const double v = dv ? dv[k] : value[k];
        sum += v * (scale ? x[j] / (*scale)[j] : x[j]);
      }
      y[i] = sum - offset;
    }
  };
  out.transpose = [=](const double* x, double* y) {
    std::fill(y, y + p, 0); double sum = 0;
    for (int64_t i = 0; i < n; ++i) {
      sum += x[i];
      for (int64_t k = ptr[i]; k < ptr[i + 1]; ++k) y[index[k]] += (dv ? dv[k] : value[k]) * x[i];
    }
    for (int64_t j = 0; j < p; ++j) {
      if (scale) y[j] /= (*scale)[j];
      if (center) y[j] -= sum * (*center)[j];
    }
  };
  return out;
}

IterativeSvd truncated_svd(const Operator& a, int number, const SvdOptions& opt) {
  const BlasThreads budget(1);
  const int64_t n = a.rows, p = a.cols, smaller = std::min(n, p);
  if (number < 1 || smaller < 1 || !(opt.tolerance > 0) || opt.max_restarts < 0)
    fail("numerics truncated_svd: invalid dimensions or options");
  const int k = static_cast<int>(std::min<int64_t>(number, smaller));
  if (smaller < 6 || 2 * int64_t(k) >= smaller) {
    // Match the documented exact fallback for small matrices or a large
    // requested rank. Realize through the same scaled/centered operator.
    DenseMatrix realized(n, p);
    std::vector<double> unit(p, 0.0), column(n);
    for (int64_t j = 0; j < p; ++j) {
      unit[j] = 1; a.apply(unit.data(), column.data()); unit[j] = 0;
      for (int64_t i = 0; i < n; ++i) realized.at(i, j) = column[i];
    }
    auto full = svd(realized, 1); IterativeSvd exact;
    exact.U = DenseMatrix(n, k); exact.V = DenseMatrix(p, k);
    exact.D.assign(full.D.begin(), full.D.begin() + k);
    for (int c = 0; c < k; ++c) {
      for (int64_t i = 0; i < n; ++i) exact.U.at(i, c) = full.U.at(i, c);
      for (int64_t j = 0; j < p; ++j) exact.V.at(j, c) = full.V.at(j, c);
    }
    exact.converged = true;
    return exact;
  }
  const int m = static_cast<int>(std::min<int64_t>(smaller, k + (opt.extra_work > 0 ? opt.extra_work : std::max(7, k))));
  std::vector<double> ub(static_cast<size_t>(m) * n), vb(static_cast<size_t>(m + 1) * p), u(n), v(p);
  auto uc = [&](int j) { return ub.data() + static_cast<size_t>(j) * n; };
  auto vc = [&](int j) { return vb.data() + static_cast<size_t>(j) * p; };
  std::mt19937_64 rng(opt.seed);
  const double invariant = std::pow(std::numeric_limits<double>::epsilon(), 0.8);
  auto orthogonalize = [threads = opt.threads](std::vector<double>& x, const std::vector<double>& basis, int count, int64_t length,
                          std::vector<double>* coefficients) {
    if (coefficients) coefficients->assign(count, 0);
    for (int pass = 0; pass < 2; ++pass) for (int j = 0; j < count; ++j) {
      const double* col = basis.data() + static_cast<size_t>(j) * length;
      const double c = dot(col, x.data(), length);
      if (coefficients) (*coefficients)[j] += c;
      ordered_axpy(length, -c, col, x.data(), threads);
    }
    return std::sqrt(dot(x.data(), x.data(), length));
  };
  auto random_direction = [&](std::vector<double>& x, const std::vector<double>& basis, int count) {
    double norm = 0;
    for (int attempt = 0; attempt < 8 && norm <= invariant; ++attempt) {
      for (size_t i = 0; i < x.size(); i += 2) {
        const auto pair = random::standard_normal(rng);
        x[i] = pair.first;
        if (i + 1 < x.size()) x[i + 1] = pair.second;
      }
      norm = orthogonalize(x, basis, count, x.size(), nullptr);
    }
    if (!(norm > invariant)) fail("numerics truncated_svd: cannot complete an orthogonal basis");
    for (double& value : x) value /= norm;
  };
  if (!opt.initial.empty()) {
    if (static_cast<int64_t>(opt.initial.size()) != p) fail("numerics truncated_svd: initial vector size mismatch");
    v = opt.initial; const double norm = std::sqrt(dot(v.data(), v.data(), p));
    if (!(norm > 0) || !std::isfinite(norm)) fail("numerics truncated_svd: invalid initial vector");
    for (double& x : v) x /= norm;
  } else random_direction(v, vb, 0);
  std::copy(v.begin(), v.end(), vc(0));
  DenseMatrix small(m, m); Svd projected;
  int kept = 0; double beta_last = 0, operator_norm = 0;
  std::vector<double> previous_values(m, 0.0);
  IterativeSvd out;
  for (int restart = 0;; ++restart) {
    for (int j = kept; j < m; ++j) {
      a.apply(vc(j), u.data());
      std::vector<double> coefficient;
      double alpha = orthogonalize(u, ub, j, n, &coefficient);
      for (int i = 0; i < j; ++i) small.at(i, j) = coefficient[i];
      if (alpha <= invariant) { random_direction(u, ub, j); alpha = 0; }
      else for (double& value : u) value /= alpha;
      std::copy(u.begin(), u.end(), uc(j)); small.at(j, j) = alpha;
      a.transpose(uc(j), v.data());
      double beta = orthogonalize(v, vb, j + 1, p, nullptr);
      if (j + 1 >= p) { beta = 0; std::fill(v.begin(), v.end(), 0); }
      else if (beta <= invariant) { random_direction(v, vb, j + 1); beta = 0; }
      else for (double& value : v) value /= beta;
      std::copy(v.begin(), v.end(), vc(j + 1));
      if (j + 1 < m) small.at(j, j + 1) = beta;
      else beta_last = beta;
    }
    projected = svd(small);
    int converged = 0;
    // Baglama--Reichel (2005), Eq.2.13: scale residuals by the
    // operator norm, estimated by the largest Ritz value seen so far.
    operator_norm = std::max(operator_norm, projected.D[0]);
    // Preserve the original solver's convergence convention: count qualifying
    // Ritz triplets across the complete workspace. Black-box HIVseed5 control:
    // nine of the wanted ten plus triplet11 qualify at restart4. Requiring the
    // first ten instead changes the annotation clusters and the kept-cell set.
    // A returned component can consequently remain above the nominal bound;
    // this pre-existing compatibility behavior is retained, not silently fixed.
    for (int c = 0; c < m; ++c) {
      const double change = std::fabs(projected.D[c] - previous_values[c]);
      const bool stable = change <= opt.tolerance * projected.D[c];
      if (stable && std::fabs(beta_last * projected.U.at(m - 1, c)) <= opt.tolerance * operator_norm) ++converged;
    }
    previous_values = projected.D;
    out.iterations = restart + 1;
    out.converged = converged >= k || m == smaller;
    if (out.converged || restart >= opt.max_restarts) break;
    // Retain the wanted vectors plus converged vectors, leaving three
    // expansion steps where the supplied workspace permits (paper, p.34).
    const int q = std::min(m - 1, std::min(k + converged, std::max(k, m - 3)));
    std::vector<double> next_u(static_cast<size_t>(q) * n), next_v(static_cast<size_t>(q) * p);
    ordered_gemm(CblasColMajor, CblasNoTrans, CblasTrans, n, q, m,
        ub.data(), n, projected.U.values.data(), m, next_u.data(), n, opt.threads);
    ordered_gemm(CblasColMajor, CblasNoTrans, CblasTrans, p, q, m,
        vb.data(), p, projected.V.values.data(), m, next_v.data(), p, opt.threads);
    std::copy(vc(m), vc(m) + p, v.begin());
    std::copy(next_u.begin(), next_u.end(), ub.begin()); std::copy(next_v.begin(), next_v.end(), vb.begin());
    std::copy(v.begin(), v.end(), vc(q));
    std::fill(small.values.begin(), small.values.end(), 0);
    for (int c = 0; c < q; ++c) {
      small.at(c, c) = projected.D[c];
      small.at(c, q) = beta_last * projected.U.at(m - 1, c);
    }
    kept = q;
  }
  out.U = DenseMatrix(n, k); out.V = DenseMatrix(p, k); out.D.assign(projected.D.begin(), projected.D.begin() + k);
  ordered_gemm(CblasRowMajor, CblasTrans, CblasNoTrans, n, k, m,
      ub.data(), n, projected.U.values.data(), m, out.U.values.data(), k, opt.threads);
  ordered_gemm(CblasRowMajor, CblasTrans, CblasNoTrans, p, k, m,
      vb.data(), p, projected.V.values.data(), m, out.V.values.data(), k, opt.threads);
  return out;
}
}  // namespace msa::numerics
