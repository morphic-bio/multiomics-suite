// tl.spectral and tl.multi_spectral of SnapATAC2 2.8.0 at their defaults. See msa/snapatac2_atac.hpp.
//
// The weighting, the normalization, the degrees, the operator and the choice of eigenpairs are
// written from the public source of SnapATAC2 2.8.0 (MIT; Copyright (c) 2022-2024 Kai Zhang):
// snapatac2-python/src/embedding.rs and snapatac2/tools/_embedding.py. SnapATAC2 takes the
// eigenpairs from scipy's eigsh (ARPACK); the iteration here is a thick-restart Lanczos
// iteration with full reorthogonalization written for this library (K. Wu and H. Simon,
// "Thick-restart Lanczos method for large symmetric eigenvalue problems", SIAM J. Matrix Anal.
// Appl. 22 (2000), is the method; no ARPACK or scipy code is used).
#include "msa/snapatac2_atac.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include "msa/numerics.hpp"
#include <omp.h>

#include "msa/common.hpp"

namespace msa {
namespace snapatac2 {

namespace {

// Double-precision CSR, the structure of the input.
struct Csr64 {
  int64_t n = 0, m = 0;
  std::vector<int64_t> indptr;
  std::vector<int32_t> indices;
  std::vector<double> values;
};

// Feature weights (embedding.rs `idf`): ln(n / c), c the number of stored entries of the column,
// 0 counted as 1 and n as n - 1; all 1 when every column has the same c. Then each row times the
// weights and divided by its Euclidean norm (`normalize`), sums in the order of the stored values.
Csr64 weighted_unit_rows(const CsrMatrix& x) {
  Csr64 a;
  a.n = x.n_rows;
  a.m = x.n_cols;
  a.indptr = x.indptr;
  a.indices = x.indices;
  a.values.resize(x.data.size());
  std::vector<double> idf(x.n_cols, 0.0);
  for (int32_t j : x.indices) idf[j] += 1.0;
  const double n = static_cast<double>(x.n_rows);
  bool all_equal = true;
  for (size_t j = 1; j < idf.size(); ++j)
    if (idf[j] != idf[0]) {
      all_equal = false;
      break;
    }
  if (all_equal) {
    std::fill(idf.begin(), idf.end(), 1.0);
  } else {
    for (double& c : idf) {
      if (c == 0.0)
        c = 1.0;
      else if (c == n)
        c = n - 1.0;
      c = std::log(n / c);
    }
  }
  for (int64_t i = 0; i < a.n; ++i) {
    double ss = 0.0;
    for (int64_t p = a.indptr[i]; p < a.indptr[i + 1]; ++p) {
      const double v = static_cast<double>(x.data[p]) * idf[a.indices[p]];
      a.values[p] = v;
      ss = ss + v * v;
    }
    const double norm = std::sqrt(ss);
    for (int64_t p = a.indptr[i]; p < a.indptr[i + 1]; ++p) a.values[p] /= norm;
  }
  return a;
}

// The operator of embedding.rs `spectral_mf`: v -> X (X' v) - D v, with X the unit rows scaled by
// sqrt(D) and D_i = 1 / (x_i . (sum of all rows) - 1).
class Operator {
 public:
  Operator(Csr64 x, int threads) : x_(std::move(x)), threads_(std::max(1, threads)) {
    std::vector<double> col_sum(x_.m, 0.0);
    for (size_t p = 0; p < x_.values.size(); ++p) col_sum[x_.indices[p]] += x_.values[p];
    d_.resize(x_.n);
    for (int64_t i = 0; i < x_.n; ++i) {
      double dot = 0.0;
      for (int64_t p = x_.indptr[i]; p < x_.indptr[i + 1]; ++p) dot += x_.values[p] * col_sum[x_.indices[p]];
      d_[i] = 1.0 / (dot - 1.0);
    }
    for (int64_t i = 0; i < x_.n; ++i) {
      const double s = std::sqrt(d_[i]);
      for (int64_t p = x_.indptr[i]; p < x_.indptr[i + 1]; ++p) x_.values[p] *= s;
    }
    if (threads_ > 1) {
      // the transpose, so that X' v is summed column by column in row order on any number of threads:
      // the same order as the single-thread loop over the rows
      t_indptr_.assign(x_.m + 1, 0);
      for (int32_t j : x_.indices) t_indptr_[j + 1]++;
      for (int64_t j = 0; j < x_.m; ++j) t_indptr_[j + 1] += t_indptr_[j];
      t_rows_.resize(x_.values.size());
      t_values_.resize(x_.values.size());
      std::vector<int64_t> next(t_indptr_.begin(), t_indptr_.end() - 1);
      for (int64_t i = 0; i < x_.n; ++i)
        for (int64_t p = x_.indptr[i]; p < x_.indptr[i + 1]; ++p) {
          const int64_t q = next[x_.indices[p]]++;
          t_rows_[q] = static_cast<int32_t>(i);
          t_values_[q] = x_.values[p];
        }
    }
    tmp_.resize(x_.m);
  }
  int64_t n() const { return x_.n; }
  int64_t products() const { return products_; }
  bool finite() const {
    for (double v : d_)
      if (!std::isfinite(v) || v <= 0.0) return false;
    return true;
  }
  void apply(const double* v, double* y) {
    ++products_;
    if (threads_ > 1) {
#pragma omp parallel for schedule(static) num_threads(threads_)
      for (int64_t j = 0; j < x_.m; ++j) {
        double s = 0.0;
        for (int64_t q = t_indptr_[j]; q < t_indptr_[j + 1]; ++q) s += t_values_[q] * v[t_rows_[q]];
        tmp_[j] = s;
      }
    } else {
      std::fill(tmp_.begin(), tmp_.end(), 0.0);
      for (int64_t i = 0; i < x_.n; ++i) {
        const double vi = v[i];
        for (int64_t p = x_.indptr[i]; p < x_.indptr[i + 1]; ++p) tmp_[x_.indices[p]] += x_.values[p] * vi;
      }
    }
#pragma omp parallel for schedule(static) num_threads(threads_)
    for (int64_t i = 0; i < x_.n; ++i) {
      double s = 0.0;
      for (int64_t p = x_.indptr[i]; p < x_.indptr[i + 1]; ++p) s += x_.values[p] * tmp_[x_.indices[p]];
      y[i] = s - d_[i] * v[i];
    }
  }

 private:
  Csr64 x_;
  int threads_;
  std::vector<double> d_, tmp_;
  std::vector<int64_t> t_indptr_;
  std::vector<int32_t> t_rows_;
  std::vector<double> t_values_;
  int64_t products_ = 0;
};

double dot(const double* a, const double* b, int64_t n) {
  double s = 0.0;
  for (int64_t i = 0; i < n; ++i) s += a[i] * b[i];
  return s;
}

// The k eigenpairs of largest magnitude of a symmetric operator, to machine precision.
Spectral largest_magnitude(Operator& op, int k, const SpectralOptions& options, int threads) {
  const int64_t n = op.n();
  Spectral r;
  if (k < 1 || k >= n) fail("snapatac2 spectral: the number of components must be between 1 and cells - 1");
  if (!op.finite()) fail("snapatac2 spectral: a cell has no counts on the features or a degree that is not positive");
  int m = options.ncv > 0 ? options.ncv : std::max(3 * k, k + 40);
  m = static_cast<int>(std::min<int64_t>(m, n));
  if (m <= k) m = static_cast<int>(std::min<int64_t>(n, k + 1));
  const int T = std::max(1, threads);
  const double eps = std::numeric_limits<double>::epsilon() / 2.0;   // the relative machine precision
  const double eps23 = std::pow(eps, 2.0 / 3.0);

  // basis: m + 1 vectors of length n, column j at v[j * n]
  std::vector<double> v(static_cast<size_t>(m + 1) * n, 0.0), w(n), coef(m + 1);
  DenseMatrix t(m, m);
  auto column = [&](int j) { return v.data() + static_cast<size_t>(j) * n; };
  // Orthogonalizes w against the first `count` basis vectors, twice.
  auto orthogonalize = [&](int count) {
    for (int pass = 0; pass < 2; ++pass) {
#pragma omp parallel for schedule(static) num_threads(T)
      for (int j = 0; j < count; ++j) coef[j] = dot(column(j), w.data(), n);
#pragma omp parallel num_threads(T)
      {
        // each thread takes a range of the entries; an entry's arithmetic does not depend on the ranges
        const int tid = omp_get_thread_num(), nt = omp_get_num_threads();
        const int64_t lo = n * tid / nt, hi = n * (tid + 1) / nt;
        for (int j = 0; j < count; ++j) {
          const double c = coef[j];
          const double* vj = column(j);
          for (int64_t i = lo; i < hi; ++i) w[i] -= c * vj[i];
        }
      }
    }
  };
  // The start vector is fixed: the result is that of a converged decomposition whatever it is.
  Rng rng(0x534e415041544143ULL);
  auto random_direction = [&](int count) {
    for (int64_t i = 0; i < n; ++i) w[i] = 2.0 * rng.uniform() - 1.0;
    orthogonalize(count);
    const double norm = std::sqrt(dot(w.data(), w.data(), n));
    for (int64_t i = 0; i < n; ++i) w[i] /= norm;
  };
  random_direction(0);
  std::copy(w.begin(), w.end(), column(0));

  int kept = 0;  // basis vectors carried over from the last restart
  std::vector<double> theta;
  DenseMatrix s;
  std::vector<int> by_magnitude(m);
  double beta_last = 0.0;
  for (int restart = 0;; ++restart) {
    for (int j = kept; j < m; ++j) {
      op.apply(column(j), w.data());
      const double alpha = dot(column(j), w.data(), n);
      orthogonalize(j + 1);
      t.at(j, j) = alpha;
      double beta = std::sqrt(dot(w.data(), w.data(), n));
      if (j + 1 >= n) {
        // the basis is the whole space
        std::fill(w.begin(), w.end(), 0.0);
        beta = 0.0;
      } else if (beta < 1e-13) {
        // the basis spans an invariant subspace: continue in a new direction, uncoupled from it
        random_direction(j + 1);
        beta = 0.0;
      } else {
        for (int64_t i = 0; i < n; ++i) w[i] /= beta;
      }
      std::copy(w.begin(), w.end(), column(j + 1));
      if (j + 1 < m) {
        t.at(j, j + 1) = beta;
        t.at(j + 1, j) = beta;
      } else {
        beta_last = beta;
      }
    }
    const auto solver = numerics::symmetric_eigen(t);
    theta = solver.values;
    s = solver.vectors;
    std::iota(by_magnitude.begin(), by_magnitude.end(), 0);
    std::sort(by_magnitude.begin(), by_magnitude.end(),
              [&](int a, int b) { return std::fabs(theta[a]) > std::fabs(theta[b]); });
    int converged = 0;
    for (int i = 0; i < k; ++i) {
      const int e = by_magnitude[i];
      const double bound = std::fabs(beta_last * s.at(m - 1, e));
      if (bound <= eps * std::max(eps23, std::fabs(theta[e]))) ++converged;
    }
    r.restarts = restart;
    if (converged == k || m == n) {
      r.converged = true;
      break;
    }
    if (restart >= options.max_restarts) break;
    // thick restart: the wanted Ritz vectors and some of the next ones, then the residual direction
    int q = k + std::max(1, std::min(converged, (m - k) / 2));
    q = std::min(q, m - 1);
    std::vector<double> y(static_cast<size_t>(q) * n);
#pragma omp parallel for schedule(static) num_threads(T)
    for (int64_t i = 0; i < n; ++i)
      for (int c = 0; c < q; ++c) {
        const int e = by_magnitude[c];
        double sum = 0.0;
        for (int j = 0; j < m; ++j) sum += v[static_cast<size_t>(j) * n + i] * s.at(j, e);
        y[static_cast<size_t>(c) * n + i] = sum;
      }
    std::copy(column(m), column(m) + n, w.begin());
    std::copy(y.begin(), y.end(), v.begin());
    std::copy(w.begin(), w.end(), column(q));
    std::fill(t.values.begin(), t.values.end(), 0);
    for (int c = 0; c < q; ++c) {
      const int e = by_magnitude[c];
      t.at(c, c) = theta[e];
      t.at(c, q) = beta_last * s.at(m - 1, e);
      t.at(q, c) = t.at(c, q);
    }
    kept = q;
  }

  // The wanted vectors, their Rayleigh quotients and residuals; descending by eigenvalue.
  std::vector<double> u(static_cast<size_t>(k) * n);
#pragma omp parallel for schedule(static) num_threads(T)
  for (int64_t i = 0; i < n; ++i)
    for (int c = 0; c < k; ++c) {
      const int e = by_magnitude[c];
      double sum = 0.0;
      for (int j = 0; j < m; ++j) sum += v[static_cast<size_t>(j) * n + i] * s.at(j, e);
      u[static_cast<size_t>(c) * n + i] = sum;
    }
  std::vector<double> value(k), residual(k);
  for (int c = 0; c < k; ++c) {
    double* uc = u.data() + static_cast<size_t>(c) * n;
    const double norm = std::sqrt(dot(uc, uc, n));
    for (int64_t i = 0; i < n; ++i) uc[i] /= norm;
    op.apply(uc, w.data());
    value[c] = dot(uc, w.data(), n);
    double rr = 0.0;
    for (int64_t i = 0; i < n; ++i) {
      const double d = w[i] - value[c] * uc[i];
      rr += d * d;
    }
    residual[c] = std::sqrt(rr);
    // sign: the entry of largest absolute value is positive (the first of several)
    int64_t arg = 0;
    for (int64_t i = 1; i < n; ++i)
      if (std::fabs(uc[i]) > std::fabs(uc[arg])) arg = i;
    if (uc[arg] < 0.0)
      for (int64_t i = 0; i < n; ++i) uc[i] = -uc[i];
  }
  std::vector<int> order(k);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return value[a] > value[b]; });
  r.all_eigenvalues.resize(k);
  r.residual.resize(k);
  r.all_vectors = DenseMatrix(n, k);
  for (int c = 0; c < k; ++c) {
    r.all_eigenvalues[c] = value[order[c]];
    r.residual[c] = residual[order[c]];
    const double* uc = u.data() + static_cast<size_t>(order[c]) * n;
    for (int64_t i = 0; i < n; ++i) r.all_vectors.at(i, c) = uc[i];
  }
  r.operator_products = op.products();

  std::vector<int> keep;
  for (int c = 0; c < k; ++c)
    if (!options.weighted_by_sd || r.all_eigenvalues[c] > 0.0) keep.push_back(c);
  r.embedding = DenseMatrix(n, static_cast<int64_t>(keep.size()));
  for (size_t c = 0; c < keep.size(); ++c) {
    const double lambda = r.all_eigenvalues[keep[c]];
    r.eigenvalues.push_back(lambda);
    const double scale = options.weighted_by_sd ? std::sqrt(lambda) : 1.0;
    for (int64_t i = 0; i < n; ++i) r.embedding.at(i, static_cast<int64_t>(c)) = r.all_vectors.at(i, keep[c]) * scale;
  }
  return r;
}

// The sum of all entries of (X X') (X X') over the listed rows of X: embedding.rs `frobenius_norm`
// evaluates numpy.power(X @ X.T, 2).sum() on a scipy sparse matrix, for which the power is the
// matrix product of X X' with itself (measured: validation/snapatac2_compat/joint_norm_check.py).
// With s the sum of the listed rows that is the sum over the rows of (x_i . s)^2.
double sum_of_squared_similarity_row_sums(const Csr64& a, const std::vector<int64_t>& rows) {
  std::vector<double> s(a.m, 0.0);
  for (int64_t row : rows)
    for (int64_t p = a.indptr[row]; p < a.indptr[row + 1]; ++p) s[a.indices[p]] += a.values[p];
  double sum = 0.0;
  for (int64_t row : rows) {
    double dot = 0.0;
    for (int64_t p = a.indptr[row]; p < a.indptr[row + 1]; ++p) dot += a.values[p] * s[a.indices[p]];
    sum += dot * dot;
  }
  return sum;
}

}  // namespace

Spectral spectral(const CsrMatrix& x, const SpectralOptions& options, int threads) {
  if (x.n_rows < 2 || x.n_cols < 1) fail("snapatac2 spectral: the matrix needs at least two cells and one feature");
  const int64_t n_vars = options.n_vars > 0 ? options.n_vars : x.n_cols;
  const int k = static_cast<int>(std::min<int64_t>(std::min<int64_t>(n_vars - 1, x.n_rows - 1), options.n_comps));
  Operator op(weighted_unit_rows(x), threads);
  return largest_magnitude(op, k, options, threads);
}

MultiSpectral multi_spectral(const std::vector<const CsrMatrix*>& x, const SpectralOptions& options, int threads) {
  if (x.empty()) fail("snapatac2 multi_spectral: no matrix");
  const int64_t n = x[0]->n_rows;
  for (const CsrMatrix* m : x)
    if (m->n_rows != n) fail("snapatac2 multi_spectral: the matrices differ in their number of cells");
  MultiSpectral r;
  std::vector<int64_t> rows;
  if (n <= 2000) {
    rows.resize(n);
    std::iota(rows.begin(), rows.end(), int64_t{0});
  }
  std::vector<Csr64> parts;
  for (const CsrMatrix* m : x) {
    parts.push_back(weighted_unit_rows(*m));
    if (n > 2000) {
      // every modality draws from a generator started again with the same fixed seed
      RustStdRng rng(2023);
      rows = rust_index_sample(rng, n, 2000);
      r.sample = rows;
    }
    const double sum = sum_of_squared_similarity_row_sums(parts.back(), rows);
    r.norm.push_back(std::sqrt(sum - static_cast<double>(rows.size())));
  }
  std::vector<double> ws;
  double w_sum = 0.0;
  for (double norm : r.norm) {
    ws.push_back(1.0 / norm);
    w_sum += ws.back();
  }
  Csr64 all;
  all.n = n;
  all.indptr.assign(n + 1, 0);
  for (size_t k = 0; k < parts.size(); ++k) {
    r.scale.push_back(std::sqrt(ws[k] / w_sum));
    all.m += parts[k].m;
    for (int64_t i = 0; i < n; ++i) all.indptr[i + 1] += parts[k].indptr[i + 1] - parts[k].indptr[i];
  }
  for (int64_t i = 0; i < n; ++i) all.indptr[i + 1] += all.indptr[i];
  all.indices.resize(all.indptr[n]);
  all.values.resize(all.indptr[n]);
  {
    std::vector<int64_t> next(all.indptr.begin(), all.indptr.end() - 1);
    int64_t offset = 0;
    for (size_t k = 0; k < parts.size(); ++k) {
      const Csr64& a = parts[k];
      for (int64_t i = 0; i < n; ++i)
        for (int64_t p = a.indptr[i]; p < a.indptr[i + 1]; ++p) {
          const int64_t q = next[i]++;
          all.indices[q] = static_cast<int32_t>(a.indices[p] + offset);
          all.values[q] = a.values[p] * r.scale[k];
        }
      offset += a.m;
      std::vector<double>().swap(parts[k].values);
    }
  }
  parts.clear();
  // multi_spectral hands n_comps to the decomposition as given
  Operator op(std::move(all), threads);
  r.spectral = largest_magnitude(op, options.n_comps, options, threads);
  return r;
}

}  // namespace snapatac2
}  // namespace msa
