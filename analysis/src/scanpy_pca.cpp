// scanpy's pca at its defaults (scikit-learn PCA, svd_solver="arpack") on a dense matrix.
// See include/msa/scanpy_rna.hpp.
#include <algorithm>
#include <cmath>

#include "msa/numerics.hpp"

#include "msa/common.hpp"
#include "msa/numpy_random.hpp"
#include "msa/scanpy_rna.hpp"

namespace msa {
namespace scanpy {

std::vector<double> arpack_start(uint32_t seed, int64_t size) {
  NumpyRandomState rs(seed);
  std::vector<double> v(static_cast<size_t>(size));
  for (double& x : v) x = rs.uniform(-1.0, 1.0);
  return v;
}

Pca pca(const DenseMatrix& x, int n_comps, bool single_output, int threads) {
  // Keep the accepted one-worker arithmetic for this dense decomposition.
  // On identical input, LAPACK's eigensolver and the refinement products
  // change their last bits with the BLAS worker count. Each numerical helper
  // scopes and restores this setting; SIMD and other pipeline workers remain
  // available. The argument is retained for the existing caller interface.
  (void)threads;
  constexpr int dense_workers = 1;
  const int64_t n = x.rows, m = x.cols;
  if (n < 2 || m < 1) fail("scanpy::pca: needs at least two cells and one gene");
  const int64_t smaller = std::min(n, m);
  if (n_comps < 1 || n_comps >= smaller)
    fail("scanpy::pca: n_comps must be at least 1 and below min(cells, genes) (the ARPACK solver's rule)");
  // Column means as numpy's mean over the cells: a sum in cell order divided by the number of cells.
  std::vector<double> mean(m, 0.0);
  for (int64_t i = 0; i < n; ++i) {
    const double* row = x.row(i);
    for (int64_t j = 0; j < m; ++j) mean[j] += row[j];
  }
  for (double& v : mean) v /= static_cast<double>(n);
  DenseMatrix xc(n, m);
  double total = 0.0;
  for (int64_t i = 0; i < n; ++i) {
    const double* row = x.row(i);
    for (int64_t j = 0; j < m; ++j) {
      const double v = row[j] - mean[j];
      xc.at(i, j) = v;
      total += v * v;
    }
  }
  const double total_var = total / static_cast<double>(n - 1);

  // Dense kernels use the pinned OpenBLAS/LAPACK backend in the fixed numerical
  // configuration above. Cell/feature order stays explicit.
  DenseMatrix v_top(m, n_comps);
  std::vector<double> s(n_comps);
  if (m <= n) {
    const auto es = numerics::symmetric_eigen(numerics::crossproduct(xc, true, dense_workers), dense_workers);
    for (int k = 0; k < n_comps; ++k)
      for (int64_t j = 0; j < m; ++j) v_top.at(j, k) = es.vectors.at(j, m - 1 - k);
  } else {
    const auto es = numerics::symmetric_eigen(numerics::crossproduct(xc, false, dense_workers), dense_workers);
    DenseMatrix initial_u(n, n_comps);
    for (int k = 0; k < n_comps; ++k)
      for (int64_t i = 0; i < n; ++i) initial_u.at(i, k) = es.vectors.at(i, n - 1 - k);
    v_top = numerics::product(xc, initial_u, true, false, dense_workers);
    for (int k = 0; k < n_comps; ++k) {
      double norm = 0;
      for (int64_t j = 0; j < m; ++j) norm += v_top.at(j, k) * v_top.at(j, k);
      norm = std::sqrt(norm);
      if (norm > 0) for (int64_t j = 0; j < m; ++j) v_top.at(j, k) /= norm;
    }
  }
  // Rayleigh--Ritz refinement in the same span as the former implementation.
  const auto q = numerics::thin_q(numerics::product(xc, v_top, false, false, dense_workers));
  const auto refined = numerics::svd(numerics::product(q, xc, true, false, dense_workers), dense_workers);
  const auto u = numerics::product(q, refined.U, false, false, dense_workers);
  v_top = refined.V;
  s = refined.D;

  Pca r;
  r.embedding = DenseMatrix(n, n_comps);
  r.components = DenseMatrix(m, n_comps);
  r.singular_values = s;
  r.variance.resize(n_comps);
  r.variance_ratio.resize(n_comps);
  for (int k = 0; k < n_comps; ++k) {
    // Sign: the loading of largest absolute value is positive (the first of equal ones).
    int64_t arg = 0;
    double best = -1.0;
    for (int64_t j = 0; j < m; ++j) {
      const double a = std::fabs(v_top.at(j, k));
      if (a > best) {
        best = a;
        arg = j;
      }
    }
    const double sign = v_top.at(arg, k) < 0 ? -1.0 : 1.0;
    for (int64_t j = 0; j < m; ++j) r.components.at(j, k) = sign * v_top.at(j, k);
    for (int64_t i = 0; i < n; ++i) {
      const double value = sign * u.at(i, k) * s[k];
      r.embedding.at(i, k) = single_output ? static_cast<double>(static_cast<float>(value)) : value;
    }
    r.variance[k] = s[k] * s[k] / static_cast<double>(n - 1);
    r.variance_ratio[k] = r.variance[k] / total_var;
  }
  return r;
}

}  // namespace scanpy
}  // namespace msa
