#include "msa/rapidols_sparse.hpp"
#include "msa/common.hpp"
#include "msa/numerics.hpp"
#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cblas.h>

namespace msa::rapidols {
namespace {
void validate(const CsrMatrix& x) {
  if (x.n_rows < 1 || x.n_rows > INT_MAX || x.n_cols < 1 || x.n_cols > INT_MAX ||
      !std::is_sorted(x.indptr.begin(), x.indptr.end()))
    fail("invalid RapidOLS CSR dimensions or offsets");
  x.validate("RapidOLS predictors");
  for (float v : x.data) if (!std::isfinite(v)) fail("nonfinite RapidOLS predictor");
}

DenseMatrix crossproducts(const CsrMatrix& x, const DenseMatrix& z, bool joint) {
  validate(x);
  const int64_t k = z.rows, n = x.n_rows;
  if (k < 0 || k > INT_MAX - x.n_cols || (z.cols != n && (k || z.cols)) ||
      z.values.size() != static_cast<size_t>(k*n))
    fail("invalid RapidOLS nuisance matrix");
  const int64_t p = k + x.n_cols;
  DenseMatrix out(p, p);
  if (k) {
    for (double v : z.values) if (!std::isfinite(v)) fail("nonfinite RapidOLS nuisance covariate");
    auto base = numerics::crossproduct(z, false);
    for (int64_t j = 0; j < k; ++j) std::copy_n(base.row(j), k, out.row(j));
  }
  // CSR rows are sorted. Form only one triangle, accumulating in cell order.
  for (int64_t i = 0; i < n; ++i) {
    for (int64_t a = x.indptr[i]; a < x.indptr[i+1]; ++a) {
      const double v = x.data[a];
      double* row = out.row(k + x.indices[a]);
      for (int64_t j = 0; j < k; ++j) row[j] += v * z.at(j, i);
      for (int64_t b = joint ? x.indptr[i] : a; b <= a; ++b)
        row[k + x.indices[b]] += v * x.data[b];
    }
  }
  for (int64_t i = k; i < p; ++i)
    for (int64_t j = 0; j < (joint ? i : k); ++j) out.at(j, i) = out.at(i, j);
  return out;
}

constexpr size_t width = SparseDesign::panel_size;
using Panel = std::array<double, width>;
template<bool Binary>
void accumulate(const CsrMatrix& x, const Vec* y, size_t count, std::vector<Panel>& xy) {
  Panel sample{};
  for (int64_t i = 0; i < x.n_rows; ++i) {
    if (x.indptr[i] == x.indptr[i+1]) continue;
    for (size_t r = 0; r < count; ++r) sample[r] = y[r][i];
    for (int64_t a = x.indptr[i]; a < x.indptr[i+1]; ++a) {
      auto& sums = xy[x.indices[a]];
      const double scale = Binary ? 1. : x.data[a];
#pragma omp simd
      for (size_t r = 0; r < width; ++r) sums[r] += scale * sample[r];
    }
  }
}
}  // namespace

SparseDesign::SparseDesign(CsrMatrix predictors, DenseMatrix nuisance, bool joint)
    : x_(std::move(predictors)), z_(std::move(nuisance)),
      model_(crossproducts(x_, z_, joint), x_.n_rows, z_.rows, joint),
      binary_(std::all_of(x_.data.begin(), x_.data.end(), [](float v) { return v == 1; })) {}

std::vector<Model::Response> SparseDesign::solve_block(const std::vector<Vec>& y) const {
  for (const auto& row : y)
    if (row.size() != static_cast<size_t>(x_.n_rows)) fail("RapidOLS sparse response shape mismatch");
  std::vector<Model::Response> result;
  result.reserve(y.size());
  for (size_t start = 0; start < y.size(); start += width) {
    const size_t count = std::min(width, y.size() - start);
    std::vector<Panel> xy(x_.n_cols);
    if (binary_) accumulate<true>(x_, y.data() + start, count, xy);
    else accumulate<false>(x_, y.data() + start, count, xy);
    for (size_t r = 0; r < count; ++r) {
      const double* values = y[start+r].data();
      Vec rhs(z_.rows + x_.n_cols);
      for (int64_t j = 0; j < z_.rows; ++j)
        rhs[j] = numerics::dot(z_.row(j), values, x_.n_rows);
      for (int64_t j = 0; j < x_.n_cols; ++j) rhs[z_.rows+j] = xy[j][r];
      result.push_back(model_.solve(std::move(rhs), numerics::dot(values, values, x_.n_rows)));
    }
  }
  return result;
}

// Paige and Saunders, LSQR (1982). Golub-Kahan bidiagonalization followed by
// plane rotations. Use the Frobenius norm for the backward-error tests and
// verify both tests with true residuals before reporting convergence.
IterativeFit lsqr(const CsrMatrix& x, const Vec& y, double tolerance, size_t max_iterations) {
  validate(x);
  if (y.size() != static_cast<size_t>(x.n_rows) || !(tolerance > 0 && tolerance < 1) ||
      !max_iterations) fail("invalid RapidOLS LSQR response or stopping parameters");
  const auto a = numerics::sparse_operator(x.n_rows, x.n_cols, x.indptr.data(),
                                           x.indices.data(), x.data.data());
  double squared = 0;
  for (double value : x.data) squared += value * value;
  const double scale = tolerance * std::sqrt(squared);
  auto norm = [](const Vec& z) {
    const double length = cblas_dnrm2(static_cast<int>(z.size()), z.data(), 1);
    if (!std::isfinite(length)) fail("nonfinite RapidOLS LSQR norm");
    return length;
  };
  auto normalize = [&](Vec& z) {
    double length = norm(z);
    if (length > 0) for (double& value : z) value /= length;
    return length;
  };
  IterativeFit out;
  auto& beta = out.coefficients;
  beta.resize(x.n_cols);
  Vec u = y, v(x.n_cols), rows(x.n_rows), cols(x.n_cols);
  const double ynorm = normalize(u);
  a.transpose(u.data(), v.data());
  double alpha = normalize(v);
  Vec w = v;
  double rho_bar = alpha, phi_bar = ynorm;
  auto verify = [&] {
    a.apply(beta.data(), rows.data());
    for (size_t i = 0; i < y.size(); ++i) rows[i] -= y[i];
    a.transpose(rows.data(), cols.data());
    out.residual_norm = norm(rows);
    out.normal_residual_norm = norm(cols);
    out.converged = out.residual_norm <= tolerance * ynorm + scale * norm(beta) ||
                    out.normal_residual_norm <= scale * out.residual_norm;
  };
  if (!alpha || !ynorm) { verify(); return out; }
  while (out.iterations < max_iterations) {
    a.apply(v.data(), rows.data());
    for (size_t i = 0; i < u.size(); ++i) u[i] = rows[i] - alpha * u[i];
    const double next = normalize(u);
    a.transpose(u.data(), cols.data());
    for (size_t j = 0; j < v.size(); ++j) v[j] = cols[j] - next * v[j];
    alpha = normalize(v);
    const double rho = std::hypot(rho_bar, next);
    if (!rho) { verify(); break; }
    const double c = rho_bar / rho, s = next / rho;
    const double phi = c * phi_bar, theta = s * alpha;
    phi_bar *= s;
    rho_bar = -c * alpha;
    for (size_t j = 0; j < w.size(); ++j) {
      beta[j] += (phi / rho) * w[j];
      w[j] = v[j] - (theta / rho) * w[j];
    }
    ++out.iterations;
    if (out.iterations == max_iterations || !alpha || !next ||
        std::abs(phi_bar) <= tolerance * ynorm + scale * norm(beta) ||
        alpha * std::abs(s * phi) <= scale * std::abs(phi_bar)) {
      verify();
      if (out.converged || !alpha || !next) break;
    }
  }
  return out;
}
}  // namespace msa::rapidols
