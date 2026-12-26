#include "msa/rapidols.hpp"
#include "msa/common.hpp"
#include "msa/numerics.hpp"
#include <algorithm>
#include <climits>
#include <cmath>
#include <numeric>
#include <lapacke.h>

namespace msa::rapidols {
constexpr double cutoff = 1e-8;

double dot(const Vec& a, const Vec& b) {
  if (a.size() != b.size()) fail("RapidOLS dot product shape mismatch");
  return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
}

Vec multiply(const DenseMatrix& m, const Vec& v) {
  if (m.cols != static_cast<int64_t>(v.size())) fail("RapidOLS matrix/vector shape mismatch");
  Vec out(m.rows);
  for (int64_t i = 0; i < m.rows; ++i)
    out[i] = std::inner_product(v.begin(), v.end(), m.row(i), 0.);
  return out;
}


// Gram matrices are symmetric positive semidefinite. For a well-conditioned
// system we can share one Cholesky inverse across all responses. The reciprocal
// 1-norm condition estimate is a conservative screen for the spectral cutoff.
static bool cholesky_inverse(DenseMatrix& a) {
  const auto n = static_cast<lapack_int>(a.rows);
  double norm = 0;
  for (int j = 0; j < n; ++j) {
    double sum = 0;
    for (int i = 0; i < n; ++i) sum += std::abs(a.at(i, j));
    norm = std::max(norm, sum);
  }
  if (LAPACKE_dpotrf(LAPACK_ROW_MAJOR, 'L', n, a.values.data(), n)) return false;
  double rcond = 0;
  if (LAPACKE_dpocon(LAPACK_ROW_MAJOR, 'L', n, a.values.data(), n, norm, &rcond) ||
      !(rcond > 10 * cutoff)) return false;
  if (LAPACKE_dpotri(LAPACK_ROW_MAJOR, 'L', n, a.values.data(), n)) return false;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < i; ++j) a.at(j, i) = a.at(i, j);
  return true;
}

Inverse inverse(const DenseMatrix& gram, double tol) {
  if (gram.rows != gram.cols || gram.rows < 1 || gram.rows > INT_MAX || !(tol > 0 && tol <= cutoff))
    fail("RapidOLS needs a nonempty square Gram matrix and a tolerance in (0, 1e-8]");
  DenseMatrix m = gram;
  if (cholesky_inverse(m)) return {std::move(m), static_cast<size_t>(gram.rows)};
  const auto eig = numerics::symmetric_eigen(gram);
  std::fill(m.values.begin(), m.values.end(), 0.);
  size_t rank = 0;
  for (int64_t k = 0; k < gram.rows; ++k) {
    if (eig.values[k] <= 0 || eig.values[k] < tol * eig.values.back()) continue;
    ++rank;
    for (int64_t i = 0; i < gram.rows; ++i) {
      const double v = eig.vectors.at(i, k) / eig.values[k];
      for (int64_t j = 0; j < gram.rows; ++j) m.at(i, j) += v * eig.vectors.at(j, k);
    }
  }
  return {std::move(m), rank};
}

DenseMatrix gram(const DenseMatrix& x) {
  DenseMatrix out(x.rows, x.rows);
  for (int64_t j = 0; j < x.rows; ++j)
    for (int64_t i = 0; i <= j; ++i)
      out.at(i, j) = out.at(j, i) = std::inner_product(x.row(i), x.row(i) + x.cols, x.row(j), 0.);
  return out;
}

// Project off the columns of a cells-by-covariates design stored transposed.
void residualize(Vec& y, const DenseMatrix& x, const Inverse& inv) {
  if (inv.matrix.rows != x.rows) fail("RapidOLS projection shape mismatch");
  const Vec coef = multiply(inv.matrix, multiply(x, y));
  for (int64_t j = 0; j < x.rows; ++j)
    for (size_t i = 0; i < y.size(); ++i) y[i] -= x.at(j, i) * coef[j];
}

Model::Model(DenseMatrix xtx, size_t cells, size_t nuisance, bool joint)
    : gram_(std::move(xtx)), cells_(cells), nuisance_(nuisance), rank_(0), joint_(joint), full_(false) {
  if (!cells || gram_.rows < 1 || gram_.rows > INT_MAX || gram_.rows != gram_.cols ||
      nuisance >= static_cast<size_t>(gram_.rows))
    fail("invalid RapidOLS design dimensions");
  if (gram_.values.size() != static_cast<size_t>(gram_.rows * gram_.cols) ||
      !std::all_of(gram_.values.begin(), gram_.values.end(), [](double v) { return std::isfinite(v); }))
    fail("invalid RapidOLS cross-products");
  if (joint_) {
    shared_ = gram_;
    full_ = cholesky_inverse(shared_);
    if (full_) rank_ = gram_.rows - 1;
    else shared_ = {};
  } else if (nuisance_) {
    DenseMatrix base(nuisance_, nuisance_);
    for (size_t i = 0; i < nuisance_; ++i) std::copy_n(gram_.row(i), nuisance_, base.row(i));
    auto inv = inverse(base);
    rank_ = inv.rank;
    shared_ = std::move(inv.matrix);
  }
}

const char* Model::solver() const {
  if (!joint_) return "shared nuisance projection and one-column update";
  return full_ ? "shared Cholesky" : "per-predictor reduced Gram pseudoinverse";
}

Model::Term Model::prepare(size_t predictor) const {
  const size_t p = gram_.rows;
  if (predictor >= p - nuisance_) fail("RapidOLS predictor out of range");
  const size_t j = nuisance_ + predictor;
  Term t{j, 0, {}, 0, {}};
  size_t rank = rank_;
  if (full_) {
    // Inverse diagonal is the reciprocal squared length of x after
    // projecting out all the other columns (Schur complement).
    t.ss = 1. / shared_.at(j, j);
  } else {
    const size_t n = joint_ ? p - 1 : nuisance_;
    Vec cross(n);
    for (size_t i = 0; i < n; ++i) cross[i] = gram_.at(j, i + (i >= j));
    if (joint_ && n) {
      DenseMatrix reduced(n, n);
      for (size_t i = 0; i < n; ++i)
        for (size_t k = 0; k < n; ++k) reduced.at(i, k) = gram_.at(i + (i >= j), k + (k >= j));
      auto inv = inverse(reduced);
      rank = inv.rank;
      t.reduced = std::move(inv.matrix);
    }
    // The squared added diagonal in the fastBMA getR2_up update.
    t.projection = multiply(joint_ ? t.reduced : shared_, cross);
    t.ss = gram_.at(j, j) - dot(t.projection, cross);
  }
  if (cells_ > rank + 1) t.df = cells_ - rank - 1;
  return t;
}

Model::Response Model::solve(Vec xy, double yy) const {
  if (xy.size() != static_cast<size_t>(gram_.rows)) fail("RapidOLS response shape mismatch");
  if (!(yy >= 0 && std::isfinite(yy)) ||
      !std::all_of(xy.begin(), xy.end(), [](double v) { return std::isfinite(v); }))
    fail("invalid RapidOLS response cross-products");
  Response y{std::move(xy), {}, yy, yy};
  if (full_) {
    y.beta = multiply(shared_, y.xy);
    y.residual -= dot(y.beta, y.xy);
  } else if (!joint_) {
    const Vec base(y.xy.begin(), y.xy.begin()+nuisance_);
    y.residual -= dot(multiply(shared_, base), base);
  }
  return y;
}

Estimate Model::test(const Term& t, const Response& y) const {
  if (t.column < nuisance_ || t.column >= static_cast<size_t>(gram_.rows) ||
      y.xy.size() != static_cast<size_t>(gram_.rows) ||
      (!joint_ && t.projection.size() != nuisance_))
    fail("RapidOLS term and response must match the design");
  Estimate e;
  e.df = t.df;
  if (!t.df) { e.error = "insufficient_df"; return e; }
  if (!(t.ss > 1e-12 * gram_.at(t.column, t.column))) { e.error = "aliased_target"; return e; }
  double rss = y.residual;
  if (full_) {
    e.coefficient = y.beta.at(t.column);
  } else {
    double xy = y.xy.at(t.column);
    if (joint_) {
      Vec other = y.xy;
      other.erase(other.begin() + t.column);
      rss -= dot(multiply(t.reduced, other), other);
      xy -= dot(t.projection, other);
    } else {
      xy -= std::inner_product(t.projection.begin(), t.projection.end(), y.xy.begin(), 0.);
    }
    e.coefficient = xy / t.ss;
    rss -= xy * e.coefficient;
  }
  const double explained = e.coefficient * e.coefficient * t.ss;
  if (!std::isfinite(explained) || !std::isfinite(rss) || rss < -1e-9 * y.yy || !(rss + explained > 1e-14 * y.yy)) {
    e.error = "degenerate_response";
    return e;
  }
  rss = std::max(0., rss);
  e.standard_error = std::sqrt(rss / (t.ss * t.df));
  e.partial_r2 = explained / (rss + explained);
  return e;
}
}  // namespace msa::rapidols
