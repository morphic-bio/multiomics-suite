#pragma once

#include <cmath>
#include <limits>

#include <boost/math/distributions/chi_squared.hpp>
#include <rapidglm/rapidglm.hpp>

namespace msa {
namespace glm {

// A peak tested through the limiting likelihood (limit_lr below): the alternative
// is separated, yet the test is valid.
inline bool da_limit(const rapidglm::FeatureTest& t) {
  return t.test.valid && t.fit.status == rapidglm::FitStatus::separation;
}
inline const char* da_status(const rapidglm::FeatureTest& t) {
  return da_limit(t) ? "separation_limit" : rapidglm::status_name(t.fit.status);
}

namespace detail {
// A peak with a positive count in one arm only is separated: its coefficient
// diverges, and RapidGLM by design reports no LR for such a fit. The likelihood
// still has a finite supremum. In the limit the cells with a positive count are
// fitted exactly and contribute nothing, and the peak column is zero for the
// others, so the supremum is the maximum of the nuisance model on the cells with
// a zero count (0 when those all have the other response and a constant column
// can carry them to it). LR = 2 (supremum - reduced log likelihood) on one degree
// of freedom, as R's glm-based tests report it; the chi-square reference is not
// asserted to be calibrated for an infinite estimate. The row has no coefficient
// or SE, its boundary flag set, and estimate = +-infinity for counts seen only
// where the response is 1 or 0. An aliased peak cannot pass: its nuisance design
// would lose rank on the zero-count cells. False leaves the row to the full fit:
// the peak is not separated, or the limit is not a regular fit of full rank.
inline bool limit_lr(const rapidglm::Matrix& nuisance, const rapidglm::SparseCSC& peaks, size_t j,
                     const rapidglm::Vector& group, const rapidglm::FitOptions& fit,
                     const rapidglm::FitResult& reduced, bool intercept, rapidglm::FeatureTest& test) {
  const size_t n = nuisance.rows, p = nuisance.cols;
  std::vector<unsigned char> detected(n, 0);
  size_t in = 0, out = 0, kept = n;
  bool negative = false;
  peaks.for_each(j, [&](size_t i, double v) {
    negative |= v < 0;
    if (v == 0) return;
    detected[i] = 1; --kept;
    ++(group[i] == 1 ? in : out);
  });
  if (negative || (in > 0) == (out > 0)) return false;
  auto sub = fit;
  sub.design.reset(); sub.offset.clear();
  sub.start = reduced.coefficients;
  rapidglm::Matrix x(kept, p);
  rapidglm::Vector y(kept);
  size_t same = 0, other = 0;  // zero-count cells with the response of the detected arm, and without
  for (size_t i = 0, k = 0; i < n; ++i) {
    if (detected[i]) continue;
    for (size_t c = 0; c < p; ++c) x(k, c) = nuisance(i, c);
    y[k++] = group[i];
    if (!fit.offset.empty()) sub.offset.push_back(fit.offset[i]);
    ++((group[i] == 1) == (in > 0) ? same : other);
  }
  if (other == 0) return false;
  double supremum = 0;
  size_t iterations = 0;
  if (same > 0) {
    const auto limit = rapidglm::fit(x, y, sub);
    if (!limit.ok() || limit.has_boundary() || limit.rank != reduced.rank) return false;
    supremum = limit.log_likelihood; iterations = limit.iterations;
  } else if (!intercept) {
    return false;
  }
  double statistic = 2 * (supremum - reduced.log_likelihood);
  if (!std::isfinite(statistic) || statistic < -1e-7 * (1 + std::abs(reduced.log_likelihood))) return false;
  statistic = std::max(0.0, statistic);
  const boost::math::chi_squared_distribution<double> chi(1);
  rapidglm::FitResult f;
  f.family = rapidglm::Family::binomial;
  f.status = rapidglm::FitStatus::separation;
  f.coefficients.assign(p + 1, rapidglm::nan);
  f.standard_errors.assign(p + 1, rapidglm::nan);
  f.boundary_coefficients.assign(p + 1, 0);
  f.boundary_coefficients[p] = 1;
  f.aliased.assign(p + 1, 0);
  f.log_likelihood = supremum; f.iterations = iterations;
  f.observations = reduced.observations; f.parameters = f.rank = p + 1;
  f.response_signature = reduced.response_signature;
  test.fit = std::move(f);
  test.test = {statistic, boost::math::cdf(boost::math::complement(chi, statistic)), rapidglm::nan, rapidglm::nan, true};
  test.estimate = in > 0 ? std::numeric_limits<double>::infinity() : -std::numeric_limits<double>::infinity();
  test.boundary = true;
  return true;
}
}  // namespace detail

// Release 1.1.0's batch DA entry point calls likelihood_ratio even for a failed
// rank-deficient alternative. Its new rank check then throws for a constant or
// aliased peak, aborting every other feature. Keep the suite's invalid-row
// contract by composing the public fit/inference APIs and calling LR only for
// regular, rank-increasing fits. RapidGLM still owns all fitting and BH. Peaks
// separated by their counts skip the full fit and take the limiting likelihood,
// which needs a regular, unpenalized, unweighted reduced fit of full rank and a
// 0/1 response.
inline std::vector<rapidglm::FeatureTest> da_tests(
    const rapidglm::Matrix& nuisance, const rapidglm::SparseCSC& peaks,
    const rapidglm::Vector& group, rapidglm::FitOptions fit, int threads) {
  nuisance.validate();
  peaks.validate();
  rapidglm::require(nuisance.rows == peaks.rows && group.size() == peaks.rows && threads > 0,
                    "DA dimensions or threads are invalid");
  fit.family = rapidglm::Family::binomial;
  fit.retain_observations = false;
  const auto reduced = rapidglm::fit(nuisance, group, fit);
  const bool regular = reduced.ok() && !reduced.has_boundary();
  bool limit = regular && fit.ridge == 0 && fit.weights.empty() && reduced.rank == nuisance.cols;
  for (double y : group) limit = limit && (y == 0 || y == 1);
  bool intercept = false;  // a constant nonzero column
  for (size_t c = 0; c < nuisance.cols && !intercept; ++c) {
    intercept = nuisance(0, c) != 0;
    for (size_t i = 1; i < nuisance.rows && intercept; ++i) intercept = nuisance(i, c) == nuisance(0, c);
  }
  std::vector<rapidglm::FeatureTest> tests(peaks.cols);
  std::vector<double> pvalues(peaks.cols, rapidglm::nan);
  rapidglm::parallel_for(peaks.cols, threads, [&](size_t j) {
    auto& test = tests[j];
    if (!limit || !detail::limit_lr(nuisance, peaks, j, group, fit, reduced, intercept, test)) {
      test.fit = rapidglm::fit(rapidglm::append_column(nuisance, peaks.column(j)), group, fit);
      if (regular && test.fit.ok() && !test.fit.has_boundary() && test.fit.rank > reduced.rank)
        test.test = rapidglm::likelihood_ratio(reduced, test.fit);
    }
    pvalues[j] = test.test.p_value;
  });
  const auto adjusted = rapidglm::adjust_pvalues(pvalues);
  for (size_t j = 0; j < tests.size(); ++j) tests[j].adjusted_p = adjusted[j];
  return tests;
}

}  // namespace glm
}  // namespace msa
