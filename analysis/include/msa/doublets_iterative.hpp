// Independent implementation of the published scDblFinder strategy.
// Specification and source boundary: docs/contracts/NATIVE_GEX_DOUBLETS_20260927.md.
#pragma once
#include "msa/sparse.hpp"
#include "msa/value.hpp"
#include <string>
#include <vector>

namespace msa {
struct IterativeDoubletOptions {
  double expected_rate = .1;
  double rate_uncertainty = -1;  // negative: 40% of expected_rate
  double sim_ratio = 1;
  int n_features = 1352, n_comps = 20, iterations = 4;
  int max_rounds = 100;
  int threads = 1;
  uint64_t seed = 0;
  bool cross_fit_scores = true;
  bool bootstrap = true;
  double fixed_threshold = -1;  // negative: expected-rate/misclassification objective
  // Independent runs whose per-cell scores are averaged before the threshold rule is applied
  // once. Run 1 uses `seed`; run k > 1 uses a seed derived from `seed` and k. 1: a single run.
  int runs = 5;
};
constexpr int kMaxIterativeDoubletRuns = 25;
struct DoubletThreshold {
  double value = 1, objective = 0, false_negative = 0, false_positive = 0, called_fraction = 0;
  double expected_low = 0, expected_high = 0, relative_deviation = 0;
  int64_t n_training_real = 0;
};
DoubletThreshold doublet_threshold(const std::vector<double>& observed,
                                   const std::vector<double>& simulated,
                                   double expected_rate, double uncertainty, double identifiable_fraction,
                                   const std::vector<bool>& observed_training = {});
// Equal-weight mean of largest-k artificial-neighbour fraction and the real-cell
// coexpression ECDF. Constant real coexpression falls back to neighbour fraction.
std::vector<double> doublet_bootstrap_scores(const std::vector<double>& simulated_fraction,
                                            const std::vector<double>& coexpression,int64_t n_real);
struct IterativeDoubletResult {
  std::vector<double> score, score_sim;
  std::vector<bool> predicted;
  std::vector<int64_t> selected_features, parent_a, parent_b;
  std::vector<bool> poisson_resampled;
  DenseMatrix predictors;  // real then artificial rows, retained for optional diagnostics
  std::vector<std::string> predictor_names;
  std::vector<bool> training_real;  // real cells in the last pass's training set
  Value record;
};
// With options.runs > 1, score and predicted describe the averaged scores; score_sim, the parents,
// the predictors and training_real are the first run's, kept for diagnostics.
bool iterative_doublets_enabled();
// Fails, with the one message for it, in a build without the XGBoost option.
void require_iterative_doublets();
// The rows with a count, in order: the cells that are scored. A cell with no counts is left
// unscored by the callers; iterative_doublets takes these rows only and fails on any other.
std::vector<int64_t> iterative_doublet_rows(const CsrMatrix& counts);
IterativeDoubletResult iterative_doublets(const CsrMatrix& counts, const IterativeDoubletOptions& options);
}  // namespace msa
