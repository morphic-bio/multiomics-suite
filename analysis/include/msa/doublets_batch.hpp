// Original Scrublet paths and Harmony batch correction, implemented from their papers
// (Wolock et al., Cell Systems 2019; Korsunsky et al., Nat Methods 2019). The configurable
// RNA path in scrublet_compat.hpp follows the MIT Scrublet package. GPL packages are not used.
#pragma once

#include <string>
#include <vector>

#include "msa/graph.hpp"
#include "msa/sparse.hpp"
#include "msa/value.hpp"

namespace msa {

struct ScrubletOptions {
  double sim_doublet_ratio = 2.0;
  double expected_doublet_rate = 0.1;
  int n_comps = 30;
  int n_neighbors = -1;       // -1: round(0.5 * sqrt(n_cells))
  int64_t n_features = 2000;  // RNA: variance-stabilized HVGs among genes with >= 3 counts in >= 3 cells
  uint64_t seed = 0;
  int threads = 1;
  // Threshold rule:
  //   "auto" [default]: the "gmm" boundary when the two mixture components are separated (Ashman's
  //          D >= 2), else the "minimum" rule; no calls when the implied overall doublet rate
  //          exceeds twice the expected rate (doublets not separable, e.g. a homotypic cell line);
  //   "gmm": two-component Gaussian mixture fitted to the simulated-doublet scores; call when the
  //          posterior of the high-score component is >= 0.5 (SnapATAC2's decision);
  //   "minimum": minimum between the two modes of the simulated-score histogram (Scrublet's rule);
  //   a number: fixed threshold.
  std::string threshold = "auto";
  // ATAC embedding for scoring: "spectral" (observed and simulated cells embedded together, as
  // SnapATAC2 does), "lsi" (SVD of log-tfidf fitted on observed cells, simulated cells projected,
  // components weighted by their singular values) or "lsi-standardized" (components scaled to sd 1).
  std::string atac_embedding = "spectral";
};

// Two-component univariate Gaussian mixture (unequal variances), fitted by EM.
struct Gmm2 {
  double w[2] = {0.5, 0.5}, mean[2] = {0, 0}, var[2] = {1, 1};
  int iterations = 0;
  bool converged = false;
  int high() const { return mean[1] >= mean[0] ? 1 : 0; }
  double posterior_high(double x) const;
};
Gmm2 fit_gmm2(const std::vector<double>& x, int max_iterations = 1000, double tol = 1e-10);

struct ScrubletResult {
  std::vector<double> score;      // observed cells
  std::vector<double> score_sim;  // simulated doublets
  std::vector<double> probability; // posterior of the high-score mixture component
  std::vector<double> error, error_sim, z_score; // configurable Scrublet path
  std::vector<bool> call_available; // false when a threshold could not be identified
  double threshold = 0.0;
  double threshold_minimum_rule = 0.0, threshold_gmm_rule = 0.0;
  std::string threshold_method;
  std::vector<bool> predicted;
  double detected_rate = 0.0;
  Value record;
};

// RNA: total-count normalization, z-scored HVGs, PCA fitted on observed cells, simulated
// doublets (sums of random cell pairs) projected, kNN score, threshold at the minimum between
// the two modes of the simulated-score histogram.
ScrubletResult scrublet_rna(const CsrMatrix& counts, const ScrubletOptions& opt);
// ATAC: same scoring on an LSI embedding (log-tfidf with the observed IDF) of the given
// features (e.g. peaks).
ScrubletResult scrublet_atac(const CsrMatrix& counts, const ScrubletOptions& opt);

// Doublet score from the number of simulated neighbours (Scrublet's Bayesian estimate).
double scrublet_score(int n_sim_neighbors, int k, double expected_rate, double sim_ratio);
// Minimum between the two modes of a histogram smoothed until it has two maxima (as
// scikit-image's threshold_minimum); returns NaN if two maxima are never found.
double threshold_minimum(const std::vector<double>& values, int nbins = 256);

struct HarmonyOptions {
  int n_clusters = -1;      // -1: min(round(n / 30), 100)
  double theta = 2.0;       // diversity penalty
  double sigma = 0.1;       // soft k-means bandwidth
  double lambda = 1.0;      // ridge penalty
  int max_iterations = 10;
  int max_iterations_cluster = 20;
  double epsilon_cluster = 1e-5;
  double epsilon_harmony = 1e-4;
  double block_size = 0.05;
  uint64_t seed = 0;
  int threads = 1;
};

struct HarmonyResult {
  DenseMatrix corrected;  // cells x dims
  std::vector<double> objective;
  int iterations = 0;
  bool converged = false;
  Value record;
};

HarmonyResult harmony(const DenseMatrix& embedding, const std::vector<int32_t>& batch, const HarmonyOptions& opt);

}  // namespace msa
