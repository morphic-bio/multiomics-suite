// Configurable RNA Scrublet path; the original scrublet_rna entry point is unchanged.
#pragma once
#include "msa/doublets_batch.hpp"

namespace msa {
struct ScrubletRnaOptions {
  ScrubletOptions score;
  std::string gene_selection = "vst";
  std::string gene_filter = "raw";
  double min_counts = 3;
  int min_cells = 3;
  double variability_percentile = 85;
  double normalization_total = 1e6;
  bool log_transform = false, mean_center = true, normalize_variance = true;
  int variance_ddof = 1;
  std::string neighbor_rounding = "half-away", simulation_rounding = "nearest";
  double umi_subsampling = 1, stdev_doublet_rate = 0.02;
  std::string threshold_fallback = "otsu";
};
ScrubletRnaOptions scrublet_package_defaults();
void validate_scrublet_options(const ScrubletRnaOptions& opt);
Value scrublet_resolved_options(const ScrubletRnaOptions& opt);

// Optional validation hook. Production runs do not retain these large intermediates.
// Parent indices refer to rows of the supplied counts, before feature selection.
struct ScrubletTrace {
  std::vector<int64_t> genes, expression_filter;
  std::vector<double> v_scores, gene_mean, gene_sd;
  std::vector<std::pair<int64_t, int64_t>> parents;
  DenseMatrix normalized_obs, normalized_sim, scaled_obs, scaled_sim, pcs_obs, pcs_sim;
  KnnResult neighbors;
};
ScrubletResult scrublet_rna_configured(
    const CsrMatrix& counts, const ScrubletRnaOptions& opt, ScrubletTrace* trace = nullptr,
    const std::vector<std::pair<int64_t, int64_t>>* fixed_parents = nullptr);
double scrublet_score_error(int n_sim, int k, double expected_rate, double sim_ratio, double rate_sd);
double threshold_minimum_scrublet(const std::vector<double>& values, int nbins = 256);
}  // namespace msa
