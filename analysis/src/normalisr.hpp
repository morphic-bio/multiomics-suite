// Internal interface for the native Normalisr RNA association engine.
#pragma once
#ifdef MSA_WITH_RAPIDGLM
#include <rapidglm/rapidglm.hpp>
#include "msa/record.hpp"
#include <set>

namespace msa {
struct DifferentialRow {
  static constexpr double missing = std::numeric_limits<double>::quiet_NaN();
  std::string feature, target, guide, kind = "discovery", status, diagnostics = "full_alternative_fit";
  double coefficient = missing, se = missing, statistic = missing, p = missing, q = 1;
  double log2fc = missing, log2fc_se = missing, boundary = missing, theta_boundary = missing;
  double rank_deficient = missing, separation = missing, iterations = missing;
  double cells = missing, draws = missing, approximation = missing, mean_ratio = missing, mean_ratio_log2 = missing;
  double nonzero_treatment = missing, nonzero_control = missing;
  double native_p = missing;
  std::string tail_status;
  bool valid = false;
};

std::vector<DifferentialRow> normalisr_tests(
    const rapidglm::SparseCSC& counts, const rapidglm::Matrix& design,
    const rapidglm::SparseCSC& assignments, const std::vector<rapidglm::Guide>& guides,
    const std::vector<std::string>& features, const std::vector<rapidglm::Pair>& pairs,
    const rapidglm::SceptreGrid& grid, const std::set<std::pair<size_t, std::string>>& left_out,
    bool listed, bool competition, size_t minimum, int threads, RunRecord& record, std::string& tally);
}  // namespace msa
#endif
