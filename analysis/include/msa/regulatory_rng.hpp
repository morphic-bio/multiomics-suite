#pragma once
#include "msa/doubletfinder_rng.hpp"
#include <cstdint>
#include <functional>
#include <vector>

namespace msa {
// Public-API-compatible weighted sampling. Uses the existing R MT stream;
// no R or Rcpp implementation code is used at runtime or incorporated here.
std::vector<int64_t> r_weighted_sample_without_replacement(
    DoubletFinderRng& rng, const std::vector<double>& weights, int64_t size);
std::vector<int64_t> weighted_sample_without_replacement(
    const std::function<double()>& uniform, const std::vector<double>& weights, int64_t size);
double signac_singleton_density_weight(double query, double value);
// chromVAR's helper consumes one uniform per alias draw (not sample.int's
// Rejection integer draw). Table and traversal orders are separately checked.
class ChromvarAliasSampler {
 public:
  explicit ChromvarAliasSampler(const std::vector<double>& weights);
  int64_t draw(DoubletFinderRng& rng) const;
 private:
  std::vector<double> probability_;
  std::vector<int64_t> alias_;
};
}  // namespace msa
