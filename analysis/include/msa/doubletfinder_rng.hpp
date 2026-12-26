#pragma once
#include <cstdint>
#include <random>
#include <vector>

namespace msa {
// R-compatible Mersenne-Twister / Inversion / Rejection stream, written for the
// DoubletFinder caller; the run stage also draws the RNA PCA start vector from it
// (--rna-pca-start r). Independently checked against public R RNG state and draws.
// The inverse-normal evaluation uses Boost.Math (BSL), not R implementation code.
class DoubletFinderRng {
 public:
  explicit DoubletFinderRng(uint64_t seed);
  double uniform();
  double normal();
  uint64_t below(uint64_t bound);
  std::vector<int64_t> sample_without_replacement(int64_t population, int64_t size);
 private:
  std::mt19937 engine_;
};
} // namespace msa
