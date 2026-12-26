// Distinct fragment records overlapping centred, odd-width windows.
// Half-open 0-based coordinates internally. Input positions are 1-based.
#pragma once
#include <algorithm>
#include <utility>
#include "msa/fragments.hpp"
#include "msa/sparse.hpp"
#include "msa/common.hpp"

namespace msa {
struct GuideSite {
  std::string target;
  int chrom;
  int64_t position;
};

inline CsrMatrix count_guide_sites(const FragmentStore& store, const std::vector<GuideSite>& sites,
                                   int64_t width) {
  if (width < 1 || width % 2 == 0 || width > INT32_MAX) fail("site width must be a positive odd integer");
  using Center = std::pair<int64_t, int32_t>;
  std::vector<std::vector<Center>> centers(store.by_chrom.size());
  for (size_t j = 0; j < sites.size(); ++j) {
    const auto& s = sites[j];
    centers.at(s.chrom).emplace_back(s.position - 1, j);
  }
  std::vector<Triplet> hits;
  const auto radius = width / 2;
  for (size_t c = 0; c < centers.size(); ++c) {
    auto& sorted = centers[c];
    if (sorted.empty()) continue;
    std::sort(sorted.begin(), sorted.end());
    // Both lists are sorted by start. A long fragment may cover several sites.
    auto first = sorted.begin();
    for (const auto& f : store.by_chrom[c]) {
      while (first != sorted.end() && first->first + radius < f.start) ++first;
      if (first == sorted.end()) break;
      for (auto it = first; it != sorted.end() && it->first - radius < f.end(); ++it)
        hits.push_back({f.cell, it->second, 1.f});  // f.count is PCR support
    }
  }
  return csr_from_triplets(store.n_cells, sites.size(), std::move(hits));
}
}  // namespace msa
