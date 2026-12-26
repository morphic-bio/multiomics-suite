#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace msa::detail {
// Keep exactly the requested nearest prefix, ordered by (distance, cell index).
// Partitioning first avoids maintaining a large heap during the pK sweep.
inline void doubletfinder_nearest_prefix(std::vector<std::pair<double,int32_t>>& distances,
    size_t count) {
  auto end=distances.begin()+count;
  std::nth_element(distances.begin(),end,distances.end());
  std::sort(distances.begin(),end);
}
} // namespace msa::detail
