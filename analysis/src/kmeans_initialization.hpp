// Narrow k-means++ sampling, with draw/cutoff behavior measured through the
// pinned API and later checked against author-approved kmeans 4.0.7 source.
// Copyright (c) 2021 Aaron Lun, MIT; analysis/licenses/kmeans-MIT.txt.
// Modified: concrete suite buffers and worker dispatch; input-order sums,
// lower-bound ties and rejection of already-zero-weight choices retained.
#pragma once
#include "msa/parallel.hpp"
#include "msa/random.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

namespace msa::centroids {
template<class Engine>
int weighted_choice(const std::vector<double>& cumulative, const std::vector<double>& distance, Engine& rng) {
  int next;
  do {
    const double cut = cumulative.back() * random::standard_uniform(rng);
    next = std::lower_bound(cumulative.begin(), cumulative.end(), cut) - cumulative.begin();
  } while (next == static_cast<int>(distance.size()) || distance[next] == 0);
  return next;
}
inline int initialize(int observations, int dimensions, int requested,
                      const double* points, uint64_t seed, double* centers,
                      int threads = 1) {
  if (observations <= 0 || requested <= 0) return 0;
  std::mt19937_64 rng(seed);
  std::vector<double> distance(observations, 1), cumulative(observations);
  int previous = 0;
  for (int chosen = 0; chosen < requested; ++chosen) {
    if (chosen) {
      const double* point = points + static_cast<std::size_t>(previous) * dimensions;
      workers::parallelize_range(threads, observations, [&](int, int start, int length) {
        for (int i = start; i < start + length; ++i) {
          if (distance[i] == 0) continue;
          const double* current = points + static_cast<std::size_t>(i) * dimensions;
          double squared = 0;
          for (int d = 0; d < dimensions; ++d) {
            const double delta = current[d] - point[d];
            squared += delta * delta;
          }
          if (chosen == 1 || squared < distance[i]) distance[i] = squared;
        }
      });
    }
    cumulative[0] = distance[0];
    for (int i = 1; i < observations; ++i) cumulative[i] = cumulative[i - 1] + distance[i];
    if (cumulative.back() == 0) return chosen;
    previous = weighted_choice(cumulative, distance, rng);
    distance[previous] = 0;
    std::copy_n(points + static_cast<std::size_t>(previous) * dimensions, dimensions,
                centers + static_cast<std::size_t>(chosen) * dimensions);
  }
  return requested;
}
}  // namespace msa::centroids
