#include "knn_hnsw.hpp"
#include "hierarchical_neighbors.hpp"
#include "msa/common.hpp"
#include "msa/parallel.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace msa {
// The public knncolle_hnsw configuration uses float index coordinates, M=16,
// ef_construction=200 and HNSW's default index seed. Retain all of those choices
// and input insertion order. Narrow attributed storage/search kernels replace
// the generic index; its original Apache-2.0 notices are retained.
KnnResult knn_hnsw(const DenseMatrix& input, int neighbors, int threads) {
  KnnResult result;
  result.n = input.rows;
  result.k = neighbors;
  if (input.rows < 2 || neighbors < 1 || neighbors >= input.rows)
    fail("HNSW requires at least two observations and between one and n-1 neighbors");
  const int ef_search = std::max(10, 2 * neighbors);
  result.method = "approximate (HNSW, M=16, ef_construction=200, ef_search=" + std::to_string(ef_search) + ")";
  std::vector<float> coordinates(input.values.begin(), input.values.end());
  hierarchical_neighbors::Index index(coordinates.data(), static_cast<size_t>(input.rows), static_cast<size_t>(input.cols));
  for (int64_t row = 0; row < input.rows; ++row)
    index.add();
  index.set_ef(ef_search);
  result.index.resize(input.rows * neighbors);
  result.dist.resize(input.rows * neighbors);
  const int workers = std::max(1, threads);
  workers::parallelize_range(workers, input.rows, [&](int, int64_t first, int64_t length) {
  auto workspace = index.query_state();
  for (int64_t row = first; row < first + length; ++row) {
    auto heap = index.search(coordinates.data() + row * input.cols, static_cast<size_t>(neighbors) + 1, workspace);
    std::vector<std::pair<size_t, float>> found;
    found.reserve(heap.size());
    while (!heap.empty()) {
      const auto item = heap.top();
      heap.pop();
      if (item.second != static_cast<size_t>(row))
        found.emplace_back(item.second, static_cast<float>(std::sqrt(static_cast<double>(item.first))));
    }
    // The heap orders by distance and then label. Reverse before truncating:
    // when ties exclude the query itself, discard the last other observation.
    std::reverse(found.begin(), found.end());
    for (int neighbor = 0; neighbor < neighbors; ++neighbor) {
      result.index[row * neighbors + neighbor] = static_cast<int32_t>(found[neighbor].first);
      result.dist[row * neighbors + neighbor] = found[neighbor].second;
    }
  }
  });
  return result;
}
}  // namespace msa
