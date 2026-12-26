#pragma once
#include <cstdint>
#include <vector>
namespace msa {
struct SeuratLouvainResult {
  std::vector<int32_t> labels;
  double quality = 0;
};
// Seurat 5.3.0's annotation algorithm and operation order, on upper-triangle
// edges in their original order. No graph or random state from another run.
SeuratLouvainResult seurat_louvain_edges(int nodes, const std::vector<int>& first,
    const std::vector<int>& second, const std::vector<double>& weights,
    double resolution, uint64_t seed, int starts, int iterations);
}
