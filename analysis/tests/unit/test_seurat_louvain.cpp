#include "msa/seurat_louvain.hpp"
#include "test.hpp"
#include <vector>

TEST(seurat_louvain_keeps_frozen_annotation_labels_and_quality) {
  // Two equal triangles and one isolated cell. Frozen Seurat 5.3.0 output;
  // equal-size numbering, singleton handling and ten-start RNG consumption matter.
  const std::vector<int> first{0, 0, 1, 3, 3, 4}, second{1, 2, 2, 4, 5, 5};
  const std::vector<double> weights(6, 1.0);
  const auto result = msa::seurat_louvain_edges(7, first, second, weights, 0.8, 1, 10, 10);
  CHECK((result.labels == std::vector<int32_t>{0, 0, 0, 1, 1, 1, 2}));
  CHECK(result.quality == 0x1.3333333333333p-1);
}
