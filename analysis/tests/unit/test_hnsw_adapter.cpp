#include "msa/graph.hpp"
#include "test.hpp"
#include <cmath>
#include <vector>

TEST(hnsw_adapter_keeps_frozen_tie_order_and_worker_results) {
  msa::DenseMatrix points(6, 2);
  points.values = {0, 0, 1, 0, 0, 1, -1, 0, 0, -1, 3, 3};
  const std::vector<int32_t> expected = {2, 3, 4, 0, 2, 4, 0, 1, 3, 0, 2, 4, 0, 1, 3, 1, 2, 0};
  const auto one = msa::knn(points, 3, msa::KnnMethod::Hnsw, 1);
  const auto four = msa::knn(points, 3, msa::KnnMethod::Hnsw, 4);
  CHECK(one.index == expected);
  CHECK(four.index == one.index);
  CHECK(four.dist == one.dist);
  CHECK(one.dist[0] == 1.0f);
  CHECK(one.dist[4] == static_cast<float>(std::sqrt(2.0)));
  CHECK(one.dist[15] == static_cast<float>(std::sqrt(13.0)));
}
