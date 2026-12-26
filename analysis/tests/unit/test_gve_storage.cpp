#include "test.hpp"
#include "../../src/gve_storage.hpp"
#include <vector>
TEST(gve_storage_keeps_active_edge_order_separate_from_capacity) {
  msa::gve::Graph<float> graph(4, 6);
  graph.offsets = {0, 2, 2, 3, 4};
  graph.degrees = {2, 0, 1, 1};
  graph.edgeKeys = {2, 1, 3, 3, 0, 0};
  graph.edgeValues = {0.25f, 0.5f, 1.f, 0.5f, 99.f, 99.f};
  CHECK_EQ(graph.order(), 4u);
  CHECK_EQ(graph.size(), 4u);  // Includes the stored self-loop, excludes capacity.
  std::vector<uint32_t> visited;
  graph.forEachEdgeKey(0, [&](uint32_t v) { visited.push_back(v); });
  CHECK(visited == std::vector<uint32_t>({2, 1}));
  graph.respan(2);
  CHECK_EQ(graph.order(), 2u);
  CHECK_EQ(graph.size(), 2u);
  CHECK_EQ(graph.edgeKeys.size(), 6u);
  CHECK_EQ(graph.degree(2), 0u);
}
