#include "msa/community.hpp"
#include "test.hpp"
#include <vector>

TEST(community_members_preserve_vertex_order_and_empty_groups) {
  msa::community::Clustering partition(6);
  partition.nClusters = 4;
  partition.clusters = {2, 0, 2, 0, 3, 2};
  const auto members = partition.members();
  CHECK((members.offsets == std::vector<size_t>{0, 2, 2, 5, 6}));
  CHECK((members.nodes == std::vector<int>{1, 3, 0, 2, 5, 4}));
  CHECK(members[1].begin() == members[1].end());
  CHECK_EQ(members[2][2], 5);
  partition.removeEmptyClusters();
  CHECK_EQ(partition.nClusters, 3);
  CHECK((partition.clusters == std::vector<int>{1, 0, 1, 0, 2, 1}));
}

TEST(community_aggregation_preserves_encounter_and_addition_order) {
  msa::community::Network graph;
  graph.nNodes = 4;
  graph.nEdges = 8;
  graph.nodeWeights = {3, 5, 7, 11};
  graph.firstNeighborIndices = {0, 2, 4, 6, 8};
  graph.neighbors = {3, 1, 0, 2, 1, 3, 2, 0};
  graph.edgeWeights = {0.5, 1.0, 1.0, 2.0, 2.0, 4.0, 4.0, 0.5};
  graph.totalEdgeWeightSelfLinks = 0.25;
  msa::community::Clustering partition(4);
  partition.nClusters = 3;
  partition.clusters = {0, 1, 1, 2};
  const auto reduced = graph.createReducedNetwork(partition);
  CHECK((reduced.nodeWeights == std::vector<double>{3, 12, 11}));
  CHECK((reduced.firstNeighborIndices == std::vector<int64_t>{0, 2, 4, 6}));
  CHECK((reduced.neighbors == std::vector<int>{2, 1, 0, 2, 1, 0}));
  CHECK((reduced.edgeWeights == std::vector<double>{0.5, 1, 1, 4, 4, 0.5}));
  CHECK(reduced.totalEdgeWeightSelfLinks == 4.25);
  std::vector<int> scratch(4, -1);
  const auto members = partition.members();
  const auto sub = graph.createSubnetwork(partition, 1, members[1], scratch);
  CHECK((sub.nodeWeights == std::vector<double>{5, 7}));
  CHECK((sub.neighbors == std::vector<int>{1, 0}));
  CHECK((sub.edgeWeights == std::vector<double>{2, 2}));
  CHECK_EQ(sub.nEdges, 2);
}
