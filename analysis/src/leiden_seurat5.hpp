// The iteration scheme of --leiden-engine seurat5: for a seed it returns the partition Seurat 5.3.0's Leiden call
// returns (FindClusters(algorithm = 4), which calls leidenbase 0.1.35) on the same graph. Provenance, scope and
// what is known not to match: leiden_seurat5.PROVENANCE.md beside this file.
//
// Built from the translated networkanalysis primitives (the suite community kernels, MIT: network,
// clustering, fast local moving, aggregation) and six rules. The rules were established from the documentation
// of the library Seurat calls and by running it through its public interfaces; no source of leidenbase,
// leidenalg or igraph was read. The library is not linked.
//   1. random numbers: MT19937 with its standard seeding; an integer below b is floor(draw * b / 2^32); a
//      permutation is a Fisher-Yates shuffle from the last position down (the RandomSource handed in does this)
//   2. local moving: the translated FastLocalMovingAlgorithm, with the empty cluster looked at after the
//      neighbouring clusters, so that a neighbouring cluster with the same gain is taken
//   3. refinement: one permutation of all vertices of the level; a vertex that is still alone in its refined
//      cluster joins, among the refined clusters of its neighbours inside its cluster, the one with the largest
//      positive gain, the last one met among equals; no cluster is drawn and no well-connectedness is tested
//   4. aggregate vertices are numbered by decreasing size (original vertices), then by decreasing number of
//      vertices of the level, then by cluster id
//   5. the neighbours of an aggregate vertex are in increasing order
//   6. every level is refined after local moving, also when every vertex is alone there, and an iteration ends
//      when a refinement merges nothing
#pragma once

#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

#include "community_leiden.hpp"

namespace msa {
namespace seurat5_leiden {

using msa::community::Clustering;
using msa::community::Network;
using msa::community::RandomSource;

// Rule 3.
inline Clustering refine(const Network& network, const Clustering& clustering, double resolution, RandomSource& random) {
  Clustering refinement(network.nNodes);
  std::vector<double> clusterWeights = network.nodeWeights;
  std::vector<char> nonSingleton(network.nNodes, 0);
  const std::vector<int> nodeOrder = random.generateRandomPermutation(network.nNodes);
  std::vector<double> edgeWeightPerCluster(network.nNodes, 0.0);
  std::vector<int> neighboringClusters(network.nNodes);
  bool update = false;
  for (int i = 0; i < network.nNodes; ++i) {
    const int j = nodeOrder[i];
    if (nonSingleton[j]) continue;
    int nNeighboringClusters = 0;
    for (int64_t k = network.firstNeighborIndices[j]; k < network.firstNeighborIndices[j + 1]; ++k) {
      const int u = network.neighbors[k];
      if (clustering.clusters[u] != clustering.clusters[j]) continue;
      const int l = refinement.clusters[u];
      if (edgeWeightPerCluster[l] == 0) neighboringClusters[nNeighboringClusters++] = l;
      edgeWeightPerCluster[l] += network.edgeWeights[k];
    }
    int best = j;
    double largest = 0;
    for (int m = 0; m < nNeighboringClusters; ++m) {
      const int l = neighboringClusters[m];
      const double gain = edgeWeightPerCluster[l] - network.nodeWeights[j] * clusterWeights[l] * resolution;
      if (gain >= largest && gain > 0) {
        best = l;
        largest = gain;
      }
      edgeWeightPerCluster[l] = 0;
    }
    if (best != j) {
      clusterWeights[best] += network.nodeWeights[j];
      clusterWeights[j] = 0;
      refinement.clusters[j] = best;
      nonSingleton[best] = 1;
      update = true;
    }
  }
  if (update) refinement.removeEmptyClusters();
  return refinement;
}

// One iteration over all levels. `sizes`: original vertices per vertex of this level.
inline bool one_iteration(const Network& network, const std::vector<double>& sizes, Clustering& clustering,
                          double resolution, RandomSource& random) {
  bool update = msa::community::fastLocalMoving(network, clustering, resolution, random, /*emptyClusterLast=*/true);
  Clustering refinement = refine(network, clustering, resolution, random);
  if (refinement.nClusters == network.nNodes) return update;  // rule 6
  // Rule 4.
  std::vector<double> size(refinement.nClusters, 0.0);
  std::vector<int> members(refinement.nClusters, 0);
  for (int i = 0; i < network.nNodes; ++i) {
    size[refinement.clusters[i]] += sizes[i];
    members[refinement.clusters[i]]++;
  }
  std::vector<int> order(refinement.nClusters), rank(refinement.nClusters);
  for (int c = 0; c < refinement.nClusters; ++c) order[c] = c;
  std::stable_sort(order.begin(), order.end(),
                   [&](int a, int b) { return size[a] != size[b] ? size[a] > size[b] : members[a] > members[b]; });
  std::vector<double> reduced_sizes(refinement.nClusters);
  for (int r = 0; r < refinement.nClusters; ++r) {
    rank[order[r]] = r;
    reduced_sizes[r] = size[order[r]];
  }
  for (int i = 0; i < network.nNodes; ++i) refinement.clusters[i] = rank[refinement.clusters[i]];
  Network reduced = network.createReducedNetwork(refinement);
  // Rule 5.
  std::vector<std::pair<int, double>> row;
  for (int v = 0; v < reduced.nNodes; ++v) {
    row.clear();
    for (int64_t k = reduced.firstNeighborIndices[v]; k < reduced.firstNeighborIndices[v + 1]; ++k)
      row.emplace_back(reduced.neighbors[k], reduced.edgeWeights[k]);
    std::sort(row.begin(), row.end());
    int64_t k = reduced.firstNeighborIndices[v];
    for (const auto& e : row) {
      reduced.neighbors[k] = e.first;
      reduced.edgeWeights[k] = e.second;
      ++k;
    }
  }
  // The non-refined clusters are the start of the next level, as in the package.
  Clustering reduced_clustering(refinement.nClusters);
  reduced_clustering.nClusters = clustering.nClusters;
  for (int i = 0; i < network.nNodes; ++i) reduced_clustering.clusters[refinement.clusters[i]] = clustering.clusters[i];
  clustering.clusters = refinement.clusters;
  clustering.nClusters = refinement.nClusters;
  update |= one_iteration(reduced, reduced_sizes, reduced_clustering, resolution, random);
  clustering.mergeClusters(reduced_clustering);
  return update;
}

inline int improve_clustering(const Network& network, Clustering& clustering, double resolution, int iterations,
                              RandomSource& random) {
  const std::vector<double> ones(network.nNodes, 1.0);
  for (int i = 0; i < iterations; ++i) one_iteration(network, ones, clustering, resolution, random);
  return iterations;
}

}  // namespace seurat5_leiden
}  // namespace msa
