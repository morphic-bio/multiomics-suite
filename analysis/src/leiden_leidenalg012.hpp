// The iteration scheme of the engine `leidenalg`: for a seed it returns the partition, and the cluster numbers,
// that scanpy 1.11.5's default Leiden call returns on the same graph: sc.tl.leiden(), which calls
// leidenalg.find_partition (leidenalg 0.12.0) with RBConfigurationVertexPartition on a directed graph that has
// one arc per stored entry of the symmetric matrix, the stored weights, n_iterations = -1 and the seed.
// Provenance, scope and what is known not to match: leiden_python.PROVENANCE.md beside this file.
//
// Built from the translated networkanalysis primitives (the suite community kernels, MIT: network,
// clustering, aggregation) and the rules below. local_moving() is the translated FastLocalMovingAlgorithm of that
// package (MIT, see the notice in include/msa/community.hpp and src/community_leiden.hpp) with rules 2 and 3. The
// rules were established from the documentation of leidenalg and by running leidenalg 0.12.0 through its public
// interfaces. No source of leidenalg, libleidenalg, igraph or python-igraph was read, copied or translated, and
// nothing was written from memory of such source. The library is not linked.
//   1. random numbers: MT19937 with its standard seeding from the low 32 bits of the seed, a seed of 0 replaced
//      by 4357; an integer below b is floor(draw * b / 2^32), a draw being rejected and replaced when the low 32
//      bits of draw * b are below 2^32 mod b (the unbiased multiply-shift method); a permutation is a
//      Fisher-Yates shuffle from the last position down
//   2. local moving: the package's fast local moving from a queue; the candidates are the clusters of the
//      neighbours in the order of first meeting, then an empty cluster; a vertex moves only for a gain (rule 8)
//      above 10 x 2^-52, to the first of the best
//   3. numbering: after every local moving and every refinement the clusters are renumbered by decreasing size
//      (original vertices), then by decreasing number of vertices of the level, then by their number before; a
//      vertex that leaves for an empty cluster takes the lowest unused number
//   4. refinement: one permutation of all vertices of the level. A vertex still alone in its refined cluster has
//      one candidate entry per arc end that joins it to a vertex of its own cluster: two per neighbour, and two
//      for itself when it stands for more than one original vertex (its loop arc), in increasing order of the
//      vertex. Without entries nothing is drawn. A first integer below (entries + 1) that is zero leaves the
//      vertex alone; otherwise a second integer below the number of entries takes one (a single entry is taken
//      without a draw). An entry of the vertex itself leaves it alone; otherwise it joins that neighbour's refined
//      cluster when the gain is not negative. No best cluster is sought and no well-connectedness is tested.
//   5. aggregation: on the refined clusters, numbered by rule 3; the neighbours of an aggregate vertex are in
//      increasing order; the non-refined clusters are the start of the next level
//   6. every level is refined after local moving, and an iteration ends when a refinement merges nothing
//   7. iterations: a positive number is run as given; otherwise iterations follow until one moves no vertex
//   8. the gain of a move is evaluated in the form in which the library's diff_move returns it bit for bit on
//      graphs with arcs both ways: with w the edge weight to a cluster, k the weight of the vertex, L the weight
//      of its loop arc, K the weight of a cluster (the vertex counted in its own), g the resolution and m the total
//      weight, new - old where old = ((w_own + L) + (w_own + L)) - ((k * K_own + k * K_own) * g) / m and
//      new = ((w + w) + 2 * L) - ((k * (K + k) + k * (K + k)) * g) / m. Local moving needs new - old above
//      10 x 2^-52 and takes the first of the largest; the refinement needs new - old >= 0. Gains that are equal as
//      real numbers can differ in the last place in this form, and the reverse; with it the engine decides such
//      cases as the library does when the weights are whole numbers.
#pragma once

#include <algorithm>
#include <cstdint>
#include <limits>
#include <random>
#include <set>
#include <utility>
#include <vector>

#include "community_leiden.hpp"

namespace msa {
namespace leidenalg012 {

using msa::community::Clustering;
using msa::community::Network;
using msa::community::RandomSource;

// Rule 1.
class Generator : public RandomSource {
 public:
  explicit Generator(uint64_t seed) : g_(seed == 0 ? 4357u : static_cast<uint32_t>(seed)) {}
  // The high half of draw * b, with the draws rejected that would make some values more frequent than others
  // (the published multiply-shift method with rejection: the low half must not be below 2^32 mod b).
  int nextInt(int bound) override {
    const uint32_t b = static_cast<uint32_t>(bound);
    uint64_t product = static_cast<uint64_t>(g_()) * b;
    uint32_t low = static_cast<uint32_t>(product);
    if (low < b) {
      const uint32_t threshold = (0u - b) % b;
      while (low < threshold) {
        product = static_cast<uint64_t>(g_()) * b;
        low = static_cast<uint32_t>(product);
      }
    }
    return static_cast<int>(product >> 32);
  }
  double nextDouble() override { return g_() * (1.0 / 4294967296.0); }
  void permuteRandomly(std::vector<int>& elements) override {
    for (int i = static_cast<int>(elements.size()) - 1; i > 0; --i) std::swap(elements[i], elements[nextInt(i + 1)]);
  }

 private:
  std::mt19937 g_;
};

// Rule 2: local moving acts on a gain only above ten units of the last place of 1 (10 x 2^-52).
constexpr double kSmallestGain = 10 * std::numeric_limits<double>::epsilon();

// Rule 3. `sizes`: original vertices per vertex of the level. The clusters must be numbered without gaps.
inline void renumber(Clustering& clustering, const std::vector<double>& sizes) {
  std::vector<double> size(clustering.nClusters, 0.0);
  std::vector<int> members(clustering.nClusters, 0);
  for (int i = 0; i < clustering.nNodes; ++i) {
    size[clustering.clusters[i]] += sizes[i];
    members[clustering.clusters[i]]++;
  }
  std::vector<int> order(clustering.nClusters), rank(clustering.nClusters);
  for (int c = 0; c < clustering.nClusters; ++c) order[c] = c;
  std::stable_sort(order.begin(), order.end(),
                   [&](int a, int b) { return size[a] != size[b] ? size[a] > size[b] : members[a] > members[b]; });
  for (int r = 0; r < clustering.nClusters; ++r) rank[order[r]] = r;
  for (int i = 0; i < clustering.nNodes; ++i) clustering.clusters[i] = rank[clustering.clusters[i]];
}

// Rule 2: FastLocalMovingAlgorithm.improveClusteringOneIteration of the networkanalysis package as translated in
// the suite community kernels, with the empty cluster after the neighbouring clusters and the lowest unused
// number for it.
inline bool local_moving(const Network& network, const std::vector<double>& loopWeights, Clustering& clustering,
                         double resolution, double totalWeight, RandomSource& random) {
  const int n = network.nNodes;
  if (n == 1) return false;
  bool update = false;
  std::vector<double> clusterWeights(n, 0.0);
  std::vector<int> nNodesPerCluster(n, 0);
  for (int i = 0; i < n; ++i) {
    clusterWeights[clustering.clusters[i]] += network.nodeWeights[i];
    nNodesPerCluster[clustering.clusters[i]]++;
  }
  std::set<int> unusedClusters;
  for (int i = 0; i < n; ++i)
    if (nNodesPerCluster[i] == 0) unusedClusters.insert(i);
  std::vector<int> nodeOrder = random.generateRandomPermutation(n);
  std::vector<double> edgeWeightPerCluster(n, 0.0);
  std::vector<char> met(n, 0);
  std::vector<int> neighboringClusters(n + 1);
  std::vector<char> stableNodes(n, 0);
  int nUnstableNodes = n;
  int i = 0;
  do {
    const int j = nodeOrder[i];
    const int currentCluster = clustering.clusters[j];
    int nNeighboringClusters = 0;
    for (int64_t k = network.firstNeighborIndices[j]; k < network.firstNeighborIndices[j + 1]; ++k) {
      const int l = clustering.clusters[network.neighbors[k]];
      if (!met[l]) {
        met[l] = 1;
        neighboringClusters[nNeighboringClusters++] = l;
      }
      edgeWeightPerCluster[l] += network.edgeWeights[k];
    }
    // The lowest unused number stands for an empty cluster (none is unused while every vertex is alone).
    if (!unusedClusters.empty()) neighboringClusters[nNeighboringClusters++] = *unusedClusters.begin();
    // Rule 8.
    const double k = network.nodeWeights[j];
    const double loop = loopWeights[j];
    const double ownEdgeWeight = edgeWeightPerCluster[currentCluster] + loop;
    const double oldValue = (ownEdgeWeight + ownEdgeWeight) -
                            ((k * clusterWeights[currentCluster] + k * clusterWeights[currentCluster]) * resolution) / totalWeight;
    int bestCluster = currentCluster;
    double maxQualityValueIncrement = kSmallestGain;
    for (int m = 0; m < nNeighboringClusters; ++m) {
      const int l = neighboringClusters[m];
      if (l != currentCluster) {
        const double newValue = ((edgeWeightPerCluster[l] + edgeWeightPerCluster[l]) + 2 * loop) -
                                ((k * (clusterWeights[l] + k) + k * (clusterWeights[l] + k)) * resolution) / totalWeight;
        const double qualityValueIncrement = newValue - oldValue;
        if (qualityValueIncrement > maxQualityValueIncrement) {
          bestCluster = l;
          maxQualityValueIncrement = qualityValueIncrement;
        }
      }
      edgeWeightPerCluster[l] = 0;
      met[l] = 0;
    }
    edgeWeightPerCluster[currentCluster] = 0;
    met[currentCluster] = 0;
    if (bestCluster != currentCluster) {
      clusterWeights[currentCluster] -= k;
      nNodesPerCluster[currentCluster]--;
      if (nNodesPerCluster[currentCluster] == 0) unusedClusters.insert(currentCluster);
      clusterWeights[bestCluster] += k;
      if (nNodesPerCluster[bestCluster] == 0) unusedClusters.erase(bestCluster);
      nNodesPerCluster[bestCluster]++;
    }
    stableNodes[j] = 1;
    nUnstableNodes--;
    if (bestCluster != currentCluster) {
      clustering.clusters[j] = bestCluster;
      if (bestCluster >= clustering.nClusters) clustering.nClusters = bestCluster + 1;
      for (int64_t k = network.firstNeighborIndices[j]; k < network.firstNeighborIndices[j + 1]; ++k) {
        const int v = network.neighbors[k];
        if (stableNodes[v] && clustering.clusters[v] != bestCluster) {
          stableNodes[v] = 0;
          nUnstableNodes++;
          nodeOrder[(i + nUnstableNodes < n) ? (i + nUnstableNodes) : (i + nUnstableNodes - n)] = v;
        }
      }
      update = true;
    }
    i = (i < n - 1) ? (i + 1) : 0;
  } while (nUnstableNodes > 0);
  if (update) clustering.removeEmptyClusters();
  return update;
}

// Rule 4. `loops`: whether the vertex has a loop arc (it stands for more than one original vertex).
inline Clustering refine(const Network& network, const std::vector<char>& loops, const std::vector<double>& loopWeights,
                         const Clustering& clustering, double resolution, double totalWeight, RandomSource& random) {
  Clustering refinement(network.nNodes);
  std::vector<double> clusterWeights = network.nodeWeights;
  std::vector<char> nonSingleton(network.nNodes, 0);
  const std::vector<int> nodeOrder = random.generateRandomPermutation(network.nNodes);
  std::vector<int> entries;
  bool update = false;
  for (int i = 0; i < network.nNodes; ++i) {
    const int j = nodeOrder[i];
    if (nonSingleton[j]) continue;
    entries.clear();
    bool selfPlaced = !loops[j];
    for (int64_t k = network.firstNeighborIndices[j]; k < network.firstNeighborIndices[j + 1]; ++k) {
      const int u = network.neighbors[k];
      if (!selfPlaced && u > j) {
        entries.push_back(j);
        entries.push_back(j);
        selfPlaced = true;
      }
      if (clustering.clusters[u] != clustering.clusters[j]) continue;
      entries.push_back(u);
      entries.push_back(u);
    }
    if (!selfPlaced) {
      entries.push_back(j);
      entries.push_back(j);
    }
    const int nEntries = static_cast<int>(entries.size());
    if (nEntries == 0) continue;
    if (random.nextInt(nEntries + 1) == 0) continue;
    const int u = entries[nEntries == 1 ? 0 : random.nextInt(nEntries)];
    if (u == j) continue;
    const int l = refinement.clusters[u];
    double edgeWeight = 0;
    for (int64_t k = network.firstNeighborIndices[j]; k < network.firstNeighborIndices[j + 1]; ++k)
      if (refinement.clusters[network.neighbors[k]] == l) edgeWeight += network.edgeWeights[k];
    // Rule 8; the vertex is alone in its refined cluster.
    const double k = network.nodeWeights[j];
    const double loop = loopWeights[j];
    const double oldValue = (loop + loop) - ((k * k + k * k) * resolution) / totalWeight;
    const double newValue = ((edgeWeight + edgeWeight) + 2 * loop) -
                            ((k * (clusterWeights[l] + k) + k * (clusterWeights[l] + k)) * resolution) / totalWeight;
    if (newValue - oldValue >= 0) {
      clusterWeights[l] += network.nodeWeights[j];
      clusterWeights[j] = 0;
      refinement.clusters[j] = l;
      nonSingleton[l] = 1;
      update = true;
    }
  }
  if (update) refinement.removeEmptyClusters();
  return refinement;
}

// One iteration over all levels. `sizes`: original vertices per vertex of this level.
inline bool one_iteration(const Network& network, const std::vector<double>& sizes, const std::vector<char>& loops,
                          const std::vector<double>& loopWeights, Clustering& clustering, double resolution,
                          double totalWeight, RandomSource& random) {
  bool update = local_moving(network, loopWeights, clustering, resolution, totalWeight, random);
  renumber(clustering, sizes);  // rule 3
  Clustering refinement = refine(network, loops, loopWeights, clustering, resolution, totalWeight, random);
  if (refinement.nClusters == network.nNodes) return update;  // rule 6
  renumber(refinement, sizes);
  std::vector<double> reduced_sizes(refinement.nClusters, 0.0);
  std::vector<int> members(refinement.nClusters, 0);
  std::vector<char> reduced_loops(refinement.nClusters, 0);
  for (int i = 0; i < network.nNodes; ++i) {
    reduced_sizes[refinement.clusters[i]] += sizes[i];
    members[refinement.clusters[i]]++;
    if (loops[i]) reduced_loops[refinement.clusters[i]] = 1;
  }
  for (int r = 0; r < refinement.nClusters; ++r)
    if (members[r] > 1) reduced_loops[r] = 1;
  // The loop arc of an aggregate vertex: the loops of its members and the arcs between them, both ways.
  std::vector<double> reduced_loop_weights(refinement.nClusters, 0.0);
  for (int i = 0; i < network.nNodes; ++i) {
    const int r = refinement.clusters[i];
    reduced_loop_weights[r] += loopWeights[i];
    for (int64_t k = network.firstNeighborIndices[i]; k < network.firstNeighborIndices[i + 1]; ++k)
      if (refinement.clusters[network.neighbors[k]] == r) reduced_loop_weights[r] += network.edgeWeights[k];
  }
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
  Clustering reduced_clustering(refinement.nClusters);
  reduced_clustering.nClusters = clustering.nClusters;
  for (int i = 0; i < network.nNodes; ++i) reduced_clustering.clusters[refinement.clusters[i]] = clustering.clusters[i];
  clustering.clusters = refinement.clusters;
  clustering.nClusters = refinement.nClusters;
  update |= one_iteration(reduced, reduced_sizes, reduced_loops, reduced_loop_weights, reduced_clustering, resolution,
                          totalWeight, random);
  clustering.mergeClusters(reduced_clustering);
  return update;
}

// Rule 7. `resolution` is the resolution itself and `totalWeight` the summed vertex weights (rule 8 divides by
// it). Returns the number of iterations run.
inline int improve_clustering(const Network& network, Clustering& clustering, double resolution, double totalWeight,
                              int iterations, RandomSource& random) {
  const std::vector<double> ones(network.nNodes, 1.0);
  const std::vector<char> no_loops(network.nNodes, 0);
  const std::vector<double> no_loop_weights(network.nNodes, 0.0);
  int run = 0;
  for (;;) {
    const bool update = one_iteration(network, ones, no_loops, no_loop_weights, clustering, resolution, totalWeight, random);
    ++run;
    if (iterations > 0 ? run >= iterations : !update) break;
  }
  renumber(clustering, ones);
  return run;
}

}  // namespace leidenalg012
}  // namespace msa
