// The iteration scheme of the engine `igraph`: for a seed it returns the partition that igraph 1.0.0's
// Graph.community_leiden returns with the objective "modularity" on the graph the two readable callers hand it:
//   SnapATAC2 2.8.0, snap.tl.leiden() at its defaults: an undirected graph with one edge per stored entry of the
//     neighbour matrix (two edges between mutual neighbours), no weights, n_iterations = -1, beta = 0.01, the
//     generator Python's random module after random.seed(seed);
//   scanpy 1.11.5, sc.tl.leiden(flavor="igraph"): one edge per stored entry of the symmetric matrix (so two per
//     pair), the stored weights, the generator scanpy's wrapper of numpy.random.RandomState(seed).
// Provenance, scope and what is known not to match: leiden_python.PROVENANCE.md beside this file.
//
// Built from the translated networkanalysis primitives (the suite community kernels, MIT: network,
// clustering, fast local moving, subnetworks, aggregation, and the structure of an iteration) and the rules below.
// local_merging() is the translated LocalMergingAlgorithm of that package (MIT, see the notice in
// include/msa/community.hpp and src/community_leiden.hpp) with rule 4. The rules were established from the
// documentation of python-igraph and by running igraph 1.0.0 through its public interfaces: a generator object
// given to igraph.set_random_number_generator records every number igraph asks for and can hand out chosen
// ones, and a model must ask for the same numbers in the same order. No source of igraph, python-igraph,
// leidenalg or libleidenalg was read, copied or translated, and nothing was written from memory of such source.
// The library is not linked.
//   1. random numbers: igraph asks the generator object for 32-bit words (getrandbits(32)) and for reals
//      (random()). An integer below b is floor(word * b / 2^32), a word being rejected and replaced when the low
//      32 bits of word * b are below 2^32 mod b; a permutation is a Fisher-Yates shuffle from the last position
//      down. The two callers' generator objects are below (rule 9).
//   2. local moving: the package's fast local moving from a queue, unchanged (the empty cluster is looked at
//      before the neighbouring clusters and keeps a tie)
//   3. after local moving the clusters are numbered by first appearance in vertex order. If every vertex of the
//      level is alone, the iteration ends; at an aggregate level what that local moving moved is then dropped
//      (the partition the level started from stands), though it counts as a move for rule 8
//   4. refinement, cluster by cluster in that order: the package's local merging on the cluster's vertices in
//      increasing order (one permutation of them, a real per vertex that is still alone and well connected, the
//      cluster drawn in proportion to exp(gain / beta) among well-connected clusters with a gain that is not
//      negative), with exp() itself where the package has an approximation, no draw when the sum overflows (the
//      best cluster is taken), and one real drawn for a cluster of a single vertex. The refined clusters of a
//      cluster are numbered by first appearance.
//   5. aggregation: on the refined clusters, cluster by cluster; the neighbours of an aggregate vertex are in
//      increasing order; the non-refined clusters are the start of the next level; if the refinement merged
//      nothing the aggregate is made of the non-refined clusters (the package's rule)
//   6. the objective: modularity with resolution, vertex weights the summed weights of the incident edges
//      (parallel edges add up), the resolution divided by their total; the gain enters exp() in units of edge
//      weight
//   7. labels: the numbers the last level gave (rule 3), handed down; they are not ordered by size
//   8. iterations: a positive number is run as given; a negative number runs until an iteration in which no local
//      moving moved a vertex
//   9. generators: Python's random module: MT19937 initialised by the reference routine for an array of 32-bit
//      words (the seed's magnitude in 32-bit pieces, lowest first); a word is one output, a real is
//      ((a >> 5) * 2^26 + (b >> 6)) / 2^53 from two. scanpy's wrapper: RandomState(seed) (MT19937 initialised for
//      one 32-bit seed); a word is the low 32 bits of tomaxint(), which takes two outputs: the low bit of the first
//      as the top bit, the upper 31 bits of the second below it; a real is random_sample().
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "community_leiden.hpp"
#include "msa/numpy_random.hpp"

namespace msa {
namespace igraph10 {

using msa::community::Clustering;
using msa::community::Network;
using msa::community::RandomSource;

// What igraph asks its generator object for.
class WordSource {
 public:
  virtual ~WordSource() = default;
  virtual uint32_t word() = 0;  // getrandbits(32)
  virtual double real() = 0;    // random()
};

// MT19937 from its published reference algorithm (Matsumoto and Nishimura; the initialisation by an array of
// 2002), as Python's random module uses it after random.seed(seed) with an integer seed.
class PythonRandom : public WordSource {
 public:
  explicit PythonRandom(uint64_t seed) {
    std::vector<uint32_t> key = {static_cast<uint32_t>(seed)};
    if (seed >> 32) key.push_back(static_cast<uint32_t>(seed >> 32));
    init_genrand(19650218u);
    int i = 1;
    size_t j = 0;
    for (size_t k = std::max<size_t>(kN, key.size()); k > 0; --k) {
      mt_[i] = (mt_[i] ^ ((mt_[i - 1] ^ (mt_[i - 1] >> 30)) * 1664525u)) + key[j] + static_cast<uint32_t>(j);
      ++i;
      ++j;
      if (i >= kN) {
        mt_[0] = mt_[kN - 1];
        i = 1;
      }
      if (j >= key.size()) j = 0;
    }
    for (int k = kN - 1; k > 0; --k) {
      mt_[i] = (mt_[i] ^ ((mt_[i - 1] ^ (mt_[i - 1] >> 30)) * 1566083941u)) - static_cast<uint32_t>(i);
      ++i;
      if (i >= kN) {
        mt_[0] = mt_[kN - 1];
        i = 1;
      }
    }
    mt_[0] = 0x80000000u;
    index_ = kN;
  }
  uint32_t word() override {
    if (index_ >= kN) {
      for (int k = 0; k < kN; ++k) {
        const uint32_t y = (mt_[k] & 0x80000000u) | (mt_[(k + 1) % kN] & 0x7fffffffu);
        mt_[k] = mt_[(k + 397) % kN] ^ (y >> 1) ^ ((y & 1u) ? 0x9908b0dfu : 0u);
      }
      index_ = 0;
    }
    uint32_t y = mt_[index_++];
    y ^= y >> 11;
    y ^= (y << 7) & 0x9d2c5680u;
    y ^= (y << 15) & 0xefc60000u;
    y ^= y >> 18;
    return y;
  }
  double real() override {
    const uint32_t a = word() >> 5, b = word() >> 6;
    return (a * 67108864.0 + b) / 9007199254740992.0;
  }

 private:
  static constexpr int kN = 624;
  void init_genrand(uint32_t s) {
    mt_[0] = s;
    for (int i = 1; i < kN; ++i) mt_[i] = 1812433253u * (mt_[i - 1] ^ (mt_[i - 1] >> 30)) + static_cast<uint32_t>(i);
  }
  uint32_t mt_[kN];
  int index_ = kN;
};

// scanpy's _RNGIgraph(seed) (scanpy/_utils/random.py, BSD-3-Clause): getrandbits(32) is
// RandomState(seed).tomaxint() & (2^32 - 1), random() is RandomState(seed).random().
class ScanpyRandomState : public WordSource {
 public:
  explicit ScanpyRandomState(uint32_t seed) : state_(seed) {}
  uint32_t word() override {
    const uint32_t first = state_.next_uint32(), second = state_.next_uint32();
    return ((first & 1u) << 31) | (second >> 1);
  }
  double real() override { return state_.random_sample(); }

 private:
  NumpyRandomState state_;
};

// Rule 1.
class Generator : public RandomSource {
 public:
  explicit Generator(WordSource& source) : source_(source) {}
  int nextInt(int bound) override {
    const uint32_t b = static_cast<uint32_t>(bound);
    uint64_t product = static_cast<uint64_t>(source_.word()) * b;
    uint32_t low = static_cast<uint32_t>(product);
    if (low < b) {
      const uint32_t threshold = (0u - b) % b;
      while (low < threshold) {
        product = static_cast<uint64_t>(source_.word()) * b;
        low = static_cast<uint32_t>(product);
      }
    }
    return static_cast<int>(product >> 32);
  }
  double nextDouble() override { return source_.real(); }
  void permuteRandomly(std::vector<int>& elements) override {
    for (int i = static_cast<int>(elements.size()) - 1; i > 0; --i) std::swap(elements[i], elements[nextInt(i + 1)]);
  }

 private:
  WordSource& source_;
};

inline void number_by_first_appearance(Clustering& clustering) {
  std::vector<int> id(clustering.nClusters > 0 ? clustering.nClusters : 1, -1);
  int next = 0;
  for (int i = 0; i < clustering.nNodes; ++i) {
    int& l = id[clustering.clusters[i]];
    if (l < 0) l = next++;
    clustering.clusters[i] = l;
  }
  clustering.nClusters = next;
}

// Rule 4: LocalMergingAlgorithm.findClustering of the networkanalysis package as translated in
// the suite community kernels, with exp() for the package's fastExp and a real drawn for a network of one
// vertex.
inline Clustering local_merging(const Network& network, double resolution, double beta, RandomSource& random) {
  Clustering clustering(network.nNodes);
  if (network.nNodes == 1) {
    (void)random.nextDouble();
    return clustering;
  }
  bool update = false;
  const double totalNodeWeight = network.getTotalNodeWeight();
  std::vector<double> clusterWeights = network.nodeWeights;
  std::vector<char> nonSingletonClusters(network.nNodes, 0);
  std::vector<double> externalEdgeWeightPerCluster = network.getTotalEdgeWeightPerNode();
  const std::vector<int> nodeOrder = random.generateRandomPermutation(network.nNodes);
  std::vector<double> edgeWeightPerCluster(network.nNodes, 0.0);
  std::vector<char> met(network.nNodes, 0);
  std::vector<int> neighboringClusters(network.nNodes);
  std::vector<double> cumTransformedQualityValueIncrementPerCluster(network.nNodes);
  for (int i = 0; i < network.nNodes; ++i) {
    const int j = nodeOrder[i];
    if (!nonSingletonClusters[j] &&
        (externalEdgeWeightPerCluster[j] >= clusterWeights[j] * (totalNodeWeight - clusterWeights[j]) * resolution)) {
      clusterWeights[j] = 0;
      externalEdgeWeightPerCluster[j] = 0;
      neighboringClusters[0] = j;
      met[j] = 1;
      int nNeighboringClusters = 1;
      for (int64_t k = network.firstNeighborIndices[j]; k < network.firstNeighborIndices[j + 1]; ++k) {
        const int l = clustering.clusters[network.neighbors[k]];
        if (!met[l]) {
          met[l] = 1;
          neighboringClusters[nNeighboringClusters++] = l;
        }
        edgeWeightPerCluster[l] += network.edgeWeights[k];
      }
      int bestCluster = j;
      double maxQualityValueIncrement = 0;
      double totalTransformedQualityValueIncrement = 0;
      for (int m = 0; m < nNeighboringClusters; ++m) {
        const int l = neighboringClusters[m];
        if (externalEdgeWeightPerCluster[l] >= clusterWeights[l] * (totalNodeWeight - clusterWeights[l]) * resolution) {
          const double qualityValueIncrement = edgeWeightPerCluster[l] - network.nodeWeights[j] * clusterWeights[l] * resolution;
          if (qualityValueIncrement > maxQualityValueIncrement) {
            bestCluster = l;
            maxQualityValueIncrement = qualityValueIncrement;
          }
          if (qualityValueIncrement >= 0) totalTransformedQualityValueIncrement += std::exp(qualityValueIncrement / beta);
        }
        cumTransformedQualityValueIncrementPerCluster[m] = totalTransformedQualityValueIncrement;
        edgeWeightPerCluster[l] = 0;
        met[l] = 0;
      }
      int chosenCluster;
      if (totalTransformedQualityValueIncrement < std::numeric_limits<double>::infinity()) {
        const double r = totalTransformedQualityValueIncrement * random.nextDouble();
        int minIdx = -1;
        int maxIdx = nNeighboringClusters + 1;
        while (minIdx < maxIdx - 1) {
          const int midIdx = (minIdx + maxIdx) / 2;
          if (cumTransformedQualityValueIncrementPerCluster[midIdx] >= r) maxIdx = midIdx;
          else minIdx = midIdx;
        }
        chosenCluster = neighboringClusters[maxIdx];
      } else {
        chosenCluster = bestCluster;
      }
      clusterWeights[chosenCluster] += network.nodeWeights[j];
      for (int64_t k = network.firstNeighborIndices[j]; k < network.firstNeighborIndices[j + 1]; ++k) {
        if (clustering.clusters[network.neighbors[k]] == chosenCluster) externalEdgeWeightPerCluster[chosenCluster] -= network.edgeWeights[k];
        else externalEdgeWeightPerCluster[chosenCluster] += network.edgeWeights[k];
      }
      if (chosenCluster != j) {
        clustering.clusters[j] = chosenCluster;
        nonSingletonClusters[chosenCluster] = 1;
        update = true;
      }
    }
  }
  if (update) clustering.removeEmptyClusters();
  return clustering;
}

inline void sort_neighbours(Network& network) {
  std::vector<std::pair<int, double>> row;
  for (int v = 0; v < network.nNodes; ++v) {
    row.clear();
    for (int64_t k = network.firstNeighborIndices[v]; k < network.firstNeighborIndices[v + 1]; ++k)
      row.emplace_back(network.neighbors[k], network.edgeWeights[k]);
    std::sort(row.begin(), row.end());
    int64_t k = network.firstNeighborIndices[v];
    for (const auto& e : row) {
      network.neighbors[k] = e.first;
      network.edgeWeights[k] = e.second;
      ++k;
    }
  }
}

// One iteration over all levels (the structure of LeidenAlgorithm.improveClusteringOneIteration of the package).
inline bool one_iteration(const Network& network, Clustering& clustering, double resolution, double beta,
                          RandomSource& random, int level) {
  const Clustering given = clustering;
  bool update = msa::community::fastLocalMoving(network, clustering, resolution, random);  // rule 2
  number_by_first_appearance(clustering);                                             // rule 3
  if (clustering.nClusters == network.nNodes) {
    if (level > 0) clustering = given;
    return update;
  }
  const auto nodesPerCluster = clustering.members();
  Clustering refinement(network.nNodes);
  refinement.nClusters = 0;
  std::vector<int> subnetworkNodes(network.nNodes);
  for (int i = 0; i < clustering.nClusters; ++i) {
    const Network subnetwork = network.createSubnetwork(clustering, i, nodesPerCluster[i], subnetworkNodes);
    Clustering clusteringSubnetwork = local_merging(subnetwork, resolution, beta, random);
    number_by_first_appearance(clusteringSubnetwork);
    for (int j = 0; j < subnetwork.nNodes; ++j)
      refinement.clusters[nodesPerCluster[i][j]] = refinement.nClusters + clusteringSubnetwork.clusters[j];
    refinement.nClusters += clusteringSubnetwork.nClusters;
  }
  Network reducedNetwork;
  Clustering clusteringReducedNetwork;
  if (refinement.nClusters < network.nNodes) {
    reducedNetwork = network.createReducedNetwork(refinement);
    clusteringReducedNetwork = Clustering(refinement.nClusters);
    clusteringReducedNetwork.nClusters = clustering.nClusters;
    for (int i = 0; i < network.nNodes; ++i) clusteringReducedNetwork.clusters[refinement.clusters[i]] = clustering.clusters[i];
    clustering.clusters = refinement.clusters;
    clustering.nClusters = refinement.nClusters;
  } else {
    reducedNetwork = network.createReducedNetwork(clustering);
    clusteringReducedNetwork = Clustering(reducedNetwork.nNodes);
  }
  sort_neighbours(reducedNetwork);  // rule 5
  update |= one_iteration(reducedNetwork, clusteringReducedNetwork, resolution, beta, random, level + 1);
  clustering.mergeClusters(clusteringReducedNetwork);
  return update;
}

// Rule 8. Returns the number of iterations run.
inline int improve_clustering(const Network& network, Clustering& clustering, double resolution, double beta,
                              int iterations, RandomSource& random) {
  int run = 0;
  for (;;) {
    const bool update = one_iteration(network, clustering, resolution, beta, random, 0);
    ++run;
    if (iterations > 0 ? run >= iterations : !update) break;
  }
  return run;
}

}  // namespace igraph10
}  // namespace msa
