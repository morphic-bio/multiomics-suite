// The Leiden algorithm of the networkanalysis package (Centre for Science and Technology Studies, Leiden
// University; https://github.com/CWTSLeiden/networkanalysis, release 1.3.0, MIT licence), translated from Java to
// C++. The translation keeps the structure of the Java classes Network, Clustering, FastLocalMovingAlgorithm,
// LocalMergingAlgorithm and LeidenAlgorithm, the order in which random numbers are drawn and the way each draw is
// used. Only what the clustering of a symmetric graph with the Constant Potts Model on weighted vertices needs is
// translated (modularity with a resolution is that model with vertex weights equal to the degrees and the
// resolution divided by the total vertex weight).
//
// Copyright (c) 2018 Centre for Science and Technology Studies (CWTS), Leiden University (original Java code).
// Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
// documentation files (the "Software"), to deal in the Software without restriction, including without limitation
// the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and
// to permit persons to whom the Software is furnished to do so, subject to the following conditions: The above
// copyright notice and this permission notice shall be included in all copies or substantial portions of the
// Software. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT
// LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT
// SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
// OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
// DEALINGS IN THE SOFTWARE.
//
// Suite-owned graph storage and Java-SE-compatible random source. Derived
// algorithm attribution is retained above and in the accompanying provenance.
#pragma once
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>
namespace msa::community {
// The random numbers the algorithm draws. The Java program uses java.util.Random for all three.
class RandomSource {
 public:
  virtual ~RandomSource() = default;
  virtual int nextInt(int bound) = 0;  // uniform integer in [0, bound)
  virtual double nextDouble() = 0;     // uniform in [0, 1)
  // nl.cwts.util.Arrays.permuteRandomly: every position is swapped with a position drawn from all positions.
  virtual void permuteRandomly(std::vector<int>& elements) {
    const int n = static_cast<int>(elements.size());
    for (int i = 0; i < n; ++i) {
      const int j = nextInt(n);
      std::swap(elements[i], elements[j]);
    }
  }
  std::vector<int> generateRandomPermutation(int nElements) {
    std::vector<int> permutation(nElements);
    for (int i = 0; i < nElements; ++i) permutation[i] = i;
    permuteRandomly(permutation);
    return permutation;
  }
};

// java.util.Random as the Java SE API documentation specifies it (48-bit linear congruential generator).
class JavaRandom : public RandomSource {
 public:
  explicit JavaRandom(int64_t seed) : seed_((static_cast<uint64_t>(seed) ^ 0x5DEECE66DULL) & kMask) {}
  int nextInt(int bound) override {
    int r = next(31);
    const int m = bound - 1;
    if ((bound & m) == 0) {
      r = static_cast<int>((static_cast<int64_t>(bound) * static_cast<int64_t>(r)) >> 31);
    } else {
      // for (int u = r; u - (r = u % bound) + m < 0; u = next(31));  with 32-bit wrap-around
      int u = r;
      for (;;) {
        r = u % bound;
        const int32_t t = static_cast<int32_t>(static_cast<uint32_t>(u) - static_cast<uint32_t>(r) + static_cast<uint32_t>(m));
        if (t >= 0) break;
        u = next(31);
      }
    }
    return r;
  }
  double nextDouble() override {
    const int64_t a = next(26);
    const int64_t b = next(27);
    return static_cast<double>((a << 27) + b) * 0x1.0p-53;
  }

 private:
  static constexpr uint64_t kMask = (1ULL << 48) - 1;
  int next(int bits) {
    seed_ = (seed_ * 0x5DEECE66DULL + 0xBULL) & kMask;
    return static_cast<int>(static_cast<int64_t>(seed_ >> (48 - bits)));
  }
  uint64_t seed_;
};

// nl.cwts.util.FastMath.fastExp
inline double fastExp(double exponent) {
  if (exponent < -256.0) return 0;
  exponent = 1.0 + exponent / 256.0;
  exponent *= exponent;
  exponent *= exponent;
  exponent *= exponent;
  exponent *= exponent;
  exponent *= exponent;
  exponent *= exponent;
  exponent *= exponent;
  exponent *= exponent;
  return exponent;
}

// Suite graph and partition storage. Membership is grouped in one flat buffer,
// in increasing input-vertex order, rather than allocating one vector per cluster.
struct ClusterMembers {
  struct Range {
    const std::vector<int>* nodes;
    size_t first, count;
    size_t size() const { return count; }
    int operator[](size_t i) const { return (*nodes)[first + i]; }
    auto begin() const { return nodes->begin() + first; }
    auto end() const { return nodes->begin() + first + count; }
  };
  std::vector<size_t> offsets;
  std::vector<int> nodes;
  ClusterMembers(const std::vector<int>& labels, int groups) : offsets(groups + 1, 0), nodes(labels.size()) {
    for (int group : labels) ++offsets[group + 1];
    for (int group = 0; group < groups; ++group) offsets[group + 1] += offsets[group];
    auto next = offsets;
    for (size_t vertex = 0; vertex < labels.size(); ++vertex) nodes[next[labels[vertex]]++] = static_cast<int>(vertex);
  }
  Range operator[](size_t group) const { return {&nodes, offsets[group], offsets[group + 1] - offsets[group]}; }
};

struct Clustering {
  int nNodes = 0, nClusters = 0;
  std::vector<int> clusters;
  Clustering() = default;
  explicit Clustering(int n) : nNodes(n), nClusters(n), clusters(n) {
    for (int vertex = 0; vertex < n; ++vertex) clusters[vertex] = vertex;
  }
  ClusterMembers members() const { return ClusterMembers(clusters, nClusters); }
  void removeEmptyClusters() {
    std::vector<int> remap(nClusters, -1);
    for (int group : clusters) remap[group] = 0;
    int next = 0;
    for (int& group : remap) if (group == 0) group = next++;
    for (int& group : clusters) group = remap[group];
    nClusters = next;
  }
  void mergeClusters(const Clustering& parent) {
    for (int& group : clusters) group = parent.clusters[group];
    nClusters = parent.nClusters;
  }
};

struct Network {
  int nNodes = 0;
  int64_t nEdges = 0;
  std::vector<double> nodeWeights;
  std::vector<int64_t> firstNeighborIndices;
  std::vector<int> neighbors;
  std::vector<double> edgeWeights;
  double totalEdgeWeightSelfLinks = 0;

  double getTotalNodeWeight() const {
    double total = 0;
    for (double weight : nodeWeights) total += weight;
    return total;
  }
  std::vector<double> getTotalEdgeWeightPerNode() const {
    std::vector<double> totals(nNodes, 0.0);
    for (int vertex = 0; vertex < nNodes; ++vertex)
      for (int64_t edge = firstNeighborIndices[vertex]; edge < firstNeighborIndices[vertex + 1]; ++edge)
        totals[vertex] += edgeWeights[edge];
    return totals;
  }
  Network createSubnetwork(const Clustering& partition, int group, ClusterMembers::Range vertices,
                          std::vector<int>& remap) const {
    Network result;
    result.nNodes = static_cast<int>(vertices.size());
    result.nodeWeights.resize(vertices.size());
    result.firstNeighborIndices.assign(vertices.size() + 1, 0);
    for (int local = 0; local < result.nNodes; ++local) remap[vertices[local]] = local;
    for (int local = 0; local < result.nNodes; ++local) {
      const int vertex = vertices[local];
      result.nodeWeights[local] = nodeWeights[vertex];
      // The historical singleton fast path excludes its self-links. Keep it.
      if (result.nNodes != 1)
        for (int64_t edge = firstNeighborIndices[vertex]; edge < firstNeighborIndices[vertex + 1]; ++edge) {
          const int other = neighbors[edge];
          if (partition.clusters[other] != group) continue;
          result.neighbors.push_back(remap[other]);
          result.edgeWeights.push_back(edgeWeights[edge]);
        }
      result.firstNeighborIndices[local + 1] = static_cast<int64_t>(result.neighbors.size());
    }
    result.nEdges = static_cast<int64_t>(result.neighbors.size());
    return result;
  }
  Network createReducedNetwork(const Clustering& partition) const {
    Network result;
    result.nNodes = partition.nClusters;
    result.nodeWeights.assign(result.nNodes, 0.0);
    result.firstNeighborIndices.assign(static_cast<size_t>(result.nNodes) + 1, 0);
    result.totalEdgeWeightSelfLinks = totalEdgeWeightSelfLinks;
    const auto grouped = partition.members();
    std::vector<double> accumulated(result.nNodes, 0.0);
    std::vector<int> encountered;
    encountered.reserve(result.nNodes);
    for (int group = 0; group < result.nNodes; ++group) {
      encountered.clear();
      for (int vertex : grouped[group]) {
        result.nodeWeights[group] += nodeWeights[vertex];
        for (int64_t edge = firstNeighborIndices[vertex]; edge < firstNeighborIndices[vertex + 1]; ++edge) {
          const int other = partition.clusters[neighbors[edge]];
          if (other == group) {
            result.totalEdgeWeightSelfLinks += edgeWeights[edge];
          } else {
            // Positive input weights make zero an unambiguous first encounter.
            if (accumulated[other] == 0) encountered.push_back(other);
            accumulated[other] += edgeWeights[edge];
          }
        }
      }
      for (int other : encountered) {
        result.neighbors.push_back(other);
        result.edgeWeights.push_back(accumulated[other]);
        accumulated[other] = 0;
      }
      result.firstNeighborIndices[group + 1] = static_cast<int64_t>(result.neighbors.size());
    }
    result.nEdges = static_cast<int64_t>(result.neighbors.size());
    return result;
  }
};

}  // namespace msa::community
