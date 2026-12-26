// Derived from Seurat 5.3.0's MIT ModularityOptimizer, revision 9938d61.
// Original notice: licenses/removed-seurat-modularity-5.3.0/LICENSE.
// The suite owns the graph/partition storage and the narrow annotation API.
// Candidate, vertex, draw and floating-point operation order are retained.
#include "msa/seurat_louvain.hpp"
#include "msa/common.hpp"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

namespace msa {
namespace {
class AnnotationRandom {
 public:
  explicit AnnotationRandom(uint64_t seed) : state_((seed ^ 0x5DEECE66DULL) & mask_) {}
  int integer(int bound) {
    if (bound <= 0) fail("annotation random bound must be positive");
    int bits = next();
    if ((bound & -bound) == bound) return static_cast<int>((uint64_t(bound) * bits) >> 31);
    for (;;) {
      const int value = bits % bound;
      const uint32_t wrapped = static_cast<uint32_t>(bits) - static_cast<uint32_t>(value) + static_cast<uint32_t>(bound - 1);
      if (static_cast<int32_t>(wrapped) >= 0) return value;
      bits = next();
    }
  }
 private:
  int next() { state_ = (state_ * 0x5DEECE66DULL + 11) & mask_; return static_cast<int>(state_ >> 17); }
  static constexpr uint64_t mask_ = (1ULL << 48) - 1;
  uint64_t state_;
};
struct AnnotationGraph {
  int nodes = 0;
  std::vector<int> offsets, adjacent;
  std::vector<double> weight, degree;
  double self = 0;
  double half_edge_weight() const { return std::accumulate(weight.begin(), weight.end(), 0.0) / 2.0; }
};
struct AnnotationPartition {
  std::vector<int> labels;
  int groups;
  explicit AnnotationPartition(int nodes) : labels(nodes), groups(nodes) { std::iota(labels.begin(), labels.end(), 0); }
};
AnnotationGraph make_graph(int nodes, const std::vector<int>& first, const std::vector<int>& second,
                           const std::vector<double>& weights) {
  AnnotationGraph graph;
  graph.nodes = nodes;
  graph.offsets.assign(static_cast<size_t>(nodes) + 1, 0);
  for (size_t edge = 0; edge < first.size(); ++edge) if (first[edge] < second[edge]) {
    ++graph.offsets[first[edge] + 1];
    ++graph.offsets[second[edge] + 1];
  }
  for (int node = 0; node < nodes; ++node) graph.offsets[node + 1] += graph.offsets[node];
  graph.adjacent.resize(graph.offsets.back());
  graph.weight.resize(graph.adjacent.size());
  auto next = graph.offsets;
  for (size_t edge = 0; edge < first.size(); ++edge) if (first[edge] < second[edge]) {
    const int a = first[edge], b = second[edge];
    int at = next[a]++;
    graph.adjacent[at] = b; graph.weight[at] = weights[edge];
    at = next[b]++;
    graph.adjacent[at] = a; graph.weight[at] = weights[edge];
  }
  graph.degree.assign(nodes, 0.0);
  for (int node = 0; node < nodes; ++node)
    graph.degree[node] = std::accumulate(graph.weight.begin() + graph.offsets[node], graph.weight.begin() + graph.offsets[node + 1], 0.0);
  return graph;
}
AnnotationGraph reduce_graph(const AnnotationGraph& graph, const AnnotationPartition& partition) {
  AnnotationGraph result;
  result.nodes = partition.groups;
  result.degree.assign(result.nodes, 0.0);
  result.offsets.assign(static_cast<size_t>(result.nodes) + 1, 0);
  result.self = graph.self;
  // Stable flat grouping, preserving the original vertex order within a group.
  std::vector<int> offsets(static_cast<size_t>(result.nodes) + 1, 0), vertices(graph.nodes);
  for (int group : partition.labels) ++offsets[group + 1];
  for (int group = 0; group < result.nodes; ++group) offsets[group + 1] += offsets[group];
  auto next = offsets;
  for (int vertex = 0; vertex < graph.nodes; ++vertex) vertices[next[partition.labels[vertex]]++] = vertex;
  std::vector<double> accumulated(result.nodes, 0.0);
  std::vector<int> encountered;
  encountered.reserve(result.nodes);
  for (int group = 0; group < result.nodes; ++group) {
    encountered.clear();
    for (int at = offsets[group]; at < offsets[group + 1]; ++at) {
      const int vertex = vertices[at];
      result.degree[group] += graph.degree[vertex];
      for (int edge = graph.offsets[vertex]; edge < graph.offsets[vertex + 1]; ++edge) {
        const int other = partition.labels[graph.adjacent[edge]];
        if (other == group) result.self += graph.weight[edge];
        else {
          if (accumulated[other] == 0) encountered.push_back(other);
          accumulated[other] += graph.weight[edge];
        }
      }
    }
    for (int other : encountered) {
      result.adjacent.push_back(other);
      result.weight.push_back(accumulated[other]);
      accumulated[other] = 0;
    }
    result.offsets[group + 1] = static_cast<int>(result.adjacent.size());
  }
  return result;
}
bool move_vertices(const AnnotationGraph& graph, AnnotationPartition& partition,
                   double resolution, AnnotationRandom& random) {
  if (graph.nodes == 1) return false;
  bool update = false;
  std::vector<double> group_weight(graph.nodes, 0.0), edge_weight(graph.nodes, 0.0);
  std::vector<int> counts(graph.nodes, 0), unused(graph.nodes), candidates(graph.nodes);
  for (int node = 0; node < graph.nodes; ++node) {
    group_weight[partition.labels[node]] += graph.degree[node];
    ++counts[partition.labels[node]];
  }
  int unused_count = 0;
  for (int group = 0; group < graph.nodes; ++group) if (counts[group] == 0) unused[unused_count++] = group;
  std::vector<int> order(graph.nodes);
  std::iota(order.begin(), order.end(), 0);
  for (int node = 0; node < graph.nodes; ++node) std::swap(order[node], order[random.integer(graph.nodes)]);
  int stable = 0, position = 0;
  do {
    const int node = order[position];
    int candidate_count = 0;
    for (int edge = graph.offsets[node]; edge < graph.offsets[node + 1]; ++edge) {
      const int group = partition.labels[graph.adjacent[edge]];
      if (edge_weight[group] == 0) candidates[candidate_count++] = group;
      edge_weight[group] += graph.weight[edge];
    }
    const int previous = partition.labels[node];
    group_weight[previous] -= graph.degree[node];
    if (--counts[previous] == 0) unused[unused_count++] = previous;
    int best = -1;
    double best_gain = 0;
    for (int at = 0; at < candidate_count; ++at) {
      const int group = candidates[at];
      const double gain = edge_weight[group] - graph.degree[node] * group_weight[group] * resolution;
      if (gain > best_gain || (gain == best_gain && group < best)) { best = group; best_gain = gain; }
      edge_weight[group] = 0;
    }
    if (best_gain == 0) best = unused[--unused_count];
    group_weight[best] += graph.degree[node];
    ++counts[best];
    if (best == previous) ++stable;
    else { partition.labels[node] = best; stable = 1; update = true; }
    position = position < graph.nodes - 1 ? position + 1 : 0;
  } while (stable < graph.nodes);
  std::vector<int> remap(graph.nodes);
  partition.groups = 0;
  for (int group = 0; group < graph.nodes; ++group) if (counts[group] > 0) remap[group] = partition.groups++;
  for (int& group : partition.labels) group = remap[group];
  return update;
}
bool improve(const AnnotationGraph& graph, AnnotationPartition& partition,
             double resolution, AnnotationRandom& random) {
  if (graph.nodes == 1) return false;
  bool updated = move_vertices(graph, partition, resolution, random);
  if (partition.groups < graph.nodes) {
    const auto reduced = reduce_graph(graph, partition);
    AnnotationPartition parent(reduced.nodes);
    if (improve(reduced, parent, resolution, random)) {
      updated = true;
      for (int& group : partition.labels) group = parent.labels[group];
      partition.groups = parent.groups;
    }
  }
  return updated;
}
double quality(const AnnotationGraph& graph, const AnnotationPartition& partition, double resolution) {
  double result = 0;
  for (int vertex = 0; vertex < graph.nodes; ++vertex)
    for (int edge = graph.offsets[vertex]; edge < graph.offsets[vertex + 1]; ++edge)
      if (partition.labels[graph.adjacent[edge]] == partition.labels[vertex]) result += graph.weight[edge];
  result += graph.self;
  std::vector<double> weights(partition.groups, 0.0);
  for (int vertex = 0; vertex < graph.nodes; ++vertex) weights[partition.labels[vertex]] += graph.degree[vertex];
  for (double weight : weights) result -= weight * weight * resolution;
  result /= 2 * graph.half_edge_weight() + graph.self;
  return result;
}
}  // namespace
SeuratLouvainResult seurat_louvain_edges(int nodes, const std::vector<int>& first,
    const std::vector<int>& second, const std::vector<double>& weights,
    double resolution, uint64_t seed, int starts, int iterations) {
  if (nodes <= 0 || first.empty() || first.size() != second.size() || first.size() != weights.size() || starts < 1 || iterations < 1)
    fail("invalid annotation graph or iteration budget");
  const auto graph = make_graph(nodes, first, second, weights);
  const double scaled = resolution / (2 * graph.half_edge_weight() + graph.self);
  AnnotationRandom random(seed);
  AnnotationPartition best(nodes);
  double best_quality = -std::numeric_limits<double>::infinity();
  for (int start = 0; start < starts; ++start) {
    AnnotationPartition current(nodes);
    for (int iteration = 0; iteration < iterations; ++iteration) if (!improve(graph, current, scaled, random)) break;
    const double value = quality(graph, current, scaled);
    if (value > best_quality) { best_quality = value; best = std::move(current); }
  }
  std::vector<int> count(best.groups, 0), order(best.groups), remap(best.groups);
  for (int group : best.labels) ++count[group];
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return count[a] > count[b]; });
  for (int group = 0; group < best.groups; ++group) remap[order[group]] = group;
  SeuratLouvainResult result;
  result.quality = best_quality;
  result.labels.reserve(nodes);
  for (int group : best.labels) result.labels.push_back(remap[group]);
  return result;
}
}  // namespace msa
