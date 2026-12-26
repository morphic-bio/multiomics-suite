// Suite-owned exact Euclidean search. No knncolle implementation body used.
// Public API probes establish distance/index ranking and exclusion of the query.
// The balanced vantage-point tree changes only traversal; every returned
// distance is computed from the original rows, with input-index tie breaking.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>

namespace msa::exact_neighbors {

class Tree {
  struct Node {
    int item = -1, inner = -1, outer = -1;
    double radius = 0;
  };
  const double* values_;
  int dimensions_, root_;
  std::vector<Node> nodes_;

  double distance(int a, int b) const {
    const double* x = values_ + size_t(a) * dimensions_;
    const double* y = values_ + size_t(b) * dimensions_;
    double sum = 0;
    for (int j = 0; j < dimensions_; ++j) {
      const double delta = x[j] - y[j];
      sum += delta * delta;
    }
    return std::sqrt(sum);
  }
  int build(std::vector<int>& ids, size_t begin, size_t end) {
    if (begin == end) return -1;
    const int node = static_cast<int>(nodes_.size());
    const int vantage = ids[begin];
    nodes_.push_back({vantage, -1, -1, 0});
    if (++begin == end) return node;
    std::vector<std::pair<double, int>> ranked;
    ranked.reserve(end - begin);
    for (size_t i = begin; i < end; ++i)
      ranked.emplace_back(distance(vantage, ids[i]), ids[i]);
    const size_t middle = ranked.size() / 2;
    std::nth_element(ranked.begin(), ranked.begin() + middle, ranked.end());
    nodes_[node].radius = ranked[middle].first;
    for (size_t i = 0; i < ranked.size(); ++i) ids[begin + i] = ranked[i].second;
    // Release distance workspace before descending, so live temporary storage
    // is linear rather than retained at every level of the tree.
    std::vector<std::pair<double, int>>().swap(ranked);
    const int inner = build(ids, begin, begin + middle);
    const int outer = build(ids, begin + middle, end);
    nodes_[node].inner = inner;
    nodes_[node].outer = outer;
    return node;
  }
  using Queue = std::priority_queue<std::pair<double, int>>;
  void visit(int node, int query, size_t k, Queue& nearest) const {
    if (node < 0) return;
    const Node& current = nodes_[node];
    const double d = distance(current.item, query);
    if (current.item != query) {
      const std::pair<double, int> candidate(d, current.item);
      if (nearest.size() < k) nearest.push(candidate);
      else if (candidate < nearest.top()) { nearest.pop(); nearest.push(candidate); }
    }
    auto possible = [&](bool inner) {
      if (nearest.size() < k) return true;
      const double radius = nearest.top().first;
      if (!std::isfinite(d) || !std::isfinite(radius) || !std::isfinite(current.radius)) return true;
      // Conservative traversal slack avoids a false exclusion from rounded
      // Euclidean triangle bounds. It never alters a score or ranking and is
      // not a comparison tolerance for outputs.
      const long double slack = 64.L * std::numeric_limits<double>::epsilon() *
          dimensions_ * (static_cast<long double>(d) + radius + current.radius + 1);
      return inner ? static_cast<long double>(d) - radius <= current.radius + slack
                   : static_cast<long double>(d) + radius + slack >= current.radius;
    };
    if (d < current.radius) {
      if (possible(true)) visit(current.inner, query, k, nearest);
      if (possible(false)) visit(current.outer, query, k, nearest);
    } else {
      if (possible(false)) visit(current.outer, query, k, nearest);
      if (possible(true)) visit(current.inner, query, k, nearest);
    }
  }
 public:
  Tree(int cells, int dimensions, const double* values)
      : values_(values), dimensions_(dimensions), root_(-1) {
    std::vector<int> ids(cells);
    std::iota(ids.begin(), ids.end(), 0);
    nodes_.reserve(cells);
    root_ = build(ids, 0, ids.size());
  }
  std::vector<std::pair<int, double>> query(int cell, size_t k) const {
    Queue nearest;
    if (k) visit(root_, cell, k, nearest);
    std::vector<std::pair<int, double>> result(nearest.size());
    for (size_t i = result.size(); i; --i) {
      result[i - 1] = {nearest.top().second, nearest.top().first};
      nearest.pop();
    }
    return result;
  }
};

}  // namespace msa::exact_neighbors
