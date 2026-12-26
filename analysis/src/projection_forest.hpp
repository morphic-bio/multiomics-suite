// Single-precision Euclidean projection forest for the suite's ordered cell queries.
// Derived from Spotify Annoy v1.17.3 (75429e5), Copyright (c) 2013 Spotify AB.
// Apache-2.0; original licence and source notice: licenses/removed-annoy-1.17.3/.
// Modified: own graph storage and narrow in-memory API; no mmap, serialization,
// alternative metrics, build policies, platform layer or templated public index.
// Draw order, split arithmetic, node numbering and query tie order are retained.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <queue>
#include <utility>
#include <vector>

namespace msa {
namespace projection_forest {

class Draws {
  uint64_t x_ = 1234567890987654321ULL, y_ = 362436362436362436ULL;
  uint64_t z_ = 1066149217761810ULL, c_ = 123456123456123456ULL;
 public:
  uint64_t next() {
    z_ = 6906969069ULL * z_ + 1234567;
    y_ ^= y_ << 13;
    y_ ^= y_ >> 17;
    y_ ^= y_ << 43;
    const uint64_t t = (x_ << 58) + c_;
    c_ = x_ >> 6;
    x_ += t;
    c_ += x_ < t;
    return x_ + y_ + z_;
  }
  int flip() { return next() & 1; }
  size_t index(size_t n) { return next() % n; }
};

class Forest {
  struct Node {
    int32_t count = 1;
    int32_t child[2] = {0, 0};
    size_t leaf_begin = 0;
    float offset = 0;
  };
  int32_t cells_;
  int dimensions_, leaf_capacity_;
  std::vector<float> points_, planes_;
  std::vector<Node> nodes_;
  std::vector<int32_t> leaves_, roots_;
  Draws draws_;

  const float* point(int32_t i) const { return points_.data() + size_t(i) * dimensions_; }
  static float squared_distance(const float* a, const float* b, int dimensions) {
    float sum = 0;
    for (int j = 0; j < dimensions; ++j) {
      const float difference = a[j] - b[j];
      sum += difference * difference;
    }
    return sum;
  }
  static float dot(const float* a, const float* b, int dimensions) {
    float sum = 0;
    for (int j = 0; j < dimensions; ++j) sum += a[j] * b[j];
    return sum;
  }
  static double imbalance(const std::vector<int32_t>& a, const std::vector<int32_t>& b) {
    const double left = static_cast<float>(a.size());
    const double right = static_cast<float>(b.size());
    const float fraction = left / (left + right + 1e-9);
    return std::max(fraction, 1 - fraction);
  }
  float split(const std::vector<int32_t>& ids, std::vector<float>& plane) {
    const size_t i = draws_.index(ids.size());
    size_t j = draws_.index(ids.size() - 1);
    j += j >= i;
    std::vector<float> first(point(ids[i]), point(ids[i]) + dimensions_);
    std::vector<float> second(point(ids[j]), point(ids[j]) + dimensions_);
    int first_count = 1, second_count = 1;
    for (int iteration = 0; iteration < 200; ++iteration) {
      const float* x = point(ids[draws_.index(ids.size())]);
      const float d_first = first_count * squared_distance(first.data(), x, dimensions_);
      const float d_second = second_count * squared_distance(second.data(), x, dimensions_);
      if (d_first < d_second) {
        for (int d = 0; d < dimensions_; ++d)
          first[d] = (first[d] * first_count + x[d] / float(1)) / (first_count + 1);
        ++first_count;
      } else if (d_second < d_first) {
        for (int d = 0; d < dimensions_; ++d)
          second[d] = (second[d] * second_count + x[d] / float(1)) / (second_count + 1);
        ++second_count;
      }
    }
    for (int d = 0; d < dimensions_; ++d) plane[d] = first[d] - second[d];
    const float norm = std::sqrt(dot(plane.data(), plane.data(), dimensions_));
    if (norm > 0)
      for (float& value : plane) value /= norm;
    float offset = 0;
    for (int d = 0; d < dimensions_; ++d)
      offset += -plane[d] * (first[d] + second[d]) / 2;
    return offset;
  }
  int32_t append(const Node& node, const std::vector<float>& plane) {
    const int32_t id = static_cast<int32_t>(nodes_.size());
    nodes_.push_back(node);
    planes_.insert(planes_.end(), plane.begin(), plane.end());
    return id;
  }
  int32_t make_tree(const std::vector<int32_t>& ids, bool root) {
    if (ids.size() == 1 && !root) return ids[0];
    Node node;
    node.count = root ? cells_ : static_cast<int32_t>(ids.size());
    std::vector<float> plane(dimensions_, 0);
    if (ids.size() <= size_t(leaf_capacity_) &&
        (!root || cells_ <= leaf_capacity_ || ids.size() == 1)) {
      node.leaf_begin = leaves_.size();
      leaves_.insert(leaves_.end(), ids.begin(), ids.end());
      return append(node, plane);
    }
    std::vector<int32_t> children[2];
    for (int attempt = 0; attempt < 3; ++attempt) {
      children[0].clear(); children[1].clear();
      node.offset = split(ids, plane);
      for (int32_t id : ids) {
        const float margin = node.offset + dot(plane.data(), point(id), dimensions_);
        const bool side = margin != 0 ? margin > 0 : bool(draws_.flip());
        children[side].push_back(id);
      }
      if (imbalance(children[0], children[1]) < 0.95) break;
    }
    while (imbalance(children[0], children[1]) > 0.99) {
      children[0].clear(); children[1].clear();
      std::fill(plane.begin(), plane.end(), 0);
      for (int32_t id : ids) children[draws_.flip()].push_back(id);
    }
    const int flip = children[0].size() > children[1].size();
    for (int side = 0; side < 2; ++side) {
      const int child = side ^ flip;
      node.child[child] = make_tree(children[child], false);
    }
    return append(node, plane);
  }

 public:
  Forest(int32_t cells, int dimensions, const double* values, int trees)
      : cells_(cells), dimensions_(dimensions), leaf_capacity_(dimensions + 2),
        points_(size_t(cells) * dimensions), planes_(size_t(cells) * dimensions),
        nodes_(cells) {
    for (size_t i = 0; i < points_.size(); ++i) points_[i] = static_cast<float>(values[i]);
    std::vector<int32_t> ids(cells);
    std::iota(ids.begin(), ids.end(), 0);
    for (int tree = 0; tree < trees; ++tree) roots_.push_back(make_tree(ids, true));
  }
  void query(const float* values, size_t k, int search_k,
             std::vector<int32_t>& items, std::vector<float>& distances) const {
    std::priority_queue<std::pair<float, int32_t>> queue;
    for (int32_t root : roots_)
      queue.emplace(std::numeric_limits<float>::infinity(), root);
    std::vector<int32_t> candidates;
    while (candidates.size() < size_t(search_k) && !queue.empty()) {
      const auto current = queue.top();
      queue.pop();
      const int32_t id = current.second;
      const Node& node = nodes_[id];
      if (node.count == 1 && id < cells_) candidates.push_back(id);
      else if (node.count <= leaf_capacity_) {
        const auto begin = leaves_.begin() + node.leaf_begin;
        candidates.insert(candidates.end(), begin, begin + node.count);
      } else {
        const float margin = node.offset + dot(planes_.data() + size_t(id) * dimensions_, values, dimensions_);
        queue.emplace(std::min(current.first, margin), node.child[1]);
        queue.emplace(std::min(current.first, -margin), node.child[0]);
      }
    }
    std::sort(candidates.begin(), candidates.end());
    std::vector<std::pair<float, int32_t>> ranked;
    int32_t previous = -1;
    for (int32_t id : candidates) {
      if (id == previous) continue;
      previous = id;
      ranked.emplace_back(squared_distance(values, point(id), dimensions_), id);
    }
    const size_t count = std::min(k, ranked.size());
    std::partial_sort(ranked.begin(), ranked.begin() + count, ranked.end());
    for (size_t i = 0; i < count; ++i) {
      items.push_back(ranked[i].second);
      distances.push_back(std::sqrt(std::max(ranked[i].first, float(0))));
    }
  }
};

}  // namespace projection_forest
}  // namespace msa
