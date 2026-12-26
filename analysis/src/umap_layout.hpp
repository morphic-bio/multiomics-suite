// Suite-owned epoch storage and Euclidean layout optimization.
// Equations adapted from the permitted umap-learn implementation, BSD-3-Clause,
// Copyright (c) 2017, Leland McInnes. Licence: ../licenses/umap-learn-BSD-3-Clause.txt.
// Modified: own contiguous state, serial input-order traversal and MT19937-64
// draws, with arithmetic order measured through the existing public API.
// The later approved BSD-2-Clause umappp review also preserves the squared-
// distance floor; its notice is analysis/licenses/umappp-BSD-2-Clause.txt.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <utility>
#include <vector>

namespace msa::layout {
using Neighbors = std::vector<std::vector<std::pair<int, double>>>;

struct Epochs {
  int total_epochs = 0;
  int current_epoch = 0;
  double negative_sample_rate = 5;
  std::vector<std::size_t> cumulative_num_edges;
  std::vector<int> edge_targets;
  std::vector<double> epochs_per_sample;
  std::vector<double> epoch_of_next_sample;
  std::vector<double> epoch_of_next_negative_sample;
};

inline Epochs make_epochs(const Neighbors& neighbors, int epochs, double negative_rate) {
  Epochs out;
  out.total_epochs = epochs;
  out.negative_sample_rate = negative_rate;
  out.cumulative_num_edges.resize(neighbors.size() + 1);
  double maximum = 0;
  for (const auto& row : neighbors)
    for (const auto& edge : row) maximum = std::max(maximum, edge.second);
  for (std::size_t i = 0; i < neighbors.size(); ++i) {
    for (const auto& edge : neighbors[i]) {
      if (edge.second >= maximum / epochs) {
        out.edge_targets.push_back(edge.first);
        const double period = maximum / edge.second;
        out.epochs_per_sample.push_back(period);
        out.epoch_of_next_sample.push_back(period);
        out.epoch_of_next_negative_sample.push_back(period / negative_rate);
      }
    }
    out.cumulative_num_edges[i + 1] = out.edge_targets.size();
  }
  return out;
}

inline double clip(double value) { return std::max(-4., std::min(4., value)); }

inline double squared_distance(const double* left, const double* right, std::size_t dimensions) {
  double total = 0;
  for (std::size_t d = 0; d < dimensions; ++d) {
    const double delta = left[d] - right[d];
    total += delta * delta;
  }
  return std::max(std::numeric_limits<double>::epsilon(), total);
}

inline void optimize(std::size_t dimensions, double* embedding, Epochs& state,
                     double a, double b, double gamma, double initial_rate,
                     std::mt19937_64& rng, int epoch_limit) {
  const std::size_t vertices = state.cumulative_num_edges.size() - 1;
  for (; state.current_epoch < epoch_limit; ++state.current_epoch) {
    const int epoch = state.current_epoch;
    const double alpha = initial_rate * (1. - static_cast<double>(epoch) / state.total_epochs);
    std::size_t edge = 0;
    for (std::size_t source = 0; source < vertices; ++source) {
      double* current = embedding + source * dimensions;
      for (; edge < state.cumulative_num_edges[source + 1]; ++edge) {
        if (state.epoch_of_next_sample[edge] > epoch) continue;
        double* other = embedding + static_cast<std::size_t>(state.edge_targets[edge]) * dimensions;
        const double distance = squared_distance(current, other, dimensions);
        double coefficient = 0;
        if (distance > 0) {
          const double power = std::pow(distance, b);
          coefficient = (-2. * a * b * power) / (distance * (a * power + 1.));
        }
        for (std::size_t d = 0; d < dimensions; ++d) {
          const double gradient = clip(coefficient * (current[d] - other[d]));
          const double update = gradient * alpha;
          current[d] += update;
          other[d] -= update;
        }
        state.epoch_of_next_sample[edge] += state.epochs_per_sample[edge];
        const double negative_period = state.epochs_per_sample[edge] / state.negative_sample_rate;
        const int negatives = static_cast<int>((epoch - state.epoch_of_next_negative_sample[edge]) /
                                               negative_period);
        for (int draw = 0; draw < negatives; ++draw) {
          const std::size_t target = rng() % vertices;
          other = embedding + target * dimensions;
          const double negative_distance = squared_distance(current, other, dimensions);
          if (negative_distance == 0 && source == target) continue;
          double repulsion = 0;
          if (negative_distance > 0)
            repulsion = (2. * gamma * b) /
                        ((.001 + negative_distance) * (a * std::pow(negative_distance, b) + 1.));
          for (std::size_t d = 0; d < dimensions; ++d) {
            const double gradient = repulsion > 0 ? clip(repulsion * (current[d] - other[d])) : 0.;
            current[d] += gradient * alpha;
          }
        }
        state.epoch_of_next_negative_sample[edge] += negatives * negative_period;
      }
    }
  }
}
}  // namespace msa::layout
