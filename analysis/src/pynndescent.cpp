// pynndescent 0.6.0's nearest-neighbour descent as scanpy's neighbors() runs it, for the same seed.
// See include/msa/pynndescent.hpp. Compiled without fused multiply-add of its own
// (analysis/CMakeLists.txt): every fused operation below is an explicit std::fma, placed where
// the package's machine code has one.
#include "msa/pynndescent.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "msa/common.hpp"
#include "msa/numpy_random.hpp"

namespace msa {

// ---------------------------------------------------------------------------
// The two single-precision kernels in the order of numba's machine code (AVX2 + FMA): blocks of
// 32 values go to four accumulators of eight lanes, which are added as (a0 + a1) + (a2 + a3) and
// then lane j + lane j+4, (s0 + s2) + (s1 + s3); what is left goes four values at a time to one
// accumulator of four lanes whose first lane starts from the sum so far, added as
// (z0 + z2) + (z1 + z3); the last one to three values are added one by one. Fewer than four
// values: one by one.
namespace {
inline float fuse(float a, float b, float c) { return std::fma(a, b, c); }

inline float reduce8(const float acc[4][8]) {
  float half[4];
  for (int j = 0; j < 4; ++j) {
    const float low = (acc[1][j] + acc[0][j]) + (acc[3][j] + acc[2][j]);
    const float high = (acc[1][j + 4] + acc[0][j + 4]) + (acc[3][j + 4] + acc[2][j + 4]);
    half[j] = high + low;
  }
  return (half[2] + half[0]) + (half[3] + half[1]);
}
}  // namespace

float pynndescent_squared_euclidean(const float* a, const float* b, int64_t dim) {
  if (dim <= 0) return 0.0f;
  float r = 0.0f;
  int64_t i = 0;
  if (dim >= 4 && dim <= 65536) {
    bool four_wide = true;
    if (dim >= 32) {
      float acc[4][8] = {};
      const int64_t main_end = dim & ~int64_t{31};
      for (; i < main_end; i += 32)
        for (int k = 0; k < 4; ++k)
          for (int l = 0; l < 8; ++l) {
            const float diff = a[i + 8 * k + l] - b[i + 8 * k + l];
            acc[k][l] = fuse(diff, diff, acc[k][l]);
          }
      r = reduce8(acc);
      if (i == dim) return r;
      four_wide = (dim & 28) != 0;
    }
    if (four_wide) {
      float z[4] = {r, 0.0f, 0.0f, 0.0f};
      const int64_t four_end = dim & ~int64_t{3};
      for (; i < four_end; i += 4)
        for (int l = 0; l < 4; ++l) {
          const float diff = a[i + l] - b[i + l];
          z[l] = fuse(diff, diff, z[l]);
        }
      r = (z[2] + z[0]) + (z[3] + z[1]);
      if (i == dim) return r;
    }
  }
  for (; i < dim; ++i) {
    const float diff = a[i] - b[i];
    r = fuse(diff, diff, r);
  }
  return r;
}

float pynndescent_margin(const float* hyperplane, const float* row, float offset, int64_t dim) {
  float r = offset;
  int64_t i = 0;
  if (dim >= 4) {
    bool four_wide = true;
    if (dim >= 32) {
      float acc[4][8] = {};
      acc[0][0] = offset;
      const int64_t main_end = dim & ~int64_t{31};
      for (; i < main_end; i += 32)
        for (int k = 0; k < 4; ++k)
          for (int l = 0; l < 8; ++l) acc[k][l] = fuse(row[i + 8 * k + l], hyperplane[i + 8 * k + l], acc[k][l]);
      r = reduce8(acc);
      if (i == dim) return r;
      four_wide = (dim & 28) != 0;
    }
    if (four_wide) {
      float z[4] = {r, 0.0f, 0.0f, 0.0f};
      const int64_t four_end = dim & ~int64_t{3};
      for (; i < four_end; i += 4)
        for (int l = 0; l < 4; ++l) z[l] = fuse(row[i + l], hyperplane[i + l], z[l]);
      r = (z[2] + z[0]) + (z[3] + z[1]);
      if (i == dim) return r;
    }
  }
  for (; i < dim; ++i) r = fuse(row[i], hyperplane[i], r);
  return r;
}

// ---------------------------------------------------------------------------
namespace {
inline int64_t python_mod(int64_t a, int64_t n) {
  const int64_t m = a % n;
  return m < 0 ? m + n : m;
}

// pynndescent's heap pushes: a max-heap on the priority in arrays of fixed size; a push replaces
// the root when the new priority is smaller and the item is not in the heap yet.
template <bool Flagged>
inline int heap_push(float* priorities, int32_t* indices, uint8_t* flags, int size, float p, int32_t item, uint8_t flag) {
  if (p >= priorities[0]) return 0;
  for (int i = 0; i < size; ++i)
    if (item == indices[i]) return 0;
  int i = 0;
  for (;;) {
    const int ic1 = 2 * i + 1;
    const int ic2 = ic1 + 1;
    int i_swap;
    if (ic1 >= size) {
      break;
    } else if (ic2 >= size) {
      if (priorities[ic1] > p) {
        i_swap = ic1;
      } else {
        break;
      }
    } else if (priorities[ic1] >= priorities[ic2]) {
      if (p < priorities[ic1]) {
        i_swap = ic1;
      } else {
        break;
      }
    } else {
      if (p < priorities[ic2]) {
        i_swap = ic2;
      } else {
        break;
      }
    }
    priorities[i] = priorities[i_swap];
    indices[i] = indices[i_swap];
    if (Flagged) flags[i] = flags[i_swap];
    i = i_swap;
  }
  priorities[i] = p;
  indices[i] = item;
  if (Flagged) flags[i] = flag;
  return 1;
}

struct Update {
  int32_t p, q;
  float d;
};

struct Forest {
  const float* data;
  int64_t n;
  int dim;
  int leaf_size;
  std::vector<std::vector<int32_t>> leaves;  // of the tree being built
  std::vector<float> hyperplane;
  std::vector<int8_t> side;

  void split(const std::vector<int32_t>& indices, TauRandState& rng, std::vector<int32_t>& left_out,
             std::vector<int32_t>& right_out) {
    const int64_t count = static_cast<int64_t>(indices.size());
    int64_t left_index = python_mod(tau_rand_int(rng), count);
    int64_t right_index = python_mod(tau_rand_int(rng), count);
    right_index += left_index == right_index ? 1 : 0;
    right_index = right_index % count;
    const float* left = data + static_cast<int64_t>(indices[left_index]) * dim;
    const float* right = data + static_cast<int64_t>(indices[right_index]) * dim;
    float offset = 0.0f;
    hyperplane.resize(dim);
    for (int d = 0; d < dim; ++d) {
      const float h = left[d] - right[d];
      hyperplane[d] = h;
      const float sum = right[d] + left[d];
      const float product = h * sum;
      offset = static_cast<float>(static_cast<double>(offset) - 0.5 * static_cast<double>(product));
    }
    side.resize(count);
    int64_t n_left = 0, n_right = 0;
    for (int64_t i = 0; i < count; ++i) {
      const float margin =
          pynndescent_margin(hyperplane.data(), data + static_cast<int64_t>(indices[i]) * dim, offset, dim);
      if (static_cast<double>(std::fabs(margin)) < 1e-8) {
        side[i] = static_cast<int8_t>(tau_rand_int(rng) & 1);
        if (side[i] == 0) {
          ++n_left;
        } else {
          ++n_right;
        }
      } else if (margin > 0.0f) {
        side[i] = 0;
        ++n_left;
      } else {
        side[i] = 1;
        ++n_right;
      }
    }
    if (n_left == 0 || n_right == 0) {
      n_left = n_right = 0;
      for (int64_t i = 0; i < count; ++i) {
        side[i] = static_cast<int8_t>(tau_rand_int(rng) & 1);
        if (side[i] == 0) {
          ++n_left;
        } else {
          ++n_right;
        }
      }
    }
    left_out.clear();
    right_out.clear();
    left_out.reserve(n_left);
    right_out.reserve(n_right);
    for (int64_t i = 0; i < count; ++i) (side[i] == 0 ? left_out : right_out).push_back(indices[i]);
  }

  void build(std::vector<int32_t> indices, TauRandState& rng, int depth_left) {
    if (static_cast<int>(indices.size()) > leaf_size && depth_left > 0) {
      std::vector<int32_t> left, right;
      split(indices, rng, left, right);
      indices = std::vector<int32_t>();
      build(std::move(left), rng, depth_left - 1);
      build(std::move(right), rng, depth_left - 1);
    } else {
      leaves.push_back(std::move(indices));
    }
  }
};
}  // namespace

PynndescentOptions pynndescent_scanpy_defaults(int64_t n) {
  PynndescentOptions o;
  // Python's round(): halves to the even integer.
  o.n_trees = static_cast<int>(std::min<double>(64.0, 5.0 + std::nearbyint(std::sqrt(static_cast<double>(n)) / 20.0)));
  o.n_iters = static_cast<int>(std::max<double>(5.0, std::nearbyint(std::log2(static_cast<double>(n)))));
  return o;
}

scanpy::Neighbors pynndescent_neighbors(const std::vector<float>& x, int64_t n, int d, int n_neighbors,
                                        const PynndescentOptions& options, PynndescentTrace* trace) {
  if (static_cast<int64_t>(x.size()) != n * d) fail("pynndescent_neighbors: embedding size does not match n x d");
  if (n >= (int64_t{1} << 24)) fail("pynndescent_neighbors: 2^24 cells or more are not supported (the package passes indices through single precision)");
  PynndescentOptions opt = options;
  const PynndescentOptions defaults = pynndescent_scanpy_defaults(n);
  if (opt.n_trees <= 0) opt.n_trees = defaults.n_trees;
  if (opt.n_iters <= 0) opt.n_iters = defaults.n_iters;
  const int items = n_neighbors + 1;  // the transformer searches for one more: the cell itself
  // Fewer cells than items is allowed, as in the package: the heaps then cannot fill, cells draw
  // random cells for the missing items, and the lists keep -1 (distance +inf) where none was found.
  if (n < 2) fail("pynndescent_neighbors: at least two cells are needed");
  const int leaf_size = opt.leaf_size > 0 ? opt.leaf_size : std::max(60, std::min(256, 5 * items));
  const int max_candidates = opt.max_candidates > 0 ? opt.max_candidates : std::min(60, items);
  const int threads = std::max(1, opt.descent_threads);
  const float* data = x.data();
  const float inf = std::numeric_limits<float>::infinity();

  // Generators: the index's own three words, the query generator's three (drawn, not used
  // here), then three words per tree, all from RandomState(seed) in that order.
  NumpyRandomState random_state(opt.seed);
  TauRandState rng_state = tau_state_from(random_state);
  (void)tau_state_from(random_state);
  std::vector<TauRandState> tree_states(opt.n_trees);
  for (auto& t : tree_states) t = tau_state_from(random_state);

  // Forest and leaf array.
  std::vector<std::vector<int32_t>> all_leaves;
  int64_t leaf_cols = leaf_size;
  {
    Forest forest;
    forest.data = data;
    forest.n = n;
    forest.dim = d;
    forest.leaf_size = leaf_size;
    for (int t = 0; t < opt.n_trees; ++t) {
      forest.leaves.clear();
      std::vector<int32_t> all(n);
      for (int64_t i = 0; i < n; ++i) all[i] = static_cast<int32_t>(i);
      forest.build(std::move(all), tree_states[t], opt.max_depth);
      for (auto& leaf : forest.leaves) {
        leaf_cols = std::max<int64_t>(leaf_cols, static_cast<int64_t>(leaf.size()));
        all_leaves.push_back(std::move(leaf));
      }
    }
  }
  const int64_t n_leaves = static_cast<int64_t>(all_leaves.size());
  if (trace) {
    trace->leaf_rows = n_leaves;
    trace->leaf_cols = leaf_cols;
    trace->leaf_array.assign(n_leaves * leaf_cols, -1);
    for (int64_t l = 0; l < n_leaves; ++l)
      std::copy(all_leaves[l].begin(), all_leaves[l].end(), trace->leaf_array.begin() + l * leaf_cols);
  }

  // The heaps: items per cell, distances +inf, indices -1, flags 0.
  std::vector<int32_t> heap_index(n * items, -1);
  std::vector<float> heap_dist(n * items, inf);
  std::vector<uint8_t> heap_flag(n * items, 0);
  auto push = [&](int32_t cell, float dist, int32_t other) {
    return heap_push<true>(heap_dist.data() + static_cast<int64_t>(cell) * items,
                           heap_index.data() + static_cast<int64_t>(cell) * items,
                           heap_flag.data() + static_cast<int64_t>(cell) * items, items, dist, other, 1);
  };

  // Initialisation from the leaves: blocks of 512 leaves, each block's pairs taken in eight
  // consecutive parts (the package's fixed eight threads) against the thresholds at the start of
  // the block, then applied part by part.
  {
    constexpr int kParts = 8;
    const int64_t block = kParts * 64;
    const int64_t cap = static_cast<int64_t>(static_cast<double>(block) * static_cast<double>(leaf_cols) *
                                             static_cast<double>(leaf_cols - 1) / (2.0 * kParts)) + 1;
    std::vector<std::vector<Update>> updates(kParts);
    for (int64_t b = 0; b <= n_leaves / block; ++b) {
      const int64_t block_start = b * block;
      const int64_t block_end = std::min(n_leaves, (b + 1) * block);
      const int64_t in_block = std::max<int64_t>(0, block_end - block_start);
      const int64_t per_part = in_block / kParts + 1;
      for (int t = 0; t < kParts; ++t) {
        updates[t].clear();
        const int64_t first = t * per_part;
        const int64_t last = std::min(first + per_part, in_block);
        for (int64_t l = first; l < last; ++l) {
          const std::vector<int32_t>& leaf = all_leaves[block_start + l];
          const int64_t size = static_cast<int64_t>(leaf.size());
          for (int64_t i = 0; i < size; ++i) {
            const int32_t p = leaf[i];
            for (int64_t j = i + 1; j < size; ++j) {
              const int32_t q = leaf[j];
              const float dist = pynndescent_squared_euclidean(data + static_cast<int64_t>(p) * d,
                                                               data + static_cast<int64_t>(q) * d, d);
              const float threshold = std::max(heap_dist[static_cast<int64_t>(p) * items],
                                               heap_dist[static_cast<int64_t>(q) * items]);
              if (dist < threshold && static_cast<int64_t>(updates[t].size()) < cap) updates[t].push_back({p, q, dist});
            }
          }
        }
      }
      for (int t = 0; t < kParts; ++t)
        for (const Update& u : updates[t]) {
          push(u.p, u.d, u.q);
          push(u.q, u.d, u.p);
        }
    }
  }
  // Cells whose heap is not full draw random cells from the index's generator.
  for (int64_t i = 0; i < n; ++i) {
    if (heap_index[i * items] >= 0) continue;
    int filled = 0;
    for (int j = 0; j < items; ++j) filled += heap_index[i * items + j] >= 0 ? 1 : 0;
    for (int j = 0; j < items - filled; ++j) {
      const int32_t draw = tau_rand_int(rng_state);
      const int64_t magnitude = draw == std::numeric_limits<int32_t>::min() ? static_cast<int64_t>(draw) : std::llabs(draw);
      const int32_t other = static_cast<int32_t>(python_mod(magnitude, n));
      const float dist = pynndescent_squared_euclidean(data + static_cast<int64_t>(other) * d, data + i * d, d);
      push(static_cast<int32_t>(i), dist, other);
      if (trace) trace->random_fills += 1;
    }
  }
  if (trace) {
    trace->init_index = heap_index;
    trace->init_dist = heap_dist;
  }

  // Nearest-neighbour descent.
  {
    const int64_t block = 16384;
    const int64_t n_blocks = n / block;
    const double pairs = static_cast<double>(max_candidates) * max_candidates +
                         static_cast<double>(max_candidates) * (max_candidates - 1) / 2.0;
    const int64_t cap = static_cast<int64_t>(pairs * static_cast<double>(block) / static_cast<double>(threads)) + 1024;
    std::vector<int32_t> new_index(n * max_candidates), old_index(n * max_candidates);
    std::vector<float> new_priority(n * max_candidates), old_priority(n * max_candidates);
    std::vector<std::vector<Update>> updates(threads);
    const int64_t vertex_block = n / threads + 1;
    int iterations = 0;
    for (int iteration = 0; iteration < opt.n_iters; ++iteration) {
      ++iterations;
      // Candidates: every (cell, neighbour) pair gets a random priority from the generator of
      // the thread whose block of cells holds the cell or the neighbour; each cell keeps the
      // max_candidates smallest among its new pairs and among its old pairs.
      std::fill(new_index.begin(), new_index.end(), -1);
      std::fill(old_index.begin(), old_index.end(), -1);
      std::fill(new_priority.begin(), new_priority.end(), inf);
      std::fill(old_priority.begin(), old_priority.end(), inf);
      for (int t = 0; t < threads; ++t) {
        TauRandState local = rng_state;
        for (int w = 0; w < 3; ++w) local.s[w] += t;
        const int64_t start = t * vertex_block;
        const int64_t end = std::min(start + vertex_block, n);
        for (int64_t i = 0; i < n; ++i) {
          const bool i_in = i >= start && i < end;
          for (int j = 0; j < items; ++j) {
            const int32_t idx = heap_index[i * items + j];
            if (idx < 0) continue;
            const bool idx_in = idx >= start && idx < end;
            if (!i_in && !idx_in) continue;
            const float priority = tau_rand(local);
            std::vector<int32_t>& cand_index = heap_flag[i * items + j] ? new_index : old_index;
            std::vector<float>& cand_priority = heap_flag[i * items + j] ? new_priority : old_priority;
            if (i_in)
              heap_push<false>(cand_priority.data() + i * max_candidates, cand_index.data() + i * max_candidates,
                               nullptr, max_candidates, priority, idx, 0);
            if (idx_in)
              heap_push<false>(cand_priority.data() + static_cast<int64_t>(idx) * max_candidates,
                               cand_index.data() + static_cast<int64_t>(idx) * max_candidates, nullptr,
                               max_candidates, priority, static_cast<int32_t>(i), 0);
          }
        }
      }
      for (int64_t i = 0; i < n; ++i)
        for (int j = 0; j < items; ++j) {
          const int32_t idx = heap_index[i * items + j];
          for (int k = 0; k < max_candidates; ++k)
            if (new_index[i * max_candidates + k] == idx) {
              heap_flag[i * items + j] = 0;
              break;
            }
        }
      // Updates: block by block of cells, each block's rows in `threads` consecutive parts.
      int64_t changes = 0;
      for (int64_t b = 0; b <= n_blocks; ++b) {
        const int64_t block_start = b * block;
        const int64_t block_end = std::min(n, (b + 1) * block);
        const int64_t in_block = std::max<int64_t>(0, block_end - block_start);
        const int64_t rows_per_part = in_block / threads + 1;
        for (int t = 0; t < threads; ++t) {
          std::vector<Update>& out = updates[t];
          out.clear();
          for (int64_t r = 0; r < rows_per_part; ++r) {
            const int64_t row = t * rows_per_part + r;
            if (row >= in_block || static_cast<int64_t>(out.size()) >= cap) break;
            const int32_t* fresh = new_index.data() + (block_start + row) * max_candidates;
            const int32_t* old = old_index.data() + (block_start + row) * max_candidates;
            for (int j = 0; j < max_candidates; ++j) {
              if (static_cast<int64_t>(out.size()) >= cap) break;
              const int32_t p = fresh[j];
              if (p < 0) continue;
              const float* row_p = data + static_cast<int64_t>(p) * d;
              const float threshold_p = heap_dist[static_cast<int64_t>(p) * items];
              for (int k = j; k < max_candidates; ++k) {
                if (static_cast<int64_t>(out.size()) >= cap) break;
                const int32_t q = fresh[k];
                if (q < 0) continue;
                const float dist = pynndescent_squared_euclidean(row_p, data + static_cast<int64_t>(q) * d, d);
                if (dist <= std::max(threshold_p, heap_dist[static_cast<int64_t>(q) * items])) out.push_back({p, q, dist});
              }
              for (int k = 0; k < max_candidates; ++k) {
                if (static_cast<int64_t>(out.size()) >= cap) break;
                const int32_t q = old[k];
                if (q < 0) continue;
                const float dist = pynndescent_squared_euclidean(row_p, data + static_cast<int64_t>(q) * d, d);
                if (dist <= std::max(threshold_p, heap_dist[static_cast<int64_t>(q) * items])) out.push_back({p, q, dist});
              }
            }
          }
        }
        for (int t = 0; t < threads; ++t)
          for (const Update& u : updates[t]) {
            changes += push(u.p, u.d, u.q);
            changes += push(u.q, u.d, u.p);
          }
      }
      if (static_cast<double>(changes) <= opt.delta * static_cast<double>(items) * static_cast<double>(n)) break;
    }
    if (trace) trace->iterations = iterations;
  }

  // Each heap sorted by increasing distance (the second half of a heap sort, as the package does it).
  for (int64_t i = 0; i < n; ++i) {
    int32_t* index = heap_index.data() + i * items;
    float* dist = heap_dist.data() + i * items;
    for (int j = items - 1; j > 0; --j) {
      std::swap(index[0], index[j]);
      std::swap(dist[0], dist[j]);
      int elt = 0;
      while (elt * 2 + 1 < j) {
        const int left_child = elt * 2 + 1;
        const int right_child = left_child + 1;
        int swap = elt;
        if (dist[swap] < dist[left_child]) swap = left_child;
        if (right_child < j && dist[swap] < dist[right_child]) swap = right_child;
        if (swap == elt) break;
        std::swap(dist[elt], dist[swap]);
        std::swap(index[elt], index[swap]);
        elt = swap;
      }
    }
  }

  scanpy::Neighbors result;
  result.n = n;
  result.k = n_neighbors;
  result.method = "pynndescent (random-projection forest, nearest-neighbour descent), " + std::to_string(opt.n_trees) +
                  " trees, at most " + std::to_string(opt.n_iters) + " iterations";
  result.index.resize(n * n_neighbors);
  result.dist.resize(n * n_neighbors);
  for (int64_t i = 0; i < n; ++i)
    for (int j = 0; j < n_neighbors; ++j) {
      result.index[i * n_neighbors + j] = heap_index[i * items + j];
      result.dist[i * n_neighbors + j] = static_cast<double>(std::sqrt(heap_dist[i * items + j]));
    }
  return result;
}

}  // namespace msa
