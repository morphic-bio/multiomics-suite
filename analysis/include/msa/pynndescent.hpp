// The approximate neighbour search of scanpy's neighbors() for 8,192 cells and more: pynndescent
// 0.6.0 as scanpy 1.11.5 calls it (PyNNDescentTransformer, Euclidean metric), for the same seed.
//
// A forest of random-projection trees gives every cell its first candidates (the cells that share
// a leaf); nearest-neighbour descent then improves the lists from the neighbours of neighbours.
// The routine reproduces the package's sequence: the three-word generators seeded from numpy's
// RandomState(seed), the trees and their leaves, the order in which candidate pairs are taken
// and pushed onto each cell's heap, and the single-precision arithmetic of the two kernels
// (squared distance, side of a hyperplane) in the order of the machine code numba generates for
// them on x86-64 processors with AVX2 and FMA and without AVX-512: four accumulators of eight
// lanes, fused multiply-add, the lanes added pairwise. On a processor of another class the
// package itself can round differently and so can return other lists.
//
// Written from pynndescent's public source (BSD-2-Clause) and from the listing numba prints for
// the two kernels; checked against the package on identical embeddings
// (validation/scanpy_compat/check_pynndescent.py).
#pragma once

#include <cstdint>
#include <vector>

#include "msa/scanpy_rna.hpp"

namespace msa {

struct PynndescentOptions {
  uint32_t seed = 0;        // neighbors(random_state=...)
  int n_trees = 0;          // scanpy: min(64, 5 + round(sqrt(n) / 20))
  int n_iters = 0;          // scanpy: max(5, round(log2(n)))
  int leaf_size = 0;        // 0: pynndescent's max(60, min(256, 5 * items)), items = n_neighbors + 1
  int max_candidates = 0;   // 0: pynndescent's min(60, items)
  double delta = 0.001;     // early stop: fewer than delta * items * n changes in an iteration
  int max_depth = 200;      // of a tree
  // Number of numba threads during the descent. scanpy passes n_jobs = settings.n_jobs, 1 by
  // default, and pynndescent sets numba to that many threads: the lists depend on this number
  // (each thread draws the candidates' priorities from its own generator), not on the machine.
  int descent_threads = 1;
};
// n_trees and n_iters as scanpy sets them for n cells; the rest at pynndescent's defaults.
PynndescentOptions pynndescent_scanpy_defaults(int64_t n);

// For validation: intermediate states of the search.
struct PynndescentTrace {
  std::vector<int32_t> leaf_array;   // leaf_rows x leaf_cols, -1 padded: the forest's leaves, tree by tree
  int64_t leaf_rows = 0, leaf_cols = 0;
  std::vector<int32_t> init_index;   // n x items: the heaps after the tree initialisation (heap order)
  std::vector<float> init_dist;      // squared distances
  int iterations = 0;                // descent iterations run
  int64_t random_fills = 0;          // random cells pushed to heaps the leaves did not fill
};

// The lists as scanpy takes them from pynndescent: for each cell n_neighbors items, nearest
// first, from a search for n_neighbors + 1 items of which the last is dropped. The cell itself is
// normally the first item, at distance 0. Distances are single-precision square roots of the
// single-precision squared distances. With fewer cells than n_neighbors + 1 the lists keep -1
// (distance +inf) where no cell was found, as the package's do.
scanpy::Neighbors pynndescent_neighbors(const std::vector<float>& x, int64_t n, int d, int n_neighbors,
                                        const PynndescentOptions& options, PynndescentTrace* trace = nullptr);

// The two kernels, exposed for tests. squared distance of two rows; margin of a row against a
// hyperplane (offset + sum of products).
float pynndescent_squared_euclidean(const float* a, const float* b, int64_t dim);
float pynndescent_margin(const float* hyperplane, const float* row, float offset, int64_t dim);

}  // namespace msa
