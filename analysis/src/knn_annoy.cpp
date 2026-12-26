// Annoy neighbour lists, as Seurat's FindNeighbors and FindMultiModalNeighbors obtain them through
// RcppAnnoy. The suite-owned narrow forest retains the attributed Apache-2.0
// algorithm; see projection_forest.hpp and licenses/removed-annoy-1.17.3/.
//
// Annoy's own arithmetic is single precision in a fixed order. This file keeps it that way on
// every build: the own forest has no manual SIMD variant, and CMake compiles the file
// with -ffp-contract=off so that a multiply and an add are never fused. A tree split or a distance
// that rounds differently would change which cells are returned.

#include "msa/graph.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>

#include "projection_forest.hpp"
#include "msa/common.hpp"

namespace msa {

AnnoyLists annoy_lists(const DenseMatrix& x, int k, const AnnoyOptions& options, int threads) {
  if (x.rows < 1 || x.cols < 1) fail("annoy: empty embedding");
  if (k < 1 || k > x.rows) fail("annoy: " + std::to_string(k) + " items asked of " + std::to_string(x.rows) + " cells");
  if (options.n_trees < 1) fail("annoy: the number of trees must be at least 1");
  if (options.search_k < 0) fail("annoy: search-k must be 0 (items asked for x trees) or positive");
  if (x.rows > std::numeric_limits<int32_t>::max() || x.cols > std::numeric_limits<int>::max())
    fail("annoy: too many cells or dimensions");
  const int64_t n = x.rows;
  const int f = static_cast<int>(x.cols);
  const int64_t search_k = options.search_k > 0 ? options.search_k : static_cast<int64_t>(k) * options.n_trees;
  if (search_k > std::numeric_limits<int>::max()) fail("annoy: search-k is too large");

  // The index of RcppAnnoy's AnnoyEuclidean: 32-bit items, single-precision vectors, the 64-bit
  // KISS generator with its default seed, trees built on one thread. Items are added in row order,
  // each row rounded to single precision.
  projection_forest::Forest index(static_cast<int32_t>(n), f, x.values.data(), options.n_trees);

  AnnoyLists r;
  r.n = n;
  r.k = k;
  r.n_trees = options.n_trees;
  r.search_k = search_k;
  r.index.assign(static_cast<size_t>(n) * k, 0);
  r.dist.assign(static_cast<size_t>(n) * k, 0.f);
  int64_t short_rows = 0;
#pragma omp parallel num_threads(std::max(1, threads))
  {
    std::vector<float> v(static_cast<size_t>(f));
    std::vector<int32_t> items;
    std::vector<float> distances;
#pragma omp for schedule(dynamic, 256) reduction(+ : short_rows)
    for (int64_t i = 0; i < n; ++i) {
      const double* row = x.row(i);
      for (int j = 0; j < f; ++j) v[j] = static_cast<float>(row[j]);
      items.clear();
      distances.clear();
      index.query(v.data(), static_cast<size_t>(k), static_cast<int>(search_k), items, distances);
      if (static_cast<int>(items.size()) < k) {
        ++short_rows;
        continue;
      }
      std::copy(items.begin(), items.begin() + k, r.index.begin() + i * k);
      std::copy(distances.begin(), distances.begin() + k, r.dist.begin() + i * k);
    }
  }
  if (short_rows > 0)
    fail("annoy: " + std::to_string(short_rows) + " cells got fewer than " + std::to_string(k) +
         " items back; raise --annoy-search-k or --annoy-trees");
  r.method = "approximate (annoy v1.17.3, euclidean, single precision, " + std::to_string(options.n_trees) +
             " trees, search_k " + std::to_string(search_k) + (options.search_k > 0 ? "" : " = items x trees") +
             ", default seed, index built on one thread)";
  return r;
}

}  // namespace msa
