#include "test.hpp"

#include <cmath>
#include <vector>

#include "msa/numpy_random.hpp"
#include "msa/pynndescent.hpp"
#include "msa/scanpy_rna.hpp"

// Small checks of the pynndescent search. The comparison with the package on identical embeddings
// and seeds is in tests/python/test_scanpy_compat.py.

TEST(pynndescent_kernels) {
  // pynndescent.distances.squared_euclidean (numba's machine code on AVX2 + FMA) for vectors
  // a, b = RandomState(3).normal(size=dim) * 3 in single precision, drawn in this order.
  const int dims[] = {1, 3, 4, 7, 31, 32, 33, 36, 50, 64, 67, 100};
  const float expected[] = {0x1.0743aap+4f, 0x1.f78f0ep+4f, 0x1.49c6a8p+6f, 0x1.8dd972p+6f, 0x1.5e5f06p+9f, 0x1.943d38p+7f,
                            0x1.c0c5d2p+8f, 0x1.ca38bep+9f, 0x1.ab3f8ep+9f, 0x1.1edddep+10f, 0x1.69daf6p+10f, 0x1.a612dap+10f};
  msa::NumpyRandomState rs(3);
  for (int c = 0; c < 12; ++c) {
    std::vector<float> a(dims[c]), b(dims[c]);
    for (float& v : a) v = static_cast<float>(rs.standard_normal()) * 3.0f;
    for (float& v : b) v = static_cast<float>(rs.standard_normal()) * 3.0f;
    CHECK_EQ(msa::pynndescent_squared_euclidean(a.data(), b.data(), dims[c]), expected[c]);
  }
  // Exactly representable sums: every order gives the plain value.
  for (int dim : {1, 3, 4, 20, 32, 35, 50, 64, 99}) {
    std::vector<float> h(dim), row(dim), zero(dim, 0.0f);
    double plain = 0.25, squares = 0.0;
    for (int i = 0; i < dim; ++i) {
      h[i] = static_cast<float>((i % 5) - 2);
      row[i] = static_cast<float>((i % 3) + 1);
      plain += static_cast<double>(h[i]) * row[i];
      squares += static_cast<double>(row[i]) * row[i];
    }
    CHECK_EQ(msa::pynndescent_margin(h.data(), row.data(), 0.25f, dim), static_cast<float>(plain));
    CHECK_EQ(msa::pynndescent_squared_euclidean(row.data(), zero.data(), dim), static_cast<float>(squares));
  }
}

TEST(pynndescent_scanpy_arguments) {
  // scanpy: n_trees = min(64, 5 + round(sqrt(n) / 20)), n_iters = max(5, round(log2(n)))
  CHECK_EQ(msa::pynndescent_scanpy_defaults(8192).n_trees, 10);
  CHECK_EQ(msa::pynndescent_scanpy_defaults(8192).n_iters, 13);
  CHECK_EQ(msa::pynndescent_scanpy_defaults(11000).n_trees, 10);
  CHECK_EQ(msa::pynndescent_scanpy_defaults(1000000).n_trees, 55);
  CHECK_EQ(msa::pynndescent_scanpy_defaults(1000000).n_iters, 20);
  CHECK_EQ(msa::pynndescent_scanpy_defaults(100000000).n_trees, 64);
  CHECK_EQ(msa::pynndescent_scanpy_defaults(20).n_iters, 5);
  // round() goes to the even integer at a half: sqrt(n) / 20 = 2.5 for n = 2500
  CHECK_EQ(msa::pynndescent_scanpy_defaults(2500).n_trees, 7);
}

TEST(pynndescent_small_search_is_exact_and_seeded) {
  // 300 points in the plane: with leaves of 80 points and 16 items per cell the descent finds
  // nearly all true neighbours; the same seed gives the same lists.
  msa::NumpyRandomState rs(5);
  const int64_t n = 300;
  std::vector<float> x(n * 2);
  for (float& v : x) v = static_cast<float>(rs.standard_normal());
  msa::PynndescentOptions o = msa::pynndescent_scanpy_defaults(n);
  o.seed = 1;
  const auto a = msa::pynndescent_neighbors(x, n, 2, 15, o);
  const auto b = msa::pynndescent_neighbors(x, n, 2, 15, o);
  CHECK(a.index == b.index);
  CHECK(a.dist == b.dist);
  const auto exact = msa::scanpy::neighbors_exact(x, n, 2, 15, 1);
  int64_t shared = 0;
  for (int64_t i = 0; i < n; ++i)
    for (int j = 0; j < 15; ++j)
      for (int l = 0; l < 15; ++l) shared += a.index[i * 15 + j] == exact.index[i * 15 + l] ? 1 : 0;
  CHECK(static_cast<double>(shared) / static_cast<double>(n * 15) > 0.98);
  for (int64_t i = 0; i < n; ++i)
    for (int j = 1; j < 15; ++j) CHECK(a.dist[i * 15 + j] >= a.dist[i * 15 + j - 1]);
}
