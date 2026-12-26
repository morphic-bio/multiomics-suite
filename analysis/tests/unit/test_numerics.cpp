#include "test.hpp"
#include "msa/numerics.hpp"
#include "msa/common.hpp"
#include "msa/graph.hpp"
#include <algorithm>
#include <cstring>
#include <cstdlib>

extern "C" int openblas_get_num_threads();

using namespace msa;

TEST(numerics_products_and_qr) {
  DenseMatrix a(7, 3); a.values = {1,2,3, 4,1,2, 3,6,1, 2,3,7, 5,4,1, 1,9,2, 8,1,3};
  const auto g = numerics::crossproduct(a, true, 1);
  const auto threaded = numerics::crossproduct(a, true, 2);
  CHECK(g.values == threaded.values);
  CHECK_NEAR(g.at(0, 0), 120, 0);
  CHECK_NEAR(g.at(1, 2), 60, 0);
  CHECK(g.values == numerics::product(a, a, true).values);
  const auto q = numerics::thin_q(a);
  const auto qtq = numerics::crossproduct(q, true);
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) CHECK_NEAR(qtq.at(i,j), i == j ? 1 : 0, 2e-15);
  auto reconstructed = numerics::product(q, numerics::product(q, a, true));
  for (size_t i = 0; i < a.values.size(); ++i) CHECK_NEAR(a.values[i], reconstructed.values[i], 1e-14);
  DenseMatrix beta(3, 2); beta.values = {2,3, -1,2, 4,-3};
  auto recovered = numerics::least_squares(a, numerics::product(a, beta));
  for (size_t i = 0; i < beta.values.size(); ++i) CHECK_NEAR(beta.values[i], recovered.values[i], 1e-14);
}

TEST(numerics_rectangular_transposes_and_empty_products) {
  DenseMatrix a(3, 4); a.values = {1,2,3,4, -2,0,5,1, 7,-1,2,3};
  DenseMatrix b(4, 2); b.values = {1,2, 3,-1, 2,0, -1,4};
  auto transpose_dense = [](const DenseMatrix& x) {
    DenseMatrix out(x.cols, x.rows);
    for (int64_t i = 0; i < x.rows; ++i) for (int64_t j = 0; j < x.cols; ++j) out.at(j,i) = x.at(i,j);
    return out;
  };
  const std::vector<double> expected{9,16, 7,0, 5,27};
  const auto at = transpose_dense(a), bt = transpose_dense(b);
  for (bool ta : {false, true}) for (bool tb : {false, true})
    CHECK(numerics::product(ta ? at : a, tb ? bt : b, ta, tb).values == expected);
  CHECK(numerics::crossproduct(a, false).values == numerics::product(a, a, false, true).values);
  CHECK(numerics::product(DenseMatrix(3,0), DenseMatrix(0,2)).values == std::vector<double>(6, 0));
  const auto op = numerics::dense_operator(a);
  const std::vector<double> x{2,3,-1,4}, y{1,-2,3};
  std::vector<double> ax(3), aty(4);
  op.apply(x.data(), ax.data()); op.transpose(y.data(), aty.data());
  CHECK(ax == std::vector<double>({21,-5,21}));
  CHECK(aty == std::vector<double>({26,-1,-1,11}));
}

TEST(numerics_blas_budget_and_restore) {
  struct Environment {
    const char* key;
    bool had;
    std::string saved;
    explicit Environment(const char* k) : key(k), had(std::getenv(k) != nullptr), saved(had ? std::getenv(k) : "") { setenv(key, "1", 1); }
    ~Environment() { if (had) setenv(key, saved.c_str(), 1); else unsetenv(key); }
  } openblas_limit("OPENBLAS_NUM_THREADS"), omp_limit("OMP_NUM_THREADS");
  const int previous = openblas_get_num_threads();
  CHECK_EQ(numerics::blas_thread_limit(8), 1);
  CHECK_EQ(numerics::blas_thread_limit(0), 1);
  DenseMatrix a(3,2); a.values = {1,2, 3,4, 5,6};
  const auto gram = numerics::crossproduct(a, true, 8);
  const auto eig = numerics::symmetric_eigen(gram, 8);
  const auto svd = numerics::svd(a, 8);
  CHECK_EQ(openblas_get_num_threads(), previous);
  CHECK(eig.values[0] > 0); CHECK(svd.D[0] > 0);
  const auto backend = numerics::backend_record(8);
  CHECK_EQ(backend.find("provider")->as_string(), "OpenBLAS");
  CHECK_EQ(backend.find("worker_limit")->as_int(), 1);
}

TEST(numerics_sparse_scaled_centered_adjoint) {
  auto x = csr_from_triplets(4, 3, {{0,0,2}, {0,2,3}, {1,1,5}, {2,0,7}, {3,2,11}});
  std::vector<double> scale{2,3,4}, center{1,2,3}, v{2,-3,1}, u{1,2,-1,4}, av(4), atu(3);
  const auto op = numerics::sparse_operator(4, 3, x.indptr.data(), x.indices.data(), x.data.data(), nullptr, &scale, &center);
  op.apply(v.data(), av.data()); op.transpose(u.data(), atu.data());
  CHECK_NEAR(numerics::dot(u.data(), av.data(), 4), numerics::dot(v.data(), atu.data(), 3), 1e-13);
  CHECK_NEAR(av[0], 3.75, 1e-14);
}

TEST(numerics_restarted_svd_residual_and_repeat) {
  DenseMatrix a(45, 30); Rng rng(93);
  for (double& x : a.values) x = rng.normal();
  const auto exact = numerics::svd(a);
  numerics::SvdOptions o; o.seed = 7; o.extra_work = 5; o.tolerance = 1e-10;
  const auto op = numerics::dense_operator(a);
  const auto s = numerics::truncated_svd(op, 4, o);
  CHECK(s.converged); CHECK(s.iterations > 1);
  const auto repeated = numerics::truncated_svd(op, 4, o);
  CHECK(s.U.values == repeated.U.values); CHECK(s.V.values == repeated.V.values); CHECK(s.D == repeated.D);
  for (int c = 0; c < 4; ++c) {
    CHECK_NEAR(s.D[c], exact.D[c], 1e-10);
    std::vector<double> v(30), u(45), av(45), atu(30);
    for (int i = 0; i < 30; ++i) v[i] = s.V.at(i,c);
    for (int i = 0; i < 45; ++i) u[i] = s.U.at(i,c);
    op.apply(v.data(), av.data()); op.transpose(u.data(), atu.data());
    double residual = 0;
    for (int i = 0; i < 45; ++i) residual += std::pow(av[i] - s.D[c] * u[i], 2);
    for (int i = 0; i < 30; ++i) residual += std::pow(atu[i] - s.D[c] * v[i], 2);
    CHECK(std::sqrt(residual) < 1e-8);
  }
}

TEST(numerics_symmetric_eigen_residual) {
  DenseMatrix a(3,3); a.values = {4,1,2, 1,3,0, 2,0,2};
  const auto e = numerics::symmetric_eigen(a);
  CHECK(e.values[0] < e.values[1]); CHECK(e.values[1] < e.values[2]);
  const auto projected = numerics::product(a,e.vectors);
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
    CHECK_NEAR(projected.at(i,j), e.vectors.at(i,j) * e.values[j], 1e-13);
}

TEST(umap_disconnected_initializer_preserves_frozen_coordinates) {
  // Public black-box output of the unchanged base: two disconnected pairs,
  // seed7 and one epoch. No optimization move is scheduled in that epoch.
  KnnResult neighbors; neighbors.n = 4; neighbors.k = 1;
  neighbors.index = {1, 0, 3, 2}; neighbors.dist = {1, 1, 1, 1};
  UmapOptions options; options.seed = 7; options.n_epochs = 1; options.threads = 1;
  const auto layout = umap(neighbors, options, nullptr);
  const std::vector<double> frozen{
    5.0877060830571601, 8.9860240578528838, -7.651714379309638, 7.8382635342495277,
    -7.1745687359242627, -8.898136829921139, 6.6504596106289142, 8.0142095291941686
  };
  CHECK(layout.values == frozen);
}

TEST(numerics_iterative_svd_retains_order_across_workers) {
  // Independent outputs share a fixed arithmetic order. This matrix crosses
  // output-block boundaries and has an incomplete final block in both axes.
  DenseMatrix a(263, 137); Rng rng(291);
  for (double& x : a.values) x = rng.normal();
  numerics::SvdOptions options; options.seed = 31; options.extra_work = 7;
  const auto baseline = numerics::truncated_svd(numerics::dense_operator(a, 1), 5, options);
  for (int workers : {2, 4}) {
    options.threads = workers;
    const auto other = numerics::truncated_svd(numerics::dense_operator(a, workers), 5, options);
    CHECK(baseline.U.values == other.U.values);
    CHECK(baseline.V.values == other.V.values);
    CHECK(baseline.D == other.D);
    CHECK_EQ(baseline.iterations, other.iterations);
    CHECK_EQ(baseline.converged, other.converged);
  }
}
