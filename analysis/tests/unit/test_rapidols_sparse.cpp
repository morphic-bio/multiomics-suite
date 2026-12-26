#include "test.hpp"
#include "msa/common.hpp"
#include "msa/numerics.hpp"
#include "msa/rapidols_sparse.hpp"
#include <limits>

using namespace msa::rapidols;
using msa::CsrMatrix;
using msa::DenseMatrix;

TEST(rapidols_sparse_signed_panels_and_nuisance) {
  // More than one panel, including an incomplete tail and empty CSR rows.
  const auto x = msa::csr_from_triplets(9, 2, {{0,0,0.25f},{1,1,2},{2,0,-1},
      {2,1,1.5f},{3,0,1},{6,1,-2},{7,1,1},{8,0,0.5f}});
  DenseMatrix all(4,9), z(2,9);
  for (int i = 0; i < 9; ++i) {
    z.at(0,i) = all.at(0,i) = 1.;
    z.at(1,i) = all.at(1,i) = i - 3.;
    for (int a = x.indptr[i]; a < x.indptr[i+1]; ++a)
      all.at(2+x.indices[a], i) = x.data[a];
  }
  std::vector<Vec> y(SparseDesign::panel_size+3, Vec(9));
  for (size_t j = 0; j < y.size(); ++j)
    for (int i = 0; i < 9; ++i) y[j][i] = std::sin(i + j) + 0.25*j;
  for (bool joint : {false, true}) {
    const SparseDesign sparse(x, z, joint);
    const Model dense(gram(all), 9, 2, joint);
    auto fits = sparse.solve_block(y);
    CHECK_EQ(fits.size(), y.size());
    for (size_t i = 0; i < y.size(); ++i) {
      const auto baseline = dense.solve(multiply(all, y[i]), dot(y[i], y[i]));
      for (size_t j : {0u, 1u}) {
        auto a = sparse.model().test(sparse.model().prepare(j), fits[i]);
        auto b = dense.test(dense.prepare(j), baseline);
        CHECK(!a.error && !b.error);
        CHECK_EQ(a.df, b.df);
        CHECK_NEAR(a.coefficient, b.coefficient, 1e-12);
        CHECK_NEAR(a.standard_error, b.standard_error, 1e-12);
        CHECK_NEAR(a.partial_r2, b.partial_r2, 1e-12);
      }
    }
  }
}

TEST(rapidols_sparse_binary_no_intercept) {
  const auto x = msa::csr_from_triplets(4, 2, {{0,0,1},{1,0,1},{2,1,1}});
  SparseDesign sparse(x);
  CHECK(sparse.solve_block({}).empty());
  auto fit = sparse.solve_block({{1.,3.,-1.,5.}}).at(0);
  CHECK_NEAR(fit.beta.at(0), 2., 1e-12);
  CHECK_NEAR(fit.beta.at(1), -1., 1e-12);
  CHECK_NEAR(fit.residual, 27., 1e-12);
}

TEST(rapidols_lsqr_vs_qr) {
  const auto x = msa::csr_from_triplets(7, 3, {{0,0,2},{0,2,-1},{1,1,-2},
      {2,0,1},{2,1,0.5f},{3,1,1},{3,2,2},{4,2,0.25f},{5,0,1}});
  DenseMatrix a(7,3), y(7,1);
  y.values = {3,4,2,-1,1,5,-2};
  for (int i = 0; i < 7; ++i)
    for (int q = x.indptr[i]; q < x.indptr[i+1]; ++q) a.at(i,x.indices[q]) = x.data[q];
  const auto qr = msa::numerics::least_squares(a,y);
  const auto fit = lsqr(x,y.values);
  CHECK(fit.converged);
  CHECK(fit.iterations > 0);
  CHECK(fit.normal_residual_norm < 1e-10);
  for (int i = 0; i < 3; ++i) CHECK_NEAR(fit.coefficients[i], qr.at(i,0), 1e-10);
  auto residual = multiply(a, fit.coefficients);
  for (int i = 0; i < 7; ++i) residual[i] -= y.at(i,0);
  CHECK_NEAR(fit.residual_norm, std::sqrt(dot(residual, residual)), 1e-12);
  auto short_fit = lsqr(x,y.values,1e-12,1);
  CHECK(!short_fit.converged);
  CHECK_EQ(short_fit.iterations, 1u);
  CHECK(short_fit.residual_norm > fit.residual_norm);
  CHECK(short_fit.normal_residual_norm > 0);
}

TEST(rapidols_lsqr_wide_rank_deficient_and_zero) {
  // An accidental dense Gram here would require 80 GB. Two duplicate
  // columns split their coefficient equally from the zero starting vector.
  auto x = msa::csr_from_triplets(3,100000,{{0,0,1},{0,99999,1},{1,7,-2}});
  auto fit = lsqr(x,{6.,8.,0.});
  CHECK(fit.converged);
  CHECK_NEAR(fit.residual_norm,0.,1e-10);
  CHECK_NEAR(fit.coefficients[0],3.,1e-10);
  CHECK_NEAR(fit.coefficients[99999],3.,1e-10);
  CHECK_NEAR(fit.coefficients[7],-4.,1e-10);
  auto zero = lsqr(x,{0,0,0});
  CHECK(zero.converged && !zero.iterations && zero.residual_norm == 0.);
  auto orthogonal = lsqr(x,{0.,0.,2.});
  CHECK(orthogonal.converged && !orthogonal.iterations);
  CHECK_NEAR(orthogonal.residual_norm,2.,1e-12);
  CHECK_NEAR(orthogonal.normal_residual_norm,0.,1e-12);
}

TEST(rapidols_sparse_rejects_invalid_input) {
  auto rejected = [](auto f) {
    try { f(); } catch (const msa::Error&) { return true; }
    return false;
  };
  auto x = msa::csr_from_triplets(2,1,{{1,0,1}});
  auto nan = std::numeric_limits<double>::quiet_NaN();
  CHECK(rejected([&] { lsqr(x,{1}); }));
  CHECK(rejected([&] { lsqr(x,{1,2},0.); }));
  CHECK(rejected([&] { lsqr(x,{1,2},1e-6,0); }));
  CHECK(rejected([&] { lsqr(x,{nan,1}); }));
  CHECK(rejected([&] { SparseDesign(x,DenseMatrix(1,1)); }));
  CHECK(rejected([&] { SparseDesign(x).solve_block({{1}}); }));
  CHECK(rejected([&] { SparseDesign(x).solve_block({{1,nan}}); }));
  x.indptr[1] = 2;
  CHECK(rejected([&] { lsqr(x,{1.,1.}); }));
  x.indptr[1] = 0;
  x.data[0] = std::numeric_limits<float>::infinity();
  CHECK(rejected([&] { SparseDesign bad(x); }));
}
