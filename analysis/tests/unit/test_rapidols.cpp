#include "test.hpp"
#include "msa/rapidols.hpp"

using namespace msa::rapidols;
using msa::DenseMatrix;

TEST(rapidols_shared_and_separate) {
  // Two observations per combination, y = 3 + 2*a - b +/- 1.
  DenseMatrix x(3, 8);
  Vec y(8);
  for (int i = 0; i < 8; ++i) {
    x.at(0,i) = 1;
    x.at(1,i) = i / 4;
    x.at(2,i) = (i / 2) % 2;
    y[i] = 3 + 2*x.at(1,i) - x.at(2,i) + (i % 2 ? 1 : -1);
  }
  for (bool joint : {false, true}) {
    Model model(gram(x), 8, 1, joint);
    auto fit = model.solve(multiply(x, y), dot(y,y));
    auto a = model.test(model.prepare(0), fit);
    auto b = model.test(model.prepare(1), fit);
    CHECK(!a.error && !b.error);
    CHECK_EQ(a.df, joint ? 5u : 6u);
    CHECK_NEAR(a.coefficient, 2, 1e-12);
    CHECK_NEAR(b.coefficient, -1, 1e-12);
    CHECK_NEAR(a.standard_error, std::sqrt((joint ? 8. : 10.) / (2*a.df)), 1e-12);
    CHECK_NEAR(a.partial_r2, 8. / (joint ? 16. : 18.), 1e-12);
    CHECK_NEAR(b.partial_r2, 2. / (joint ? 10. : 18.), 1e-12);
  }
  // Duplicate nuisance columns exercise the reduced Gram inverse and rank.
  for (int i = 0; i < 8; ++i) x.at(2,i) = 1;
  Model singular(gram(x), 8, 1, true);
  auto fit = singular.solve(multiply(x, y), dot(y,y));
  auto estimated = singular.test(singular.prepare(0), fit);
  CHECK(!estimated.error);
  CHECK_EQ(estimated.df, 6u);
  CHECK_NEAR(estimated.coefficient, 2, 1e-12);
  CHECK_NEAR(estimated.partial_r2, 8./18, 1e-12);
  auto alias = singular.test(singular.prepare(1), fit);
  CHECK(alias.error && std::string(alias.error) == "aliased_target");
}

TEST(rapidols_degenerate) {
  DenseMatrix x(2, 2);
  x.values = {1,1,0,1};
  Model model(gram(x), 2, 1, true);
  const auto e = model.test(model.prepare(0), model.solve({3,2},5));
  CHECK(e.error && std::string(e.error) == "insufficient_df");
  DenseMatrix base(1, 3, 1);
  Vec y{2,3,4};
  residualize(y, base, inverse(gram(base)));
  CHECK_NEAR(dot(y,y), 2, 1e-12);
  Model no_intercept(gram(base), 3, 0, false);
  auto m = no_intercept.test(no_intercept.prepare(0), no_intercept.solve({9},29));
  CHECK(!m.error);
  CHECK_NEAR(m.coefficient, 3, 1e-12);
}
