#include "msa/normalize.hpp"
#include "test.hpp"
#include <vector>
namespace msa { std::vector<double> loess_fit_seurat_order(const std::vector<double>&, const std::vector<double>&, double, LoessRunTie); }

TEST(own_loess_recovers_quadratic_values_with_repeated_predictors) {
  std::vector<double> x, y;
  for (int i = 0; i < 60; ++i) {
    const double value = (i / 2 - 15) / 7.0;
    x.push_back(value);
    y.push_back(2 + 3 * value + 0.5 * value * value);
  }
  for (auto tie : {msa::LoessRunTie::Lower, msa::LoessRunTie::Upper}) {
    const auto fitted = msa::loess_fit_seurat_order(x, y, 0.75, tie);
    CHECK_EQ(fitted.size(), y.size());
    for (size_t i = 0; i < y.size(); ++i) CHECK_NEAR(fitted[i], y[i], 1e-10);
  }
}
