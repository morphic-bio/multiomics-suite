// Shared-design ordinary least squares from cross-products. No implicit
// intercept, weights, transformation, probability model or multiple testing.
#pragma once
#include "msa/sparse.hpp"

namespace msa::rapidols {
using Vec = std::vector<double>;
double dot(const Vec& a, const Vec& b);
Vec multiply(const DenseMatrix& m, const Vec& v);
DenseMatrix gram(const DenseMatrix& rows);
struct Inverse {
  DenseMatrix matrix;
  size_t rank;
};
Inverse inverse(const DenseMatrix& gram, double tolerance = 1e-8);
void residualize(Vec& y, const DenseMatrix& rows, const Inverse& inv);

struct Estimate {
  double coefficient = 0, standard_error = 0, partial_r2 = 0;
  size_t df = 0;
  const char* error = nullptr;
};

// X contains nuisance columns followed by predictors. With joint=false,
// each predictor is added separately to the same nuisance model.
class Model {
 public:
  Model(DenseMatrix xtx, size_t cells, size_t nuisance, bool joint);
  const char* solver() const;
  // A reduced inverse costs O(p^2) per term. In this case visit terms
  // sequentially and reuse a response's cross-products across predictors.
  bool needs_reduced_fit() const { return joint_ && !full_; }
  struct Term {
    size_t column, df;
    Vec projection;
    double ss;
    DenseMatrix reduced;  // only for rank-deficient joint fits
  };
  Term prepare(size_t predictor) const;
  // The joint fast path solves all coefficients for a response at once.
  struct Response {
    Vec xy, beta;
    double yy, residual;
  };
  Response solve(Vec xty, double yty) const;
  Estimate test(const Term& term, const Response& response) const;

 private:
  DenseMatrix gram_, shared_;
  size_t cells_, nuisance_, rank_;
  bool joint_, full_;
};
}  // namespace msa::rapidols
