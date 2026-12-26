// Sparse ordinary least squares for shared-design inference and for wide
// coefficient-only problems. Neither path adds an intercept or rescales X.
#pragma once
#include "msa/rapidols.hpp"

namespace msa::rapidols {

// Predictors are observations x features (CSR). Nuisance rows are dense,
// transposed, and optional. As in Model, allow O((features+nuisance)^2)
// storage for inference. The design owns its buffers and supports concurrent
// calls from independent response workers.
class SparseDesign {
 public:
  SparseDesign(CsrMatrix predictors, DenseMatrix nuisance = {}, bool joint = true);
  const Model& model() const { return model_; }
  // One vector per response in input order. Small panels amortize each CSR
  // traversal. Callers can stream as many panels as memory permits.
  static constexpr size_t panel_size = 16;
  std::vector<Model::Response> solve_block(const std::vector<Vec>& responses) const;
 private:
  CsrMatrix x_;
  DenseMatrix z_;
  Model model_;
  bool binary_;
};

// Matrix-free LSQR. No Gram, covariance, p-values or rank estimate. Always
// inspect converged before using the result. Residual norms are recomputed
// from the returned iterate even at the iteration limit.
struct IterativeFit {
  Vec coefficients;
  size_t iterations = 0;
  double residual_norm = 0;
  double normal_residual_norm = 0;
  bool converged = false;
};
IterativeFit lsqr(const CsrMatrix& x, const Vec& y, double tolerance = 1e-10,
                  size_t max_iterations = 1000);
}  // namespace msa::rapidols
