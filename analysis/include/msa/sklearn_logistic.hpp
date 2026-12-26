// scikit-learn's LogisticRegression without a penalty, fitted by scipy's L-BFGS-B, as SnapATAC2's
// tl.diff_test calls it:
//   LogisticRegression(penalty=None, random_state=0, n_jobs=1, solver="lbfgs", warm_start=False,
//                      max_iter=1000).fit(X, y)          (tol=1e-4, fit_intercept=True)
//   -log_loss(y, model.predict_proba(X), normalize=False)
//
// Written from the public sources of scikit-learn 1.9.1 (BSD-3-Clause: sklearn/linear_model/
// _logistic.py, _linear_loss.py, sklearn/_loss/_loss.pyx.tp, sklearn/metrics/_classification.py)
// and scipy 1.17.1 (BSD-3-Clause: scipy/optimize/_lbfgsb_py.py and scipy/optimize/__lbfgsb.c, the
// C translation of L-BFGS-B 3.0 by C. Zhu, R. Byrd, J. Nocedal and J. L. Morales, with the line
// search dcsrch/dcstep of MINPACK-2 by J. J. More' and D. J. Thuente).
//
// The fit is NOT the maximum of the likelihood: scikit-learn stops scipy's iteration when the
// largest gradient component of the MEAN loss is at most 1e-4 (or the loss falls by less than
// 64 machine epsilons, relatively), so the coefficients, the log-likelihood and everything
// computed from it depend on the path of the iteration. This code follows that path: the same
// start (zeros), the same first step, the same line search with the same constants, the same rule
// for keeping or skipping a correction pair, the same memory (10 pairs), the same two stopping
// tests in the same order. Two things are evaluated differently, each equal to the routine's up to
// rounding: the search direction, by the two-loop recursion instead of the routine's compact form
// (so the routine's restart on a failed factorization of its small matrices has no counterpart
// here), and the sums scikit-learn takes from the BLAS (the linear predictor and the gradient),
// in the order of the samples.
#pragma once

#include <cstdint>
#include <functional>
#include <vector>

namespace msa {
namespace sklearn {

struct LbfgsOptions {
  int m = 10;                    // maxcor
  double factr = 64.0;           // ftol / machine epsilon, scikit-learn's ftol = 64 eps
  double pgtol = 1e-4;           // gtol = LogisticRegression.tol
  int max_iter = 1000;
  int max_ls = 50;
  int max_fun = 15000;
};
struct LbfgsResult {
  std::vector<double> x;
  double f = 0.0;
  int n_iter = 0;
  int n_fun = 0;
  // 0: converged (gradient), 1: converged (decrease of f), 2: iteration or evaluation limit,
  // 3: abnormal termination of the line search
  int status = 0;
  int restarts = 0;              // times the memory was dropped after a failed line search
};
// scipy.optimize.minimize(method="L-BFGS-B", jac=True) without bounds. fg(x, g) returns f and
// fills the gradient.
LbfgsResult lbfgsb_unconstrained(const std::function<double(const std::vector<double>&, std::vector<double>&)>& fg,
                                 std::vector<double> x0, const LbfgsOptions& options = LbfgsOptions());

struct LogisticFit {
  std::vector<double> coef;      // one per column of X
  double intercept = 0.0;
  int n_iter = 0;
  int status = 0;
  double loss = 0.0;             // the mean loss at the end of the iteration
  double log_likelihood = 0.0;   // -log_loss(y, predict_proba(X), normalize=False)
};
// X: n x p row-major; y: 0 or 1 per sample (both classes must occur).
LogisticFit logistic_regression(const std::vector<double>& x, int64_t n, int p, const std::vector<double>& y,
                                int max_iter = 1000, double tol = 1e-4);

}  // namespace sklearn
}  // namespace msa
