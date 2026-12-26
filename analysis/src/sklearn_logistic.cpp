// scikit-learn's unpenalized LogisticRegression fitted by scipy's L-BFGS-B. See
// msa/sklearn_logistic.hpp.
//
// Written from the public sources of
//   scipy 1.17.1 (BSD-3-Clause; Copyright (c) 2001-2002 Enthought, Inc. 2003, SciPy Developers):
//     scipy/optimize/__lbfgsb.c (mainlb, cauchy, lnsrlb, matupd, projgr, dcsrch, dcstep: the C
//     translation of L-BFGS-B 3.0 by Ciyou Zhu, Richard Byrd, Jorge Nocedal and Jose Luis Morales,
//     with the MINPACK-2 line search of Jorge J. More' and David J. Thuente) and
//     scipy/optimize/_lbfgsb_py.py (the driver loop and its limits);
//   scikit-learn 1.9.1 (BSD-3-Clause; Copyright (c) 2007-2026 The scikit-learn developers):
//     sklearn/linear_model/_logistic.py (the call of the optimizer), _linear_loss.py
//     (loss_gradient), sklearn/_loss/_loss.pyx.tp (closs_grad_half_binomial),
//     sklearn/linear_model/_base.py (_predict_proba_lr), sklearn/metrics/_classification.py
//     (_log_loss).
// Only the case without bounds is written. Every expression is evaluated in the order of the
// source; this file is compiled without fused multiply-add.
#include "msa/sklearn_logistic.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "msa/common.hpp"
#include "msa/sklearn_mixture.hpp"

namespace msa {
namespace sklearn {

namespace {

enum class LsTask { Start, Fg, Convergence, Warning, Error };

struct LineSearch {
  bool brackt = false;
  int stage = 1;
  double ginit = 0, gtest = 0, gx = 0, gy = 0, finit = 0, fx = 0, fy = 0, stx = 0, sty = 0, stmin = 0, stmax = 0, width = 0, width1 = 0;
};

// dcstep: a safeguarded step and the update of the interval that holds a minimizer.
void dcstep(double& stx, double& fx, double& dx, double& sty, double& fy, double& dy, double& stp, double fp, double dp,
            bool& brackt, double stpmin, double stpmax) {
  double gamma, p, q, r, s, stpc, stpf, stpq, theta;
  const double sgnd = dp * (dx / std::fabs(dx));
  if (fp > fx) {
    theta = 3.0 * (fx - fp) / (stp - stx) + dx + dp;
    s = std::fmax(std::fabs(theta), std::fmax(std::fabs(dx), std::fabs(dp)));
    gamma = s * std::sqrt((theta / s) * (theta / s) - (dx / s) * (dp / s));
    if (stp < stx) gamma = -gamma;
    p = (gamma - dx) + theta;
    q = ((gamma - dx) + gamma) + dp;
    r = p / q;
    stpc = stx + r * (stp - stx);
    stpq = stx + ((dx / ((fx - fp) / (stp - stx) + dx)) / 2.0) * (stp - stx);
    if (std::fabs(stpc - stx) < std::fabs(stpq - stx))
      stpf = stpc;
    else
      stpf = stpc + (stpq - stpc) / 2.0;
    brackt = true;
  } else if (sgnd < 0.0) {
    theta = 3.0 * (fx - fp) / (stp - stx) + dx + dp;
    s = std::fmax(std::fabs(theta), std::fmax(std::fabs(dx), std::fabs(dp)));
    gamma = s * std::sqrt((theta / s) * (theta / s) - (dx / s) * (dp / s));
    if (stp > stx) gamma = -gamma;
    p = (gamma - dp) + theta;
    q = ((gamma - dp) + gamma) + dx;
    r = p / q;
    stpc = stp + r * (stx - stp);
    stpq = stp + (dp / (dp - dx)) * (stx - stp);
    if (std::fabs(stpc - stp) > std::fabs(stpq - stp))
      stpf = stpc;
    else
      stpf = stpq;
    brackt = true;
  } else if (std::fabs(dp) < std::fabs(dx)) {
    theta = 3.0 * (fx - fp) / (stp - stx) + dx + dp;
    s = std::fmax(std::fabs(theta), std::fmax(std::fabs(dx), std::fabs(dp)));
    gamma = s * std::sqrt(std::fmax(0.0, (theta / s) * (theta / s) - (dx / s) * (dp / s)));
    if (stp > stx) gamma = -gamma;
    p = (gamma - dp) + theta;
    q = (gamma + (dx - dp)) + gamma;
    r = p / q;
    if (r < 0.0 && gamma != 0.0)
      stpc = stp + r * (stx - stp);
    else if (stp > stx)
      stpc = stpmax;
    else
      stpc = stpmin;
    stpq = stp + (dp / (dp - dx)) * (stx - stp);
    if (brackt) {
      if (std::fabs(stpc - stp) < std::fabs(stpq - stp))
        stpf = stpc;
      else
        stpf = stpq;
      if (stp > stx)
        stpf = std::fmin(stp + 0.66 * (sty - stp), stpf);
      else
        stpf = std::fmax(stp + 0.66 * (sty - stp), stpf);
    } else {
      if (std::fabs(stpc - stp) > std::fabs(stpq - stp))
        stpf = stpc;
      else
        stpf = stpq;
      stpf = std::fmin(stpmax, stpf);
      stpf = std::fmax(stpmin, stpf);
    }
  } else {
    if (brackt) {
      theta = 3.0 * (fp - fy) / (sty - stp) + dy + dp;
      s = std::fmax(std::fabs(theta), std::fmax(std::fabs(dy), std::fabs(dp)));
      gamma = s * std::sqrt((theta / s) * (theta / s) - (dy / s) * (dp / s));
      if (stp > sty) gamma = -gamma;
      p = (gamma - dp) + theta;
      q = ((gamma - dp) + gamma) + dy;
      r = p / q;
      stpc = stp + r * (sty - stp);
      stpf = stpc;
    } else if (stp > stx) {
      stpf = stpmax;
    } else {
      stpf = stpmin;
    }
  }
  if (fp > fx) {
    sty = stp;
    fy = fp;
    dy = dp;
  } else {
    if (sgnd < 0.0) {
      sty = stx;
      fy = fx;
      dy = dx;
    }
    stx = stp;
    fx = fp;
    dx = dp;
  }
  stp = stpf;
}

// dcsrch: one call of the line search; `task` is Start on the first call of a search.
void dcsrch(double f, double g, double& stp, double ftol, double gtol, double xtol, double stpmin, double stpmax, LsTask& task,
            LineSearch& s) {
  const double xtrapl = 1.1, xtrapu = 4.0;
  if (task == LsTask::Start) {
    if (stp < stpmin || stp > stpmax || g >= 0.0 || stpmax < stpmin) {
      task = LsTask::Error;
      return;
    }
    s.brackt = false;
    s.stage = 1;
    s.finit = f;
    s.ginit = g;
    s.gtest = ftol * s.ginit;
    s.width = stpmax - stpmin;
    s.width1 = s.width / 0.5;
    s.stx = 0.0;
    s.fx = s.finit;
    s.gx = s.ginit;
    s.sty = 0.0;
    s.fy = s.finit;
    s.gy = s.ginit;
    s.stmin = 0.0;
    s.stmax = stp + xtrapu * stp;
    task = LsTask::Fg;
    return;
  }
  const double ftest = s.finit + stp * s.gtest;
  if (s.stage == 1 && f <= ftest && g >= 0.0) s.stage = 2;
  if (s.brackt && (stp <= s.stmin || stp >= s.stmax)) task = LsTask::Warning;
  if (s.brackt && (s.stmax - s.stmin) <= xtol * s.stmax) task = LsTask::Warning;
  if (stp == stpmax && f <= ftest && g <= s.gtest) task = LsTask::Warning;
  if (stp == stpmin && (f > ftest || g >= s.gtest)) task = LsTask::Warning;
  if (f <= ftest && std::fabs(g) <= gtol * (-s.ginit)) task = LsTask::Convergence;
  if (task == LsTask::Warning || task == LsTask::Convergence) return;
  if (s.stage == 1 && f <= s.fx && f > ftest) {
    const double fm = f - stp * s.gtest;
    double fxm = s.fx - s.stx * s.gtest;
    double fym = s.fy - s.sty * s.gtest;
    const double gm = g - s.gtest;
    double gxm = s.gx - s.gtest;
    double gym = s.gy - s.gtest;
    dcstep(s.stx, fxm, gxm, s.sty, fym, gym, stp, fm, gm, s.brackt, s.stmin, s.stmax);
    s.fx = fxm + s.stx * s.gtest;
    s.fy = fym + s.sty * s.gtest;
    s.gx = gxm + s.gtest;
    s.gy = gym + s.gtest;
  } else {
    dcstep(s.stx, s.fx, s.gx, s.sty, s.fy, s.gy, stp, f, g, s.brackt, s.stmin, s.stmax);
  }
  if (s.brackt) {
    if (std::fabs(s.sty - s.stx) >= 0.66 * s.width1) stp = s.stx + 0.5 * (s.sty - s.stx);
    s.width1 = s.width;
    s.width = std::fabs(s.sty - s.stx);
  }
  if (s.brackt) {
    s.stmin = std::fmin(s.stx, s.sty);
    s.stmax = std::fmax(s.stx, s.sty);
  } else {
    s.stmin = stp + xtrapl * (stp - s.stx);
    s.stmax = stp + xtrapu * (stp - s.stx);
  }
  stp = std::fmax(stp, stpmin);
  stp = std::fmin(stp, stpmax);
  if ((s.brackt && (stp <= s.stmin || stp >= s.stmax)) || (s.brackt && (s.stmax - s.stmin <= xtol * s.stmax))) stp = s.stx;
  task = LsTask::Fg;
}

inline double dot(const std::vector<double>& a, const std::vector<double>& b) {
  double s = 0.0;
  for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return s;
}

inline double max_abs(const std::vector<double>& g) {
  double m = 0.0;
  for (double v : g) m = std::fmax(m, std::fabs(v));
  return m;
}

}  // namespace

LbfgsResult lbfgsb_unconstrained(const std::function<double(const std::vector<double>&, std::vector<double>&)>& fg,
                                 std::vector<double> x, const LbfgsOptions& o) {
  const size_t n = x.size();
  const double epsmach = 2.220446049250313e-016;
  const double tol = o.factr * epsmach;
  const double ftol = 1e-3, gtol = 0.9, xtol = 0.1;
  LbfgsResult res;
  std::vector<double> g(n), d(n), z(n), t(n), r(n), q(n);
  // correction pairs, oldest first: s, y and s'y as the routine stores it
  std::vector<std::vector<double>> ws, wy;
  std::vector<double> sy;
  double theta = 1.0;
  int iter = 0;
  double f = fg(x, g);
  res.n_fun = 1;
  double sbgnrm = max_abs(g);
  auto finish = [&](int status) {
    res.x = x;
    res.f = f;
    res.n_iter = iter;
    res.status = status;
    return res;
  };
  if (sbgnrm <= o.pgtol) return finish(0);
  for (;;) {
    const size_t col = ws.size();
    if (col == 0) {
      // the generalized Cauchy point without bounds: along -g by -f1 / f2, f1 = -g'g, f2 = -theta f1
      z = x;
      if (sbgnrm > 0.0) {
        double f1 = 0.0;
        for (size_t i = 0; i < n; ++i) {
          const double neggi = -g[i];
          d[i] = neggi;
          f1 = f1 - neggi * neggi;
        }
        const double f2 = -theta * f1;
        double dtm = -f1 / f2;
        if (dtm <= 0.0) dtm = 0.0;
        const double tsum = 0.0 + dtm;
        for (size_t i = 0; i < n; ++i) z[i] = z[i] + tsum * d[i];
      }
    } else {
      // d = -B^-1 g for the limited-memory matrix of the stored pairs with B0 = theta I (two-loop recursion)
      std::vector<double> alpha(col);
      q = g;
      for (size_t k = col; k-- > 0;) {
        alpha[k] = dot(ws[k], q) / sy[k];
        for (size_t i = 0; i < n; ++i) q[i] -= alpha[k] * wy[k][i];
      }
      for (size_t i = 0; i < n; ++i) q[i] = q[i] / theta;
      for (size_t k = 0; k < col; ++k) {
        const double beta = dot(wy[k], q) / sy[k];
        for (size_t i = 0; i < n; ++i) q[i] += (alpha[k] - beta) * ws[k][i];
      }
      for (size_t i = 0; i < n; ++i) z[i] = x[i] + (-q[i]);
    }
    for (size_t i = 0; i < n; ++i) d[i] = z[i] - x[i];

    // ---- line search (lnsrlb) ----
    const double dnorm = std::sqrt(dot(d, d));
    const double stpmx = 1.0e+10;
    double stp = iter == 0 ? std::fmin(1.0 / dnorm, stpmx) : 1.0;
    t = x;
    r = g;
    const double fold = f;
    int ifun = 0, iback = 0;
    LsTask task = LsTask::Start;
    LineSearch ls;
    double gd = 0.0, gdold = 0.0;
    bool failed = false;
    for (;;) {
      gd = dot(g, d);
      if (ifun == 0) {
        gdold = gd;
        if (gd >= 0.0) {  // no descent along d: the search is impossible
          failed = true;
          break;
        }
      }
      dcsrch(f, gd, stp, ftol, gtol, xtol, 0.0, stpmx, task, ls);
      if (task == LsTask::Convergence || task == LsTask::Warning) break;
      ++ifun;
      iback = ifun - 1;
      if (stp == 1.0) {
        x = z;
      } else {
        for (size_t i = 0; i < n; ++i) x[i] = stp * d[i] + t[i];
      }
      if (iback >= o.max_ls) {
        failed = true;
        break;
      }
      f = fg(x, g);
      ++res.n_fun;
    }
    if (failed) {
      x = t;
      g = r;
      f = fold;
      if (col == 0) return finish(3);
      // drop the memory and restart from the steepest descent direction
      ws.clear();
      wy.clear();
      sy.clear();
      theta = 1.0;
      ++res.restarts;
      continue;
    }

    // ---- a new iterate ----
    ++iter;
    sbgnrm = max_abs(g);
    if (iter >= o.max_iter || res.n_fun > o.max_fun) return finish(2);
    if (sbgnrm <= o.pgtol) return finish(0);
    {
      const double ddum = std::fmax(std::fmax(std::fabs(fold), std::fabs(f)), 1.0);
      if ((fold - f) <= tol * ddum) return finish(1);
    }
    for (size_t i = 0; i < n; ++i) r[i] = g[i] - r[i];
    const double rnorm = std::sqrt(dot(r, r));
    const double rr = rnorm * rnorm;
    double dr, ddum;
    if (stp == 1.0) {
      dr = gd - gdold;
      ddum = -gdold;
    } else {
      dr = (gd - gdold) * stp;
      for (double& v : d) v *= stp;
      ddum = -gdold * stp;
    }
    if (dr <= epsmach * ddum) continue;  // the pair is not kept
    if (static_cast<int>(ws.size()) == o.m) {
      ws.erase(ws.begin());
      wy.erase(wy.begin());
      sy.erase(sy.begin());
    }
    ws.push_back(d);
    wy.push_back(r);
    sy.push_back(dr);
    theta = rr / dr;
  }
}

LogisticFit logistic_regression(const std::vector<double>& x, int64_t n, int p, const std::vector<double>& y, int max_iter,
                                double tol) {
  if (static_cast<int64_t>(x.size()) != n * p || static_cast<int64_t>(y.size()) != n) fail("logistic regression: sizes do not match");
  {
    bool zero = false, one = false;
    for (double v : y) (v == 0.0 ? zero : one) = true;
    if (!zero || !one) fail("logistic regression: samples of two classes are needed");
  }
  std::vector<double> loss(n), grad(n);
  const double dn = static_cast<double>(n);
  // LinearModelLoss.loss_gradient with HalfBinomialLoss, no sample weights, no penalty (C = inf)
  auto fg = [&](const std::vector<double>& w, std::vector<double>& g) {
    for (int64_t i = 0; i < n; ++i) {
      double raw = 0.0;
      for (int k = 0; k < p; ++k) raw += x[i * p + k] * w[k];
      raw = raw + w[p];
      const double yt = y[i];
      double l, gr;
      if (raw <= -37) {
        gr = std::exp(raw);
        l = gr - yt * raw;
        gr -= yt;
      } else if (raw <= -2) {
        gr = std::exp(raw);
        l = std::log1p(gr) - yt * raw;
        gr = ((1 - yt) * gr - yt) / (1 + gr);
      } else if (raw <= 18) {
        gr = std::exp(-raw);
        l = std::log1p(gr) + (1 - yt) * raw;
        gr = ((1 - yt) - yt * gr) / (1 + gr);
      } else {
        gr = std::exp(-raw);
        l = gr + (1 - yt) * raw;
        gr = ((1 - yt) - yt * gr) / (1 + gr);
      }
      loss[i] = l;
      grad[i] = gr;
    }
    double value = numpy_pairwise_sum(loss.data(), n) / dn;
    value += 0.0;
    for (int64_t i = 0; i < n; ++i) grad[i] /= dn;
    for (int k = 0; k < p; ++k) {
      double s = 0.0;
      for (int64_t i = 0; i < n; ++i) s += x[i * p + k] * grad[i];
      g[k] = s + 0.0 * w[k];
    }
    g[p] = numpy_pairwise_sum(grad.data(), n);
    return value;
  };
  LbfgsOptions o;
  o.max_iter = max_iter;
  o.pgtol = tol;
  const LbfgsResult r = lbfgsb_unconstrained(fg, std::vector<double>(p + 1, 0.0), o);
  LogisticFit fit;
  fit.coef.assign(r.x.begin(), r.x.begin() + p);
  fit.intercept = r.x[p];
  fit.n_iter = std::min(r.n_iter, max_iter);
  fit.status = r.status;
  fit.loss = r.f;
  // -log_loss(y, predict_proba(X), normalize=False): expit of the decision function, the two
  // probabilities cut to [eps, 1 - eps], the log of the one of the sample's class
  const double eps = std::numeric_limits<double>::epsilon();
  for (int64_t i = 0; i < n; ++i) {
    double dec = 0.0;
    for (int k = 0; k < p; ++k) dec += x[i * p + k] * fit.coef[k];
    dec = dec + fit.intercept;
    const double p1 = 1.0 / (1.0 + std::exp(-dec));
    const double p0 = 1 - p1;
    const double chosen = std::min(std::max(y[i] != 0.0 ? p1 : p0, eps), 1 - eps);
    loss[i] = -(y[i] != 0.0 ? 0.0 + y[i] * std::log(chosen) : (1.0 - y[i]) * std::log(chosen) + 0.0);
  }
  fit.log_likelihood = -numpy_pairwise_sum(loss.data(), n);
  return fit;
}

}  // namespace sklearn
}  // namespace msa
