#include "msa/normalize.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>

#include "msa/numerics.hpp"

#include "msa/common.hpp"

namespace msa {
std::vector<double> loess_fit_seurat_order(const std::vector<double>&,const std::vector<double>&,double,LoessRunTie);

CsrMatrix shifted_log(const CsrMatrix& counts, double target_sum) {
  CsrMatrix out = counts;
  const auto totals = row_sums(counts);
#pragma omp parallel for schedule(static)
  for (int64_t r = 0; r < out.n_rows; ++r) {
    const double f = totals[r] > 0 ? target_sum / totals[r] : 0.0;
    for (int64_t k = out.indptr[r]; k < out.indptr[r + 1]; ++k)
      out.data[k] = static_cast<float>(std::log1p(out.data[k] * f));
  }
  return out;
}

std::vector<double> shifted_log_values(const CsrMatrix& counts, double target_sum, const std::vector<int64_t>& features) {
  if (!std::is_sorted(features.begin(), features.end())) fail("shifted_log_values: features must be ascending");
  const auto totals = row_sums(counts);
  std::vector<uint8_t> keep(counts.n_cols, 0);
  for (int64_t j : features) keep[j] = 1;
  std::vector<double> out;
  for (int64_t r = 0; r < counts.n_rows; ++r) {
    for (int64_t k = counts.indptr[r]; k < counts.indptr[r + 1]; ++k) {
      if (!keep[counts.indices[k]]) continue;
      // count / total * target, the order of the operations of Seurat's LogNormalize
      out.push_back(totals[r] > 0 ? std::log1p(static_cast<double>(counts.data[k]) / totals[r] * target_sum) : 0.0);
    }
  }
  return out;
}

DenseMatrix pearson_residuals(const CsrMatrix& counts, const std::vector<int64_t>& features, double theta, double clip) {
  const int64_t n = counts.n_rows;
  const auto cell_tot = row_sums(counts);
  const auto gene_tot_all = col_sums(counts);
  double total = 0;
  for (double v : cell_tot) total += v;
  if (clip <= 0) clip = std::sqrt(static_cast<double>(n));
  const int64_t m = static_cast<int64_t>(features.size());
  std::vector<int32_t> pos(counts.n_cols, -1);
  for (int64_t j = 0; j < m; ++j) pos[features[j]] = static_cast<int32_t>(j);
  DenseMatrix out(n, m);
#pragma omp parallel for schedule(static)
  for (int64_t i = 0; i < n; ++i) {
    double* row = out.row(i);
    for (int64_t j = 0; j < m; ++j) {
      const double mu = cell_tot[i] * gene_tot_all[features[j]] / total;
      const double sd = std::sqrt(mu + mu * mu / theta);
      row[j] = sd > 0 ? -mu / sd : 0.0;
    }
    for (int64_t k = counts.indptr[i]; k < counts.indptr[i + 1]; ++k) {
      const int32_t j = pos[counts.indices[k]];
      if (j < 0) continue;
      const double mu = cell_tot[i] * gene_tot_all[features[j]] / total;
      const double sd = std::sqrt(mu + mu * mu / theta);
      row[j] = sd > 0 ? (counts.data[k] - mu) / sd : 0.0;
    }
    for (int64_t j = 0; j < m; ++j) row[j] = std::max(-clip, std::min(clip, row[j]));
  }
  return out;
}

TfIdf parse_tfidf(const std::string& s) {
  if (s == "log-tfidf") return TfIdf::LogTfIdf;
  if (s == "tf-logidf") return TfIdf::TfLogIdf;
  if (s == "logtf-logidf") return TfIdf::LogTfLogIdf;
  if (s == "idf") return TfIdf::Idf;
  fail("unknown TF-IDF variant: " + s + " (log-tfidf|tf-logidf|logtf-logidf|idf)");
}

std::string tfidf_name(TfIdf t) {
  switch (t) {
    case TfIdf::LogTfIdf: return "log-tfidf";
    case TfIdf::TfLogIdf: return "tf-logidf";
    case TfIdf::LogTfLogIdf: return "logtf-logidf";
    case TfIdf::Idf: return "idf";
  }
  return "";
}

CsrMatrix tfidf(const CsrMatrix& counts, TfIdf variant, double s, std::vector<double>* idf_out) {
  CsrMatrix out = counts;
  const auto cell_tot = row_sums(counts);
  const auto feat_tot = col_sums(counts);
  const double n = static_cast<double>(counts.n_rows);
  std::vector<double> idf(counts.n_cols, 0.0);
  for (int64_t j = 0; j < counts.n_cols; ++j) idf[j] = feat_tot[j] > 0 ? n / feat_tot[j] : 0.0;
#pragma omp parallel for schedule(static)
  for (int64_t r = 0; r < out.n_rows; ++r) {
    const double inv = cell_tot[r] > 0 ? 1.0 / cell_tot[r] : 0.0;
    for (int64_t k = out.indptr[r]; k < out.indptr[r + 1]; ++k) {
      const double x = counts.data[k];
      const double tf = x * inv;
      const double f = idf[out.indices[k]];
      double v = 0;
      switch (variant) {
        case TfIdf::LogTfIdf: v = std::log1p(tf * f * s); break;
        case TfIdf::TfLogIdf: v = tf * std::log1p(f); break;
        case TfIdf::LogTfLogIdf: v = std::log1p(tf * s) * std::log1p(f); break;
        case TfIdf::Idf: v = x * f; break;
      }
      out.data[k] = static_cast<float>(v);
    }
  }
  if (idf_out) *idf_out = idf;
  return out;
}

std::vector<double> tfidf_values(const CsrMatrix& counts, TfIdf variant, double s, const std::vector<int64_t>& features) {
  if (!std::is_sorted(features.begin(), features.end())) fail("tfidf_values: features must be ascending");
  const auto cell_tot = row_sums(counts);
  const auto feat_tot = col_sums(counts);
  const double n = static_cast<double>(counts.n_rows);
  std::vector<uint8_t> keep(counts.n_cols, 0);
  for (int64_t j : features) keep[j] = 1;
  std::vector<double> out;
  for (int64_t r = 0; r < counts.n_rows; ++r) {
    const double inv = cell_tot[r] > 0 ? 1.0 / cell_tot[r] : 0.0;
    for (int64_t k = counts.indptr[r]; k < counts.indptr[r + 1]; ++k) {
      const int64_t j = counts.indices[k];
      if (!keep[j]) continue;
      // the arithmetic of tfidf(), without the cast
      const double x = counts.data[k];
      const double tf = x * inv;
      const double f = feat_tot[j] > 0 ? n / feat_tot[j] : 0.0;
      double v = 0;
      switch (variant) {
        case TfIdf::LogTfIdf: v = std::log1p(tf * f * s); break;
        case TfIdf::TfLogIdf: v = tf * std::log1p(f); break;
        case TfIdf::LogTfLogIdf: v = std::log1p(tf * s) * std::log1p(f); break;
        case TfIdf::Idf: v = x * f; break;
      }
      out.push_back(v);
    }
  }
  return out;
}

CsrMatrix clr_per_cell(const CsrMatrix& counts) {
  CsrMatrix out = counts;
  const double nf = static_cast<double>(counts.n_cols);
#pragma omp parallel for schedule(static)
  for (int64_t r = 0; r < out.n_rows; ++r) {
    double s = 0;
    for (int64_t k = out.indptr[r]; k < out.indptr[r + 1]; ++k) s += std::log1p(counts.data[k]);
    const double g = std::exp(s / nf);
    for (int64_t k = out.indptr[r]; k < out.indptr[r + 1]; ++k)
      out.data[k] = static_cast<float>(std::log1p(counts.data[k] / g));
  }
  return out;
}

namespace {
// Two-component univariate Gaussian mixture (unequal variances) by EM; returns the mean of the
// component with the smaller mean.
double gmm2_lower_mean(const std::vector<double>& x, int iterations) {
  const size_t n = x.size();
  if (n < 2) return n ? x[0] : 0.0;
  std::vector<double> s = x;
  std::sort(s.begin(), s.end());
  const size_t h = n / 2;
  double m1 = std::accumulate(s.begin(), s.begin() + h, 0.0) / h;
  double m2 = std::accumulate(s.begin() + h, s.end(), 0.0) / (n - h);
  auto var_of = [](const std::vector<double>& v, size_t a, size_t b, double m) {
    double acc = 0;
    for (size_t i = a; i < b; ++i) acc += (v[i] - m) * (v[i] - m);
    return std::max(acc / std::max<size_t>(1, b - a), 1e-6);
  };
  double v1 = var_of(s, 0, h, m1), v2 = var_of(s, h, n, m2);
  double p1 = 0.5;
  std::vector<double> r(n);
  double prev = -1e300;
  for (int it = 0; it < iterations; ++it) {
    double ll = 0;
    for (size_t i = 0; i < n; ++i) {
      const double a = p1 * std::exp(-0.5 * (x[i] - m1) * (x[i] - m1) / v1) / std::sqrt(v1);
      const double b = (1 - p1) * std::exp(-0.5 * (x[i] - m2) * (x[i] - m2) / v2) / std::sqrt(v2);
      const double t = a + b;
      r[i] = t > 0 ? a / t : 0.5;
      ll += std::log(std::max(t, 1e-300));
    }
    double w1 = 0, s1 = 0, s2 = 0;
    for (size_t i = 0; i < n; ++i) {
      w1 += r[i];
      s1 += r[i] * x[i];
      s2 += (1 - r[i]) * x[i];
    }
    const double w2 = n - w1;
    if (w1 < 1e-9 || w2 < 1e-9) break;
    m1 = s1 / w1;
    m2 = s2 / w2;
    double q1 = 0, q2 = 0;
    for (size_t i = 0; i < n; ++i) {
      q1 += r[i] * (x[i] - m1) * (x[i] - m1);
      q2 += (1 - r[i]) * (x[i] - m2) * (x[i] - m2);
    }
    v1 = std::max(q1 / w1, 1e-6);
    v2 = std::max(q2 / w2, 1e-6);
    p1 = w1 / n;
    if (std::fabs(ll - prev) < 1e-8 * std::fabs(ll)) break;
    prev = ll;
  }
  return std::min(m1, m2);
}

// One model of mixture2_first_mean: false when the fit breaks down.
bool mixture2_fit(const std::vector<double>& x, bool equal_variance, double* mean1, double* loglik) {
  const size_t n = x.size();
  std::vector<size_t> order(n);
  std::iota(order.begin(), order.end(), size_t(0));
  std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return x[a] < x[b]; });
  std::vector<double> z(n, 0.0);  // weight of the first component
  for (size_t r = 0; r < n / 2; ++r) z[order[r]] = 1.0;
  const double tiny = std::numeric_limits<double>::epsilon();
  const double log_2pi = std::log(2.0 * 3.14159265358979323846);
  double m1 = 0, m2 = 0, v1 = 0, v2 = 0, p1 = 0, previous = 0;
  auto m_step = [&]() {
    double w1 = 0, s1 = 0, s2 = 0;
    for (size_t i = 0; i < n; ++i) {
      w1 += z[i];
      s1 += z[i] * x[i];
      s2 += (1.0 - z[i]) * x[i];
    }
    const double w2 = static_cast<double>(n) - w1;
    if (!(w1 > 0) || !(w2 > 0)) return false;
    m1 = s1 / w1;
    m2 = s2 / w2;
    double q1 = 0, q2 = 0;
    for (size_t i = 0; i < n; ++i) {
      q1 += z[i] * (x[i] - m1) * (x[i] - m1);
      q2 += (1.0 - z[i]) * (x[i] - m2) * (x[i] - m2);
    }
    if (equal_variance) v1 = v2 = (q1 + q2) / static_cast<double>(n);
    else {
      v1 = q1 / w1;
      v2 = q2 / w2;
    }
    p1 = w1 / static_cast<double>(n);
    return v1 > tiny && v2 > tiny && std::isfinite(v1) && std::isfinite(v2);
  };
  for (int iteration = 1; iteration <= 100000; ++iteration) {
    if (!m_step()) return false;
    double ll = 0;
    for (size_t i = 0; i < n; ++i) {
      const double a = std::log(p1) - 0.5 * (log_2pi + std::log(v1)) - 0.5 * (x[i] - m1) * (x[i] - m1) / v1;
      const double b = std::log1p(-p1) - 0.5 * (log_2pi + std::log(v2)) - 0.5 * (x[i] - m2) * (x[i] - m2) / v2;
      const double top = std::max(a, b);
      const double total = top + std::log(std::exp(a - top) + std::exp(b - top));
      z[i] = std::exp(a - total);
      ll += total;
    }
    if (!std::isfinite(ll)) return false;
    *loglik = ll;
    if (iteration > 1 && std::fabs(ll - previous) / (1.0 + std::fabs(ll)) < 1e-5) break;
    previous = ll;
  }
  // The parameters at hand are those of the last M-step, and the weights z those of the E-step
  // after it. When the mixing proportions and the mean weights differ by more than the square root
  // of the machine epsilon (sum of squares over the two components), one more M-step gives the
  // reported parameters.
  double w1 = 0;
  for (size_t i = 0; i < n; ++i) w1 += z[i];
  const double shift = w1 / static_cast<double>(n) - p1;
  if (2.0 * shift * shift > std::sqrt(tiny) && !m_step()) return false;
  *mean1 = m1;
  return true;
}
}  // namespace

double mixture2_first_mean(const std::vector<double>& x, bool* ok, bool* unequal_variances) {
  double mean_e = 0, mean_v = 0, ll_e = 0, ll_v = 0;
  const bool fit_e = x.size() >= 2 && mixture2_fit(x, true, &mean_e, &ll_e);
  const bool fit_v = x.size() >= 2 && mixture2_fit(x, false, &mean_v, &ll_v);
  if (ok) *ok = fit_e || fit_v;
  if (!fit_e && !fit_v) return std::numeric_limits<double>::quiet_NaN();
  // BIC = 2 log likelihood - parameters x log(n): four parameters with equal variances, five without.
  const double log_n = std::log(static_cast<double>(x.size()));
  const bool take_v = fit_v && (!fit_e || 2.0 * ll_v - 5.0 * log_n > 2.0 * ll_e - 4.0 * log_n);
  if (unequal_variances) *unequal_variances = take_v;
  return take_v ? mean_v : mean_e;
}

DsbResult dsb(const CsrMatrix& cells, const CsrMatrix& empty, const std::vector<int64_t>& isotypes,
              const DsbOptions& opt) {
  const int64_t n = cells.n_rows, p = cells.n_cols;
  if (empty.n_cols != p) fail("dsb: empty-droplet matrix has a different number of proteins");
  if (empty.n_rows < 2) fail("dsb: need empty droplets");
  // Background mean and sd of log(x + pseudocount) per protein over empty droplets.
  std::vector<double> mu(p, 0.0), sd(p, 0.0);
  {
    std::vector<double> s1(p, 0.0), s2(p, 0.0);
    const double base = std::log(opt.pseudocount);
    std::vector<int64_t> nz(p, 0);
    std::vector<double> nzs1(p, 0.0), nzs2(p, 0.0);
    for (int64_t k = 0; k < empty.nnz(); ++k) {
      const double v = std::log(empty.data[k] + opt.pseudocount);
      nz[empty.indices[k]]++;
      nzs1[empty.indices[k]] += v;
      nzs2[empty.indices[k]] += v * v;
    }
    const double ne = static_cast<double>(empty.n_rows);
    for (int64_t j = 0; j < p; ++j) {
      const double zeros = ne - nz[j];
      const double t1 = nzs1[j] + zeros * base, t2 = nzs2[j] + zeros * base * base;
      mu[j] = t1 / ne;
      sd[j] = std::sqrt(std::max((t2 - ne * mu[j] * mu[j]) / (ne - 1), 1e-12));
    }
  }
  DsbResult res;
  res.normalized = DenseMatrix(n, p);
  const double base = std::log(opt.pseudocount);
  for (int64_t i = 0; i < n; ++i) {
    double* row = res.normalized.row(i);
    for (int64_t j = 0; j < p; ++j) row[j] = (base - mu[j]) / sd[j];
    for (int64_t k = cells.indptr[i]; k < cells.indptr[i + 1]; ++k) {
      const int64_t j = cells.indices[k];
      row[j] = (std::log(cells.data[k] + opt.pseudocount) - mu[j]) / sd[j];
    }
  }
  res.record["method"] = "dsb";
  res.record["pseudocount"] = opt.pseudocount;
  res.record["n_empty_droplets"] = empty.n_rows;
  res.record["denoise"] = opt.denoise;
  if (!opt.denoise) return res;
  // Step II: per-cell background mean (lower GMM component), technical component = PC1 of
  // [background mean, isotype controls], regressed out of each protein.
  res.background_mean.assign(n, 0.0);
  int64_t mixture_failed = 0, mixture_unequal = 0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : mixture_failed, mixture_unequal)
  for (int64_t i = 0; i < n; ++i) {
    std::vector<double> v(res.normalized.row(i), res.normalized.row(i) + p);
    if (opt.mixture_background) {
      bool ok = false, unequal = false;
      const double m = mixture2_first_mean(v, &ok, &unequal);
      res.background_mean[i] = ok ? m : gmm2_lower_mean(v, opt.gmm_iterations);
      mixture_failed += !ok;
      mixture_unequal += ok && unequal;
    } else {
      res.background_mean[i] = gmm2_lower_mean(v, opt.gmm_iterations);
    }
  }
  const bool iso = opt.use_isotypes && !isotypes.empty();
  const int64_t q = 1 + (iso ? static_cast<int64_t>(isotypes.size()) : 0);
  DenseMatrix M(n, q);
  for (int64_t i = 0; i < n; ++i) {
    M.at(i, 0) = res.background_mean[i];
    for (int64_t k = 1; k < q; ++k) M.at(i, k) = res.normalized.at(i, isotypes[k - 1]);
  }
  std::vector<double> t(n);
  if (q == 1) {
    for (int64_t i = 0; i < n; ++i) t[i] = M.at(i, 0);
  } else {
    const auto mean = numerics::column_means(M);
    auto C = numerics::centered(M, mean);
    if (opt.scale_noise) {
      for (int64_t k = 0; k < q; ++k) {
        double ss = 0; for (int64_t i = 0; i < n; ++i) ss += C.at(i, k) * C.at(i, k);
        const double sd = n > 1 ? std::sqrt(ss / static_cast<double>(n - 1)) : 0.0;
        if (sd > 0) for (int64_t i = 0; i < n; ++i) C.at(i, k) /= sd;
      }
    }
    const auto decomposition = numerics::svd(C);
    DenseMatrix v(q, 1);
    for (int64_t k = 0; k < q; ++k) v.at(k, 0) = decomposition.V.at(k, 0);
    const auto scores = numerics::product(C, v);
    double c = 0;
    for (int64_t i = 0; i < n; ++i) c += scores.at(i, 0) * (M.at(i, 0) - mean[0]);
    for (int64_t i = 0; i < n; ++i) t[i] = (c < 0 ? -1 : 1) * scores.at(i, 0);
  }
  res.technical_component = t;
  const double tm = std::accumulate(t.begin(), t.end(), 0.0) / n;
  double tvar = 0;
  for (double x : t) tvar += (x - tm) * (x - tm);
#pragma omp parallel for schedule(static)
  for (int64_t j = 0; j < p; ++j) {
    double ym = 0;
    for (int64_t i = 0; i < n; ++i) ym += res.normalized.at(i, j);
    ym /= n;
    double cov = 0;
    for (int64_t i = 0; i < n; ++i) cov += (t[i] - tm) * (res.normalized.at(i, j) - ym);
    const double beta = tvar > 0 ? cov / tvar : 0.0;
    for (int64_t i = 0; i < n; ++i) res.normalized.at(i, j) -= beta * (t[i] - tm);
  }
  res.record["technical_component"] = iso ? "PC1 of background mean and isotype controls" : "background mean";
  res.record["n_isotypes"] = static_cast<int64_t>(iso ? isotypes.size() : 0);
  if (opt.scale_noise || opt.mixture_background) {
    res.record["technical_component_columns"] =
        opt.scale_noise ? "centred and divided by their standard deviations (dsb: prcomp(scale = TRUE))" : "centred";
    res.record["background_mean"] =
        opt.mixture_background
            ? "mean of the first component of a two-component mixture fitted as mclust::Mclust(x, G = 2) reports it: EM from "
              "the lower half of the cell's values, tolerance 1e-5, equal or unequal variances by BIC"
            : "lower mean of a two-component mixture with unequal variances (the suite's fit)";
    if (opt.mixture_background) {
      res.record["background_mean_cells_with_unequal_variances"] = mixture_unequal;
      res.record["background_mean_cells_without_a_fit"] = mixture_failed;
    }
  }
  return res;
}

// ---------------------------------------------------------------------------
std::vector<double> loess_fit(const std::vector<double>& x, const std::vector<double>& y, double span) {
  const size_t n = x.size();
  std::vector<double> fitted(n, 0.0);
  if (n == 0) return fitted;
  std::vector<size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return x[a] < x[b]; });
  std::vector<double> xs(n), ys(n);
  for (size_t i = 0; i < n; ++i) {
    xs[i] = x[ord[i]];
    ys[i] = y[ord[i]];
  }
  const size_t q = std::max<size_t>(3, std::min(n, static_cast<size_t>(std::floor(span * n))));
  std::vector<double> fs(n);
#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < n; ++i) {
    // The q nearest neighbours of xs[i] form a contiguous window in sorted order.
    size_t lo = i >= q ? i - q + 1 : 0;
    // Slide the window right while that brings it closer to xs[i].
    size_t best_lo = lo;
    {
      size_t a = lo;
      size_t max_lo = std::min(i, n - q);
      // binary search would do, but a linear scan from the lower bound is short relative to q.
      while (a < max_lo && xs[i] - xs[a] > xs[a + q] - xs[i]) ++a;
      best_lo = a;
    }
    const size_t a = best_lo, b = best_lo + q;  // [a, b)
    double dmax = std::max(xs[i] - xs[a], xs[b - 1] - xs[i]);
    if (dmax <= 0) dmax = 1e-12;
    double S0 = 0, S1 = 0, S2 = 0, S3 = 0, S4 = 0, T0 = 0, T1 = 0, T2 = 0;
    for (size_t k = a; k < b; ++k) {
      const double d = std::fabs(xs[k] - xs[i]) / dmax;
      if (d >= 1.0) continue;
      const double t = 1 - d * d * d;
      const double w = t * t * t;
      const double u = xs[k] - xs[i];
      const double u2 = u * u;
      S0 += w;
      S1 += w * u;
      S2 += w * u2;
      S3 += w * u2 * u;
      S4 += w * u2 * u2;
      T0 += w * ys[k];
      T1 += w * u * ys[k];
      T2 += w * u2 * ys[k];
    }
    DenseMatrix A(3, 3), rhs(3, 1);
    A.values = {S0, S1, S2, S1, S2, S3, S2, S3, S4}; rhs.values = {T0, T1, T2};
    // A singular local quadratic falls back to its weighted intercept.
    double v = std::numeric_limits<double>::quiet_NaN();
    try { v = numerics::solve(A, rhs).at(0, 0); } catch (const Error&) {}
    if (!std::isfinite(v)) v = S0 > 0 ? T0 / S0 : ys[i];
    fs[i] = v;
  }
  for (size_t i = 0; i < n; ++i) fitted[ord[i]] = fs[i];
  return fitted;
}

HvgResult hvg_vst(const CsrMatrix& counts, int64_t n_top, double span) {
  const int64_t n = counts.n_rows, g = counts.n_cols;
  HvgResult r;
  r.mean.assign(g, 0.0);
  r.variance.assign(g, 0.0);
  std::vector<double> sq(g, 0.0);
  for (int64_t k = 0; k < counts.nnz(); ++k) {
    r.mean[counts.indices[k]] += counts.data[k];
    sq[counts.indices[k]] += static_cast<double>(counts.data[k]) * counts.data[k];
  }
  for (int64_t j = 0; j < g; ++j) {
    r.mean[j] /= n;
    r.variance[j] = n > 1 ? (sq[j] - n * r.mean[j] * r.mean[j]) / (n - 1) : 0.0;
  }
  std::vector<double> lx, ly;
  std::vector<int64_t> idx;
  for (int64_t j = 0; j < g; ++j) {
    if (r.variance[j] > 0) {
      idx.push_back(j);
      lx.push_back(std::log10(r.mean[j]));
      ly.push_back(std::log10(r.variance[j]));
    }
  }
  const auto fit = loess_fit(lx, ly, span);
  r.variance_expected.assign(g, 0.0);
  for (size_t k = 0; k < idx.size(); ++k) r.variance_expected[idx[k]] = std::pow(10.0, fit[k]);
  // Standardized variance with clipping at mean + sqrt(n) * sd_expected.
  std::vector<double> reg_sd(g), clip_val(g), sum_c(g, 0.0), sum_c2(g, 0.0);
  for (int64_t j = 0; j < g; ++j) {
    reg_sd[j] = std::sqrt(r.variance_expected[j] > 0 ? r.variance_expected[j] : 1.0);
    clip_val[j] = reg_sd[j] * std::sqrt(static_cast<double>(n)) + r.mean[j];
  }
  for (int64_t k = 0; k < counts.nnz(); ++k) {
    const int64_t j = counts.indices[k];
    const double v = std::min<double>(counts.data[k], clip_val[j]);
    sum_c[j] += v;
    sum_c2[j] += v * v;
  }
  r.variance_standardized.assign(g, 0.0);
  for (int64_t j = 0; j < g; ++j) {
    const double m = r.mean[j];
    r.variance_standardized[j] =
        (n * m * m + sum_c2[j] - 2 * sum_c[j] * m) / ((n - 1) * reg_sd[j] * reg_sd[j]);
  }
  std::vector<int64_t> ord(g);
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(),
                   [&](int64_t a, int64_t b) { return r.variance_standardized[a] > r.variance_standardized[b]; });
  r.rank.assign(g, -1);
  const int64_t k = std::min(n_top, g);
  for (int64_t i = 0; i < k; ++i) {
    r.selected.push_back(ord[i]);
    r.rank[ord[i]] = i;
  }
  return r;
}

// One-dimensional local quadratic regression evaluated as R's loess does by default: vertices at
// medians, a tricube weighted fit at each vertex, cubic Hermite interpolation between vertices.
// An independent implementation of the published loess model, checked against the fitted values
// and the tree R returns; no R implementation source is used. The arithmetic is that of the
// function the DoubletFinder caller was released with; only the `tie` argument is new.
std::vector<double> loess_fit_interpolated(const std::vector<double>& x, const std::vector<double>& y, double span,
                                           LoessRunTie tie) {
  const size_t n = x.size();
  if (n < 4) return y;
  std::vector<size_t> ord(n);
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(), [&](auto a, auto b) { return x[a] < x[b]; });
  std::vector<double> xs(n), ys(n);
  for (size_t i = 0; i < n; ++i) {
    xs[i] = x[ord[i]];
    ys[i] = y[ord[i]];
  }
  double range = xs.back() - xs.front();
  if (range == 0) return std::vector<double>(n, std::accumulate(y.begin(), y.end(), 0.) / n);
  const double pad = .005 * range;
  std::vector<double> knots{xs.front() - pad, xs.back() + pad};
  const size_t leaf = std::max<size_t>(1, std::floor(n * span * .2));
  std::function<void(size_t, size_t)> split = [&](size_t lo, size_t hi) {
    if (hi - lo <= leaf || xs[lo] == xs[hi - 1]) return;
    size_t mid = (lo + hi - 1) / 2;
    // Never cut a group of identical predictor values in half: the cut goes to the nearer end of
    // the group. When both ends are equally far, R's loess cuts after the group (found by running
    // it on inputs with such groups: 120 of 120 cases); Lower cuts before it.
    if (xs[mid] == xs[mid + 1]) {
      size_t left = mid, right = mid + 1;
      while (left > lo && xs[left - 1] == xs[mid]) --left;
      while (right < hi && xs[right] == xs[mid]) ++right;
      if (left == lo) mid = right - 1;
      else if (right == hi) mid = left - 1;
      else if (tie == LoessRunTie::Lower) mid = (mid - left + 1 <= right - mid - 1) ? left - 1 : right - 1;
      else mid = (mid - left + 1 < right - mid - 1) ? left - 1 : right - 1;
    }
    if (mid + 1 >= hi) return;
    knots.push_back(xs[mid]);
    split(lo, mid + 1);
    split(mid + 1, hi);
  };
  split(0, n);
  std::sort(knots.begin(), knots.end());
  knots.erase(std::unique(knots.begin(), knots.end()), knots.end());
  std::vector<double> fit(knots.size()), der(knots.size());
  const size_t q = std::min(n, std::max<size_t>(3, std::floor(span * n)));
  for (size_t t = 0; t < knots.size(); ++t) {
    const double z = knots[t];
    size_t lo = 0, hi = n - q;
    while (lo < hi) {
      const size_t m = (lo + hi) / 2;
      if (z - xs[m] > xs[m + q] - z) lo = m + 1;
      else hi = m;
    }
    double radius = std::max(std::abs(xs[lo] - z), std::abs(xs[lo + q - 1] - z));
    if (radius <= 0) radius = 1;
    DenseMatrix design(q, 3);
    DenseMatrix response(q, 1);
    for (size_t j = 0; j < q; ++j) {
      const double u = (xs[lo + j] - z) / radius, w = std::pow(std::max(0., 1 - std::pow(std::abs(u), 3)), 1.5);
      design.at(j, 0) = w;
      design.at(j, 1) = w * u;
      design.at(j, 2) = w * u * u;
      response.at(j, 0) = ys[lo + j] * w;
    }
    const auto beta = numerics::least_squares(design, response);
    fit[t] = beta.at(0, 0);
    der[t] = beta.at(1, 0) / radius;
  }
  std::vector<double> result(n);
  for (size_t i = 0; i < n; ++i) {
    size_t b = std::upper_bound(knots.begin(), knots.end(), x[i]) - knots.begin(), a = b - 1;
    const double h = knots[b] - knots[a], u = (x[i] - knots[a]) / h, v = 1 - u;
    result[i] = v * v * (1 + 2 * u) * fit[a] + u * u * (3 - 2 * u) * fit[b] + h * u * v * (v * der[a] - u * der[b]);
  }
  return result;
}

HvgResult hvg_vst_seurat(const CsrMatrix& x, int64_t n_top, double span, LoessRunTie tie, bool seurat_order) {
  const int64_t n = x.n_rows, g = x.n_cols;
  std::vector<double> mean(g), var(g), sumsq(g), logmean, logvar;
  for (size_t k = 0; k < x.data.size(); ++k) mean[x.indices[k]] += x.data[k];
  for (double& v : mean) v /= n;
  std::vector<int64_t> nz(g);
  for (size_t k = 0; k < x.data.size(); ++k) {
    const int j = x.indices[k];
    const double d = x.data[k] - mean[j];
    sumsq[j] += d * d;
    ++nz[j];
  }
  std::vector<int64_t> eligible;
  for (int j = 0; j < g; ++j) {
    // Seurat's order for the cells without counts: (mean * mean) * their number.
    var[j] = (sumsq[j] + (mean[j] * mean[j]) * (n - nz[j])) / (n - 1);
    if (var[j] > 0) {
      eligible.push_back(j);
      logmean.push_back(std::log10(mean[j]));
      logvar.push_back(std::log10(var[j]));
    }
  }
  const auto fit = seurat_order?loess_fit_seurat_order(logmean,logvar,span,tie):loess_fit_interpolated(logmean, logvar, span, tie);
  std::vector<double> sd(g), score(g);
  for (size_t k = 0; k < eligible.size(); ++k) sd[eligible[k]] = std::sqrt(std::pow(10., fit[k]));
  const double clip = std::sqrt(double(n));
  // Standardized variance: each count as (count - mean) / sd, limited to sqrt(n), summed over the
  // cells in their order, as Seurat sums it.
  for (size_t k = 0; k < x.data.size(); ++k) {
    const int j = x.indices[k];
    if (sd[j] > 0) {
      const double v = std::min(clip, (x.data[k] - mean[j]) / sd[j]);
      score[j] += v * v;
    }
  }
  for (int j = 0; j < g; ++j)
    if (sd[j] > 0) score[j] = (score[j] + std::pow(-mean[j] / sd[j], 2) * (n - nz[j])) / (n - 1);
  // Genes without counts are left out; equal scores stay in input order.
  std::vector<int64_t> order;
  for (int64_t j = 0; j < g; ++j)
    if (mean[j] > 0) order.push_back(j);
  std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) { return score[a] > score[b]; });
  order.resize(std::min<size_t>(n_top, order.size()));
  HvgResult out;
  out.rank.assign(g, -1);
  for (size_t i = 0; i < order.size(); ++i) out.rank[order[i]] = static_cast<int64_t>(i);
  out.selected = std::move(order);
  out.mean = std::move(mean);
  out.variance = std::move(var);
  out.variance_standardized = std::move(score);
  out.variance_expected.resize(g);
  for (size_t j = 0; j < eligible.size(); ++j) out.variance_expected[eligible[j]] = std::pow(10., fit[j]);
  return out;
}

AtacSelect parse_atac_select(const std::string& s) {
  if (s == "count-quantile") return AtacSelect::CountQuantile;
  if (s == "min-count") return AtacSelect::MinCount;
  if (s == "top-n") return AtacSelect::TopN;
  if (s == "all") return AtacSelect::All;
  if (s == "count-percentile") return AtacSelect::CountPercentile;
  fail("unknown ATAC feature selection: " + s + " (count-quantile|count-percentile|min-count|top-n|all)");
}

std::vector<int64_t> select_atac_features(const CsrMatrix& counts, AtacSelect mode, double value) {
  const auto tot = col_sums(counts);
  const int64_t m = counts.n_cols;
  std::vector<int64_t> out;
  switch (mode) {
    case AtacSelect::All:
      for (int64_t j = 0; j < m; ++j)
        if (tot[j] > 0) out.push_back(j);
      break;
    case AtacSelect::MinCount:
      for (int64_t j = 0; j < m; ++j)
        if (tot[j] >= value && tot[j] > 0) out.push_back(j);
      break;
    case AtacSelect::CountQuantile: {
      std::vector<double> s = tot;
      std::sort(s.begin(), s.end());
      // Quantile by linear interpolation (type 7, as R's quantile()).
      const double h = (m - 1) * value;
      const size_t lo = static_cast<size_t>(std::floor(h));
      const double q = s.empty() ? 0.0 : s[lo] + (h - lo) * (s[std::min<size_t>(lo + 1, s.size() - 1)] - s[lo]);
      for (int64_t j = 0; j < m; ++j)
        if (tot[j] >= q && tot[j] > 0) out.push_back(j);
      break;
    }
    case AtacSelect::CountPercentile: {
      // Signac's FindTopFeatures: percentile = ecdf(totals)(total), the share of features with a total at or
      // below this one; kept when it is above the cutoff. A feature without counts is kept like any other.
      std::vector<double> s = tot;
      std::sort(s.begin(), s.end());
      for (int64_t j = 0; j < m; ++j) {
        const double at_or_below = static_cast<double>(std::upper_bound(s.begin(), s.end(), tot[j]) - s.begin());
        if (at_or_below / static_cast<double>(m) > value) out.push_back(j);
      }
      break;
    }
    case AtacSelect::TopN: {
      std::vector<int64_t> ord;
      for (int64_t j = 0; j < m; ++j)
        if (tot[j] > 0) ord.push_back(j);
      std::stable_sort(ord.begin(), ord.end(), [&](int64_t a, int64_t b) { return tot[a] < tot[b]; });
      const size_t nn = ord.size();
      const size_t lo = static_cast<size_t>(0.005 * nn), hi = static_cast<size_t>(0.005 * nn);
      std::vector<int64_t> mid(ord.begin() + lo, ord.end() - hi);
      std::reverse(mid.begin(), mid.end());
      if (static_cast<int64_t>(mid.size()) > static_cast<int64_t>(value)) mid.resize(static_cast<size_t>(value));
      out = mid;
      std::sort(out.begin(), out.end());
      break;
    }
  }
  return out;
}

}  // namespace msa
