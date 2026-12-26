// tl.marker_regions and tl.diff_test of SnapATAC2 2.8.0 at their defaults. See
// msa/snapatac2_markers.hpp.
//
// Written from the public source of SnapATAC2 2.8.0 (MIT; Copyright (c) 2022-2024 Kai Zhang):
// snapatac2/tools/_diff.py (marker_regions, diff_test, _filter_features, _diff_test_helper,
// _likelihood_ratio_test, _p_adjust_bh) and snapatac2/tools/_misc.py (aggregate_X, _normalize,
// _get_sizes); the z-score from scipy 1.17.1 (BSD-3-Clause): scipy/stats/_stats_py.py (zmap,
// _xp_mean, _xp_var). The order of the groups is that of the natsort package at its defaults,
// established from its documentation and its results on small inputs (natsort is MIT; its
// source was not needed). Every expression is evaluated in the order of the Python source; this
// file is compiled without fused multiply-add.
#include "msa/snapatac2_markers.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

#include <omp.h>

#include "msa/common.hpp"
#include "msa/sklearn_logistic.hpp"
#include "msa/sklearn_mixture.hpp"

namespace msa {
namespace snapatac2 {

namespace {

inline bool is_digit(char c) { return c >= '0' && c <= '9'; }

// The natsort key of a label: runs of other characters and runs of digits in turn, starting with
// a run of other characters (empty when the label starts with a digit).
struct NaturalKey {
  std::vector<std::string> text;
  std::vector<std::string> number;  // digits without leading zeros
};
NaturalKey natural_key(const std::string& s) {
  NaturalKey k;
  size_t i = 0;
  while (i < s.size() || k.text.empty()) {
    size_t j = i;
    while (j < s.size() && !is_digit(s[j])) ++j;
    k.text.push_back(s.substr(i, j - i));
    i = j;
    if (i >= s.size()) break;
    while (j < s.size() && is_digit(s[j])) ++j;
    size_t a = i;
    while (a + 1 < j && s[a] == '0') ++a;
    k.number.push_back(s.substr(a, j - a));
    i = j;
  }
  return k;
}
// -1, 0, 1
int compare_keys(const NaturalKey& a, const NaturalKey& b) {
  for (size_t i = 0;; ++i) {
    const bool at = i < a.text.size(), bt = i < b.text.size();
    if (!at || !bt) return at == bt ? 0 : (at ? 1 : -1);
    if (a.text[i] != b.text[i]) return a.text[i] < b.text[i] ? -1 : 1;
    const bool an = i < a.number.size(), bn = i < b.number.size();
    if (!an || !bn) return an == bn ? 0 : (an ? 1 : -1);
    if (a.number[i].size() != b.number[i].size()) return a.number[i].size() < b.number[i].size() ? -1 : 1;
    if (a.number[i] != b.number[i]) return a.number[i] < b.number[i] ? -1 : 1;
  }
}

// scipy.special.ndtr: the standard normal distribution function through erf near 0 and erfc
// in the tails.
double ndtr(double a) {
  if (std::isnan(a)) return std::numeric_limits<double>::quiet_NaN();
  const double x = a * M_SQRT1_2;
  const double z = std::fabs(x);
  if (z < 1.0) return 0.5 + 0.5 * std::erf(x);
  double y = 0.5 * std::erfc(z);
  if (x > 0) y = 1.0 - y;
  return y;
}

// numpy.minimum: a NaN operand gives NaN.
inline double np_minimum(double a, double b) {
  if (std::isnan(a) || std::isnan(b)) return std::numeric_limits<double>::quiet_NaN();
  return a < b ? a : b;
}

}  // namespace

std::vector<std::string> natural_order(const std::vector<std::string>& labels) {
  std::vector<std::string> u(labels);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  std::vector<NaturalKey> keys;
  keys.reserve(u.size());
  for (const std::string& s : u) keys.push_back(natural_key(s));
  std::vector<size_t> order(u.size());
  for (size_t i = 0; i < order.size(); ++i) order[i] = i;
  std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return compare_keys(keys[a], keys[b]) < 0; });
  std::vector<std::string> out;
  out.reserve(u.size());
  for (size_t i : order) out.push_back(u[i]);
  return out;
}

std::vector<int64_t> region_lengths(const std::vector<std::string>& names) {
  std::vector<int64_t> out;
  out.reserve(names.size());
  for (const std::string& s : names) {
    // x.split(':')[1].split('-'): the text between the first and the second colon, cut at '-'
    const size_t colon = s.find(':');
    if (colon == std::string::npos) fail("region name without ':': " + s);
    const size_t next = s.find(':', colon + 1);
    const std::string range = s.substr(colon + 1, next == std::string::npos ? std::string::npos : next - colon - 1);
    const size_t dash = range.find('-');
    if (dash == std::string::npos) fail("region name without '-': " + s);
    const size_t dash2 = range.find('-', dash + 1);
    out.push_back(std::stoll(range.substr(dash + 1, dash2 == std::string::npos ? std::string::npos : dash2 - dash - 1)) -
                  std::stoll(range.substr(0, dash)));
  }
  return out;
}

MarkerRegions marker_regions(const CsrMatrix& x, const std::vector<std::string>& group_of_cell,
                             const std::vector<int64_t>& feature_length, const MarkerRegionsOptions& options) {
  if (static_cast<int64_t>(group_of_cell.size()) != x.n_rows) fail("marker_regions: one group per cell is required");
  if (static_cast<int64_t>(feature_length.size()) != x.n_cols) fail("marker_regions: one length per feature is required");
  MarkerRegions r;
  r.groups = natural_order(group_of_cell);
  const int64_t G = static_cast<int64_t>(r.groups.size());
  const int64_t P = x.n_cols;
  std::map<std::string, int64_t> at;
  for (int64_t g = 0; g < G; ++g) at[r.groups[g]] = g;
  // aggregate_X(normalize="RPKM"): sums per group, over (total / 1e6), over (length / 1000)
  DenseMatrix v(G, P, 0.0);
  for (int64_t i = 0; i < x.n_rows; ++i) {
    double* row = v.row(at[group_of_cell[i]]);
    for (int64_t p = x.indptr[i]; p < x.indptr[i + 1]; ++p) row[x.indices[p]] += static_cast<double>(x.data[p]);
  }
  for (int64_t g = 0; g < G; ++g) {
    double* row = v.row(g);
    const double total = sklearn::numpy_pairwise_sum(row, P);
    const double scale = total / 1000000.0;
    for (int64_t j = 0; j < P; ++j) {
      row[j] = row[j] / scale;
      row[j] /= static_cast<double>(feature_length[j]) / 1000.0;
    }
  }
  DenseMatrix z(G, P, 0.0), sf(G, P, 0.0);
  r.markers.assign(G, std::vector<int32_t>());
  const double eps = std::numeric_limits<double>::epsilon();
  std::vector<double> a(G);
  for (int64_t j = 0; j < P; ++j) {
    double sum = 0.0;
    for (int64_t g = 0; g < G; ++g) {
      a[g] = std::log2(1 + v.at(g, j));
      sum += a[g];
    }
    const double mean = sum / static_cast<double>(G);
    double ss = 0.0;
    for (int64_t g = 0; g < G; ++g) {
      const double d = a[g] - mean;
      ss += d * d;
    }
    const double sd = std::sqrt(ss / static_cast<double>(G));
    const bool constant = sd <= std::fabs(eps * mean);
    if (constant) ++r.features_without_z;
    for (int64_t g = 0; g < G; ++g) {
      const double zz = constant ? std::numeric_limits<double>::quiet_NaN() : (a[g] - mean) / sd;
      const double tail = ndtr(-zz);
      z.at(g, j) = zz;
      sf.at(g, j) = tail;
      if (tail < options.pvalue) {
        r.markers[g].push_back(static_cast<int32_t>(j));
        ++r.n_rows;
      }
    }
  }
  if (options.keep_statistics) {
    r.rpkm = std::move(v);
    r.z = std::move(z);
    r.sf = std::move(sf);
  }
  return r;
}

std::vector<double> p_adjust_bh(const std::vector<double>& p) {
  const size_t n = p.size();
  std::vector<size_t> order(n);
  for (size_t i = 0; i < n; ++i) order[i] = i;
  // ascending, NaN last (numpy.argsort); read from the end
  std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
    if (std::isnan(p[a]) || std::isnan(p[b])) return !std::isnan(p[a]) && std::isnan(p[b]);
    return p[a] < p[b];
  });
  std::vector<double> q(n);
  double running = 0.0;
  for (size_t k = 0; k < n; ++k) {
    const size_t i = order[n - 1 - k];
    const double step = static_cast<double>(n) / static_cast<double>(n - k);
    const double value = step * p[i];
    running = k == 0 ? value : np_minimum(running, value);
    q[i] = np_minimum(1.0, running);
  }
  return q;
}

std::vector<int64_t> DiffTest::order_by_adjusted_p() const {
  std::vector<int64_t> order(feature.size());
  for (size_t i = 0; i < order.size(); ++i) order[i] = static_cast<int64_t>(i);
  std::stable_sort(order.begin(), order.end(), [&](int64_t a, int64_t b) { return adjusted_p_value[a] < adjusted_p_value[b]; });
  return order;
}

DiffTest diff_test(const CsrMatrix& x, const std::vector<int64_t>& cells1, const std::vector<int64_t>& cells2,
                   const std::vector<int64_t>& features_in, const DiffTestOptions& options, int threads) {
  const int64_t n1 = static_cast<int64_t>(cells1.size()), n2 = static_cast<int64_t>(cells2.size());
  if (n1 < 1 || n2 < 1) fail("diff_test: both groups need cells");
  const int64_t n = n1 + n2;
  const int64_t P = x.n_cols;
  std::vector<int64_t> cells(cells1);
  cells.insert(cells.end(), cells2.begin(), cells2.end());
  for (int64_t c : cells)
    if (c < 0 || c >= x.n_rows) fail("diff_test: cell index out of range");
  std::vector<int64_t> features(features_in);
  if (features.empty()) {
    features.resize(P);
    for (int64_t j = 0; j < P; ++j) features[j] = j;
  }
  DiffTest r;
  r.features_given = static_cast<int64_t>(features.size());

  // _filter_features: counts per group over every column (+ 1), per million, log2 of the ratio
  std::vector<double> sum1(P, 0.0), sum2(P, 0.0);
  std::vector<int64_t> nz1(P, 0), nz2(P, 0);
  std::vector<double> covariate(n);  // log1p of the cell's total count
  for (int64_t k = 0; k < n; ++k) {
    const int64_t c = cells[k];
    double total = 0.0;
    for (int64_t p = x.indptr[c]; p < x.indptr[c + 1]; ++p) {
      const double v = static_cast<double>(x.data[p]);
      total += v;
      (k < n1 ? sum1 : sum2)[x.indices[p]] += v;
      if (v != 0.0) ++(k < n1 ? nz1 : nz2)[x.indices[p]];
    }
    covariate[k] = std::log1p(total);
  }
  double s1 = 0.0, s2 = 0.0;
  for (int64_t j = 0; j < P; ++j) {
    sum1[j] += 1;
    sum2[j] += 1;
    s1 += sum1[j];
    s2 += sum2[j];
  }
  const double scale1 = s1 / 1000000, scale2 = s2 / 1000000;
  std::vector<uint8_t> tested(P, 0);
  for (int64_t j : features) {
    if (j < 0 || j >= P) fail("diff_test: feature index out of range");
    const bool pct = static_cast<double>(nz1[j]) / static_cast<double>(n1) >= options.min_pct ||
                     static_cast<double>(nz2[j]) / static_cast<double>(n2) >= options.min_pct;
    if (!pct) continue;
    ++r.features_passing_min_pct;
    const double fc = std::log2((sum1[j] / scale1) / (sum2[j] / scale2));
    const double signed_fc = options.direction == 0 ? std::fabs(fc) : (options.direction > 0 ? fc : -fc);
    if (signed_fc >= options.min_log_fc) {
      r.feature.push_back(j);
      r.log2_fold_change.push_back(fc);
      tested[j] = 1;
    }
  }
  const int64_t T = static_cast<int64_t>(r.feature.size());
  r.p_value.assign(T, 0.0);
  r.chi.assign(T, 0.0);
  r.loglik_reduced.assign(T, 0.0);
  r.loglik_full.assign(T, 0.0);
  r.iterations_reduced.assign(T, 0);
  r.iterations_full.assign(T, 0);
  r.status_reduced.assign(T, 0);
  r.status_full.assign(T, 0);
  if (T == 0) return r;

  // the cells with a stored entry, per tested feature (a feature given twice is tested twice)
  std::vector<int64_t> slot(P, -1);
  std::vector<std::vector<int32_t>> present;
  {
    int64_t distinct = 0;
    for (int64_t j : r.feature)
      if (slot[j] < 0) slot[j] = distinct++;
    present.assign(distinct, std::vector<int32_t>());
    for (int64_t k = 0; k < n; ++k) {
      const int64_t c = cells[k];
      for (int64_t p = x.indptr[c]; p < x.indptr[c + 1]; ++p)
        if (slot[x.indices[p]] >= 0) present[slot[x.indices[p]]].push_back(static_cast<int32_t>(k));
    }
    for (int64_t j : r.feature) {
      const size_t with = present[slot[j]].size();
      if (with == 0 || static_cast<int64_t>(with) == n)
        fail("diff_test: a tested feature is present in none or in all of the cells (scikit-learn refuses a fit with one class)");
    }
  }
  // the two designs: the covariate, and the covariate with the group (0 for group 1, 1 for group 2)
  std::vector<double> x0(covariate), x1(2 * n);
  for (int64_t k = 0; k < n; ++k) {
    x1[2 * k] = covariate[k];
    x1[2 * k + 1] = k < n1 ? 0.0 : 1.0;
  }
#pragma omp parallel num_threads(std::max(1, threads))
  {
    std::vector<double> y(n);
#pragma omp for schedule(dynamic, 16)
    for (int64_t t = 0; t < T; ++t) {
      std::fill(y.begin(), y.end(), 0.0);
      for (int32_t k : present[slot[r.feature[t]]]) y[k] = 1.0;
      const sklearn::LogisticFit reduced = sklearn::logistic_regression(x0, n, 1, y, options.max_iter, options.tol);
      const sklearn::LogisticFit full = sklearn::logistic_regression(x1, n, 2, y, options.max_iter, options.tol);
      const double chi = -2 * (reduced.log_likelihood - full.log_likelihood);
      r.chi[t] = chi;
      r.loglik_reduced[t] = reduced.log_likelihood;
      r.loglik_full[t] = full.log_likelihood;
      // chi2.sf(chi, 1): 1 at or below 0, else the upper tail of chi-square with one degree of freedom
      r.p_value[t] = std::isnan(chi) ? chi : (chi <= 0.0 ? 1.0 : std::erfc(std::sqrt(chi / 2.0)));
      r.iterations_reduced[t] = reduced.n_iter;
      r.iterations_full[t] = full.n_iter;
      r.status_reduced[t] = static_cast<int8_t>(reduced.status);
      r.status_full[t] = static_cast<int8_t>(full.status);
    }
  }
  r.adjusted_p_value = p_adjust_bh(r.p_value);
  return r;
}

}  // namespace snapatac2
}  // namespace msa
