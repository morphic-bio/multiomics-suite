// scanpy's normalize_total, log1p, highly_variable_genes and scale, and numpy's default sort.
// See include/msa/scanpy_rna.hpp. Compiled without fused multiply-add (analysis/CMakeLists.txt):
// every product and sum below is rounded separately, as in the packages' builds.
#include "msa/scanpy_rna.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "msa/common.hpp"
#include "msa/normalize.hpp"

namespace msa {
namespace scanpy {

// ---------------------------------------------------------------------------
// numpy's argsort for double precision without the AVX-512 sort: an introsort (median of three,
// insertion sort for runs of 16 items or fewer, heap sort when the depth limit is reached).
namespace {
inline bool np_less(double a, double b) { return a < b || (b != b && a == a); }

void np_aheapsort(const double* v, int64_t* tosort, int64_t n) {
  int64_t* a = tosort - 1;  // one-based indexing
  int64_t i, j, l, tmp;
  for (l = n >> 1; l > 0; --l) {
    tmp = a[l];
    for (i = l, j = l << 1; j <= n;) {
      if (j < n && np_less(v[a[j]], v[a[j + 1]])) j += 1;
      if (np_less(v[tmp], v[a[j]])) {
        a[i] = a[j];
        i = j;
        j += j;
      } else {
        break;
      }
    }
    a[i] = tmp;
  }
  for (; n > 1;) {
    tmp = a[n];
    a[n] = a[1];
    n -= 1;
    for (i = 1, j = 2; j <= n;) {
      if (j < n && np_less(v[a[j]], v[a[j + 1]])) j++;
      if (np_less(v[tmp], v[a[j]])) {
        a[i] = a[j];
        i = j;
        j += j;
      } else {
        break;
      }
    }
    a[i] = tmp;
  }
}

void np_aquicksort(const double* v, int64_t* tosort, int64_t num) {
  constexpr int kStack = 128;
  constexpr int64_t kSmall = 15;
  if (num < 2) return;
  double vp;
  int64_t* pl = tosort;
  int64_t* pr = tosort + num - 1;
  int64_t* stack[kStack];
  int64_t** sptr = stack;
  int64_t *pm, *pi, *pj, *pk, vi;
  int depth[kStack];
  int* psdepth = depth;
  int cdepth = 0;
  for (uint64_t u = static_cast<uint64_t>(num); u >>= 1;) ++cdepth;
  cdepth *= 2;
  for (;;) {
    if (cdepth < 0) {
      np_aheapsort(v, pl, pr - pl + 1);
      goto stack_pop;
    }
    while ((pr - pl) > kSmall) {
      pm = pl + ((pr - pl) >> 1);
      if (np_less(v[*pm], v[*pl])) std::swap(*pm, *pl);
      if (np_less(v[*pr], v[*pm])) std::swap(*pr, *pm);
      if (np_less(v[*pm], v[*pl])) std::swap(*pm, *pl);
      vp = v[*pm];
      pi = pl;
      pj = pr - 1;
      std::swap(*pm, *pj);
      for (;;) {
        do {
          ++pi;
        } while (np_less(v[*pi], vp));
        do {
          --pj;
        } while (np_less(vp, v[*pj]));
        if (pi >= pj) break;
        std::swap(*pi, *pj);
      }
      pk = pr - 1;
      std::swap(*pi, *pk);
      if (pi - pl < pr - pi) {
        *sptr++ = pi + 1;
        *sptr++ = pr;
        pr = pi - 1;
      } else {
        *sptr++ = pl;
        *sptr++ = pi - 1;
        pl = pi + 1;
      }
      *psdepth++ = --cdepth;
    }
    for (pi = pl + 1; pi <= pr; ++pi) {
      vi = *pi;
      vp = v[vi];
      pj = pi;
      pk = pi - 1;
      while (pj > pl && np_less(vp, v[*pk])) *pj-- = *pk--;
      *pj = vi;
    }
  stack_pop:
    if (sptr == stack) break;
    pr = *(--sptr);
    pl = *(--sptr);
    cdepth = *(--psdepth);
  }
}
}  // namespace

std::vector<int64_t> numpy_argsort(const std::vector<double>& values) {
  std::vector<int64_t> order(values.size());
  std::iota(order.begin(), order.end(), int64_t{0});
  np_aquicksort(values.data(), order.data(), static_cast<int64_t>(order.size()));
  return order;
}

// ---------------------------------------------------------------------------
MeanVar mean_var(const CsrMatrix& x, int stripes, bool squares_single) {
  const int64_t n = x.n_rows, g = x.n_cols;
  const int t_count = std::max(1, stripes);
  MeanVar r;
  r.mean.assign(g, 0.0);
  r.var.assign(g, 0.0);
  if (n == 0) return r;
  std::vector<double> sum(g, 0.0), sq(g, 0.0), part_sum, part_sq;
  if (t_count > 1) {
    part_sum.resize(g);
    part_sq.resize(g);
  }
  for (int t = 0; t < t_count; ++t) {
    std::vector<double>& s = t_count > 1 ? part_sum : sum;
    std::vector<double>& q = t_count > 1 ? part_sq : sq;
    if (t_count > 1) {
      std::fill(s.begin(), s.end(), 0.0);
      std::fill(q.begin(), q.end(), 0.0);
    }
    for (int64_t row = t; row < n; row += t_count)
      for (int64_t e = x.indptr[row]; e < x.indptr[row + 1]; ++e) {
        const float value = x.data[e];
        const int32_t c = x.indices[e];
        s[c] += static_cast<double>(value);
        if (squares_single) {
          const float square = value * value;
          q[c] += static_cast<double>(square);
        } else {
          q[c] += static_cast<double>(value) * static_cast<double>(value);
        }
      }
    if (t_count > 1)
      for (int64_t c = 0; c < g; ++c) {
        sum[c] += s[c];
        sq[c] += q[c];
      }
  }
  const double nd = static_cast<double>(n);
  const double unbiased = n != 1 ? nd / static_cast<double>(n - 1) : 1.0;
  for (int64_t c = 0; c < g; ++c) {
    const double mean = sum[c] / nd;
    const double mean_sq = sq[c] / nd;
    const double square_of_mean = mean * mean;
    double var = mean_sq - square_of_mean;
    if (n != 1) var *= unbiased;
    r.mean[c] = mean;
    r.var[c] = var;
  }
  return r;
}

// ---------------------------------------------------------------------------
NormalizeTotal normalize_total(const CsrMatrix& counts, double target_sum) {
  NormalizeTotal r;
  r.x = counts;
  const int64_t n = counts.n_rows;
  std::vector<float> total(n);
  for (int64_t i = 0; i < n; ++i) {
    double c = 0.0;
    for (int64_t e = counts.indptr[i]; e < counts.indptr[i + 1]; ++e) c += static_cast<double>(counts.data[e]);
    total[i] = static_cast<float>(c);
  }
  if (target_sum > 0) {
    r.target = static_cast<float>(target_sum);
  } else if (n > 0) {
    std::vector<float> sorted = total;
    std::sort(sorted.begin(), sorted.end());
    if (n % 2 == 1) {
      r.target = sorted[n / 2];
    } else {
      const float pair_sum = sorted[n / 2 - 1] + sorted[n / 2];
      r.target = pair_sum / 2.0f;
    }
  }
  r.factor.resize(n);
  for (int64_t i = 0; i < n; ++i) {
    const float factor = total[i] / r.target;
    r.factor[i] = factor;
    const float divisor = factor == 0.0f ? 1.0f : factor;
    for (int64_t e = counts.indptr[i]; e < counts.indptr[i + 1]; ++e) r.x.data[e] = counts.data[e] / divisor;
  }
  return r;
}

void log1p_inplace(CsrMatrix& x) {
  for (float& v : x.data) v = std::log1p(v);
}

// ---------------------------------------------------------------------------
HvgSeurat highly_variable_genes_seurat(const CsrMatrix& lognorm, const HvgSeuratOptions& options) {
  const int64_t g = lognorm.n_cols;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  HvgSeurat r;
  CsrMatrix x = lognorm;
  for (float& v : x.data) v = std::expm1(v);
  const MeanVar mv = mean_var(x, options.stripes, true);
  x = CsrMatrix();
  r.means.resize(g);
  r.dispersions.resize(g);
  for (int64_t c = 0; c < g; ++c) {
    const double mean = mv.mean[c] == 0.0 ? 1e-12 : mv.mean[c];
    double dispersion = mv.var[c] / mean;
    if (dispersion == 0.0) dispersion = nan;
    r.dispersions[c] = std::log(dispersion);
    r.means[c] = std::log1p(mean);
  }
  // Bins of equal width over the range of the means (pandas.cut with an integer number of bins):
  // n_bins + 1 edges from the smallest to the largest mean, the first lowered by 0.1% of the
  // range; a gene is in bin b when edge[b] < mean <= edge[b + 1].
  const int nb = options.n_bins;
  std::vector<int> bin(g, -1);
  if (g > 0) {
    double mn = r.means[0], mx = r.means[0];
    for (double m : r.means) {
      mn = std::min(mn, m);
      mx = std::max(mx, m);
    }
    std::vector<double> edge(nb + 1);
    if (mn == mx) {
      const double lo = mn - (mn != 0 ? 0.001 * std::fabs(mn) : 0.001);
      const double hi = mx + (mx != 0 ? 0.001 * std::fabs(mx) : 0.001);
      const double step = (hi - lo) / nb;
      for (int b = 0; b <= nb; ++b) edge[b] = b * step + lo;
      edge[nb] = hi;
    } else {
      const double step = (mx - mn) / nb;
      for (int b = 0; b <= nb; ++b) {
        const double scaled = b * step;
        edge[b] = scaled + mn;
      }
      edge[nb] = mx;
      edge[0] -= (mx - mn) * 0.001;
    }
    for (int64_t c = 0; c < g; ++c) {
      const int id = static_cast<int>(std::lower_bound(edge.begin(), edge.end(), r.means[c]) - edge.begin());
      if (id >= 1 && id <= nb) bin[c] = id - 1;
    }
  }
  // Mean and standard deviation (n - 1) of the dispersions in each bin, genes in order, NaN left
  // out: the mean from a compensated sum, the deviation from a running mean and sum of squares.
  std::vector<double> total(nb, 0.0), comp(nb, 0.0), run_mean(nb, 0.0), run_ss(nb, 0.0);
  std::vector<int64_t> count(nb, 0);
  for (int64_t c = 0; c < g; ++c) {
    const int b = bin[c];
    const double v = r.dispersions[c];
    if (b < 0 || std::isnan(v)) continue;
    const double y = v - comp[b];
    const double t = total[b] + y;
    comp[b] = (t - total[b]) - y;
    total[b] = t;
    count[b] += 1;
    const double old_mean = run_mean[b];
    run_mean[b] += (v - old_mean) / static_cast<double>(count[b]);
    run_ss[b] += (v - run_mean[b]) * (v - old_mean);
  }
  std::vector<double> avg(nb, nan), dev(nb, nan);
  for (int b = 0; b < nb; ++b) {
    if (count[b] > 0) avg[b] = total[b] / static_cast<double>(count[b]);
    if (count[b] > 1) dev[b] = std::sqrt(run_ss[b] / static_cast<double>(count[b] - 1));
    // A bin with one gene: its deviation is its mean and its mean 0, so the gene gets 1.
    if (std::isnan(dev[b])) {
      dev[b] = avg[b];
      avg[b] = 0.0;
    }
  }
  r.dispersions_norm.assign(g, nan);
  for (int64_t c = 0; c < g; ++c)
    if (bin[c] >= 0) r.dispersions_norm[c] = (r.dispersions[c] - avg[bin[c]]) / dev[bin[c]];
  r.highly_variable.assign(g, 0);
  if (options.n_top_genes > 0) {
    std::vector<double> finite;
    finite.reserve(g);
    for (double v : r.dispersions_norm)
      if (!std::isnan(v)) finite.push_back(v);
    int64_t n_top = std::min<int64_t>(options.n_top_genes, g);
    n_top = std::min<int64_t>(n_top, static_cast<int64_t>(finite.size()));
    if (n_top > 0) {
      std::sort(finite.begin(), finite.end(), std::greater<double>());
      const double cutoff = finite[n_top - 1];
      for (int64_t c = 0; c < g; ++c)
        if (!std::isnan(r.dispersions_norm[c]) && r.dispersions_norm[c] >= cutoff) r.highly_variable[c] = 1;
    }
  } else {
    for (int64_t c = 0; c < g; ++c) {
      const double dn = std::isnan(r.dispersions_norm[c]) ? 0.0 : r.dispersions_norm[c];
      const double mean = r.means[c];
      if (mean > options.min_mean && mean < options.max_mean && dn > options.min_disp && dn < options.max_disp)
        r.highly_variable[c] = 1;
    }
  }
  for (uint8_t h : r.highly_variable) r.n_selected += h;
  return r;
}

// ---------------------------------------------------------------------------
HvgSeuratV3 highly_variable_genes_seurat_v3(const CsrMatrix& counts, const HvgSeuratV3Options& options) {
  const int64_t n = counts.n_rows, g = counts.n_cols;
  HvgSeuratV3 r;
  const MeanVar mv = mean_var(counts, options.stripes, options.squares_single);
  r.means = mv.mean;
  r.variances = mv.var;
  std::vector<double> lx, ly;
  std::vector<int64_t> not_const;
  for (int64_t c = 0; c < g; ++c)
    if (mv.var[c] > 0) {
      not_const.push_back(c);
      ly.push_back(std::log10(mv.var[c]));
      lx.push_back(std::log10(mv.mean[c]));
    }
  std::vector<double> estimate(g, 0.0);
  if (!not_const.empty()) {
    const std::vector<double> fitted = loess_fit_interpolated(lx, ly, options.span, LoessRunTie::Upper);
    for (size_t i = 0; i < not_const.size(); ++i) estimate[not_const[i]] = fitted[i];
  }
  const double nd = static_cast<double>(n);
  const double vmax = std::sqrt(nd);
  std::vector<double> reg_std(g), clip(g);
  for (int64_t c = 0; c < g; ++c) {
    reg_std[c] = std::sqrt(std::pow(10.0, estimate[c]));
    const double scaled = reg_std[c] * vmax;
    clip[c] = scaled + mv.mean[c];
  }
  std::vector<double> sum(g, 0.0), sq(g, 0.0);
  for (int64_t e = 0; e < counts.nnz(); ++e) {
    const int32_t c = counts.indices[e];
    const double element = std::min(static_cast<double>(counts.data[e]), clip[c]);
    const double square = element * element;
    sq[c] += square;
    sum[c] += element;
  }
  r.variances_norm.resize(g);
  std::vector<double> negated(g);
  for (int64_t c = 0; c < g; ++c) {
    const double mean = mv.mean[c];
    const double reg_var = reg_std[c] * reg_std[c];
    const double scale = 1.0 / ((nd - 1.0) * reg_var);
    const double mean_sq = mean * mean;
    const double a = nd * mean_sq;
    const double b = a + sq[c];
    const double twice = 2.0 * sum[c];
    const double cross = twice * mean;
    const double d = b - cross;
    r.variances_norm[c] = scale * d;
    negated[c] = -r.variances_norm[c];
  }
  const std::vector<int64_t> order = numpy_argsort(negated);
  r.rank.assign(g, std::numeric_limits<double>::quiet_NaN());
  r.highly_variable.assign(g, 0);
  const int64_t n_top = std::min<int64_t>(options.n_top_genes, g);
  for (int64_t pos = 0; pos < n_top; ++pos) {
    r.rank[order[pos]] = static_cast<double>(pos);
    r.highly_variable[order[pos]] = 1;
  }
  return r;
}

// ---------------------------------------------------------------------------
Scale scale_parameters(const CsrMatrix& lognorm, int stripes) {
  const MeanVar mv = mean_var(lognorm, stripes, true);
  Scale s;
  s.mean = mv.mean;
  s.std.resize(mv.var.size());
  for (size_t c = 0; c < mv.var.size(); ++c) {
    const double sd = std::sqrt(mv.var[c]);
    s.std[c] = sd == 0.0 ? 1.0 : sd;
  }
  return s;
}

DenseMatrix scaled_columns(const CsrMatrix& lognorm, const Scale& scale, const std::vector<int64_t>& genes) {
  const int64_t n = lognorm.n_rows, k = static_cast<int64_t>(genes.size());
  std::vector<int64_t> position(lognorm.n_cols, -1);
  for (int64_t j = 0; j < k; ++j) position[genes[j]] = j;
  DenseMatrix out(n, k);
  for (int64_t i = 0; i < n; ++i) {
    double* row = out.row(i);
    for (int64_t j = 0; j < k; ++j) row[j] = (0.0 - scale.mean[genes[j]]) / scale.std[genes[j]];
    for (int64_t e = lognorm.indptr[i]; e < lognorm.indptr[i + 1]; ++e) {
      const int64_t j = position[lognorm.indices[e]];
      if (j < 0) continue;
      const double centred = static_cast<double>(lognorm.data[e]) - scale.mean[genes[j]];
      row[j] = centred / scale.std[genes[j]];
    }
  }
  return out;
}

DenseMatrix dense_columns(const CsrMatrix& x, const std::vector<int64_t>& genes) {
  const int64_t n = x.n_rows, k = static_cast<int64_t>(genes.size());
  std::vector<int64_t> position(x.n_cols, -1);
  for (int64_t j = 0; j < k; ++j) position[genes[j]] = j;
  DenseMatrix out(n, k, 0.0);
  for (int64_t i = 0; i < n; ++i)
    for (int64_t e = x.indptr[i]; e < x.indptr[i + 1]; ++e) {
      const int64_t j = position[x.indices[e]];
      if (j >= 0) out.at(i, j) = static_cast<double>(x.data[e]);
    }
  return out;
}

}  // namespace scanpy
}  // namespace msa
