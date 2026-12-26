#include "msa/reduce.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "msa/numerics.hpp"

#include "msa/common.hpp"

namespace msa {

namespace {
// Largest absolute loading, first in input order, determines the sign.
void fix_signs(DenseMatrix& u, DenseMatrix& v) {
  for (int64_t c = 0; c < v.cols; ++c) {
    int64_t arg = 0;
    for (int64_t j = 1; j < v.rows; ++j)
      if (std::fabs(v.at(j, c)) > std::fabs(v.at(arg, c))) arg = j;
    if (v.at(arg, c) < 0) {
      for (int64_t j = 0; j < v.rows; ++j) v.at(j, c) *= -1;
      for (int64_t i = 0; i < u.rows; ++i) u.at(i, c) *= -1;
    }
  }
}

void column_stats(const CsrMatrix& x, std::vector<double>& mean, std::vector<double>& sd) {
  const int64_t n = x.n_rows, p = x.n_cols;
  mean.assign(p, 0.0);
  std::vector<double> sq(p, 0.0);
  for (int64_t k = 0; k < x.nnz(); ++k) {
    mean[x.indices[k]] += x.data[k];
    sq[x.indices[k]] += static_cast<double>(x.data[k]) * x.data[k];
  }
  sd.assign(p, 0.0);
  for (int64_t j = 0; j < p; ++j) {
    mean[j] /= n;
    const double var = n > 1 ? (sq[j] - n * mean[j] * mean[j]) / (n - 1) : 0.0;
    sd[j] = std::sqrt(std::max(var, 0.0));
  }
}

// The same from double-precision values of the stored entries. The variance is the sum of squared
// deviations from the mean over every cell (the stored entries, and the mean squared once for
// each cell without one), which keeps its digits where the sum of squares less n times the
// squared mean does not.
void column_stats_values(const CsrMatrix& x, const std::vector<double>& values, std::vector<double>& mean,
                         std::vector<double>& sd) {
  const int64_t n = x.n_rows, p = x.n_cols;
  mean.assign(p, 0.0);
  std::vector<int64_t> stored(p, 0);
  for (int64_t k = 0; k < x.nnz(); ++k) {
    mean[x.indices[k]] += values[k];
    ++stored[x.indices[k]];
  }
  for (int64_t j = 0; j < p; ++j) mean[j] /= n;
  std::vector<double> ss(p, 0.0);
  for (int64_t k = 0; k < x.nnz(); ++k) {
    const double d = values[k] - mean[x.indices[k]];
    ss[x.indices[k]] += d * d;
  }
  sd.assign(p, 0.0);
  for (int64_t j = 0; j < p; ++j) {
    const double total = ss[j] + static_cast<double>(n - stored[j]) * mean[j] * mean[j];
    sd[j] = n > 1 ? std::sqrt(total / (n - 1)) : 0.0;
  }
}

// Seed, start vector and working dimension of an iterative decomposition for PCA.
numerics::SvdOptions pca_irlba_options(const PcaOptions& opt, int64_t n_features) {
  numerics::SvdOptions o;
  o.seed = opt.seed;
  o.threads = opt.threads;
  if (!opt.start.empty()) {
    if (static_cast<int64_t>(opt.start.size()) != n_features) fail("PCA start vector: one value per feature is needed");
    o.initial = opt.start;
  }
  if (opt.extra_work > 0) o.extra_work = opt.extra_work;
  return o;
}

// What a non-default start vector or working dimension adds to the record of an embedding.
void record_pca_start(const PcaOptions& opt, Embedding& e) {
  if (!opt.start.empty()) e.record["start_vector"] = "given";
  if (opt.extra_work > 0) e.record["extra_work"] = static_cast<int64_t>(opt.extra_work);
}

Embedding finish_embedding(DenseMatrix& U, DenseMatrix& V, std::vector<double>& D, int64_t n, double total_variance) {
  fix_signs(U, V);
  Embedding e;
  e.cells = DenseMatrix(U.rows, U.cols);
  for (int64_t i = 0; i < U.rows; ++i)
    for (int64_t j = 0; j < U.cols; ++j) e.cells.at(i, j) = U.at(i, j) * D[j];
  e.loadings = V;
  for (int64_t j = 0; j < static_cast<int64_t>(D.size()); ++j) {
    e.singular_values.push_back(D[j]);
    const double var = D[j] * D[j] / std::max<int64_t>(1, n - 1);
    e.variance.push_back(var);
    e.variance_ratio.push_back(total_variance > 0 ? var / total_variance : 0.0);
  }
  return e;
}
}  // namespace

void truncated_svd(const CsrMatrix& x, int k, uint64_t seed, int threads, DenseMatrix* u, std::vector<double>* d,
                   DenseMatrix* v, const std::vector<double>* col_center, const std::vector<double>* col_scale,
                   int extra_work, const std::vector<double>* start, const std::vector<double>* values) {
  if (values && static_cast<int64_t>(values->size()) != x.nnz()) fail("SVD values: one value per stored entry is needed");
  numerics::SvdOptions o; o.seed = seed; o.extra_work = extra_work; o.threads = threads;
  if (start) o.initial = *start;
  const auto op = numerics::sparse_operator(x.n_rows, x.n_cols, x.indptr.data(), x.indices.data(), x.data.data(),
      values ? values->data() : nullptr, col_scale, col_center);
  auto res = numerics::truncated_svd(op, k, o);
  if (!res.converged) fail("SVD did not converge");
  fix_signs(res.U, res.V);
  if (u) *u = std::move(res.U);
  if (v) *v = std::move(res.V);
  if (d) *d = std::move(res.D);
}

namespace {
// Dense reference path for clipping: z-score, clip, re-centre unless clip_recenter is false, PCA.
Embedding pca_clip_dense(const CsrMatrix& x, const PcaOptions& opt, const std::vector<double>& mean,
                         const std::vector<double>& sd) {
  const int64_t n = x.n_rows, p = x.n_cols;
  DenseMatrix dense(n, p);
  for (int64_t i = 0; i < n; ++i) {
    double* row = dense.row(i);
    for (int64_t j = 0; j < p; ++j) row[j] = opt.center ? -mean[j] : 0.0;
    for (int64_t k = x.indptr[i]; k < x.indptr[i + 1]; ++k)
      row[x.indices[k]] += opt.values ? (*opt.values)[k] : static_cast<double>(x.data[k]);
    for (int64_t j = 0; j < p; ++j) {
      if (opt.scale) row[j] /= sd[j];
      row[j] = std::max(-opt.clip, std::min(opt.clip, row[j]));
    }
  }
  PcaOptions o2 = opt;
  // Re-centre after clipping, as scanpy's pca does (it centres the matrix it is given). Seurat
  // does not: RunPCA with approx = TRUE decomposes the clipped matrix as ScaleData left it.
  o2.center = opt.clip_recenter;
  o2.scale = false;
  o2.clip = 0;
  o2.values = nullptr;
  Embedding e = pca_dense(dense, o2);
  e.record["scaling"] = "z-score, clipped at +/-" + format_double(opt.clip, 4) + " (dense path)";
  if (!opt.clip_recenter) e.record["center_after_clip"] = false;
  if (opt.values) e.record["values_precision"] = "double";
  return e;
}

// pca() on double-precision values of the stored entries (PcaOptions::values): the arithmetic of the
// single-precision path, in doubles throughout.
Embedding pca_values(const CsrMatrix& x, const PcaOptions& opt) {
  const int64_t n = x.n_rows, p = x.n_cols;
  if (static_cast<int64_t>(opt.values->size()) != x.nnz()) fail("PCA values: one value per stored entry is needed");
  std::vector<double> mean, sd;
  column_stats_values(x, *opt.values, mean, sd);
  for (auto& s : sd)
    if (s <= 0) s = 1.0;  // constant features contribute nothing after centering
  std::vector<double> values = *opt.values;
  std::vector<double> center(p);
  bool clip_applied = false;
  int64_t n_clipped = 0;
  if (opt.clip > 0) {
    if (!opt.center || !opt.scale) return pca_clip_dense(x, opt, mean, sd);
    for (int64_t j = 0; j < p; ++j)
      if (mean[j] / sd[j] > opt.clip) return pca_clip_dense(x, opt, mean, sd);
    for (int64_t k = 0; k < x.nnz(); ++k) {
      const int64_t j = x.indices[k];
      const double hi = mean[j] + opt.clip * sd[j];
      if (values[k] > hi) {
        values[k] = hi;
        ++n_clipped;
      }
    }
    clip_applied = true;
    std::vector<double> m2(p, 0.0);
    for (int64_t k = 0; k < x.nnz(); ++k) m2[x.indices[k]] += values[k];
    for (int64_t j = 0; j < p; ++j) center[j] = opt.clip_recenter ? m2[j] / n / sd[j] : mean[j] / sd[j];
  } else {
    for (int64_t j = 0; j < p; ++j) center[j] = opt.center ? (opt.scale ? mean[j] / sd[j] : mean[j]) : 0.0;
  }
  const auto op = numerics::sparse_operator(n, p, x.indptr.data(), x.indices.data(), nullptr, values.data(),
      opt.scale ? &sd : nullptr, opt.center ? &center : nullptr);
  auto res = numerics::truncated_svd(op, opt.n_comps, pca_irlba_options(opt, p));
  if (!res.converged) fail("PCA did not converge");
  // Total variance of the matrix that was decomposed.
  double total = 0;
  {
    std::vector<double> clipped_mean, clipped_sd;
    column_stats_values(x, values, clipped_mean, clipped_sd);
    for (int64_t j = 0; j < p; ++j) {
      double var = clipped_sd[j] * clipped_sd[j];
      if (opt.scale) var /= sd[j] * sd[j];
      total += std::max(var, 0.0);
    }
  }
  Embedding e = finish_embedding(res.U, res.V, res.D, n, total);
  e.record["method"] = "pca (suite restarted Golub-Kahan)";
  e.record["n_comps"] = static_cast<int64_t>(opt.n_comps);
  e.record["center"] = opt.center;
  if (clip_applied) {
    e.record["scaling"] = "z-score, clipped at +/-" + format_double(opt.clip, 4) + " (sparse: upper clip on stored values)";
    e.record["n_values_clipped"] = n_clipped;
    if (!opt.clip_recenter) e.record["center_after_clip"] = false;
  } else {
    e.record["scaling"] = opt.scale ? "z-score (implicit, no clipping)" : "none";
  }
  e.record["values_precision"] = "double";
  e.record["seed"] = static_cast<int64_t>(opt.seed);
  e.record["irlba_iterations"] = static_cast<int64_t>(res.iterations);
  e.record["irlba_converged"] = res.converged;
  record_pca_start(opt, e);
  return e;
}
}  // namespace

Embedding pca(const CsrMatrix& x, const PcaOptions& opt) {
  if (opt.values) return pca_values(x, opt);
  const int64_t n = x.n_rows, p = x.n_cols;
  std::vector<double> mean, sd;
  column_stats(x, mean, sd);
  for (auto& s : sd)
    if (s <= 0) s = 1.0;  // constant features contribute nothing after centering
  // Clipping z-scores at +/-clip without densifying: a stored value is clipped from above at
  // mean + clip * sd; zeros have z = -mean / sd and need clipping only when mean / sd > clip,
  // in which case the dense path is used. The clipped matrix is re-centred by its own column
  // means, as scanpy's pca does. Seurat does not centre again: its RunPCA (approx = TRUE) hands
  // the clipped matrix to the decomposition as it is, so a clipped gene keeps a small negative
  // mean. clip_recenter = false does that: the centre stays the mean of the unclipped values.
  const CsrMatrix* src = &x;
  CsrMatrix clipped;
  std::vector<double> center(p);
  bool clip_applied = false;
  int64_t n_clipped = 0;
  if (opt.clip > 0) {
    if (!opt.center || !opt.scale) return pca_clip_dense(x, opt, mean, sd);
    for (int64_t j = 0; j < p; ++j)
      if (mean[j] / sd[j] > opt.clip) return pca_clip_dense(x, opt, mean, sd);
    clipped = x;
    for (int64_t k = 0; k < clipped.nnz(); ++k) {
      const int64_t j = clipped.indices[k];
      const double hi = mean[j] + opt.clip * sd[j];
      if (clipped.data[k] > hi) {
        clipped.data[k] = static_cast<float>(hi);
        ++n_clipped;
      }
    }
    src = &clipped;
    clip_applied = true;
    std::vector<double> m2(p, 0.0);
    for (int64_t k = 0; k < clipped.nnz(); ++k) m2[clipped.indices[k]] += clipped.data[k];
    for (int64_t j = 0; j < p; ++j) center[j] = opt.clip_recenter ? m2[j] / n / sd[j] : mean[j] / sd[j];
  } else {
    for (int64_t j = 0; j < p; ++j) center[j] = opt.center ? (opt.scale ? mean[j] / sd[j] : mean[j]) : 0.0;
  }
  const auto op = numerics::sparse_operator(n, p, src->indptr.data(), src->indices.data(), src->data.data(), nullptr,
      opt.scale ? &sd : nullptr, opt.center ? &center : nullptr);
  auto res = numerics::truncated_svd(op, opt.n_comps, pca_irlba_options(opt, p));
  if (!res.converged) fail("PCA did not converge");
  // Total variance of the matrix that was decomposed.
  double total = 0;
  {
    std::vector<double> s1(p, 0.0), s2(p, 0.0);
    for (int64_t k = 0; k < src->nnz(); ++k) {
      s1[src->indices[k]] += src->data[k];
      s2[src->indices[k]] += static_cast<double>(src->data[k]) * src->data[k];
    }
    for (int64_t j = 0; j < p; ++j) {
      const double m = s1[j] / n;
      double var = n > 1 ? (s2[j] - n * m * m) / (n - 1) : 0.0;
      if (opt.scale) var /= sd[j] * sd[j];
      total += std::max(var, 0.0);
    }
  }
  Embedding e = finish_embedding(res.U, res.V, res.D, n, total);
  e.record["method"] = "pca (suite restarted Golub-Kahan)";
  e.record["n_comps"] = static_cast<int64_t>(opt.n_comps);
  e.record["center"] = opt.center;
  if (clip_applied) {
    e.record["scaling"] = "z-score, clipped at +/-" + format_double(opt.clip, 4) + " (sparse: upper clip on stored values)";
    e.record["n_values_clipped"] = n_clipped;
    if (!opt.clip_recenter) e.record["center_after_clip"] = false;
  } else {
    e.record["scaling"] = opt.scale ? "z-score (implicit, no clipping)" : "none";
  }
  e.record["seed"] = static_cast<int64_t>(opt.seed);
  e.record["irlba_iterations"] = static_cast<int64_t>(res.iterations);
  e.record["irlba_converged"] = res.converged;
  record_pca_start(opt, e);
  return e;
}

Embedding pca_dense(const DenseMatrix& x, const PcaOptions& opt) {
  const int64_t n = x.rows, p = x.cols;
  DenseMatrix m = x;
  double total = 0;
  const auto means = numerics::column_means(m);
  for (int64_t j = 0; j < p; ++j) {
    const double mu = means[j];
    double var = 0;
    for (int64_t i = 0; i < n; ++i) {
      if (opt.center) m.at(i, j) -= mu;
      const double d = m.at(i, j) - (opt.center ? 0.0 : mu); var += d * d;
    }
    var /= std::max<int64_t>(1, n - 1);
    if (opt.scale && var > 0) {
      const double sd = std::sqrt(var);
      for (int64_t i = 0; i < n; ++i) m.at(i, j) /= sd;
      var = 1.0;
    }
    total += var;
  }
  auto res = numerics::truncated_svd(numerics::dense_operator(m, opt.threads), opt.n_comps, pca_irlba_options(opt, p));
  if (!res.converged) fail("dense PCA did not converge");
  Embedding e = finish_embedding(res.U, res.V, res.D, n, total);
  e.record["method"] = "pca (suite restarted Golub-Kahan, dense)";
  e.record["n_comps"] = static_cast<int64_t>(opt.n_comps);
  e.record["seed"] = static_cast<int64_t>(opt.seed);
  record_pca_start(opt, e);
  return e;
}

LsiResult lsi(const CsrMatrix& tfidf_m, const std::vector<double>& depth, const LsiOptions& opt) {
  const int64_t n = tfidf_m.n_rows;
  DenseMatrix u, v;
  std::vector<double> d;
  truncated_svd(tfidf_m, opt.n_comps, opt.seed, opt.threads, &u, &d, &v, nullptr, nullptr, opt.extra_work, &opt.start,
                opt.values);
  const int64_t k = u.cols;
  LsiResult r;
  // Pearson correlation of each component with log depth.
  std::vector<double> ld(n);
  for (int64_t i = 0; i < n; ++i) ld[i] = std::log(std::max(depth[i], 1.0));
  const double lm = std::accumulate(ld.begin(), ld.end(), 0.0) / n;
  double lv = 0;
  for (double x : ld) lv += (x - lm) * (x - lm);
  for (int64_t c = 0; c < k; ++c) {
    double m = 0;
    for (int64_t i = 0; i < n; ++i) m += u.at(i, c);
    m /= n;
    double cov = 0, var = 0;
    for (int64_t i = 0; i < n; ++i) {
      cov += (u.at(i, c) - m) * (ld[i] - lm);
      var += (u.at(i, c) - m) * (u.at(i, c) - m);
    }
    r.depth_correlation.push_back(var > 0 && lv > 0 ? cov / std::sqrt(var * lv) : 0.0);
  }
  for (int64_t c = 0; c < k; ++c)
    if (opt.drop_first >= 0 ? c >= opt.drop_first : std::fabs(r.depth_correlation[c]) < opt.depth_cor_max) r.kept.push_back(c);
  Embedding& e = r.embedding;
  e.cells = DenseMatrix(n, static_cast<int64_t>(r.kept.size()));
  e.loadings = DenseMatrix(v.rows, static_cast<int64_t>(r.kept.size()));
  for (size_t kc = 0; kc < r.kept.size(); ++kc) {
    const int64_t c = r.kept[kc];
    double m = 0, s = 0;
    for (int64_t i = 0; i < n; ++i) m += u.at(i, c) * d[c];
    m /= n;
    for (int64_t i = 0; i < n; ++i) s += std::pow(u.at(i, c) * d[c] - m, 2);
    s = std::sqrt(s / std::max<int64_t>(1, n - 1));
    for (int64_t i = 0; i < n; ++i) {
      const double val = u.at(i, c) * d[c];
      e.cells.at(i, static_cast<int64_t>(kc)) = opt.standardize ? (s > 0 ? (val - m) / s : 0.0) : val;
    }
    for (int64_t j = 0; j < v.rows; ++j) e.loadings.at(j, static_cast<int64_t>(kc)) = v.at(j, c);
    e.singular_values.push_back(d[c]);
  }
  e.record["method"] = "lsi (suite restarted Golub-Kahan SVD of TF-IDF)";
  e.record["n_comps_computed"] = k;
  e.record["depth_cor_max"] = opt.depth_cor_max;
  e.record["depth_correlation"] = r.depth_correlation;
  e.record["kept_components"] = r.kept;
  e.record["standardized"] = opt.standardize;
  e.record["seed"] = static_cast<int64_t>(opt.seed);
  if (opt.extra_work > 0) e.record["extra_work"] = static_cast<int64_t>(opt.extra_work);
  if (!opt.start.empty()) e.record["start_vector"] = "given";
  if (opt.values) e.record["values_precision"] = "double";
  if (opt.drop_first >= 0)
    e.record["kept_by"] = "position: the components after the first " + std::to_string(opt.drop_first) +
                          "; depth_cor_max is not applied";
  return r;
}

Embedding spectral(const CsrMatrix& counts, const SpectralOptions& opt) {
  const int64_t n = counts.n_rows, p = counts.n_cols;
  // IDF weights from document frequency.
  std::vector<double> df(p, 0.0);
  for (int64_t k = 0; k < counts.nnz(); ++k) df[counts.indices[k]] += 1.0;
  bool all_equal = true;
  for (int64_t j = 1; j < p; ++j) all_equal &= df[j] == df[0];
  std::vector<double> w(p, 1.0);
  if (!all_equal) {
    for (int64_t j = 0; j < p; ++j) {
      double x = df[j] == 0 ? 1.0 : (df[j] == n ? n - 1.0 : df[j]);
      w[j] = std::log(static_cast<double>(n) / x);
    }
  }
  CsrMatrix X = counts;
#pragma omp parallel for schedule(static)
  for (int64_t i = 0; i < n; ++i) {
    double norm = 0;
    for (int64_t k = X.indptr[i]; k < X.indptr[i + 1]; ++k) {
      X.data[k] = static_cast<float>(X.data[k] * w[X.indices[k]]);
      norm += static_cast<double>(X.data[k]) * X.data[k];
    }
    norm = std::sqrt(norm);
    for (int64_t k = X.indptr[i]; k < X.indptr[i + 1]; ++k) X.data[k] = norm > 0 ? static_cast<float>(X.data[k] / norm) : 0.f;
  }
  // Degrees of S - I: d = X (X^T 1) - 1.
  std::vector<double> colsum = col_sums(X);
  std::vector<double> dinv(n);
  for (int64_t i = 0; i < n; ++i) {
    double s = 0;
    for (int64_t k = X.indptr[i]; k < X.indptr[i + 1]; ++k) s += X.data[k] * colsum[X.indices[k]];
    dinv[i] = s - 1.0 > 0 ? 1.0 / (s - 1.0) : 0.0;
  }
#pragma omp parallel for schedule(static)
  for (int64_t i = 0; i < n; ++i) {
    const double f = std::sqrt(dinv[i]);
    for (int64_t k = X.indptr[i]; k < X.indptr[i + 1]; ++k) X.data[k] = static_cast<float>(X.data[k] * f);
  }
  auto apply = [&](const DenseMatrix& q) {
    DenseMatrix t = multiply_transposed(X, q);
    DenseMatrix y = multiply(X, t);
    for (int64_t i = 0; i < n; ++i)
      for (int64_t j = 0; j < q.cols; ++j) y.at(i, j) -= dinv[i] * q.at(i, j);
    return y;
  };
  const int64_t b = std::min<int64_t>(n, opt.n_comps + opt.oversample);
  Rng rng(opt.seed);
  DenseMatrix q(n, b);
  for (auto& x : q.values) x = rng.normal();
  auto orthonormalize = [&](DenseMatrix& m) { m = numerics::thin_q(m); };
  orthonormalize(q);
  for (int it = 0; it < opt.iterations; ++it) {
    q = apply(q);
    orthonormalize(q);
  }
  DenseMatrix aq = apply(q);
  DenseMatrix B = numerics::product(q, aq, true);
  for (int64_t i = 0; i < b; ++i) for (int64_t j = 0; j < i; ++j)
    B.at(i, j) = B.at(j, i) = 0.5 * (B.at(i, j) + B.at(j, i));
  const auto es = numerics::symmetric_eigen(B);
  std::vector<int64_t> order(b);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int64_t a, int64_t c) { return es.values[a] > es.values[c]; });
  Embedding e;
  std::vector<int64_t> keep;
  for (int64_t k = 0; k < std::min<int64_t>(opt.n_comps, b); ++k) {
    const double ev = es.values[order[k]];
    if (opt.weight_by_sqrt_eigenvalue && ev <= 0) continue;
    keep.push_back(order[k]);
    e.singular_values.push_back(ev);  // eigenvalues
  }
  auto vecs = numerics::product(q, es.vectors);
  e.cells = DenseMatrix(n, static_cast<int64_t>(keep.size()));
  for (size_t c = 0; c < keep.size(); ++c) {
    const double f = opt.weight_by_sqrt_eigenvalue ? std::sqrt(e.singular_values[c]) : 1.0;
    // deterministic sign: largest-magnitude entry positive
    int64_t arg = 0;
    for (int64_t i = 1; i < n; ++i)
      if (std::fabs(vecs.at(i, keep[c])) > std::fabs(vecs.at(arg, keep[c]))) arg = i;
    const double sgn = vecs.at(arg, keep[c]) < 0 ? -1.0 : 1.0;
    for (int64_t i = 0; i < n; ++i) e.cells.at(i, static_cast<int64_t>(c)) = sgn * f * vecs.at(i, keep[c]);
  }
  e.record["method"] = "spectral (cosine similarity without self-similarity; D^-1/2 (S - I) D^-1/2)";
  e.record["eigenvalues"] = e.singular_values;
  e.record["n_comps"] = static_cast<int64_t>(opt.n_comps);
  e.record["weighted_by_sqrt_eigenvalue"] = opt.weight_by_sqrt_eigenvalue;
  e.record["subspace_iterations"] = static_cast<int64_t>(opt.iterations);
  e.record["seed"] = static_cast<int64_t>(opt.seed);
  return e;
}

std::vector<double> subspace_cosines(const DenseMatrix& a, const DenseMatrix& b) {
  if (a.rows != b.rows) fail("subspace_cosines: row mismatch");
  const auto qa = numerics::thin_q(a), qb = numerics::thin_q(b);
  return numerics::svd(numerics::product(qa, qb, true)).D;
}

}  // namespace msa
