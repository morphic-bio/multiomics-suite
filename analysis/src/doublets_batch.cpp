#include "msa/doublets_batch.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <numeric>

#include "msa/numerics.hpp"

#include "msa/common.hpp"
#include "msa/normalize.hpp"
#include "msa/reduce.hpp"

namespace msa {

double Gmm2::posterior_high(double x) const {
  const int h = high(), l = 1 - h;
  auto dens = [&](int c) { return w[c] * std::exp(-0.5 * (x - mean[c]) * (x - mean[c]) / var[c]) / std::sqrt(var[c]); };
  const double a = dens(h), b = dens(l);
  return a + b > 0 ? a / (a + b) : (x > mean[h] ? 1.0 : 0.0);
}

Gmm2 fit_gmm2(const std::vector<double>& x, int max_iterations, double tol) {
  Gmm2 g;
  const size_t n = x.size();
  if (n < 4) return g;
  // Initialize from the lower and upper halves of the sorted values.
  std::vector<double> s = x;
  std::sort(s.begin(), s.end());
  const size_t h = n / 2;
  for (int c = 0; c < 2; ++c) {
    const size_t a = c == 0 ? 0 : h, b = c == 0 ? h : n;
    double m = 0;
    for (size_t i = a; i < b; ++i) m += s[i];
    m /= (b - a);
    double v = 0;
    for (size_t i = a; i < b; ++i) v += (s[i] - m) * (s[i] - m);
    g.mean[c] = m;
    g.var[c] = std::max(v / (b - a), 1e-8);
    g.w[c] = 0.5;
  }
  std::vector<double> r(n);
  double prev = -std::numeric_limits<double>::infinity();
  for (int it = 0; it < max_iterations; ++it) {
    double ll = 0;
    for (size_t i = 0; i < n; ++i) {
      const double d0 = g.w[0] * std::exp(-0.5 * (x[i] - g.mean[0]) * (x[i] - g.mean[0]) / g.var[0]) / std::sqrt(g.var[0]);
      const double d1 = g.w[1] * std::exp(-0.5 * (x[i] - g.mean[1]) * (x[i] - g.mean[1]) / g.var[1]) / std::sqrt(g.var[1]);
      const double t = d0 + d1;
      r[i] = t > 0 ? d0 / t : 0.5;
      ll += std::log(std::max(t, 1e-300));
    }
    double n0 = 0, s0 = 0, s1 = 0;
    for (size_t i = 0; i < n; ++i) {
      n0 += r[i];
      s0 += r[i] * x[i];
      s1 += (1 - r[i]) * x[i];
    }
    const double n1 = n - n0;
    if (n0 < 1e-9 || n1 < 1e-9) break;
    g.mean[0] = s0 / n0;
    g.mean[1] = s1 / n1;
    double v0 = 0, v1 = 0;
    for (size_t i = 0; i < n; ++i) {
      v0 += r[i] * (x[i] - g.mean[0]) * (x[i] - g.mean[0]);
      v1 += (1 - r[i]) * (x[i] - g.mean[1]) * (x[i] - g.mean[1]);
    }
    g.var[0] = std::max(v0 / n0, 1e-8);
    g.var[1] = std::max(v1 / n1, 1e-8);
    g.w[0] = n0 / n;
    g.w[1] = n1 / n;
    g.iterations = it + 1;
    if (std::fabs(ll - prev) <= tol * std::fabs(ll)) {
      g.converged = true;
      break;
    }
    prev = ll;
  }
  return g;
}

double scrublet_score(int n_sim, int k, double rho, double r) {
  const double q = (n_sim + 1.0) / (k + 2.0);
  return q * rho / r / (1.0 - rho - q * (1.0 - rho - rho / r));
}

double threshold_minimum(const std::vector<double>& values, int nbins) {
  if (values.empty()) return std::numeric_limits<double>::quiet_NaN();
  const double lo = *std::min_element(values.begin(), values.end());
  const double hi = *std::max_element(values.begin(), values.end());
  if (hi <= lo) return std::numeric_limits<double>::quiet_NaN();
  std::vector<double> h(nbins, 0.0), centers(nbins);
  const double w = (hi - lo) / nbins;
  for (int b = 0; b < nbins; ++b) centers[b] = lo + (b + 0.5) * w;
  for (double v : values) h[std::min(nbins - 1, static_cast<int>((v - lo) / w))] += 1.0;
  auto maxima = [&](const std::vector<double>& x) {
    std::vector<int> idx;
    int direction = 1;
    for (int i = 0; i + 1 < static_cast<int>(x.size()); ++i) {
      if (direction > 0) {
        if (x[i + 1] < x[i]) {
          direction = -1;
          idx.push_back(i);
        }
      } else if (x[i + 1] > x[i]) {
        direction = 1;
      }
    }
    return idx;
  };
  std::vector<int> mx;
  for (int it = 0; it < 10000; ++it) {
    // 3-point moving average with reflected edges.
    std::vector<double> s(nbins);
    for (int i = 0; i < nbins; ++i) {
      const double a = h[i > 0 ? i - 1 : 0], c = h[i + 1 < nbins ? i + 1 : nbins - 1];
      s[i] = (a + h[i] + c) / 3.0;
    }
    h.swap(s);
    mx = maxima(h);
    if (mx.size() < 3) break;
  }
  if (mx.size() != 2) return std::numeric_limits<double>::quiet_NaN();
  int best = mx[0];
  for (int i = mx[0]; i <= mx[1]; ++i)
    if (h[i] < h[best]) best = i;
  return centers[best];
}

namespace {

// Otsu's threshold, the fallback when the histogram has no two modes.
double threshold_otsu(const std::vector<double>& values, int nbins = 256) {
  const double lo = *std::min_element(values.begin(), values.end());
  const double hi = *std::max_element(values.begin(), values.end());
  if (hi <= lo) return lo;
  std::vector<double> h(nbins, 0.0);
  const double w = (hi - lo) / nbins;
  for (double v : values) h[std::min(nbins - 1, static_cast<int>((v - lo) / w))] += 1.0;
  const double total = static_cast<double>(values.size());
  double sum_all = 0;
  for (int b = 0; b < nbins; ++b) sum_all += b * h[b];
  double wb = 0, sb = 0, best = -1, thr = 0;
  for (int b = 0; b < nbins; ++b) {
    wb += h[b];
    if (wb == 0 || wb == total) continue;
    sb += b * h[b];
    const double mb = sb / wb, mf = (sum_all - sb) / (total - wb);
    const double between = wb * (total - wb) * (mb - mf) * (mb - mf);
    if (between > best) {
      best = between;
      thr = lo + (b + 1) * w;
    }
  }
  return thr;
}

// Simulated doublets: sums of the raw counts of random pairs of observed cells.
CsrMatrix simulate_doublets(const CsrMatrix& counts, int64_t n_sim, uint64_t seed, std::vector<std::pair<int64_t, int64_t>>* pairs) {
  Rng rng(seed);
  std::vector<Triplet> t;
  pairs->resize(n_sim);
  for (int64_t s = 0; s < n_sim; ++s) {
    const int64_t a = static_cast<int64_t>(rng.below(counts.n_rows));
    const int64_t b = static_cast<int64_t>(rng.below(counts.n_rows));
    (*pairs)[s] = {a, b};
    for (int64_t k = counts.indptr[a]; k < counts.indptr[a + 1]; ++k) t.push_back({s, counts.indices[k], counts.data[k]});
    for (int64_t k = counts.indptr[b]; k < counts.indptr[b + 1]; ++k) t.push_back({s, counts.indices[k], counts.data[k]});
  }
  return csr_from_triplets(n_sim, counts.n_cols, std::move(t));
}

void normalize_total(CsrMatrix& m, double target) {
  auto tot = row_sums(m);
  for (int64_t i = 0; i < m.n_rows; ++i) {
    const double f = tot[i] > 0 ? target / tot[i] : 0.0;
    for (int64_t k = m.indptr[i]; k < m.indptr[i + 1]; ++k) m.data[k] = static_cast<float>(m.data[k] * f);
  }
}

ScrubletResult score_embeddings(const DenseMatrix& obs, const DenseMatrix& sim, const ScrubletOptions& opt, Value record) {
  const int64_t n = obs.rows, ns = sim.rows;
  DenseMatrix all(n + ns, obs.cols);
  std::copy(obs.values.begin(), obs.values.end(), all.values.begin());
  std::copy(sim.values.begin(), sim.values.end(), all.values.begin() + obs.values.size());
  const int n_neighbors = opt.n_neighbors > 0 ? opt.n_neighbors : static_cast<int>(std::lround(0.5 * std::sqrt(static_cast<double>(n))));
  const double r = static_cast<double>(ns) / n;
  const int k_adj = static_cast<int>(std::lround(n_neighbors * (1.0 + r)));
  KnnResult nn = knn(all, k_adj, KnnMethod::Auto, opt.threads);
  ScrubletResult res;
  res.score.resize(n);
  res.score_sim.resize(ns);
  for (int64_t i = 0; i < n + ns; ++i) {
    int nsim = 0;
    for (int j = 0; j < nn.k; ++j) nsim += nn.index[i * nn.k + j] >= n;
    const double sc = scrublet_score(nsim, nn.k, opt.expected_doublet_rate, r);
    if (i < n) {
      res.score[i] = sc;
    } else {
      res.score_sim[i - n] = sc;
    }
  }
  // Both automatic rules are computed and recorded; the chosen one calls doublets.
  res.threshold_minimum_rule = threshold_minimum(res.score_sim);
  std::string minimum_note = "minimum between the two modes of the simulated-score histogram";
  if (!std::isfinite(res.threshold_minimum_rule)) {
    res.threshold_minimum_rule = threshold_otsu(res.score_sim);
    minimum_note = "Otsu (the simulated-score histogram did not have two modes)";
  }
  const Gmm2 g = fit_gmm2(res.score_sim);
  {
    // Decision boundary: smallest score above the low component's mean with posterior >= 0.5.
    const double lo = g.mean[1 - g.high()], hi = *std::max_element(res.score_sim.begin(), res.score_sim.end());
    double t = hi;
    const int steps = 20000;
    for (int s = 0; s <= steps; ++s) {
      const double x = lo + (hi - lo) * s / steps;
      if (g.posterior_high(x) >= 0.5) {
        t = x;
        break;
      }
    }
    res.threshold_gmm_rule = t;
  }
  res.probability.resize(n);
  for (int64_t i = 0; i < n; ++i) res.probability[i] = res.score[i] >= g.mean[1 - g.high()] ? g.posterior_high(res.score[i]) : 0.0;
  // Separation of the two mixture components (Ashman's D; > 2 means clearly separated) and the
  // overall doublet rate each threshold implies (Scrublet's estimate: observed fraction called
  // divided by the fraction of simulated doublets above the threshold).
  const double ashman_d = std::sqrt(2.0) * std::fabs(g.mean[1] - g.mean[0]) / std::sqrt(g.var[0] + g.var[1]);
  auto implied_rate = [&](double thr, double* detectable) {
    int64_t sim_above = 0, obs_above = 0;
    for (double v : res.score_sim) sim_above += v > thr;
    for (double v : res.score) obs_above += v > thr;
    *detectable = static_cast<double>(sim_above) / std::max<size_t>(1, res.score_sim.size());
    const double called = static_cast<double>(obs_above) / std::max<int64_t>(1, n);
    return *detectable > 0 ? called / *detectable : (called > 0 ? std::numeric_limits<double>::infinity() : 0.0);
  };
  double det_gmm = 0, det_min = 0;
  const double rate_gmm = implied_rate(res.threshold_gmm_rule, &det_gmm);
  const double rate_min = implied_rate(res.threshold_minimum_rule, &det_min);
  std::string warning;
  if (opt.threshold == "auto") {
    if (ashman_d >= 2.0) {
      res.threshold = res.threshold_gmm_rule;
      res.threshold_method = "auto: mixture boundary (components separated, Ashman's D >= 2)";
    } else {
      res.threshold = res.threshold_minimum_rule;
      res.threshold_method = "auto: " + minimum_note + " (mixture components not separated, Ashman's D < 2)";
    }
    double det = 0;
    const double rate = implied_rate(res.threshold, &det);
    if (rate > 2.0 * opt.expected_doublet_rate) {
      warning = "implied overall doublet rate " + format_double(rate, 3) + " exceeds twice the expected rate; " +
                "doublets are not separable here (e.g. a homotypic cell line), so none are called";
      res.threshold = std::numeric_limits<double>::infinity();
      res.threshold_method += "; no calls (implausible implied rate)";
    }
  } else if (opt.threshold == "gmm") {
    res.threshold = res.threshold_gmm_rule;
    res.threshold_method = "gmm: two-component Gaussian mixture on simulated-doublet scores; posterior of the high component >= 0.5";
  } else if (opt.threshold == "minimum") {
    res.threshold = res.threshold_minimum_rule;
    res.threshold_method = minimum_note;
  } else {
    char* e = nullptr;
    res.threshold = std::strtod(opt.threshold.c_str(), &e);
    if (*e != '\0') fail("unknown doublet threshold rule: " + opt.threshold + " (auto|gmm|minimum|NUMBER)");
    res.threshold_method = "fixed";
  }
  res.record["ashman_d"] = ashman_d;
  res.record["detectable_fraction_gmm_rule"] = det_gmm;
  res.record["implied_doublet_rate_gmm_rule"] = rate_gmm;
  res.record["detectable_fraction_minimum_rule"] = det_min;
  res.record["implied_doublet_rate_minimum_rule"] = rate_min;
  if (!warning.empty()) {
    res.record["warning"] = warning;
    log_warn("scrublet: " + warning);
  }
  Value gm = Value::dict();
  gm["weights"] = std::vector<double>{g.w[0], g.w[1]};
  gm["means"] = std::vector<double>{g.mean[0], g.mean[1]};
  gm["sds"] = std::vector<double>{std::sqrt(g.var[0]), std::sqrt(g.var[1])};
  gm["iterations"] = static_cast<int64_t>(g.iterations);
  gm["converged"] = g.converged;
  res.record["gmm_fit_to_simulated_scores"] = gm;
  res.record["threshold_minimum_rule"] = res.threshold_minimum_rule;
  res.record["threshold_minimum_rule_method"] = minimum_note;
  res.record["threshold_gmm_rule"] = res.threshold_gmm_rule;
  {
    int64_t a = 0, b = 0;
    for (int64_t i = 0; i < n; ++i) {
      a += res.score[i] > res.threshold_minimum_rule;
      b += res.score[i] > res.threshold_gmm_rule;
    }
    res.record["n_called_minimum_rule"] = a;
    res.record["n_called_gmm_rule"] = b;
  }
  res.predicted.resize(n);
  int64_t called = 0;
  // (the record is filled below; keep the diagnostic fields written above)
  Value diag = res.record;
  for (int64_t i = 0; i < n; ++i) {
    res.predicted[i] = res.score[i] > res.threshold;
    called += res.predicted[i];
  }
  res.detected_rate = static_cast<double>(called) / n;
  res.record = record;
  for (const auto& kv : diag.items()) res.record[kv.first] = kv.second;
  res.record["sim_doublet_ratio"] = opt.sim_doublet_ratio;
  res.record["expected_doublet_rate"] = opt.expected_doublet_rate;
  res.record["n_neighbors"] = static_cast<int64_t>(n_neighbors);
  res.record["k_adjusted"] = static_cast<int64_t>(nn.k);
  res.record["n_comps"] = static_cast<int64_t>(obs.cols);
  res.record["threshold"] = res.threshold;
  res.record["threshold_method"] = res.threshold_method;
  res.record["n_predicted_doublets"] = called;
  res.record["detected_rate"] = res.detected_rate;
  res.record["seed"] = static_cast<int64_t>(opt.seed);
  return res;
}

}  // namespace

ScrubletResult scrublet_rna(const CsrMatrix& counts, const ScrubletOptions& opt) {
  const int64_t n = counts.n_rows;
  // Genes with >= 3 counts in >= 3 cells, then variance-stabilized HVGs among them.
  std::vector<int64_t> ok_cells(counts.n_cols, 0);
  for (int64_t k = 0; k < counts.nnz(); ++k)
    if (counts.data[k] >= 3) ok_cells[counts.indices[k]]++;
  std::vector<int64_t> eligible;
  for (int64_t j = 0; j < counts.n_cols; ++j)
    if (ok_cells[j] >= 3) eligible.push_back(j);
  CsrMatrix sub = select_cols(counts, eligible);
  HvgResult hv = hvg_vst(sub, opt.n_features);
  std::vector<int64_t> genes;
  for (int64_t j : hv.selected) genes.push_back(eligible[j]);
  std::sort(genes.begin(), genes.end());
  // Simulate from raw counts (all genes), then restrict to the selected genes.
  const int64_t n_sim = static_cast<int64_t>(std::lround(opt.sim_doublet_ratio * n));
  std::vector<std::pair<int64_t, int64_t>> pairs;
  CsrMatrix sim_all = simulate_doublets(counts, n_sim, opt.seed, &pairs);
  // Normalize both to 1e6 total counts over all genes, then select genes.
  CsrMatrix obs_n = counts, sim_n = sim_all;
  normalize_total(obs_n, 1e6);
  normalize_total(sim_n, 1e6);
  CsrMatrix obs = select_cols(obs_n, genes), sim = select_cols(sim_n, genes);
  // z-score with the observed cells' gene means and sds; PCA fitted on observed cells.
  PcaOptions po;
  po.n_comps = opt.n_comps;
  po.seed = opt.seed;
  po.threads = opt.threads;
  Embedding pe = pca(obs, po);
  const int64_t g = static_cast<int64_t>(genes.size());
  std::vector<double> mean(g, 0.0), sq(g, 0.0), sd(g);
  for (int64_t k = 0; k < obs.nnz(); ++k) {
    mean[obs.indices[k]] += obs.data[k];
    sq[obs.indices[k]] += static_cast<double>(obs.data[k]) * obs.data[k];
  }
  for (int64_t j = 0; j < g; ++j) {
    mean[j] /= n;
    sd[j] = std::sqrt(std::max((sq[j] - n * mean[j] * mean[j]) / (n - 1), 0.0));
    if (sd[j] <= 0) sd[j] = 1.0;
  }
  // Project simulated doublets: ((x - mean) / sd) V.
  DenseMatrix V = pe.loadings;
  DenseMatrix Vs(g, V.cols);
  std::vector<double> offset(V.cols, 0.0);
  for (int64_t j = 0; j < g; ++j)
    for (int64_t c = 0; c < V.cols; ++c) {
      Vs.at(j, c) = V.at(j, c) / sd[j];
      offset[c] += mean[j] / sd[j] * V.at(j, c);
    }
  DenseMatrix sim_emb = multiply(sim, Vs);
  for (int64_t i = 0; i < sim_emb.rows; ++i)
    for (int64_t c = 0; c < sim_emb.cols; ++c) sim_emb.at(i, c) -= offset[c];
  Value rec = Value::dict();
  rec["method"] = "scrublet (RNA), implemented from Wolock et al. 2019";
  rec["gene_selection"] = "variance-stabilized HVGs among genes with >= 3 counts in >= 3 cells (Scrublet uses V-scores)";
  rec["n_genes"] = g;
  rec["normalization"] = "total counts to 1e6, z-score by observed cells (no log)";
  return score_embeddings(pe.cells, sim_emb, opt, rec);
}

ScrubletResult scrublet_atac(const CsrMatrix& counts, const ScrubletOptions& opt) {
  const int64_t n = counts.n_rows;
  const int64_t n_sim = static_cast<int64_t>(std::lround(opt.sim_doublet_ratio * n));
  std::vector<std::pair<int64_t, int64_t>> pairs;
  CsrMatrix sim = simulate_doublets(counts, n_sim, opt.seed, &pairs);
  Value rec = Value::dict();
  rec["method"] = "scrublet scoring on an ATAC embedding";
  rec["n_features"] = counts.n_cols;
  rec["atac_embedding"] = opt.atac_embedding;
  if (opt.atac_embedding == "spectral") {
    // Joint spectral embedding of observed and simulated cells (binarized counts).
    CsrMatrix all = vstack({&counts, &sim});
    binarize(all);
    SpectralOptions so;
    so.n_comps = opt.n_comps;
    so.seed = opt.seed;
    so.threads = opt.threads;
    Embedding e = spectral(all, so);
    DenseMatrix obs_e(n, e.cells.cols), sim_e(n_sim, e.cells.cols);
    for (int64_t i = 0; i < n; ++i) std::copy(e.cells.row(i), e.cells.row(i) + e.cells.cols, obs_e.row(i));
    for (int64_t i = 0; i < n_sim; ++i) std::copy(e.cells.row(n + i), e.cells.row(n + i) + e.cells.cols, sim_e.row(i));
    rec["embedding"] = "spectral (cosine, IDF-weighted, binarized) of observed and simulated cells together";
    return score_embeddings(obs_e, sim_e, opt, rec);
  }
  if (opt.atac_embedding != "lsi" && opt.atac_embedding != "lsi-standardized")
    fail("unknown ATAC Scrublet embedding: " + opt.atac_embedding);
  std::vector<double> idf;
  CsrMatrix obs_t = tfidf(counts, TfIdf::LogTfIdf, 1e4, &idf);
  CsrMatrix sim_t = sim;
  auto stot = row_sums(sim);
  for (int64_t i = 0; i < sim_t.n_rows; ++i)
    for (int64_t k = sim_t.indptr[i]; k < sim_t.indptr[i + 1]; ++k)
      sim_t.data[k] = static_cast<float>(std::log1p(sim.data[k] / stot[i] * idf[sim_t.indices[k]] * 1e4));
  DenseMatrix u, v;
  std::vector<double> d;
  truncated_svd(obs_t, opt.n_comps + 1, opt.seed, opt.threads, &u, &d, &v);
  const bool standardize = opt.atac_embedding == "lsi-standardized";
  const int64_t kc = u.cols - 1;
  DenseMatrix obs_e(n, kc), sim_e = multiply(sim_t, v);
  std::vector<double> m(kc, 0.0), s(kc, 1.0);
  for (int64_t c = 0; c < kc; ++c) {
    for (int64_t i = 0; i < n; ++i) obs_e.at(i, c) = u.at(i, c + 1) * d[c + 1];
    for (int64_t i = 0; i < n; ++i) m[c] += obs_e.at(i, c);
    m[c] /= n;
    if (standardize) {
      double ss = 0;
      for (int64_t i = 0; i < n; ++i) ss += std::pow(obs_e.at(i, c) - m[c], 2);
      s[c] = std::sqrt(ss / (n - 1));
      if (s[c] <= 0) s[c] = 1;
    }
    for (int64_t i = 0; i < n; ++i) obs_e.at(i, c) = (obs_e.at(i, c) - m[c]) / s[c];
  }
  DenseMatrix sim_k(sim_e.rows, kc);
  for (int64_t i = 0; i < sim_e.rows; ++i)
    for (int64_t c = 0; c < kc; ++c) sim_k.at(i, c) = (sim_e.at(i, c + 1) - m[c]) / s[c];
  rec["embedding"] = std::string("log-tfidf (observed IDF), SVD fitted on observed cells, component 1 dropped, ") +
                     (standardize ? "components standardized" : "components weighted by singular values");
  return score_embeddings(obs_e, sim_k, opt, rec);
}

// ---------------------------------------------------------------------------
HarmonyResult harmony(const DenseMatrix& embedding, const std::vector<int32_t>& batch, const HarmonyOptions& opt) {
  using EM = DenseMatrix;
  const int64_t N = embedding.rows, d = embedding.cols;
  int32_t B = 0;
  for (int32_t b : batch) B = std::max(B, b + 1);
  if (B < 2) fail("harmony needs at least two batches");
  const int K = opt.n_clusters > 0 ? opt.n_clusters
                                   : static_cast<int>(std::min<int64_t>(100, std::max<int64_t>(2, std::lround(N / 30.0))));
  EM Z(N, d);
  for (int64_t i = 0; i < N; ++i)
    for (int64_t j = 0; j < d; ++j) Z.at(i, j) = embedding.at(i, j);
  auto cosine_normalize = [](EM m) {
    for (int64_t i = 0; i < m.rows; ++i) {
      const double s = std::sqrt(numerics::dot(m.row(i), m.row(i), m.cols));
      if (s > 0) for (int64_t j = 0; j < m.cols; ++j) m.at(i, j) /= s;
    }
    return m;
  };
  EM Zc = cosine_normalize(Z), Zhat = Z;
  std::vector<double> pr(B, 0.0);
  for (int32_t b : batch) pr[b] += 1.0 / N;
  // Initial centroids from k-means on the normalized embedding.
  DenseMatrix zc_dense(N, d);
  for (int64_t i = 0; i < N; ++i)
    for (int64_t j = 0; j < d; ++j) zc_dense.at(i, j) = Zc.at(i, j);
  ClusterResult km = kmeans(zc_dense, K, opt.seed, opt.threads, 3);
  EM Y = EM(K, d);
  for (int64_t i = 0; i < N; ++i) for (int64_t j = 0; j < d; ++j) Y.at(km.labels[i], j) += Zc.at(i, j);
  Y = cosine_normalize(Y);
  // O(k, b): soft count of batch b in cluster k. The expected count E(k, b) = (sum_b O(k, b)) pr[b]
  // is derived from O when needed, so a cell's update costs O(K), not O(K B).
  // Cell x cluster matrices are row-major: the assignment updates walk one cell's row at a time.
  using RM = DenseMatrix;
  RM R(N, K), dist(N, K);
  EM O(K, B);
  auto compute_dist = [&]() {
    dist = numerics::product(Zc, Y, false, true, opt.threads);
    for (double& value : dist.values) value = 2.0 * (1.0 - value);
  };
  compute_dist();
  // Initial soft assignments without the diversity term.
#pragma omp parallel for schedule(static) num_threads(std::max(1, opt.threads))
  for (int64_t i = 0; i < N; ++i) {
    double mn = *std::min_element(dist.row(i), dist.row(i) + K);
    double z = 0;
    for (int k = 0; k < K; ++k) {
      R.at(i, k) = std::exp(-(dist.at(i, k) - mn) / opt.sigma);
      z += R.at(i, k);
    }
    for (int k = 0; k < K; ++k) R.at(i, k) /= z;
  }
  auto recompute_O = [&]() {
    std::fill(O.values.begin(), O.values.end(), 0);
    for (int64_t i = 0; i < N; ++i)
      for (int k = 0; k < K; ++k) O.at(k, batch[i]) += R.at(i, k);
  };
  recompute_O();
  // Each cell's terms are computed in parallel and then summed in cell order. A parallel
  // reduction adds the threads' partial sums in the order the threads finish, so its last bits
  // varied from run to run, and with them the recorded objective and the convergence tests.
  std::vector<double> cell_kmeans(static_cast<size_t>(N)), cell_entropy(static_cast<size_t>(N));
  auto objective = [&]() {
#pragma omp parallel for schedule(static) num_threads(std::max(1, opt.threads))
    for (int64_t i = 0; i < N; ++i) {
      double err = 0, ent = 0;
      for (int k = 0; k < K; ++k) {
        const double r = R.at(i, k);
        err += r * dist.at(i, k);
        if (r > 0) ent += r * std::log(r);
      }
      cell_kmeans[static_cast<size_t>(i)] = err;
      cell_entropy[static_cast<size_t>(i)] = ent;
    }
    double kmeans_err = 0, entropy = 0;
    for (int64_t i = 0; i < N; ++i) {
      kmeans_err += cell_kmeans[static_cast<size_t>(i)];
      entropy += cell_entropy[static_cast<size_t>(i)];
    }
    double cross = 0;
    for (int k = 0; k < K; ++k) {
      const double rk = std::accumulate(O.row(k), O.row(k) + B, 0.0);
      for (int b = 0; b < B; ++b) cross += O.at(k, b) * std::log((O.at(k, b) + 1.0) / (rk * pr[b] + 1.0));
    }
    return kmeans_err + opt.sigma * entropy + opt.sigma * opt.theta * cross;
  };
  HarmonyResult res;
  Rng rng(opt.seed);
  const int64_t block = std::max<int64_t>(1, static_cast<int64_t>(std::ceil(N * opt.block_size)));
  std::vector<int64_t> order(N);
  std::iota(order.begin(), order.end(), 0);
  EM penalty(K, B);  // ((E + 1) / (O + 1))^theta with the block's cells removed
  double prev_harmony = objective();
  for (int it = 0; it < opt.max_iterations; ++it) {
    // --- clustering with diversity penalty
    double prev = objective();
    for (int ci = 0; ci < opt.max_iterations_cluster; ++ci) {
      // Centroids.
      Y = cosine_normalize(numerics::product(R, Zc, true, false, opt.threads));
      compute_dist();
      // Assignments in random blocks: remove the block from O, update its cells against the
      // remaining counts, add it back.
      for (int64_t i = N - 1; i > 0; --i) std::swap(order[i], order[rng.below(static_cast<uint64_t>(i + 1))]);
      for (int64_t s = 0; s < N; s += block) {
        const int64_t e = std::min(N, s + block);
        for (int64_t t = s; t < e; ++t) {
          const int64_t i = order[t];
          for (int k = 0; k < K; ++k) O.at(k, batch[i]) -= R.at(i, k);
        }
        for (int k = 0; k < K; ++k) {
          const double rk = std::accumulate(O.row(k), O.row(k) + B, 0.0);
          for (int b = 0; b < B; ++b) penalty.at(k, b) = std::pow((rk * pr[b] + 1.0) / (O.at(k, b) + 1.0), opt.theta);
        }
#pragma omp parallel for schedule(static) num_threads(std::max(1, opt.threads))
        for (int64_t t = s; t < e; ++t) {
          const int64_t i = order[t];
          const int b = batch[i];
          double mn = *std::min_element(dist.row(i), dist.row(i) + K);
          double z = 0;
          for (int k = 0; k < K; ++k) {
            const double v = std::exp(-(dist.at(i, k) - mn) / opt.sigma) * penalty.at(k, b);
            R.at(i, k) = v;
            z += v;
          }
          if (z > 0) for (int k = 0; k < K; ++k) R.at(i, k) /= z;
        }
        for (int64_t t = s; t < e; ++t) {
          const int64_t i = order[t];
          for (int k = 0; k < K; ++k) O.at(k, batch[i]) += R.at(i, k);
        }
      }
      const double cur = objective();
      const bool done = std::fabs(prev - cur) < opt.epsilon_cluster * std::fabs(prev);
      prev = cur;
      if (done) break;
    }
    res.objective.push_back(prev);
    // --- mixture-of-experts ridge correction. The design Phi = [1, one-hot batch] is sparse, so
    // Phi^T diag(R_k) Phi and Phi^T diag(R_k) Z are per-batch sums, and the correction of cell i
    // is sum_k R.at(i, k) W_k[1 + batch(i)] (the intercept row is kept).
    recompute_O();
    std::vector<EM> G(B, EM(K, d));  // G[b](k, :) = sum over cells of batch b of R.at(i, k) Z.at(i, :)
    {
      std::vector<std::vector<int64_t>> cells_of(B);
      for (int64_t i = 0; i < N; ++i) cells_of[batch[i]].push_back(i);
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, opt.threads))
      for (int b = 0; b < B; ++b) {
        const auto& ids = cells_of[b];
        EM Rb(static_cast<int64_t>(ids.size()), K), Zb(static_cast<int64_t>(ids.size()), d);
        for (size_t t = 0; t < ids.size(); ++t) {
          std::copy(R.row(ids[t]), R.row(ids[t]) + K, Rb.row(t));
          std::copy(Z.row(ids[t]), Z.row(ids[t]) + d, Zb.row(t));
        }
        G[b] = numerics::product(Rb, Zb, true);
      }
    }
    std::vector<EM> Wb(B, EM(K, d));  // Wb[b](k, :) = W_k[1 + b, :]
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, opt.threads))
    for (int k = 0; k < K; ++k) {
      EM A = EM(B + 1, B + 1), rhs = EM(B + 1, d);
      for (int b = 0; b < B; ++b) {
        A.at(0, 0) += O.at(k, b);
        A.at(0, 1 + b) = A.at(1 + b, 0) = O.at(k, b);
        A.at(1 + b, 1 + b) = O.at(k, b) + opt.lambda;  // no penalty on the intercept
        for (int64_t j = 0; j < d; ++j) rhs.at(0, j) += G[b].at(k, j);
        std::copy(G[b].row(k), G[b].row(k) + d, rhs.row(1 + b));
      }
      EM W = numerics::solve(A, rhs);
      for (int b = 0; b < B; ++b) std::copy(W.row(1 + b), W.row(1 + b) + d, Wb[b].row(k));
    }
    Zhat = Z;
#pragma omp parallel for schedule(static) num_threads(std::max(1, opt.threads))
    for (int64_t i = 0; i < N; ++i) for (int64_t j = 0; j < d; ++j) {
      double correction = 0;
      for (int k = 0; k < K; ++k) correction += R.at(i, k) * Wb[batch[i]].at(k, j);
      Zhat.at(i, j) -= correction;
    }
    Zc = cosine_normalize(Zhat);
    compute_dist();
    res.iterations = it + 1;
    const double cur = objective();
    const bool converged = std::fabs(prev_harmony - cur) < opt.epsilon_harmony * std::fabs(prev_harmony);
    prev_harmony = cur;
    if (converged) {
      res.converged = true;
      break;
    }
  }
  res.corrected = DenseMatrix(N, d);
  for (int64_t i = 0; i < N; ++i)
    for (int64_t j = 0; j < d; ++j) res.corrected.at(i, j) = Zhat.at(i, j);
  res.record["method"] = "harmony, implemented from Korsunsky et al. 2019";
  res.record["n_clusters"] = static_cast<int64_t>(K);
  res.record["theta"] = opt.theta;
  res.record["sigma"] = opt.sigma;
  res.record["lambda"] = opt.lambda;
  res.record["block_size"] = opt.block_size;
  res.record["iterations"] = static_cast<int64_t>(res.iterations);
  res.record["converged"] = res.converged;
  res.record["objective"] = res.objective;
  res.record["n_batches"] = static_cast<int64_t>(B);
  res.record["seed"] = static_cast<int64_t>(opt.seed);
  return res;
}

}  // namespace msa
