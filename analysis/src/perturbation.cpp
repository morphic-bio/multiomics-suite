// Mixscape/module score procedures informed by Seurat 5.3.0 (MIT, Seurat authors).
// The native numerical implementation uses suite-owned matrix routines and the pinned LAPACK backend.
// See licenses/chromVAR-Seurat-MIT.txt for attribution and permission notice.
#include "msa/perturbation.hpp"

#include "msa/numerics.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>

#include "msa/common.hpp"
#include "msa/doubletfinder_rng.hpp"
#include "msa/glm_seam.hpp"
#include "msa/markers.hpp"
#include "msa/reduce.hpp"
#include "msa/textio.hpp"
namespace msa {
namespace {
constexpr double missing = std::numeric_limits<double>::quiet_NaN();
void finite_matrix(const CsrMatrix& x, const std::string& what) {
  x.validate(what);
  if (x.n_rows < 2 || x.n_cols < 1) fail(what + ": matrix too small");
  for (float v : x.data)
    if (!std::isfinite(v)) fail(what + ": nonfinite values");
}
std::pair<double, double> mean_sd(const std::vector<double>& x, const std::vector<int>& ids) {
  double mean = 0, var = 0;
  int n = 0;
  for (int i : ids) {
    ++n;
    double d = x[i] - mean;
    mean += d / n;
    var += d * (x[i] - mean);
  }
  return {mean, n > 1 ? std::sqrt(var / (n - 1)) : 0};
}
double logdensity(double x, double mu, double sd) {
  double d = (x - mu) / sd;
  return -std::log(sd) - 0.5 * d * d;
}
struct Mixture {
  double mu = 0, sd = 1, weight = .5, ll = -INFINITY;
  bool converged = false;
  int iterations = 0;
};
Mixture fit_mixture(const std::vector<double>& x, double null_mu, double null_sd, double initial_mu,
                    double initial_sd) {
  Mixture best;
  for (double start : {.25, .5, .75}) {
    Mixture fit;
    fit.mu = initial_mu;
    fit.sd = std::max(initial_sd, null_sd * 1e-6);
    fit.weight = start;
    double previous = -INFINITY;
    for (int iteration = 0; iteration < 5000; ++iteration) {
      double sw = 0, sx = 0, ll = 0;
      std::vector<double> weights(x.size());
      for (int i = 0; i < x.size(); ++i) {
        double a = std::log1p(-fit.weight) + logdensity(x[i], null_mu, null_sd),
               b = std::log(fit.weight) + logdensity(x[i], fit.mu, fit.sd), mx = std::max(a, b);
        double logsum = mx + std::log(std::exp(a - mx) + std::exp(b - mx));
        ll += logsum;
        weights[i] = std::exp(b - logsum);
        sw += weights[i];
        sx += weights[i] * x[i];
      }
      fit.ll = ll;
      fit.iterations = iteration + 1;
      if (std::abs(ll - previous) < 1e-8) {
        fit.converged = true;
        break;
      }
      previous = ll;
      if (sw < 1e-8 || sw > x.size() - 1e-8) break;
      fit.mu = sx / sw;
      double var = 0;
      for (int i = 0; i < x.size(); ++i) var += weights[i] * (x[i] - fit.mu) * (x[i] - fit.mu);
      fit.sd = std::max(std::sqrt(var / sw), null_sd * 1e-6);
      fit.weight = std::clamp(sw / x.size(), 1e-8, 1 - 1e-8);
    }
    if (fit.ll > best.ll) best = fit;
  }
  return best;
}
// The start of RunMixscape's mixture fit: R's first two uniforms after set.seed(1), normalized.
double r_start_weight() {
  DoubletFinderRng rng(1);
  const double u1 = rng.uniform(), u2 = rng.uniform();
  return u2 / (u1 + u2);
}
// The fit as mixtools::normalmixEM returns it for RunMixscape's call (first component fixed), established
// from its returned values after one, two, three, 60 and up to 5,000 iterations: one start; each
// iteration takes the posteriors, updates the proportion and the mean of the free component, takes the
// posteriors again with those, and updates the standard deviation and the proportion from them; it
// stops when the log-likelihood rises by less than 1e-8, or after max_iterations iterations with the
// parameters of the last one.
Mixture fit_mixture_as_r(const std::vector<double>& x, double null_mu, double null_sd, double initial_mu,
                         double initial_sd, int max_iterations, std::vector<double>* first_logliks = nullptr) {
  Mixture fit;
  fit.mu = initial_mu;
  fit.sd = std::max(initial_sd, null_sd * 1e-6);
  fit.weight = r_start_weight();
  const double n = static_cast<double>(x.size());
  std::vector<double> weights(x.size());
  // Posteriors of the free component under (weight, mu, sd); returns the log-likelihood.
  auto posteriors = [&](double weight, double mu, double sd, double* sum_w, double* sum_wx) {
    double sw = 0, sx = 0, ll = 0;
    for (size_t i = 0; i < x.size(); ++i) {
      double a = std::log1p(-weight) + logdensity(x[i], null_mu, null_sd),
             b = std::log(weight) + logdensity(x[i], mu, sd), mx = std::max(a, b);
      double logsum = mx + std::log(std::exp(a - mx) + std::exp(b - mx));
      ll += logsum;
      weights[i] = std::exp(b - logsum);
      sw += weights[i];
      sx += weights[i] * x[i];
    }
    *sum_w = sw;
    *sum_wx = sx;
    return ll;
  };
  double sw = 0, sx = 0;
  double previous = posteriors(fit.weight, fit.mu, fit.sd, &sw, &sx);
  fit.ll = previous;
  if (first_logliks) first_logliks->push_back(previous);
  while (fit.iterations < max_iterations) {
    if (sw < 1e-8 || sw > n - 1e-8) break;
    const double weight_first = std::clamp(sw / n, 1e-8, 1 - 1e-8);
    fit.mu = sx / sw;
    posteriors(weight_first, fit.mu, fit.sd, &sw, &sx);
    if (sw < 1e-8 || sw > n - 1e-8) break;
    double var = 0;
    for (size_t i = 0; i < x.size(); ++i) var += weights[i] * (x[i] - fit.mu) * (x[i] - fit.mu);
    fit.sd = std::max(std::sqrt(var / sw), null_sd * 1e-6);
    fit.weight = std::clamp(sw / n, 1e-8, 1 - 1e-8);
    const double ll = posteriors(fit.weight, fit.mu, fit.sd, &sw, &sx);
    ++fit.iterations;
    fit.ll = ll;
    if (first_logliks && first_logliks->size() < 3) first_logliks->push_back(ll);
    if (ll - previous < 1e-8) {
      fit.converged = true;
      break;
    }
    previous = ll;
  }
  return fit;
}
std::vector<int64_t> de_genes(const CsrMatrix& expression, const std::vector<int64_t>& target,
                              const std::vector<int64_t>& nt, const MixscapeOptions& o) {
  if (target.size() < o.min_cells || nt.size() < o.min_cells) return {};
  std::vector<int32_t> labels(expression.n_rows, -1);
  for (auto i : target) labels[i] = 0;
  for (auto i : nt) labels[i] = 1;
  MarkerOptions mo;
  mo.top = 0;
  mo.threads = o.threads;
  mo.continuity_correct = o.de_seurat;  // the test FindMarkers calls carries the correction
  mo.ties_below_largest = o.de_seurat;    // and its tie term
  auto tests = wilcoxon_markers(expression, labels, 2, mo);
  std::vector<double> s1(expression.n_cols), s0(expression.n_cols);
  for (auto i : target)
    for (auto k = expression.indptr[i]; k < expression.indptr[i + 1]; ++k)
      s1[expression.indices[k]] += std::expm1(expression.data[k]);
  for (auto i : nt)
    for (auto k = expression.indptr[i]; k < expression.indptr[i + 1]; ++k)
      s0[expression.indices[k]] += std::expm1(expression.data[k]);
  std::vector<int64_t> selected;
  for (auto& r : tests.rows)
    if (r.group == 0) {
      double fc = std::log2((s1[r.feature] + 1) / target.size()) - std::log2((s0[r.feature] + 1) / nt.size());
      // FindMarkers compares the fractions with min.pct after rounding them to three decimals.
      const double pct = o.de_seurat ? std::max(r_round3(r.pct_in), r_round3(r.pct_out)) : std::max(r.pct_in, r.pct_out);
      if (pct >= .1 && std::abs(fc) >= o.logfc &&
          r.pval * expression.n_cols < o.pvalue)
        selected.push_back(r.feature);
    }
  std::sort(selected.begin(), selected.end());
  return selected;
}
}  // namespace
MixtureFit mixscape_mixture_as_r(const std::vector<double>& x, double control_mean, double control_sd,
                                 double start_mean, double start_sd, int max_iterations) {
  if (x.size() < 2 || !(control_sd > 0) || !(start_sd > 0) || max_iterations < 1) fail("invalid mixture fit inputs");
  MixtureFit out;
  const Mixture fit = fit_mixture_as_r(x, control_mean, control_sd, start_mean, start_sd, max_iterations, &out.first_logliks);
  out.mu = fit.mu;
  out.sd = fit.sd;
  out.weight = fit.weight;
  out.converged = fit.converged;
  out.iterations = fit.iterations;
  // the log-likelihood constant of the normal density, which logdensity leaves out
  const double constant = -0.5 * std::log(2 * 3.14159265358979323846) * static_cast<double>(x.size());
  out.loglik = fit.ll + constant;
  for (auto& v : out.first_logliks) v += constant;
  return out;
}
std::vector<GeneSet> read_gmt(const std::string& path) {
  LineReader f(path);
  std::string line;
  std::vector<GeneSet> sets;
  std::set<std::string> names;
  while (f.next(line)) {
    if (line.empty() || line[0] == '#') continue;
    auto fields = split(line, '\t');
    if (fields.size() < 3 || fields[0].empty() || !names.insert(fields[0]).second)
      fail("GMT requires unique name, description, genes");
    GeneSet set;
    set.name = fields[0];
    for (int j = 2; j < fields.size(); ++j)
      if (!fields[j].empty()) set.genes.push_back(fields[j]);
    if (set.genes.empty()) fail("empty gene set");
    sets.push_back(set);
  }
  if (sets.empty()) fail("no GMT gene sets");
  return sets;
}
ModuleResult module_scores(const CsrMatrix& x, const std::vector<std::string>& symbols,
                           const std::vector<GeneSet>& sets, const ModuleOptions& o,
                           const std::vector<std::vector<int64_t>>& supplied) {
  finite_matrix(x, "module expression");
  if (symbols.size() != x.n_cols || o.bins < 1 || o.bins > x.n_cols || o.controls < 1 || sets.empty() ||
      (!supplied.empty() && supplied.size() != sets.size()))
    fail("invalid module score options");
  std::map<std::string, int> lookup;
  for (int j = 0; j < symbols.size(); ++j)
    if (!lookup.emplace(symbols[j], j).second) fail("ambiguous gene symbol: " + symbols[j]);
  auto means = col_sums(x);
  std::vector<int> order(x.n_cols);
  std::iota(order.begin(), order.end(), 0);
  Rng tie_rng(derive_seed(o.seed, "expression_bin_ties"));
  std::vector<uint64_t> tie(x.n_cols);
  for (auto& v : tie) v = tie_rng.next();
  std::sort(order.begin(), order.end(),
            [&](int a, int b) { return means[a] != means[b] ? means[a] < means[b] : tie[a] < tie[b]; });
  std::vector<std::vector<int>> bins(o.bins);
  std::vector<int> bin(x.n_cols);
  for (int k = 0; k < order.size(); ++k) {
    int b = int64_t(k) * o.bins / order.size();
    bins[b].push_back(order[k]);
    bin[order[k]] = b;
  }
  ModuleResult out;
  out.scores = DenseMatrix(x.n_rows, sets.size(), missing);
  out.features.resize(sets.size());
  out.controls.resize(sets.size());
  auto t = transpose(x);
  for (int s = 0; s < sets.size(); ++s) {
    std::set<int64_t> features, controls;
    std::vector<std::string> absent;
    for (auto& name : sets[s].genes) {
      auto it = lookup.find(name);
      if (it == lookup.end())
        absent.push_back(name);
      else
        features.insert(it->second);
    }
    out.record[sets[s].name]["missing_genes"] = absent;
    out.features[s].assign(features.begin(), features.end());
    if (features.empty()) {
      out.record[sets[s].name]["status"] = "no_matching_genes";
      continue;
    }
    int capped = 0;
    if (supplied.empty()) {
      Rng rng(derive_seed(o.seed, "module:" + sets[s].name));
      for (auto j : features) {
        auto pool = bins[bin[j]];
        int n = std::min<int>(o.controls, pool.size());
        if (n < o.controls) ++capped;
        for (int k = 0; k < n; ++k) {
          int q = k + rng.below(pool.size() - k);
          std::swap(pool[k], pool[q]);
          controls.insert(pool[k]);
        }
      }
    } else
      for (auto j : supplied[s]) {
        if (j < 0 || j >= x.n_cols) fail("module control gene out of range");
        controls.insert(j);
      }
    if (controls.empty()) fail("module controls are empty");
    out.controls[s].assign(controls.begin(), controls.end());
    for (int i = 0; i < x.n_rows; ++i) out.scores.at(i, s) = 0;
    for (auto j : features)
      for (auto k = t.indptr[j]; k < t.indptr[j + 1]; ++k)
        out.scores.at(t.indices[k], s) += t.data[k] / double(features.size());
    for (auto j : controls)
      for (auto k = t.indptr[j]; k < t.indptr[j + 1]; ++k)
        out.scores.at(t.indices[k], s) -= t.data[k] / double(controls.size());
    out.record[sets[s].name]["status"] = "ok";
    out.record[sets[s].name]["feature_indices"] = out.features[s];
    out.record[sets[s].name]["control_indices"] = out.controls[s];
    out.record[sets[s].name]["capped_control_draws"] = capped;
  }
  out.record["method"] =
      "equal-frequency mean-expression bins; per-gene uniform controls without replacement; unique union; "
      "mean(set)-mean(controls)";
  out.record["bins"] = o.bins;
  out.record["controls_per_gene"] = o.controls;
  out.record["seed"] = o.seed;
  return out;
}
std::vector<std::string> cell_cycle_phase(const DenseMatrix& x, int s, int g) {
  if (s < 0 || g < 0 || s >= x.cols || g >= x.cols || s == g) fail("invalid cell cycle columns");
  std::vector<std::string> out;
  for (int i = 0; i < x.rows; ++i) {
    double a = x.at(i, s), b = x.at(i, g);
    out.push_back(!std::isfinite(a) || !std::isfinite(b) ? "Unscored"
                  : a < 0 && b < 0                       ? "G1"
                  : a == b                               ? "Undecided"
                  : a > b                                ? "S"
                                                         : "G2M");
  }
  return out;
}
SignatureResult perturbation_signature(const CsrMatrix& x, const DenseMatrix& emb,
                                       const std::vector<std::string>& target, const std::string& nt,
                                       const std::vector<std::string>& splits, int neighbors, int threads) {
  finite_matrix(x, "perturbation expression");
  for (float value : x.data)
    if (value < 0 || value > 700) fail("signature input must be finite nonnegative log expression below 700");
  if (emb.rows != x.n_rows || emb.cols < 1 || target.size() != x.n_rows || splits.size() != x.n_rows ||
      neighbors < 1 || threads < 1)
    fail("invalid perturbation signature inputs");
  for (double v : emb.values)
    if (!std::isfinite(v)) fail("nonfinite perturbation embedding");
  std::map<std::string, std::vector<int>> controls;
  for (int i = 0; i < x.n_rows; ++i) {
    if (target[i].empty() || splits[i].empty()) fail("missing perturbation label");
    if (target[i] == nt) controls[splits[i]].push_back(i);
  }
  for (auto& s : splits)
    if (controls[s].size() < neighbors) fail("fewer control cells than signature neighbors in split: " + s);
  SignatureResult out;
  out.values = DenseMatrix(x.n_rows, x.n_cols);
  out.neighbors = DenseMatrix(x.n_rows, neighbors);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
  for (int i = 0; i < x.n_rows; ++i) {
    const auto& pool = controls.at(splits[i]);
    std::vector<std::pair<double, int>> dist;
    dist.reserve(pool.size());
    for (int j : pool) {
      double d = 0;
      for (int k = 0; k < emb.cols; ++k) {
        double v = emb.at(i, k) - emb.at(j, k);
        d += v * v;
      }
      dist.emplace_back(d, j);
    }
    std::partial_sort(dist.begin(), dist.begin() + neighbors, dist.end());
    for (int k = 0; k < neighbors; ++k) {
      int j = dist[k].second;
      out.neighbors.at(i, k) = j;
      for (auto z = x.indptr[j]; z < x.indptr[j + 1]; ++z)
        out.values.at(i, x.indices[z]) += std::expm1(double(x.data[z])) / neighbors;
    }
    for (int j = 0; j < x.n_cols; ++j) out.values.at(i, j) = std::log1p(out.values.at(i, j));
    for (auto z = x.indptr[i]; z < x.indptr[i + 1]; ++z) out.values.at(i, x.indices[z]) -= x.data[z];
  }
  out.record["formula"] =
      "log1p(mean(expm1(log_expression[NT neighbors]))) - log_expression[cell]; Seurat 5.3.0 "
      "expected-minus-observed convention";
  out.record["neighbors"] = neighbors;
  out.record["distance"] = "exact Euclidean; ties by input cell index";
  out.record["control_self_neighbor"] = true;
  out.record["split_matched_controls"] = true;
  return out;
}
MixscapeResult mixscape(const CsrMatrix& x, const DenseMatrix& emb, const std::vector<std::string>& targets,
                        const std::string& nt, const std::vector<std::string>& sig_splits,
                        const std::vector<std::string>& cls_splits, const MixscapeOptions& o, int neighbors) {
  finite_matrix(x, "Mixscape expression");
  if (targets.size() != x.n_rows || cls_splits.size() != x.n_rows || o.min_genes < 1 || o.min_cells < 2 ||
      o.iterations < 1 || o.threads < 1 || o.logfc < 0 || !std::isfinite(o.logfc) ||
      !(o.pvalue > 0 && o.pvalue < 1) || o.perturbation_type.empty())
    fail("invalid Mixscape inputs/options");
  std::map<std::string, std::map<std::string, std::vector<int64_t>>> groups;
  for (int i = 0; i < x.n_rows; ++i) {
    if (cls_splits[i].empty() || targets[i].empty()) fail("empty classification label");
    groups[cls_splits[i]][targets[i]].push_back(i);
  }
  struct Model {
    std::string key, split, target;
    std::vector<int64_t> cells, controls, genes;
  };
  std::vector<Model> models;
  std::set<int64_t> features;
  MixscapeResult out;
  out.classes.resize(x.n_rows);
  out.global.resize(x.n_rows);
  out.status.resize(x.n_rows);
  out.probability.assign(x.n_rows, 0);
  out.initial_projection.assign(x.n_rows, missing);
  for (auto& [split, g] : groups) {
    if (g[nt].size() < o.min_cells) fail("insufficient Mixscape control cells in split: " + split);
    for (auto& [target, cells] : g)
      if (target != nt) {
        Model m;
        m.key = std::to_string(split.size()) + ":" + split + ":" + target;
        m.split = split;
        m.target = target;
        m.cells = cells;
        m.controls = g[nt];
        m.genes = de_genes(x, cells, g[nt], o);
        if (m.genes.size() >= o.min_genes)
          features.insert(m.genes.begin(), m.genes.end());
        else
          m.genes.clear();
        out.markers[m.key] = m.genes;
        models.push_back(std::move(m));
      }
  }
  if (o.signature_features.empty())
    out.features.assign(features.begin(), features.end());
  else {
    // The features asked for, in their order, then the Mixscape genes outside them (ascending):
    // RunMixscape adds the signature of the genes its assay lacks, from the same neighbours.
    std::set<int64_t> held;
    for (auto j : o.signature_features) {
      if (j < 0 || j >= x.n_cols || !held.insert(j).second) fail("invalid signature features");
      out.features.push_back(j);
    }
    for (auto j : features)
      if (!held.count(j)) out.features.push_back(j);
  }
  // A placeholder feature permits neighbor export even when no target has enough DE genes.
  std::vector<int64_t> requested = out.features;
  if (requested.empty()) requested.push_back(0);
  out.signature =
      perturbation_signature(select_cols(x, requested), emb, targets, nt, sig_splits, neighbors, o.threads);
  if (out.features.empty()) out.signature.values = DenseMatrix(x.n_rows, 0);
  std::map<int64_t, int> column;
  for (int j = 0; j < out.features.size(); ++j) column[out.features[j]] = j;
  for (int i = 0; i < x.n_rows; ++i) {
    bool control = targets[i] == nt;
    out.global[i] = control ? nt : "NP";
    out.classes[i] = control ? nt : targets[i] + " NP";
    out.status[i] = control ? "control" : "insufficient_de_genes";
  }
  std::vector<std::string> model_target, model_split, model_status;
  std::vector<int64_t> model_genes, model_n, model_iterations, model_em_iterations, model_at_cap;
  std::vector<double> null_means, null_sds, free_means, free_sds, weights;
  for (auto& m : models) {
    int niter = 0, emiter = 0, at_cap = 0;
    std::string status = "insufficient_de_genes";
    double nm = missing, ns = missing;
    Mixture fit;
    fit.mu = fit.sd = fit.weight = missing;
    if (!m.genes.empty()) {
      std::vector<int64_t> cells = m.cells;
      cells.insert(cells.end(), m.controls.begin(), m.controls.end());
      DenseMatrix dat(cells.size(), m.genes.size());
      for (int j = 0; j < m.genes.size(); ++j) {
        for (int i = 0; i < cells.size(); ++i)
          dat.at(i, j) = out.signature.values.at(cells[i], column[m.genes[j]]);
        double mean = 0, ss = 0;
        for (int i = 0; i < cells.size(); ++i) mean += dat.at(i, j);
        mean /= cells.size();
        for (int i = 0; i < cells.size(); ++i) { dat.at(i, j) -= mean; ss += dat.at(i, j) * dat.at(i, j); }
        const double sd = std::sqrt(ss / (cells.size() - 1));
        for (int i = 0; i < cells.size(); ++i) dat.at(i, j) = std::min(10.0, sd > 0 ? dat.at(i, j) / sd : 0.0);
      }
      std::vector<int> called(m.cells.size()), controls(m.controls.size());
      std::iota(called.begin(), called.end(), 0);
      std::iota(controls.begin(), controls.end(), m.cells.size());
      status = "iteration_cap";
      for (int iteration = 0; iteration < o.iterations; ++iteration) {
        ++niter;
        std::vector<double> direction(dat.cols, 0.0);
        for (int i : called) for (int64_t j = 0; j < dat.cols; ++j) direction[j] += dat.at(i, j) / called.size();
        for (int i : controls) for (int64_t j = 0; j < dat.cols; ++j) direction[j] -= dat.at(i, j) / controls.size();
        const double norm = numerics::dot(direction.data(), direction.data(), direction.size());
        if (norm <= 1e-20) {
          status = "zero_signature_direction";
          called.clear();
          break;
        }
        std::vector<double> values(dat.rows);
        for (int64_t i = 0; i < dat.rows; ++i) values[i] = numerics::dot(dat.row(i), direction.data(), dat.cols) / norm;
        if (iteration == 0)
          for (int i = 0; i < cells.size(); ++i)
            if (i < m.cells.size()) out.initial_projection[cells[i]] = values[i];
        auto null = mean_sd(values, controls), alternative = mean_sd(values, called);
        nm = null.first;
        ns = null.second;
        if (!(ns > 1e-12)) {
          status = "zero_control_variance";
          called.clear();
          break;
        }
        fit = o.em_start_r ? fit_mixture_as_r(values, nm, ns, alternative.first, alternative.second, 5000)
                           : fit_mixture(values, nm, ns, alternative.first, alternative.second);
        emiter += fit.iterations;
        if (!fit.converged) {
          if (!o.em_classify_at_cap) {
            status = "em_not_converged";
            called.clear();
            break;
          }
          ++at_cap;  // classified from the fit as it stands, as RunMixscape does
        }
        std::vector<int> next;
        for (int i = 0; i < m.cells.size(); ++i) {
          double delta = logdensity(values[i], nm, ns) - logdensity(values[i], fit.mu, fit.sd);
          double prob = 1 / (1 + std::exp(std::clamp(delta, -700., 700.)));
          out.probability[cells[i]] = prob;
          if (prob > .5) next.push_back(i);
        }
        if (next.size() < o.min_cells) {
          called.clear();
          status = "insufficient_perturbed_cells";
          break;
        }
        if (next == called) {
          status = "converged";
          called = std::move(next);
          break;
        }
        called = std::move(next);
      }
      // A classification that rests on a fit at its iteration cap says so in its status.
      const bool classified = status == "converged" || status == "iteration_cap";
      if (classified && at_cap > 0) status += "_em_at_cap";
      for (auto i : m.cells) out.status[i] = status;
      if (classified)
        for (int i : called) {
          out.global[cells[i]] = o.perturbation_type;
          out.classes[cells[i]] = m.target + " " + o.perturbation_type;
        }
      else if (status != "insufficient_perturbed_cells")
        for (auto i : m.cells) {
          out.global[i] = "Unclassified";
          out.classes[i] = m.target + " Unclassified";
          out.probability[i] = missing;
        }
    }
    out.models.index.push_back(m.key);
    model_target.push_back(m.target);
    model_split.push_back(m.split);
    model_status.push_back(status);
    model_genes.push_back(m.genes.size());
    model_n.push_back(m.cells.size());
    model_iterations.push_back(niter);
    model_em_iterations.push_back(emiter);
    model_at_cap.push_back(at_cap);
    null_means.push_back(nm);
    null_sds.push_back(ns);
    free_means.push_back(fit.mu);
    free_sds.push_back(fit.sd);
    weights.push_back(fit.weight);
  }
  out.models.add_str("target", model_target);
  out.models.add_str("split", model_split);
  out.models.add_str("status", model_status);
  out.models.add_i64("de_genes", model_genes);
  out.models.add_i64("cells", model_n);
  out.models.add_i64("iterations", model_iterations);
  out.models.add_i64("em_iterations", model_em_iterations);
  if (o.em_classify_at_cap) out.models.add_i64("em_fits_at_cap", model_at_cap);
  out.models.add_f64("null_mean", null_means);
  out.models.add_f64("null_sd", null_sds);
  out.models.add_f64("perturbed_mean", free_means);
  out.models.add_f64("perturbed_sd", free_sds);
  out.models.add_f64("fitted_mixture_weight", weights);
  out.record["classification"] =
      "fixed NT Gaussian; free perturbation Gaussian; equal-prior density probability > 0.5";
  out.record["de"] = o.de_seurat ? "Wilcoxon with continuity correction and the tie term of FindMarkers' test (without the "
                                   "group of the largest value), Bonferroni across all genes; Seurat v5 "
                                   "log2((sum(expm1)+1)/n); min.pct 0.1 on fractions rounded to three decimals"
                                 : "Wilcoxon, Bonferroni across all genes; Seurat v5 log2((sum(expm1)+1)/n); min.pct 0.1";
  out.record["de_genes_fixed_across_iterations"] = true;
  out.record["min_de_genes"] = o.min_genes;
  out.record["min_cells"] = o.min_cells;
  out.record["logfc_threshold"] = o.logfc;
  out.record["pvalue"] = o.pvalue;
  out.record["iterations"] = o.iterations;
  out.record["em_initialization"] =
      o.em_start_r ? "one start, the one RunMixscape has in effect: mixture weights u1/(u1+u2) and u2/(u1+u2) of R's "
                     "first two uniforms after set.seed(1) (0.41640 control, 0.58360 perturbed); 5000 iterations; "
                     "tolerance 1e-8 on the increase of the likelihood"
                   : "deterministic mixture weights 0.25,0.5,0.75; best likelihood; 5000 iterations; absolute likelihood "
                     "tolerance 1e-8";
  if (o.em_classify_at_cap)
    out.record["em_at_iteration_cap"] = "classified from the fit at the cap (status ..._em_at_cap; models column "
                                        "em_fits_at_cap counts the fits)";
  out.record["em_sd_floor"] = "NT SD * 1e-6";
  out.record["signature"] = out.signature.record;
  return out;
}
EffectOptions effect_compat(const std::string& name) {
  EffectOptions o;
  o.compat = name;
  if (name == "seurat5" || name == "seurat4") {
    // FindMarkers' own parameters: no floor on detecting cells in the Wilcoxon test, fractions
    // rounded to three decimals, the continuity correction of its test, min.cells.group = 3.
    o.min_feature_cells = 0;
    o.round_pct = true;
    o.continuity = true;
    o.tie_skip_largest = true;  // the P values FindMarkers returns through presto
    o.min_group_cells = 3;
    // The same call for a peak assay: the Wilcoxon test on the data layer (log-TF-IDF). Its fold
    // change is Signac's: a peak assay is a ChromatinAssay, for which Signac supplies the
    // fold-change method, log2(mean(x) + 1e-4) of the data-layer values, whatever Seurat's version.
    o.atac_test = "wilcoxon";
    o.atac_fold_change = FoldChange::PeakMean;
    if (name == "seurat4") {
      o.min_pct = .1;
      o.logfc = .25;
      o.rna_fold_change = FoldChange::Log1pMean;
    }
    // One call for every modality: its minimum fraction and fold-change threshold apply to peaks too.
    o.atac_min_pct = o.min_pct;
    o.atac_min_feature_cells = o.min_feature_cells;
    o.atac_logfc = o.logfc;
  } else if (name != "none")
    fail("--effect-compat must be none, seurat5 or seurat4");
  return o;
}
EffectTest effect_test(const EffectOptions& o, const std::string& modality, int threads) {
  EffectTest t;
  t.threads = threads;
  t.continuity = o.continuity;
  t.round_pct = o.round_pct;
  t.tie_skip_largest = o.tie_skip_largest;
  if (modality == "atac") {  // own detection floors; a fold-change threshold only when one is set
    t.lr = o.atac_test == "lr";
    t.min_pct = o.atac_min_pct;
    t.min_feature_cells = o.atac_min_feature_cells;
    t.log1p_depth = o.atac_log1p_depth;
    t.fold_change = o.atac_fold_change;
    t.logfc = o.atac_logfc;
    // a difference of means of log-TF-IDF values is in natural logs, as the CLR difference is
    if (t.fold_change == FoldChange::MeanDiff) t.logfc_scale = 1 / std::log(2.0);
  } else {
    t.min_pct = o.min_pct;
    t.min_feature_cells = o.min_feature_cells;
    t.logfc = o.logfc;
    if (modality == "rna")
      t.fold_change = o.rna_fold_change;
    else
      t.logfc_scale = 1 / std::log(2.0);  // CLR differences are natural logs
  }
  return t;
}
EffectResult effect_tests(const CsrMatrix& x, const std::vector<int32_t>& codes, const EffectTest& t,
                          const CsrMatrix* raw, const std::vector<double>* depth) {
  if (codes.size() != x.n_rows || t.threads < 1 || !(t.min_pct >= 0 && t.min_pct <= 1) ||
      t.min_feature_cells < 0 || !(t.logfc >= 0) || !std::isfinite(t.logfc))
    fail("invalid effect test inputs/options");
  EffectResult out;
  out.features = x.n_cols;
  std::vector<int64_t> cells;
  std::vector<double> group;
  for (int64_t i = 0; i < x.n_rows; ++i) {
    if (codes[i] < -1 || codes[i] > 1) fail("effect test codes must be 0, 1 or -1");
    if (codes[i] < 0) continue;
    ++(codes[i] == 0 ? out.n_target : out.n_control);
    cells.push_back(i);
    group.push_back(codes[i] == 0);
  }
  if (!out.n_target || !out.n_control) fail("effect test needs target and control cells");
  MarkerOptions mo;
  mo.top = 0;
  mo.threads = t.threads;
  mo.fold_change = t.fold_change;
  mo.continuity_correct = t.continuity;
  mo.ties_below_largest = t.tie_skip_largest;
  for (const auto& r : wilcoxon_markers(x, codes, 2, mo).rows) {
    if (r.group != 0) continue;
    const int64_t detecting_target = std::llround(r.pct_in * out.n_target),
                  detecting_control = std::llround(r.pct_out * out.n_control);
    const int64_t detecting = std::max(detecting_target, detecting_control);
    // Seurat compares the fractions after rounding them to three decimals, and lists them rounded.
    const double pct_target = t.round_pct ? r_round3(r.pct_in) : r.pct_in,
                 pct_control = t.round_pct ? r_round3(r.pct_out) : r.pct_out;
    if (std::max(pct_target, pct_control) < t.min_pct)
      ++out.dropped_min_pct;
    else if (detecting < t.min_feature_cells)
      ++out.dropped_min_feature_cells;
    else if (std::abs(r.logfc) * t.logfc_scale < t.logfc)
      ++out.dropped_logfc;
    else {
      EffectRow e;
      e.feature = r.feature;
      e.mean_target = r.mean_in;
      e.mean_control = r.mean_out;
      e.effect = r.logfc;
      e.z = r.z;
      e.pval = r.pval;
      e.pct_target = pct_target;
      e.pct_control = pct_control;
      e.detecting_target = detecting_target;
      e.detecting_control = detecting_control;
      out.rows.push_back(e);
    }
  }
  if (t.lr) {
    if (!raw || !depth || raw->n_rows != x.n_rows || raw->n_cols != x.n_cols || depth->size() != x.n_rows)
      fail("effect LR test needs raw counts and depth of the same cells and features");
    for (float v : raw->data)
      if (!std::isfinite(v) || v < 0 || std::floor(v) != v || v >= 16777216.0f)
        fail("effect LR test requires exact nonnegative integer counts below 2^24");
    std::sort(out.rows.begin(), out.rows.end(),
              [](const EffectRow& a, const EffectRow& b) { return a.feature < b.feature; });
    std::vector<int64_t> features;
    std::vector<double> cell_depth;
    for (const auto& e : out.rows) features.push_back(e.feature);
    for (auto i : cells) cell_depth.push_back((*depth)[i]);
    if (!features.empty()) {
      const auto tests = glm::da_lr(select_cols(select_rows(*raw, cells), features), cell_depth, group, t.threads,
                                    t.log1p_depth);
      for (int k = 0; k < tests.size(); ++k) {
        auto& e = out.rows[k];
        const auto& d = tests[k];
        e.coefficient = d.coefficient;
        e.standard_error = d.standard_error;
        e.statistic = d.statistic;
        e.valid = d.valid;
        e.status = d.status;
        e.pval = d.pval;
        e.z = d.valid ? std::copysign(std::sqrt(std::max(0.0, d.statistic)), d.limit ? d.limit : d.coefficient)
                      : missing;
        out.invalid += !d.valid;
        out.separation_limit += d.limit != 0;
      }
    }
    std::stable_sort(out.rows.begin(), out.rows.end(), [](const EffectRow& a, const EffectRow& b) {
      return std::isnan(a.z) != std::isnan(b.z) ? std::isnan(b.z) : a.z > b.z;
    });
  }
  // BH over the features that pass the detection rules. Those dropped by the fold-change
  // threshold, and rows without a test, count as P = 1.
  out.bh_family = out.rows.size() + out.dropped_logfc;
  auto p = [&](int64_t i) { return out.rows[i].valid ? out.rows[i].pval : 1.0; };
  std::vector<int64_t> order(out.rows.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](int64_t a, int64_t b) { return p(a) < p(b); });
  double run = 1;
  for (int64_t r = order.size(); r-- > 0;) {
    run = std::min(run, p(order[r]) * static_cast<double>(out.bh_family) / static_cast<double>(r + 1));
    out.rows[order[r]].padj = std::min(run, 1.0);
  }
  for (auto& e : out.rows) {
    e.padj_bonferroni = e.valid ? std::min(1.0, e.pval * static_cast<double>(x.n_cols)) : missing;
    const bool one_arm = e.detecting_target == 0 || e.detecting_control == 0;
    if (e.valid && e.padj < .05) {
      ++out.called_bh;
      out.called_bh_one_arm += one_arm;
    }
    if (e.valid && e.padj_bonferroni < .05) {
      ++out.called_bonferroni;
      out.called_bonferroni_one_arm += one_arm;
    }
  }
  return out;
}
DenseMatrix mixscape_lda(const MixscapeResult& result, const std::vector<std::string>& targets,
                         const std::string& nt, int pcs, uint64_t seed, int threads, Value* record,
                         const CsrMatrix* class_gene_expression, const MixscapeOptions* class_gene_options,
                         DenseMatrix* class_components) {
  if (pcs < 1 || threads < 1 || targets.size() != result.global.size()) fail("invalid Mixscape LDA inputs");
  const bool class_genes = class_gene_expression != nullptr;
  if (class_genes && (!class_gene_options || class_gene_expression->n_rows != static_cast<int64_t>(targets.size()) ||
                      result.signature.neighbors.rows != static_cast<int64_t>(targets.size())))
    fail("Mixscape LDA: class gene sets need the expression matrix, the Mixscape options and the control neighbours");
  int n = targets.size();
  std::vector<int> train, ntcells;
  std::map<std::string, std::vector<int>> groups;
  for (int i = 0; i < n; ++i)
    if (result.global[i] == nt || result.global[i] == "KO" || result.global[i] == "KD" ||
        result.global[i] == "perturbed") {
      train.push_back(i);
      groups[targets[i]].push_back(i);
      if (targets[i] == nt) ntcells.push_back(i);
    }
  if (groups.size() < 2 || ntcells.size() < 2) {
    if (record) (*record)["status"] = "insufficient_classes";
    return {};
  }
  std::vector<DenseMatrix> blocks;
  std::vector<std::string> block_classes;
  std::map<int64_t, int> feature_map;
  for (int j = 0; j < result.features.size(); ++j) feature_map[result.features[j]] = j;
  const std::vector<int64_t> control_cells(ntcells.begin(), ntcells.end());
  for (const auto& [label, cells] : groups)
    if (label != nt && cells.size() > pcs) {
      std::set<int64_t> union_genes;
      if (class_genes) {
        // PrepLDA: the differential genes of the classified cells of the target against the controls.
        const std::vector<int64_t> classified(cells.begin(), cells.end());
        const auto found = de_genes(*class_gene_expression, classified, control_cells, *class_gene_options);
        union_genes.insert(found.begin(), found.end());
        if (record) (*record)["class_genes"][label] = found;
      } else {
        for (const auto& [key, genes] : result.markers)
          if (ends_with(key, ":" + label)) union_genes.insert(genes.begin(), genes.end());
      }
      if (union_genes.size() <= pcs) continue;
      std::vector<int64_t> genes(union_genes.begin(), union_genes.end());
      // The signature of the class genes: the stored one, or, for recomputed genes, the same
      // formula from the stored control neighbours.
      DenseMatrix class_signature;
      if (class_genes) {
        const CsrMatrix sub = select_cols(*class_gene_expression, genes);
        const DenseMatrix& nb = result.signature.neighbors;
        class_signature = DenseMatrix(n, genes.size());
#pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
        for (int i = 0; i < n; ++i) {
          for (int k = 0; k < nb.cols; ++k) {
            const int64_t c = static_cast<int64_t>(nb.at(i, k));
            for (auto z = sub.indptr[c]; z < sub.indptr[c + 1]; ++z)
              class_signature.at(i, sub.indices[z]) += std::expm1(double(sub.data[z])) / nb.cols;
          }
          for (int j = 0; j < genes.size(); ++j) class_signature.at(i, j) = std::log1p(class_signature.at(i, j));
          for (auto z = sub.indptr[i]; z < sub.indptr[i + 1]; ++z) class_signature.at(i, sub.indices[z]) -= sub.data[z];
        }
      }
      auto signature_value = [&](int cell, int j) {
        return class_genes ? class_signature.at(cell, j) : result.signature.values.at(cell, feature_map.at(genes[j]));
      };
      std::vector<int> rows = cells;
      rows.insert(rows.end(), ntcells.begin(), ntcells.end());
      DenseMatrix local(rows.size(), genes.size());
      std::vector<double> means(genes.size()), sds(genes.size());
      for (int j = 0; j < genes.size(); ++j) {
        double mean = 0, var = 0;
        for (int k = 0; k < rows.size(); ++k) {
          double v = signature_value(rows[k], j);
          double d = v - mean;
          mean += d / (k + 1);
          var += d * (v - mean);
        }
        means[j] = mean;
        sds[j] = std::sqrt(var / (rows.size() - 1));
        if (sds[j] == 0) sds[j] = 1;
        for (int k = 0; k < rows.size(); ++k)
          local.at(k, j) = std::min(10., (signature_value(rows[k], j) - mean) / sds[j]);
      }
      PcaOptions po;
      po.n_comps = pcs;
      po.center = true;
      po.scale = false;
      po.seed = derive_seed(seed, label);
      po.threads = threads;
      auto pc = pca_dense(local, po);
      DenseMatrix projected(n, pc.loadings.cols);
      for (int i = 0; i < n; ++i)
        for (int j = 0; j < genes.size(); ++j) {
          double value = std::min(10., (signature_value(i, j) - means[j]) / sds[j]);
          for (int k = 0; k < projected.cols; ++k) projected.at(i, k) += value * pc.loadings.at(j, k);
        }
      blocks.push_back(std::move(projected));
      block_classes.push_back(label);
    }
  int cols = 0;
  for (auto& b : blocks) cols += b.cols;
  if (!cols) {
    if (record) (*record)["status"] = "insufficient_class_markers";
    return {};
  }
  DenseMatrix all(n, cols);
  int offset = 0;
  for (auto& b : blocks) {
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < b.cols; ++j) all.at(i, offset + j) = b.at(i, j);
    offset += b.cols;
  }
  if (class_components) {
    *class_components = DenseMatrix(n, cols);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < cols; ++j) class_components->at(i, j) = all.at(i, j);
  }
  if (record && (class_genes || class_components)) {
    (*record)["gene_sets"] = class_genes ? "differential genes of the classified cells of a target against the control "
                                           "cells, recomputed (Seurat's PrepLDA)"
                                         : "the Mixscape genes of the target (all its cells against the control cells)";
    (*record)["component_classes"] = block_classes;
    (*record)["components_per_class"] = static_cast<int64_t>(blocks.empty() ? 0 : blocks[0].cols);
  }
  std::vector<double> mean(cols, 0.0);
  for (int i : train) for (int j = 0; j < cols; ++j) mean[j] += all.at(i, j) / train.size();
  DenseMatrix within(cols, cols), between(cols, cols);
  for (auto& [label, cells] : groups) {
    std::vector<double> center(cols, 0.0), delta(cols);
    for (int i : cells) for (int j = 0; j < cols; ++j) center[j] += all.at(i, j) / cells.size();
    for (int i : cells) {
      for (int j = 0; j < cols; ++j) delta[j] = all.at(i, j) - center[j];
      for (int j = 0; j < cols; ++j) for (int k = 0; k < cols; ++k) within.at(j, k) += delta[j] * delta[k];
    }
    for (int j = 0; j < cols; ++j) delta[j] = center[j] - mean[j];
    for (int j = 0; j < cols; ++j) for (int k = 0; k < cols; ++k) between.at(j, k) += cells.size() * delta[j] * delta[k];
  }
  for (double& x : within.values) x /= std::max<int>(1, train.size() - groups.size());
  const auto eig = numerics::symmetric_eigen(within);
  std::vector<int> retained;
  const double cutoff = std::max(1e-12, eig.values.back() * 1e-8);
  for (int j = 0; j < cols; ++j) if (eig.values[j] > cutoff) retained.push_back(j);
  if (retained.empty()) {
    if (record) (*record)["status"] = "zero_within_class_rank";
    return {};
  }
  DenseMatrix whitening(cols, retained.size());
  for (int j = 0; j < retained.size(); ++j) for (int i = 0; i < cols; ++i)
    whitening.at(i, j) = eig.vectors.at(i, retained[j]) / std::sqrt(eig.values[retained[j]]);
  const auto b = numerics::product(numerics::product(whitening, between, true), whitening);
  const auto be = numerics::symmetric_eigen(b);
  const int dims = std::min<int>(groups.size() - 1, retained.size());
  DenseMatrix top(b.cols, dims);
  for (int k = 0; k < dims; ++k) for (int64_t i = 0; i < b.cols; ++i) top.at(i, k) = be.vectors.at(i, b.cols - 1 - k);
  const auto axes = numerics::product(whitening, top);
  DenseMatrix out = numerics::product(numerics::centered(all, mean), axes);
  if (record) {
    (*record)["status"] = "ok";
    (*record)["training_cells"] = int64_t(train.size());
    (*record)["classes"] = int64_t(groups.size());
    (*record)["projected_pc_dimensions"] = cols;
    (*record)["within_class_rank"] = int64_t(retained.size());
    (*record)["rank_tolerance"] = 1e-8;
    (*record)["excluded_from_training"] = "NP and Unclassified";
  }
  return out;
}
}  // namespace msa
