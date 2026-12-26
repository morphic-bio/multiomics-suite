// Normalisr 1.0.0, Wang (2021), doi:10.1038/s41467-021-26682-1.
// Native adaptation of lcpm, normcov, compute_var, normvar and de (single=0,4).
// See licenses/Normalisr-BSD-3-Clause.txt. All arrays here are in double precision.
#include "normalisr.hpp"
#ifdef MSA_WITH_RAPIDGLM
#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <map>
#include <numeric>
#include <sstream>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include "msa/rapidols_sparse.hpp"
#include "msa/common.hpp"

namespace msa {
namespace {
using rapidglm::SparseCSC;
using Row = DifferentialRow;
constexpr const char* kinds[] = {"discovery", "negative", "positive"};

using namespace rapidols;

struct Normalization {
  const SparseCSC& raw;
  Vec offset, gene_weight, weight, increment;
  DenseMatrix cov, normalized;
  std::vector<size_t> detected;

  Normalization(const SparseCSC& counts, const rapidglm::Matrix& extra, Value& params)
      : raw(counts), offset(raw.rows), gene_weight(raw.cols), increment(raw.values.size()), detected(raw.cols) {
    const size_t n = raw.rows;
    Vec depth(n), zeros(n);
    size_t genes = 0;
    // digamma(total+2) cancels in the column log-sum-exp. Store differences
    // from the zero-count value, so a dense genes-by-cells matrix is unnecessary.
    const double zero = boost::math::digamma(1.);
    for (size_t g = 0; g < raw.cols; ++g) {
      for (size_t k = raw.column_ptr[g]; k < raw.column_ptr[g+1]; ++k) {
        const double v = raw.values[k];
        if (!v) continue;
        ++detected[g];
        const size_t i = raw.row_index[k];
        depth[i] += v;
        ++zeros[i];
        increment[k] = boost::math::digamma(1. + v) - zero;
        offset[i] += std::expm1(increment[k]);
      }
      if (detected[g]) {
        ++genes;
        gene_weight[g] = 1. - static_cast<double>(detected[g]) / n;
      }
    }
    if (genes < 2) fail("Normalisr needs at least two expressed RNA features");
    const double max_zero = *std::max_element(gene_weight.begin(), gene_weight.end());
    if (!(max_zero > 0)) fail("Normalisr needs RNA features with some zero counts for variance scaling");
    for (double& v : gene_weight) v /= max_zero;
    Vec squared(n);
    for (size_t i = 0; i < n; ++i) {
      if (!depth[i]) fail("Normalisr found a cell without RNA counts");
      offset[i] = std::log(1.e6) - std::log(genes + offset[i]);
      zeros[i] = genes - zeros[i];
      depth[i] = std::log(depth[i]);
      squared[i] = depth[i] * depth[i];
    }
    std::vector<Vec> columns;
    std::vector<std::string> omitted;
    auto add = [&](Vec x, const std::string& name, bool automatic) {
      const auto range = std::minmax_element(x.begin(), x.end());
      if (*range.first == *range.second) {
        if (!automatic) fail("Normalisr received a constant user covariate: " + name);
        omitted.push_back(name);
        return;
      }
      if (std::any_of(x.begin(), x.end(), [](double v) { return v != 0 && v != 1; })) {
        const double mean = std::accumulate(x.begin(), x.end(), 0.) / n;
        for (double& v : x) v -= mean;
        const double sd = std::sqrt(dot(x, x) / n);
        if (!(sd > 0 && std::isfinite(sd))) fail("invalid Normalisr covariate scale");
        for (double& v : x) v /= sd;
      }
      columns.push_back(std::move(x));
    };
    for (size_t j = 1; j < extra.cols; ++j) {
      Vec x(n);
      for (size_t i = 0; i < n; ++i) x[i] = extra(i, j);
      add(std::move(x), "design column " + std::to_string(j), false);
    }
    add(std::move(depth), "log_depth", true);
    add(std::move(zeros), "zero_genes", true);
    add(std::move(squared), "log_depth_squared", true);
    columns.emplace_back(n, 1.);
    cov = DenseMatrix(columns.size(), n);
    for (size_t j = 0; j < columns.size(); ++j) std::copy(columns[j].begin(), columns[j].end(), cov.row(j));
    params["normalization_features"] = genes;
    params["empty_features_excluded"] = raw.cols - genes;
    params["constant_automatic_covariates_omitted"] = omitted;
    params["technical_columns"] = cov.rows;
    params["technical_covariates"] = "user design, log RNA depth, zero genes, squared log RNA depth, intercept";
  }

  Vec expression(size_t g) const {
    Vec y = offset;
    for (size_t k = raw.column_ptr[g]; k < raw.column_ptr[g+1]; ++k) y[raw.row_index[k]] += increment[k];
    return y;
  }

  // compute_var(stepmax=1). Accumulate in gene order for fixed results
  // across thread counts. Only the follow-up pass needs gene-specific solves.
  void estimate_weights(Value& params) {
    const size_t n = raw.rows;
    const auto inv = inverse(gram(cov), 1e-14);
    if (n <= inv.rank + 1) fail("insufficient cells for Normalisr covariates");
    Vec variance(n);
    size_t used = 0;
    for (size_t g = 0; g < raw.cols; ++g) {
      if (!detected[g]) continue;
      Vec y = expression(g);
      residualize(y, cov, inv);
      const double mean = std::accumulate(y.begin(), y.end(), 0.) / n;
      for (double& v : y) v -= mean;
      const double ss = dot(y, y);
      if (!(ss > 1e-24*n)) continue;
      ++used;
      for (size_t i = 0; i < n; ++i) variance[i] += y[i]*y[i] * (n / ss);
    }
    if (!used) fail("Normalisr found no residual RNA variation");
    for (double& v : variance) {
      if (!(v > 0)) fail("Normalisr found a cell without residual variation");
      v = 0.5 * std::log(v / used);
    }
    const Vec coef = multiply(inv.matrix, multiply(cov, variance));
    weight.assign(n, 0.);
    for (int64_t j = 0; j < cov.rows; ++j)
      for (size_t i = 0; i < n; ++i) weight[i] += coef[j] * cov.at(j, i);
    const double largest = *std::max_element(weight.begin(), weight.end());
    for (double& v : weight) {
      v = std::exp(largest - v);
      if (!std::isfinite(v)) fail("nonfinite Normalisr weight");
    }
    normalized = cov;
    for (int64_t j = 0; j < cov.rows; ++j) {
      const auto row = cov.row(j);
      if (j + 1 == cov.rows || std::any_of(row, row+n, [](double v) { return v != 0 && v != 1; }))
        for (size_t i = 0; i < n; ++i) normalized.at(j, i) *= weight[i];
    }
    params["variance_features"] = used;
    params["max_cell_weight"] = *std::max_element(weight.begin(), weight.end());
  }

  Vec response(size_t g) const {
    Vec y = expression(g);
    const double power = gene_weight[g];
    DenseMatrix scaled = cov;
    for (size_t i = 0; i < raw.rows; ++i) {
      const double w = std::pow(weight[i], power);
      y[i] *= w;
      for (int64_t j = 0; j < scaled.rows; ++j) scaled.at(j, i) *= w;
    }
    const double mean = std::accumulate(y.begin(), y.end(), 0.) / raw.rows;
    double centered = 0;
    for (double v : y) centered += (v-mean)*(v-mean);
    residualize(y, scaled, inverse(gram(scaled)));
    const double ss = dot(y, y);
    if (!(ss > 1e-24 * raw.rows && centered > 0)) return {};
    const double factor = std::pow(std::sqrt(centered / ss), power);
    for (double& v : y) v *= factor;
    return y;
  }
};

struct Group {
  std::vector<size_t> cells;
  bool nt = true;
  size_t index = 0;
};

struct Task { size_t row, predictor; };
}  // namespace

std::vector<DifferentialRow> normalisr_tests(
    const SparseCSC& counts, const rapidglm::Matrix& design, const SparseCSC& assignments,
    const std::vector<rapidglm::Guide>& guides, const std::vector<std::string>& features,
    const std::vector<rapidglm::Pair>& pairs, const rapidglm::SceptreGrid& grid,
    const std::set<std::pair<size_t, std::string>>& left_out, bool listed, bool joint,
    size_t minimum, int threads, RunRecord& record, std::string& tally) {
  auto& params = record.params()["resolved"]["normalisr"];
  params["reference_version"] = "1.0.0";
  params["mode"] = joint ? "covariate" : "ignore";
  params["min_nonzero"] = minimum;
  params["seed_used"] = false;
  params["resampling"] = "none";
  params["integration"] = "union";
  params["control_group"] = "complement";
  params["adjustment_family"] = "tested";
  params["statistic"] = "partial R squared";
  params["effect"] = "normalized expression coefficient (log2fc = coefficient / ln(2))";
  const size_t n = counts.rows;
  if (!n || n > INT32_MAX || guides.size() > INT32_MAX) fail("invalid Normalisr design dimensions");
  Normalization norm(counts, design, params);

  // A cell contributes at most once per target. In joint mode the adjustment
  // set is fixed by the guide table, independent of the requested pairs.
  std::map<std::string, Group> groups;
  for (size_t j = 0; j < guides.size(); ++j) {
    auto& group = groups[guides[j].target];
    group.nt &= guides[j].non_targeting;
    assignments.for_each(j, [&](size_t i, double v) {
      if (v) group.cells.push_back(i);
    });
  }
  CsrMatrix by_target = CsrMatrix::zeros(0, n);
  std::vector<std::string> names, constants;
  for (auto& entry : groups) {
    auto& group = entry.second;
    auto& cells = group.cells;
    std::sort(cells.begin(), cells.end());
    cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
    if (cells.empty() || cells.size() == n) {
      constants.push_back(entry.first);
      continue;
    }
    group.index = names.size();
    names.push_back(entry.first);
    by_target.indices.insert(by_target.indices.end(), cells.begin(), cells.end());
    by_target.indptr.push_back(by_target.indices.size());
    ++by_target.n_rows;
  }
  by_target.data.assign(by_target.indices.size(), 1.f);
  auto membership = transpose(by_target);
  by_target = {};
  params["variable_targets"] = names;
  params["constant_targets_excluded"] = constants;

  using Kind = rapidglm::PairKind;
  std::vector<rapidglm::PairTally> totals;
  std::vector<std::vector<size_t>> requested(counts.cols);
  if (listed) {
    for (size_t j = 0; j < pairs.size(); ++j) requested[pairs[j].response].push_back(j);
  } else {
    for (const auto& t : grid.discovery_targets) totals.push_back({t, Kind::discovery});
    for (const auto& t : grid.negative_targets) totals.push_back({t, Kind::negative_control});
  }
  std::array<std::vector<size_t>, 3> families;
  std::vector<Row> rows;
  if (listed) rows.resize(pairs.size());
  std::vector<std::vector<Task>> tasks(counts.cols);
  std::vector<size_t> responses;
  std::vector<bool> needed(names.size());
  for (size_t g = 0; g < counts.cols; ++g) {
    if (listed ? requested[g].empty() : norm.detected[g] < minimum) continue;
    std::vector<size_t> nonzero(names.size());
    counts.for_each(g, [&](size_t i, double value) {
      if (value) for (int64_t a = membership.indptr[i]; a < membership.indptr[i+1]; ++a)
        ++nonzero[membership.indices[a]];
    });
    auto add = [&](const std::string& target, Kind kind, size_t index) {
      const auto& group = groups.at(target);
      if (kind == Kind::negative_control && !group.nt)
        fail("negative-control target must contain only explicitly non-targeting guides");
      const size_t t = group.cells.empty() ? 0 : group.cells.size() == n ? norm.detected[g] : nonzero[group.index];
      const size_t c = norm.detected[g] - t;
      const bool pass = t >= minimum && c >= minimum;
      if (!listed) {
        auto& total = totals[index];
        ++total.requested;
        if (!pass) {
          if (t < minimum) ++total.few_treatment;
          else ++total.few_control;
          return;
        }
        ++total.passing;
        index = rows.size();
        rows.emplace_back();
      }
      auto& r = rows[index];
      r.feature = features[g]; r.target = target; r.guide = "union";
      r.kind = kinds[static_cast<size_t>(kind)];
      r.cells = n; r.draws = 0; r.approximation = 0;
      r.nonzero_treatment = t; r.nonzero_control = c;
      r.diagnostics = "normalisr_partial_r2";
      if (!pass) {
        r.status = "failed_pair_qc"; r.q = Row::missing;
        return;
      }
      families[static_cast<size_t>(kind)].push_back(index);
      tasks[g].push_back({index, group.index});
      needed[group.index] = true;
    };
    if (listed) {
      for (size_t i : requested[g]) add(pairs[i].target, pairs[i].kind, i);
    } else {
      for (size_t j = 0; j < totals.size(); ++j)
        if (left_out.empty() || !left_out.count({g, totals[j].target})) add(totals[j].target, totals[j].kind, j);
    }
    if (!tasks[g].empty()) responses.push_back(g);
  }
  if (!listed) {
    size_t few_t = 0, few_c = 0;
    std::ostringstream out;
    out << "target\tkind\trequested\tpassing\tfew_treatment\tfew_control\n";
    for (const auto& t : totals) {
      out << t.target << '\t' << kinds[static_cast<size_t>(t.kind)] << '\t' << t.requested << '\t'
          << t.passing << '\t' << t.few_treatment << '\t' << t.few_control << '\n';
      few_t += t.few_treatment; few_c += t.few_control;
    }
    tally = out.str();
    auto& results = record.results();
    results["features_requested"] = grid.responses.size();
    results["pairs_left_out"] = left_out.size();
    results["pairs_failed_pair_qc_by_reason"]["few_treatment"] = few_t;
    results["pairs_failed_pair_qc_by_reason"]["few_control"] = few_c;
  }

  if (!responses.empty()) {
    norm.estimate_weights(params);
    const SparseDesign sparse(std::move(membership), std::move(norm.normalized), joint);
    const Model& model = sparse.model();
    params["predictor_storage"] = "CSR";
    params["solver"] = model.solver();
    const auto evaluate = [&](size_t row, const Model::Term& term, const Model::Response& fit) {
      auto& r = rows[row];
      const auto e = model.test(term, fit);
      if (e.error) { r.status = e.error; return; }
      r.coefficient = e.coefficient; r.se = e.standard_error;
      r.statistic = e.partial_r2;
      r.p = boost::math::ibeta(e.df / 2., 0.5, 1. - e.partial_r2);
      r.log2fc = r.coefficient / std::log(2.);
      r.log2fc_se = r.se / std::log(2.);
      r.status = "ok"; r.valid = true;
    };
    // A singular design may require a different reduced pseudoinverse for
    // each tested target. Cache small response summaries in that case, never
    // all the O(p^2) reduced inverses. The shared fit streams responses.
    const bool reduced = model.needs_reduced_fit();
    std::vector<Model::Response> summaries(reduced ? responses.size() : 0);
    std::vector<Model::Term> terms(names.size());
    if (!reduced)
      for (size_t j = 0; j < names.size(); ++j) if (needed[j]) terms[j] = model.prepare(j);

    // Limit normalized-response scratch to 8 MiB per worker or a single
    // response if larger. Input order and the QC families stay fixed.
    const size_t scratch_rows = (8u << 20) / sizeof(double) / n;
    const size_t block = std::clamp(scratch_rows, size_t{1}, SparseDesign::panel_size);
    std::exception_ptr error;
#pragma omp parallel for schedule(dynamic) num_threads(threads)
    for (size_t start = 0; start < responses.size(); start += block) {
      try {
        std::vector<Vec> y;
        std::vector<size_t> indices;
        for (size_t i = start; i < std::min(responses.size(), start + block); ++i) {
          const size_t g = responses[i];
          Vec values = norm.response(g);
          if (values.empty()) {
            for (auto t : tasks[g]) rows[t.row].status = "degenerate_response";
          } else {
            y.push_back(std::move(values));
            indices.push_back(i);
          }
        }
        auto fits = sparse.solve_block(y);
        for (size_t r = 0; r < fits.size(); ++r) {
          const size_t i = indices[r];
          if (reduced) summaries[i] = std::move(fits[r]);
          else for (auto task : tasks[responses[i]])
            evaluate(task.row, terms[task.predictor], fits[r]);
        }
      } catch (...) {
#pragma omp critical(normalisr_error)
        { if (!error) error = std::current_exception(); }
      }
    }
    if (error) std::rethrow_exception(error);
    if (reduced) {
      std::vector<std::vector<std::pair<size_t, size_t>>> by_target(names.size());
      for (size_t i = 0; i < responses.size(); ++i) {
        if (summaries[i].xy.empty()) continue;
        for (auto t : tasks[responses[i]]) by_target[t.predictor].emplace_back(t.row, i);
      }
      for (size_t j = 0; j < names.size(); ++j) {
        if (by_target[j].empty()) continue;
        const auto term = model.prepare(j);
        for (auto [row, i] : by_target[j]) evaluate(row, term, summaries[i]);
      }
    }
  }
  for (size_t k = 0; k < 3; ++k) {
    const auto& family = families[k];
    Vec p;
    for (auto i : family) p.push_back(rows[i].valid ? rows[i].p : 1.);
    const Vec q = rapidglm::adjust_pvalues(p);
    for (size_t i = 0; i < q.size(); ++i) rows[family[i]].q = q[i];
    record.results()["pairs_passing_pair_qc"][kinds[k]] = family.size();
    record.results()["family_size"][kinds[k]] = family.size();
  }
  return rows;
}
}  // namespace msa
#endif
