#include "msa/differential.hpp"
#include "msa/differential_snapatac2.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <optional>
#include <limits>
#include <map>
#include <set>

#include "msa/build_info.hpp"
#include "msa/common.hpp"
#include "msa/glm_seam.hpp"
#include "msa/h5io.hpp"
#include "msa/record.hpp"
#include "msa/textio.hpp"

#ifdef MSA_WITH_RAPIDGLM
#include <rapidglm/rapidglm.hpp>
#include <tiles.hpp>
#include "rapidglm_da.hpp"
#include "normalisr.hpp"
#include "sceptre_execution.hpp"
extern "C" void openblas_set_num_threads(int);
extern "C" int openblas_get_parallel();
extern "C" char* openblas_get_config();
#endif

namespace msa {

std::string differential_usage() {
  return R"(multiomics-analyze differential: differential tests through pinned RapidGLM.
  --input PATH --out-dir DIR --modality rna|atac|protein
  --method regression|da-lr|pseudobulk-nb|sceptre|normalisr|snapatac2-lr --test-id ID [method]
  --layer counts|X [counts; explicit, no normalized-X fallback]
  --features LIST              optional feature names; full-assay depth retained
  --feature-key index|gene_ids  use unique RNA IDs in a pair list and retain symbols in the table
  --covariates LIST            numeric obs columns or log1p(COLUMN) with intercept
  --factor-covariates LIST     categorical obs columns; sorted first level is reference
  --log-depth yes|no           [yes for da-lr/sceptre; no otherwise]
  --offset-column NAME        numeric obs column already on link scale (optional)
  --threads N [8] --seed S [0]

Regression, DA and pseudobulk comparisons
  --group-column NAME --treatment LABEL --control LABEL
  --family nb|poisson|binomial|gaussian [nb; DA always binomial]
  --test wald|lr [wald; DA always LR]
  --replicate-column NAME      required for pseudobulk; units = replicate x group
  Pseudobulk uses NB and full-assay log-library-size offsets; >=2 replicates per arm.
  Covariates must be constant within each pseudobulk unit. Cells in other groups
  are excluded explicitly and counted in the record.

Normalisr uses fixed calls, high MOI, raw RNA counts and complement controls.
  --normalisr-mode covariate|ignore [covariate]  adjust for other variable targets or omit them
  Use --pairs or --targets and --min-nonzero as below. No resampling options apply.

Guide-target association (sceptre and normalisr): a list of pairs, or targets against every feature
  --pairs PATH                header TSV: feature, target, kind (discovery|negative|positive);
                              every listed pair gets a row
  --targets PATH              header TSV: target, kind (discovery|negative); every target against
                              every feature with a nonzero count in at least --min-nonzero cells,
                              with no list. The pairs that pass pair QC are tested and get rows;
                              the others are counted in tables/ID.tally.tsv by target and kind
  --leave-out PATH            with --targets, a file as for --pairs: its pairs (feature, target)
                              are not requested (a positive control tested in its own family)
  --stream-keys identity|position [identity] identity: a pair's draws depend on the seed, its
                              feature and its target only; position: on its place in the list
                              (RapidGLM before 1.3.0)
  --adjustment-family tested|listed [tested] tested: adjusted p-values over the pairs that pass
                              pair QC, the others get none; listed: over every requested pair,
                              the others counting with p = 1 (RapidGLM before 1.3.0)
  --guide-mod guide           aligned modality with guide metadata and fixed calls
  --guide-calls-column NAME   obs column of | separated guide IDs (default feature_call),
                              read from the guide modality or else the global observations
  --guide-target-column NAME var column (default target_gene)
  --non-targeting-prefix STR required explicit naming convention (e.g. NTC)
  --guides PATH               header TSV: id, target, non_targeting (0|1), one row for every
                              guide of the guide modality; replaces --guide-target-column
                              and --non-targeting-prefix
  --moi low|high              required; high MOI requires complement controls
  --control-group nt_cells|complement [nt_cells for low; complement for high]
  --resampling-mechanism permutations|crt [permutations for low; crt for high]
  --null-model direct|sceptre [direct; sceptre requires NB ML]
  --assignment-qc yes|no [yes] --integration union|singleton|bonferroni [union]
  --min-nonzero [7] --budgets 499,4999,19999 --approximation yes|no [yes]
  --side left|right|both [both] --alpha [0.1]
  --fit-check strict|ks [strict] --confirm-draws N [10*(last budget+1)-1; 0 disables]
  --screen P [0.02] --sequential-screen yes|no [yes] --early-stop-p P [0.002]
  --crt-draw hazard|thinned|direct [hazard]; draws are independent per test
  --null-start refine|cold [refine]; with nt_cells and --null-model sceptre only;
                              cold gives the nulls of RapidGLM before 1.6.0
  --association-compat none|sceptre [none]  sceptre: SCEPTRE's documented defaults without its
                              first-stage return. It sets --null-model sceptre, --reuse-draws yes,
                              --fit-check ks, --confirm-draws 0, --screen 0, --sequential-screen no,
                              --early-stop-p 0, --log-detected yes and, at high MOI,
                              --log-guide-counts yes; an obs column `capture` with several
                              values is the batch factor unless --factor-covariates is given;
                              a single option given with it wins
  --reuse-draws yes|no [no]   the pairs of a target share its resamples (permutations, or CRT with
                              complement controls); CRT with NT controls cannot share them
  --log-detected yes|no [no]  design column log(max(features with a nonzero count, 1)), full assay
  --log-guide-counts yes|no [no]  design columns log(max(guides with a nonzero count, 1)) and
                              log(max(guide UMIs, 1)), from the guide modality's counts. A column
                              that is constant or a shift of another is left out and recorded
  --device cpu|cuda [cpu]  CUDA requires an empirical high-MOI CRT and one visible GPU
  --tail-calibration none|non-targeting [none] --calibration-folds N [5]
  --adaptive-empirical yes --prior-m N --prior-r N --confirmation-seed N  CUDA discovery list
  --effect-fits significant|all|none [significant]
  --sampler-cache-mb N [4096]
  --checkpoint-dir PATH       resume completed RapidGLM tiles on repeated invocation
  --tile-targets N --tile-responses N [automatic targets; 256 responses]
  Small fixed-budget families: --sequential-screen no --early-stop-p 0 --approximation no
  Cell QC is disabled inside RapidGLM: provide the already filtered analysis object.

Outputs: tables/ID.tsv (all rows, including failures; with --targets the pairs that pass
pair QC), analysis.h5mu with the same table and parameters in
uns['analysis']['differential'][ID], and run_record.json.
  --write-object yes|no [yes] no writes the table and the record without analysis.h5mu
DA fits group ~ log_depth + covariates + peak count; no implicit binarization.
No R/Python runtime. Missing fit diagnostics are reported as unavailable.
)" + differential_snapatac2_usage();
}

const char* rapidglm_tag() {
#ifdef MSA_WITH_RAPIDGLM
  return MSA_RAPIDGLM_TAG;
#else
  return "disabled";
#endif
}

bool rapidglm_enabled() {
#ifdef MSA_WITH_RAPIDGLM
  return true;
#else
  return false;
#endif
}

#ifdef MSA_WITH_RAPIDGLM
namespace {
using rapidglm::Matrix;
using rapidglm::SparseCSC;
constexpr double missing = std::numeric_limits<double>::quiet_NaN();

void unique_ids(const std::vector<std::string>& ids, const std::string& what) {
  std::set<std::string> seen;
  for (const auto& id : ids)
    if (id.empty() || !seen.insert(id).second) fail(what + ": empty or duplicate ID: " + id);
}

std::vector<std::string> labels(const Frame& f, const std::string& key) {
  const auto* c = f.find(key);
  if (!c) fail("missing obs/var column: " + key);
  auto v = c->labels();
  for (const auto& s : v)
    if (s.empty()) fail("missing value in " + key);
  return v;
}

std::vector<double> numeric(const Frame& f, const std::string& key) {
  const auto* c = f.find(key);
  if (!c) fail("missing numeric column: " + key);
  std::vector<double> out;
  for (size_t i = 0; i < f.rows(); ++i) {
    double x = missing;
    switch (c->type) {
      case Column::Type::Float64: x = c->f64[i]; break;
      case Column::Type::Float32: x = c->f32[i]; break;
      case Column::Type::Int64: x = static_cast<double>(c->i64[i]); break;
      case Column::Type::Int32: x = c->i32[i]; break;
      case Column::Type::Bool: x = c->b[i]; break;
      default: fail("numeric covariate required: " + key + "; use --factor-covariates for factors");
    }
    if (!std::isfinite(x)) fail("nonfinite value in " + key);
    out.push_back(x);
  }
  return out;
}

const CsrMatrix& response_matrix(const AnnData& a, const std::string& layer) {
  if (layer == "X") {
    if (!a.has_x) fail("requested X is absent");
    return a.X;
  }
  const auto* x = find_named(a.layers, layer);
  if (!x) fail("requested layer " + layer + " is absent; specify --layer X only for actual raw input");
  return *x;
}

SparseCSC to_csc(const CsrMatrix& csr) {
  csr.validate("RapidGLM responses");
  const auto t = transpose(csr);
  SparseCSC r;
  r.rows = static_cast<size_t>(csr.n_rows);
  r.cols = static_cast<size_t>(csr.n_cols);
  r.column_ptr.assign(t.indptr.begin(), t.indptr.end());
  r.row_index.assign(t.indices.begin(), t.indices.end());
  r.values.assign(t.data.begin(), t.data.end());
  r.validate();
  return r;
}

Matrix make_design(const Frame& obs, const Args& args, const std::vector<std::string>& factor_covariates,
                   const std::vector<double>& depth, bool log_depth, Value& record, std::vector<std::string>& names) {
  std::vector<std::vector<double>> cols(1, std::vector<double>(obs.rows(), 1));
  names = {"intercept"};
  for (const auto& key : args.get_list("covariates")) {
    if (key.compare(0, 6, "log1p(") == 0) {
      if (key.size() <= 7 || key.back() != ')' || key.find_first_of("()", 6) != key.size() - 1)
        fail("expected log1p(COLUMN) in --covariates: " + key);
      auto values = numeric(obs, key.substr(6, key.size() - 7));
      for (auto& v : values) {
        if (v <= -1) fail("log1p requires values greater than -1 in " + key);
        v = std::log1p(v);
      }
      cols.push_back(std::move(values));
    } else cols.push_back(numeric(obs, key));
    names.push_back(key);
  }
  for (const auto& key : factor_covariates) {
    auto v = labels(obs, key);
    std::set<std::string> levels(v.begin(), v.end());
    record["factor_reference_levels"][key] = *levels.begin();
    for (auto it = std::next(levels.begin()); it != levels.end(); ++it) {
      std::vector<double> c(obs.rows());
      for (size_t i = 0; i < v.size(); ++i) c[i] = v[i] == *it;
      cols.push_back(std::move(c));
      names.push_back(key + "=" + *it);
    }
  }
  if (log_depth) {
    auto d = depth;
    for (auto& v : d) v = std::log(std::max(v, 1.0));
    cols.push_back(std::move(d));
    names.push_back("log_depth");
    record["log_depth"] = "natural log(max(input matrix raw count total before feature selection, 1))";
  }
  unique_ids(names, "design columns");
  Matrix x(obs.rows(), cols.size());
  for (size_t i = 0; i < obs.rows(); ++i)
    for (size_t j = 0; j < cols.size(); ++j) x(i, j) = cols[j][i];
  x.validate();
  return x;
}

// log(max(number of nonzero values, 1)) of each row.
std::vector<double> log_detected(const CsrMatrix& counts) {
  std::vector<double> out(static_cast<size_t>(counts.n_rows));
  for (int64_t i = 0; i < counts.n_rows; ++i) {
    int64_t nonzero = 0;
    for (auto k = counts.indptr[i]; k < counts.indptr[i + 1]; ++k) nonzero += counts.data[k] != 0;
    out[i] = std::log(std::max(static_cast<double>(nonzero), 1.0));
  }
  return out;
}

using Row = DifferentialRow;

Row regression_row(const rapidglm::FeatureTest& t, const std::string& name, size_t coefficient) {
  Row r;
  r.feature = name;
  r.status = rapidglm::status_name(t.fit.status);
  if (coefficient < t.fit.coefficients.size()) r.coefficient = t.fit.coefficients[coefficient];
  if (coefficient < t.fit.standard_errors.size()) r.se = t.fit.standard_errors[coefficient];
  r.statistic = t.test.statistic; r.p = t.test.p_value; r.q = t.adjusted_p;
  r.log2fc = t.log2fc; r.log2fc_se = t.log2fc_se;
  r.boundary = coefficient < t.fit.boundary_coefficients.size() ? t.fit.boundary_coefficients[coefficient] : 0;
  r.theta_boundary = t.fit.theta_boundary; r.rank_deficient = t.fit.rank_deficient;
  r.separation = t.fit.status == rapidglm::FitStatus::separation;
  r.iterations = t.fit.iterations; r.cells = t.fit.observations; r.valid = t.test.valid;
  return r;
}

Frame rows_to_frame(const std::vector<Row>& rows, bool association) {
  Frame f;
  std::vector<std::string> feature, target, guide, kind, status, diagnostics;
  std::vector<bool> valid;
  for (size_t i = 0; i < rows.size(); ++i) {
    f.index.push_back(std::to_string(i));
    const auto& r = rows[i];
    feature.push_back(r.feature); target.push_back(r.target); guide.push_back(r.guide);
    kind.push_back(r.kind); status.push_back(r.status); diagnostics.push_back(r.diagnostics); valid.push_back(r.valid);
  }
  f.add_str("feature_id", feature); f.add_str("target", target); f.add_str("guide", guide);
  f.add_str("kind", kind); f.add_str("fit_status", status); f.add_str("diagnostics_available", diagnostics);
  f.add_bool("test_valid", valid);
  if (std::any_of(rows.begin(), rows.end(), [](const Row& r) { return !r.tail_status.empty(); })) {
    std::vector<double> native;
    std::vector<std::string> tail;
    for (const auto& r : rows) {
      native.push_back(r.native_p);
      tail.push_back(r.tail_status.empty() ? "unavailable" : r.tail_status);
    }
    f.add_f64("native_p_value", std::move(native));
    f.add_str("tail_status", std::move(tail));
  }
  const std::vector<std::pair<std::string, double Row::*>> fields = {
    {"coefficient", &Row::coefficient}, {"standard_error", &Row::se}, {"statistic", &Row::statistic},
    {"p_value", &Row::p}, {"p_adj_bh", &Row::q}, {"log2fc", &Row::log2fc}, {"log2fc_se", &Row::log2fc_se},
    {"coefficient_boundary", &Row::boundary}, {"theta_boundary", &Row::theta_boundary},
    {"rank_deficient", &Row::rank_deficient}, {"separation", &Row::separation}, {"iterations", &Row::iterations},
    {"n_cells", &Row::cells}, {"draws", &Row::draws}, {"approximation", &Row::approximation},
    {"sceptre_mean_ratio", &Row::mean_ratio}, {"mean_ratio_log2", &Row::mean_ratio_log2}};
  for (const auto& kv : fields) {
    std::vector<double> v;
    for (const auto& r : rows) v.push_back(r.*kv.second);
    f.add_f64(kv.first, std::move(v));
  }
  if (association) {
    std::vector<double> treatment, control;
    for (const auto& r : rows) { treatment.push_back(r.nonzero_treatment); control.push_back(r.nonzero_control); }
    f.add_f64("nonzero_treatment", std::move(treatment));
    f.add_f64("nonzero_control", std::move(control));
  }
  return f;
}

void write_results(const Frame& f, const std::string& path) {
  const auto tmp = path + ".tmp";
  std::ofstream out(tmp);
  if (!out) fail("cannot write differential table: " + tmp);
  out.precision(17);
  out << "test_row";
  for (const auto& c : f.columns) out << '\t' << c.name;
  out << '\n';
  for (size_t i = 0; i < f.rows(); ++i) {
    out << f.index[i];
    for (const auto& c : f.columns) {
      out << '\t';
      if (c.type == Column::Type::Float64) {
        if (std::isfinite(c.f64[i])) out << c.f64[i]; else out << "NA";
      } else out << c.text(i);
    }
    out << '\n';
  }
  out.close();
  if (!out) fail("failed while writing differential table: " + tmp);
  std::filesystem::rename(tmp, path);
}

Value table_value(const Frame& f) {
  Value v = Value::dict();
  v["test_row"] = f.index;
  for (const auto& c : f.columns) {
    if (c.type == Column::Type::Float64) v[c.name] = c.f64;
    else if (c.type == Column::Type::Bool) v[c.name] = std::vector<int64_t>(c.b.begin(), c.b.end());
    else v[c.name] = c.labels();
  }
  return v;
}

rapidglm::Family family_from(const std::string& f) {
  if (f == "nb") return rapidglm::Family::negative_binomial;
  if (f == "poisson") return rapidglm::Family::poisson;
  if (f == "binomial") return rapidglm::Family::binomial;
  if (f == "gaussian") return rapidglm::Family::gaussian;
  fail("unknown GLM family: " + f);
}

// `tally` receives, for a request without a list, the pairs of each target and kind by the
// outcome of pair QC (the text of tables/ID.tally.tsv).
std::vector<Row> guide_tests(MuData& m, const AnnData& response, const SparseCSC& counts,
                             const Matrix& design, const rapidglm::FitOptions& fit,
                             const Args& args, RunRecord& rec, int threads, uint64_t seed, std::string& tally,
                             const std::function<void(const std::vector<Row>&)>& publish) {
  auto* g = find_named(m.mods, args.get("guide-mod", "guide"));
  if (!g) fail("guide modality not found");
  if (g->obs.index != response.obs.index) fail("guide and response cell IDs/order differ");
  unique_ids(g->var.index, "guide IDs");
  // The guide targets: a table (id, target, non_targeting) covering every guide of the
  // modality, or else a var column with a naming convention for the non-targeting guides.
  const std::string guide_table = args.get("guides", "");
  std::vector<std::string> targets;
  std::vector<bool> non_targeting(g->var.rows(), false);
  std::string nt;
  if (!guide_table.empty()) {
    rec.add_input("guides", guide_table, true);
    LineReader table(guide_table);
    std::string row;
    if (!table.next(row) || trim(row) != "id\ttarget\tnon_targeting")
      fail("guides header must be id<TAB>target<TAB>non_targeting");
    std::map<std::string, std::pair<std::string, bool>> listed;
    while (table.next(row)) {
      if (trim(row).empty()) continue;
      const auto f = split(trim(row), '\t');
      if (f.size() != 3 || f[0].empty() || f[1].empty() || (f[2] != "0" && f[2] != "1"))
        fail("malformed guides row: " + row);
      if (!listed.emplace(f[0], std::make_pair(f[1], f[2] == "1")).second) fail("guide listed twice: " + f[0]);
    }
    if (listed.size() != g->var.rows()) fail("the guides table must list every guide of the guide modality once");
    for (size_t j = 0; j < g->var.rows(); ++j) {
      const auto it = listed.find(g->var.index[j]);
      if (it == listed.end()) fail("guide absent from the guides table: " + g->var.index[j]);
      targets.push_back(it->second.first);
      non_targeting[j] = it->second.second;
    }
  } else {
    targets = labels(g->var, args.get("guide-target-column", "target_gene"));
    nt = args.require("non-targeting-prefix");
    if (nt.empty()) fail("non-targeting prefix must not be empty");
    for (size_t j = 0; j < g->var.rows(); ++j) non_targeting[j] = starts_with(targets[j], nt);
  }
  const std::string calls_name = args.get("guide-calls-column", "feature_call");
  const auto* calls_column = g->obs.find(calls_name);
  const bool global_calls = !calls_column && m.obs.find(calls_name);
  if (global_calls) calls_column = m.obs.find(calls_name);
  if (!calls_column) fail("fixed guide-call column is absent (raw UMI counts are not assignments)");
  auto calls = calls_column->labels();
  if (calls.size() != static_cast<size_t>(response.n_obs())) fail("guide-call column and response cells differ in number");
  std::map<std::string, int32_t> ids;
  std::set<std::string> target_set;
  std::vector<rapidglm::Guide> guides;
  for (size_t j = 0; j < g->var.rows(); ++j) {
    ids[g->var.index[j]] = static_cast<int32_t>(j);
    guides.push_back({g->var.index[j], targets[j], non_targeting[j]});
    target_set.insert(targets[j]);
  }
  std::vector<Triplet> trip;
  for (size_t i = 0; i < calls.size(); ++i) {
    if (calls[i].empty() || calls[i] == "none") continue;
    std::set<int32_t> seen;
    for (const auto& id : split(calls[i], '|')) {
      auto it = ids.find(id);
      if (it == ids.end() || !seen.insert(it->second).second) fail("unknown or repeated guide call: " + id);
      trip.push_back({static_cast<int64_t>(i), it->second, 1});
    }
  }
  auto assignments = to_csc(csr_from_triplets(response.n_obs(), g->n_vars(), std::move(trip)));
  // The request: a list of pairs, or every target of a table against every feature.
  const std::string path = args.get("pairs", ""), grid_path = args.get("targets", "");
  if (path.empty() == grid_path.empty())
    fail("guide association takes --pairs (a list of pairs) or --targets (every target against every feature)");
  const bool listed_request = grid_path.empty();
  if (listed_request && args.has("leave-out")) fail("--leave-out applies to --targets");
  LineReader in(listed_request ? path : grid_path);
  std::string line;
  std::map<std::string, size_t> features;
  for (size_t j = 0; j < response.var.rows(); ++j) features[response.var.index[j]] = j;
  std::vector<rapidglm::Pair> pairs;
  std::vector<Row> missing_rows;
  rapidglm::SceptreGrid grid;
  std::set<std::string> grid_targets;
  if (listed_request) {
    rec.add_input("pairs", path, true);
    if (!in.next(line) || trim(line) != "feature\ttarget\tkind") fail("pairs header must be feature<TAB>target<TAB>kind");
    std::set<std::string> pair_ids;
    while (in.next(line)) {
      auto f = split(trim(line), '\t');
      if (f.size() != 3 || !target_set.count(f[1])) fail("malformed pair or unknown target: " + line);
      if (!pair_ids.insert(line).second) fail("duplicate requested pair: " + line);
      rapidglm::PairKind kind;
      if (f[2] == "discovery") kind = rapidglm::PairKind::discovery;
      else if (f[2] == "negative") kind = rapidglm::PairKind::negative_control;
      else if (f[2] == "positive") kind = rapidglm::PairKind::positive_control;
      else fail("invalid pair kind: " + f[2]);
      if (args.get_bool("adaptive-empirical", false) && kind != rapidglm::PairKind::discovery)
        fail("adaptive empirical accepts discovery pairs only");
      auto it = features.find(f[0]);
      if (it == features.end()) {
        if (args.get("feature-key", "index") == "gene_ids") fail("unknown gene ID in pair list: " + f[0]);
        Row r; r.feature = f[0]; r.target = f[1]; r.kind = f[2];
        r.status = "missing_feature"; r.diagnostics = "unavailable"; missing_rows.push_back(std::move(r));
      } else pairs.push_back({it->second, f[1], kind});
    }
    if (pair_ids.empty()) fail("no pairs requested");
  } else {
    rec.add_input("targets", grid_path, true);
    if (!in.next(line) || trim(line) != "target\tkind") fail("targets header must be target<TAB>kind");
    while (in.next(line)) {
      if (trim(line).empty()) continue;
      const auto f = split(trim(line), '\t');
      if (f.size() != 2 || !target_set.count(f[0]) || (f[1] != "discovery" && f[1] != "negative") ||
          !grid_targets.insert(f[0]).second)
        fail("malformed, unknown or repeated target: " + line);
      (f[1] == "discovery" ? grid.discovery_targets : grid.negative_targets).push_back(f[0]);
    }
    if (grid_targets.empty()) fail("no targets requested");
  }
  const auto min_nonzero = args.get_int("min-nonzero", 7);
  if (min_nonzero < 1) fail("--min-nonzero must be positive");
  std::set<std::pair<size_t, std::string>> left_out;  // pairs (feature column, target) not requested
  if (!listed_request) {
    // A feature with fewer nonzero cells than --min-nonzero has no pair that can pass pair QC.
    for (size_t j = 0; j < counts.cols; ++j) {
      size_t nonzero = 0;
      for (auto k = counts.column_ptr[j]; k < counts.column_ptr[j + 1]; ++k) nonzero += counts.values[k] != 0;
      if (nonzero >= static_cast<size_t>(min_nonzero)) grid.responses.push_back(j);
    }
    if (grid.responses.empty()) fail("no pairs requested: no feature has a nonzero count in at least --min-nonzero cells");
    if (args.has("leave-out")) {
      const std::string leave_out = args.require("leave-out");
      rec.add_input("leave_out", leave_out, true);
      const std::set<size_t> columns(grid.responses.begin(), grid.responses.end());
      LineReader out(leave_out);
      if (!out.next(line) || trim(line) != "feature\ttarget\tkind") fail("leave-out header must be feature<TAB>target<TAB>kind");
      while (out.next(line)) {
        if (trim(line).empty()) continue;
        const auto f = split(trim(line), '\t');
        if (f.size() != 3) fail("malformed leave-out row: " + line);
        const auto it = features.find(f[0]);
        if (it != features.end() && columns.count(it->second) && grid_targets.count(f[1])) left_out.insert({it->second, f[1]});
      }
    }
  }
  auto record_guides = [&](Value& p) {
    p["guide_calls"] = "fixed calls from obs, pipe-separated guide IDs; raw counts not used";
    p["guide_modality"] = args.get("guide-mod", "guide");
    p["guide_calls_column"] = calls_name;
    p["guide_calls_source"] = global_calls ? "global observations" : "guide modality observations";
    if (guide_table.empty()) {
      p["guide_target_column"] = args.get("guide-target-column", "target_gene");
      p["non_targeting_prefix"] = nt;
    } else {
      p["guide_table"] = guide_table;
      p["guide_table_sha256"] = sha256_file(guide_table);
    }
  };
  if (args.get("method", "") == "normalisr") {
    const auto mode = args.get("normalisr-mode", "covariate");
    if (mode != "covariate" && mode != "ignore") fail("--normalisr-mode must be covariate or ignore");
    if (args.get("control-group", "complement") != "complement" ||
        args.get("adjustment-family", "tested") != "tested")
      fail("Normalisr requires complement controls and tested families");
    auto& p = rec.params()["resolved"]["normalisr"];
    record_guides(p);
    const double alpha = args.get_double("alpha", 0.1);
    if (!(alpha > 0 && alpha < 1)) fail("--alpha must be in (0, 1)");
    p["alpha"] = alpha;
    p["high_moi"] = true;
    auto rows = normalisr_tests(counts, design, assignments, guides, response.var.index, pairs, grid, left_out,
                               listed_request, mode == "covariate", min_nonzero, threads, rec, tally);
    for (auto& r : missing_rows) {
      r.guide = "union"; r.q = missing;
      rows.push_back(std::move(r));
    }
    std::map<std::string, size_t> requested{{"discovery", 0}, {"negative", 0}, {"positive", 0}};
    if (listed_request) {
      for (const auto& r : rows) ++requested[r.kind];
    } else {
      requested["negative"] = grid.responses.size() * grid.negative_targets.size();
      requested["discovery"] = grid.responses.size() * grid.discovery_targets.size();
      const std::set<std::string> neg(grid.negative_targets.begin(), grid.negative_targets.end());
      for (const auto& entry : left_out) --requested[neg.count(entry.second) ? "negative" : "discovery"];
    }
    for (const auto& kv : requested) rec.results()["pairs_requested"][kv.first] = kv.second;
    return rows;
  }
  // A compatibility value sets single options; each of them can still be given.
  const auto association_compat = args.get("association-compat", "none");
  const bool sceptre_set = association_compat == "sceptre";
  rapidglm::SceptreOptions o;
  o.model = fit; o.threads = threads; o.cell_qc = false;
  const auto keys = args.get("stream-keys", "identity"), adjustment = args.get("adjustment-family", "tested");
  if (keys != "identity" && keys != "position") fail("--stream-keys must be identity or position");
  if (adjustment != "tested" && adjustment != "listed") fail("--adjustment-family must be tested or listed");
  if (!listed_request && keys != "identity") fail("--targets needs --stream-keys identity: only a listed pair has a position");
  o.stream_keys = keys == "identity" ? rapidglm::StreamKeys::identity : rapidglm::StreamKeys::position;
  o.family = adjustment == "tested" ? rapidglm::AdjustmentFamily::tested : rapidglm::AdjustmentFamily::listed;
  o.response_ids = response.var.index;  // a feature keeps its stream wherever its column is
  const auto moi = args.require("moi");
  if (moi != "low" && moi != "high") fail("--moi must be low or high");
  o.high_moi = moi == "high";
  const auto control = args.get("control-group", o.high_moi ? "complement" : "nt_cells");
  if (control != "complement" && control != "nt_cells") fail("invalid --control-group");
  o.nt_controls = control == "nt_cells";
  if (o.high_moi && o.nt_controls) fail("high MOI requires complement controls");
  const auto mechanism = args.get("resampling-mechanism", o.high_moi ? "crt" : "permutations");
  if (mechanism != "crt" && mechanism != "permutations") fail("invalid --resampling-mechanism");
  o.crt = mechanism == "crt";
  // The library leaves this option unset to follow its own rule; this layer always states it.
  const bool reuse_draws = args.get_bool("reuse-draws", sceptre_set);
  o.reuse_draws = reuse_draws;
  if (reuse_draws && o.crt && o.nt_controls)
    fail("shared draws (--reuse-draws, --association-compat sceptre) need permutations or CRT with "
         "complement controls: CRT with non-targeting controls cannot share draws");
  const auto null = args.get("null-model", sceptre_set ? "sceptre" : "direct");
  if (null != "direct" && null != "sceptre") fail("invalid --null-model");
  o.null_model = null == "direct" ? rapidglm::FitMethod::direct : rapidglm::FitMethod::sceptre_null;
  o.assignment_qc = args.get_bool("assignment-qc", true);
  o.min_nonzero = static_cast<size_t>(min_nonzero);
  o.alpha = args.get_double("alpha", 0.1);
  const auto integration = args.get("integration", "union");
  if (integration == "union") o.integration = rapidglm::Integration::union_guides;
  else if (integration == "singleton") o.integration = rapidglm::Integration::singleton;
  else if (integration == "bonferroni") o.integration = rapidglm::Integration::bonferroni;
  else fail("invalid --integration");
  o.resampling.seed = seed;
  o.resampling.approximate = args.get_bool("approximation", true);
  const auto side = args.get("side", "both");
  if (side == "both") o.resampling.side = rapidglm::Side::both;
  else if (side == "left") o.resampling.side = rapidglm::Side::left;
  else if (side == "right") o.resampling.side = rapidglm::Side::right;
  else fail("invalid --side");
  if (args.has("budgets")) {
    o.resampling.budgets.clear();
    for (const auto& x : args.get_list("budgets")) {
      char* end = nullptr;
      long long n = std::strtoll(x.c_str(), &end, 10);
      if (x.empty() || *end || n <= 0 || (!o.resampling.budgets.empty() && n <= static_cast<long long>(o.resampling.budgets.back())))
        fail("budgets must be positive increasing integers");
      o.resampling.budgets.push_back(static_cast<size_t>(n));
    }
    if (o.resampling.budgets.empty()) fail("budgets must not be empty");
  }
  const auto fit_check = args.get("fit-check", sceptre_set ? "ks" : "strict");
  if (fit_check != "strict" && fit_check != "ks") fail("--fit-check must be strict or ks");
  o.resampling.fit_check = fit_check == "strict" ? rapidglm::FitCheck::strict : rapidglm::FitCheck::ks;
  if (args.has("confirm-draws")) {
    const auto confirm = args.get_int("confirm-draws", 0);
    if (confirm < 0 || (confirm > 0 && (!o.resampling.approximate || fit_check != "strict" ||
        static_cast<uint64_t>(confirm) <= o.resampling.budgets.back())))
      fail("--confirm-draws must be 0 or exceed the last budget with approximation and strict fit check");
    o.resampling.confirm = static_cast<size_t>(confirm);
  } else if (sceptre_set) {
    o.resampling.confirm = 0;
  }
  if (o.resampling.budgets.back() > (std::numeric_limits<size_t>::max() - 9) / 10)
    fail("resampling budget exceeds the confirmation range");
  o.resampling.confirm = o.resampling.confirmation_draws();
  o.resampling.screen = args.get_double("screen", sceptre_set ? 0.0 : 0.02);
  o.resampling.sequential_screen = args.get_bool("sequential-screen", !sceptre_set);
  o.resampling.early_stop = args.get_double("early-stop-p", sceptre_set ? 0.0 : 0.002);
  for (double p : {o.resampling.screen, o.resampling.early_stop})
    if (!std::isfinite(p) || p < 0 || p >= 1) fail("--screen and --early-stop-p must be in [0, 1)");
  const auto crt_draw = args.get("crt-draw", "hazard");
  if (crt_draw == "hazard") o.crt_draw = rapidglm::CrtDraw::hazard;
  else if (crt_draw == "thinned") o.crt_draw = rapidglm::CrtDraw::thinned;
  else if (crt_draw == "direct") o.crt_draw = rapidglm::CrtDraw::direct;
  else fail("--crt-draw must be hazard, thinned or direct");
  const auto null_start = args.get("null-start", "refine");
  if (null_start == "refine") o.null_start = rapidglm::NullStart::refine;
  else if (null_start == "cold") o.null_start = rapidglm::NullStart::cold;
  else fail("--null-start must be refine or cold");
  const auto effects = args.get("effect-fits", "significant");
  if (effects == "significant") o.effect_fits = rapidglm::EffectFits::significant;
  else if (effects == "all") o.effect_fits = rapidglm::EffectFits::all;
  else if (effects == "none") o.effect_fits = rapidglm::EffectFits::none;
  else fail("--effect-fits must be significant, all or none");
  const auto cache_mb = args.get_int("sampler-cache-mb", 4096);
  if (cache_mb < 0 || static_cast<uint64_t>(cache_mb) > (std::numeric_limits<size_t>::max() >> 20))
    fail("--sampler-cache-mb is out of range");
  o.sampler_cache_bytes = static_cast<size_t>(cache_mb) << 20;
  const auto checkpoint = args.get("checkpoint-dir", "");
  auto& p = rec.params()["resolved"]["sceptre"];
  const auto device = args.get("device", "cpu");
  const auto calibration = args.get("tail-calibration", "none");
  const bool calibrate = calibration == "non-targeting";
  const bool adaptive = args.get_bool("adaptive-empirical", false);
  const auto folds = args.get_int("calibration-folds", 5);
  if (!calibrate && calibration != "none") fail("--tail-calibration must be none or non-targeting");
  if (!calibrate && args.has("calibration-folds")) fail("--calibration-folds requires non-targeting calibration");
  if (calibrate && (!o.high_moi || !o.crt || side != "both" || integration != "union" || folds < 2 ||
                    !checkpoint.empty() || o.reuse_by_target() || keys != "identity"))
    fail("tail calibration needs independent high-MOI two-sided CRT, union guides, identity streams, at least two folds and no checkpoint");
  if (calibrate && o.resampling.approximate && fit_check != "strict")
    fail("tail calibration with approximation requires strict fit checks");
  if (device != "cpu" && device != "cuda") fail("--device must be cpu or cuda");
  if (adaptive && (device != "cuda" || !listed_request || !missing_rows.empty() ||
                   !args.has("prior-m") || !args.has("prior-r") || !args.has("confirmation-seed")))
    fail("adaptive empirical requires CUDA, present listed discovery pairs, --prior-m, --prior-r, and --confirmation-seed");
  if (adaptive && (o.family != rapidglm::AdjustmentFamily::tested || o.nt_controls ||
                   o.effect_fits != rapidglm::EffectFits::significant || keys != "identity" ||
                   static_cast<uint64_t>(args.get_int("confirmation-seed", -1)) == o.resampling.seed))
    fail("adaptive empirical requires tested families, identity streams, significant fits, all other cells and independent seeds");
  if (device == "cuda" && (!o.high_moi || !o.crt || o.resampling.approximate || o.reuse_by_target() ||
                            o.resampling.sequential_screen || o.resampling.early_stop != 0 ||
                            args.has("crt-draw") || !checkpoint.empty() || side != "both"))
    fail("CUDA needs independent high-MOI two-sided CRT with --approximation no --sequential-screen no --early-stop-p 0, no checkpoint or draw override");
  if (device == "cuda" || calibrate) {
    p["device"] = device;
    p["tail_calibration"] = calibration;
    if (calibrate) p["calibration_folds"] = folds;
  }
  if (device == "cuda") {
    p["adaptive_empirical"] = adaptive;
#ifdef MSA_WITH_CUDA
    o.crt_draw = rapidglm::CrtDraw::alias_philox_direct;
#else
    fail("--device cuda requested on a CPU build. Rebuild with -DMSA_WITH_CUDA=ON");
#endif
  }
  const auto tile_targets = args.get_int("tile-targets", 0), tile_responses = args.get_int("tile-responses", 256);
  if (tile_targets < 0 || tile_responses < 0) fail("tile sizes must be nonnegative");
  if (checkpoint.empty() && (args.has("tile-targets") || args.has("tile-responses")))
    fail("tile sizes require --checkpoint-dir");
  if (!checkpoint.empty() && !listed_request) fail("--checkpoint-dir applies to --pairs");
  // One row per pair, or per guide of its target with singleton integration, as the library counts.
  std::map<std::string, size_t> guides_of;
  for (const auto& guide : guides) ++guides_of[guide.target];
  auto rows_of = [&](const std::string& target) {
    return o.integration == rapidglm::Integration::singleton ? guides_of.at(target) : size_t(1);
  };
  auto kind_index = [](const std::string& kind) { return kind == "discovery" ? 0 : kind == "negative" ? 1 : 2; };
  const char* const kind_names[] = {"discovery", "negative", "positive"};
  std::array<size_t, 3> requested{};  // rows of every requested pair, by kind
  if (listed_request) {
    for (const auto& pair : pairs) requested[static_cast<size_t>(pair.kind)] += rows_of(pair.target);
    for (const auto& r : missing_rows) requested[kind_index(r.kind)] += rows_of(r.target);
  }
  p["high_moi"] = o.high_moi; p["nt_controls"] = o.nt_controls; p["crt"] = o.crt;
  p["cell_qc"] = o.cell_qc; p["assignment_qc"] = o.assignment_qc;
  p["null_model"] = null; p["integration"] = integration;
  p["min_nonzero"] = static_cast<int64_t>(o.min_nonzero); p["alpha"] = o.alpha;
  p["bonferroni_adjustment"] = o.bonferroni_adjustment;
  p["parallel_draws"] = o.parallel_draws; p["parallel_pairs"] = o.parallel_pairs;
  p["warm_start_effects"] = o.warm_start_effects;
  p["threads"] = threads; p["seed"] = seed;
  p["stream_keys"] = keys; p["adjustment_family"] = adjustment;
  p["request"] = listed_request ? "a list of pairs" : "every target against every feature with enough nonzero cells";
  p["budgets"] = std::vector<int64_t>(o.resampling.budgets.begin(), o.resampling.budgets.end());
  p["approximation"] = o.resampling.approximate; p["side"] = side;
  p["fit_check"] = fit_check; p["confirm_draws"] = static_cast<uint64_t>(o.resampling.confirm);
  p["screen"] = o.resampling.screen; p["sequential_screen"] = o.resampling.sequential_screen;
  p["early_stop_p"] = o.resampling.early_stop;
  if (args.has("association-compat")) p["association_compat"] = association_compat;
  p["reuse_draws"] = reuse_draws; p["shared_screen"] = false; p["shared_screen_p_unused"] = o.shared_screen_p;
  p[reuse_draws && o.crt ? "draw_cache_bytes" : "draw_cache_bytes_unused"] = static_cast<uint64_t>(o.draw_cache_bytes);
  p["crt_draw"] = device == "cuda" ? "alias_philox_direct" : crt_draw;
  p["crt_draw_used"] = device == "cuda" ? "alias_philox_direct" : !o.crt ? "not_used" : crt_draw == "hazard" && !rapidglm::aes_instructions() ? "thinned" : crt_draw;
  // The refine start applies only to NT-control pairs under the SCEPTRE null. RapidGLM batch-scores
  // high-MOI CRT pairs only without sequential screening and early stopping, with the pair
  // pipeline's records bit for bit. The division mode is RapidGLM's resolved one.
  p["null_start"] = null_start;
  p["null_start_used"] = o.nt_controls && o.null_model == rapidglm::FitMethod::sceptre_null ? null_start : "not_used";
  p["batch_scoring_used"] = o.batch_scoring && o.crt && !o.nt_controls && !o.resampling.sequential_screen &&
                           o.resampling.early_stop == 0;
  p["division"] = rapidglm::vmath::division_name();
  p["effect_fits"] = effects; p["sampler_cache_mb"] = cache_mb;
  p["qc_lower_unused"] = o.lower_quantile; p["qc_upper_unused"] = o.upper_quantile; p["max_mito_unused"] = o.max_mito;
  record_guides(p);
  std::vector<Row> rows;
  std::vector<rapidglm::PairTally> counted;
  if (pairs.empty() && listed_request && (calibrate || device == "cuda"))
    fail("no available pairs for the requested calibration or device");
  if (!pairs.empty() || !listed_request) {
    auto append_rows = [&](const rapidglm::SceptreResult& result) {
      for (const auto& t : result.tests) {
        Row r; r.feature = response.var.index[t.response]; r.target = t.target; r.guide = t.guide;
        r.kind = t.kind == rapidglm::PairKind::discovery ? "discovery" : t.kind == rapidglm::PairKind::negative_control ? "negative" : "positive";
        r.status = t.status; r.diagnostics = "pair_status_only";
        if (calibrate) {
          r.native_p = t.native_p;
          r.tail_status = std::isfinite(t.native_p) ? rapidglm::pareto_status(t.pareto_status) : "unavailable";
        }
        r.p = t.p_value; r.q = t.adjusted_p; r.statistic = t.statistic; r.log2fc = t.log2fc; r.log2fc_se = t.log2fc_se;
        r.valid = std::isfinite(t.p_value); r.cells = t.cells; r.draws = t.draws; r.approximation = t.approximation;
        r.nonzero_treatment = t.nonzero_treatment; r.nonzero_control = t.nonzero_control;
        if (adaptive && !r.valid && r.status != "failed_pair_qc")
          r.nonzero_treatment = r.nonzero_control = Row::missing;
        r.mean_ratio = t.sceptre_mean_ratio; r.mean_ratio_log2 = t.mean_ratio_log2;
        if (fit.family == rapidglm::Family::negative_binomial || fit.family == rapidglm::Family::poisson) {
          r.coefficient = t.log2fc * std::log(2.0); r.se = t.log2fc_se * std::log(2.0);
        }
        rows.push_back(std::move(r));
      }
    };
    bool published = false;
    auto run = [&](const auto& responses) {
      if (!listed_request) {
        // Pair QC of every requested pair in one pass over each feature; the pairs that pass
        // are then tested as a list of them would be (their streams do not depend on a list).
        auto checked = rapidglm::sceptre_pair_qc(design, responses, assignments, guides, grid, {}, o);
        counted = std::move(checked.tally);
        std::map<std::string, size_t> entry;
        for (size_t k = 0; k < counted.size(); ++k) entry[counted[k].target] = k;
        auto failing = left_out;  // the left-out pairs that do not pass
        for (auto& pair : checked.passing) {
          if (failing.erase({pair.response, pair.target})) {
            auto& t = counted[entry.at(pair.target)];
            --t.requested; --t.passing;
          } else pairs.push_back(std::move(pair));
        }
        if (!failing.empty()) {
          // Which count a left-out pair that fails pair QC leaves: the library's record of the
          // pair says (nothing is fitted or drawn for a pair that fails pair QC).
          std::vector<rapidglm::Pair> list;
          for (const auto& pair : failing) list.push_back({pair.first, pair.second, counted[entry.at(pair.second)].kind});
          auto qc = o;
          qc.effect_fits = rapidglm::EffectFits::none;
          if (qc.integration == rapidglm::Integration::bonferroni) qc.integration = rapidglm::Integration::singleton;
          std::map<std::pair<size_t, std::string>, bool> enough_treated;
          for (const auto& t : rapidglm::sceptre(design, responses, assignments, guides, list, {}, qc).tests) {
            if (t.status != "failed_pair_qc") fail("pair QC of a left-out pair disagrees with the request's");
            auto& enough = enough_treated[{t.response, t.target}];
            enough = enough || t.nonzero_treatment >= o.min_nonzero;
          }
          for (const auto& kv : enough_treated) {
            auto& t = counted[entry.at(kv.first.second)];
            --t.requested; --(kv.second ? t.few_control : t.few_treatment);
          }
        }
        for (const auto& t : counted) requested[static_cast<size_t>(t.kind)] += t.requested * rows_of(t.target);
      }
      // The listed family is every requested pair: those the library does not see count with p = 1.
      if (o.family == rapidglm::AdjustmentFamily::listed) o.family_size = requested;
      if (device == "cuda" || calibrate) {
        const auto dir = join_path(args.require("out-dir"), "tables");
        make_dirs(dir);
        std::set<size_t> selected;
        if (listed_request) {
          for (const auto& pair : pairs) selected.insert(pair.response);
        } else selected.insert(grid.responses.begin(), grid.responses.end());
        return execution::screen(design, responses, assignments, guides, pairs, o, selected, device == "cuda",
                                 calibrate, folds, adaptive, args, rec, dir, [&](const auto& result) {
          // Adaptive requests are required to contain only present, listed pairs.
          append_rows(result);
          publish(rows);
          published = true;
        });
      }
      if (checkpoint.empty()) return rapidglm::sceptre(design, responses, assignments, guides, pairs, {}, o);
      rapidglm::cli::TileRun tiled;
      tiled.directory = checkpoint;
      tiled.tile_targets = static_cast<size_t>(tile_targets);
      tiled.tile_responses = static_cast<size_t>(tile_responses);
      tiled.automatic = !args.has("tile-targets") && !args.has("tile-responses");
      Value identity = Value::dict();
      identity["schema"] = "multiomics-rapidglm-checkpoint/1";
      identity["build"] = build_info();
      identity["input_sha256"] = sha256_file(args.require("input"));
      identity["pairs_sha256"] = sha256_file(path);
      // Thread count and output location may change on resume; every scientific
      // option, selection and seed stays fixed. The engine plan also fixes tiling.
      const std::set<std::string> volatile_keys = {"threads", "out-dir", "checkpoint-dir"};
      const auto options = args.as_value();
      const std::map<std::string, Value> sorted_options(options.items().begin(), options.items().end());
      for (const auto& kv : sorted_options)
        if (!volatile_keys.count(kv.first)) identity["options"][kv.first] = kv.second;
      tiled.fingerprint = sha256_bytes(identity.to_json());
      auto merged = rapidglm::cli::sceptre_tiled(tiled, design, responses, assignments, guides, pairs, {}, o);
      if (!merged) fail("RapidGLM checkpoint run did not produce a merged result");
      auto& t = rec.results()["checkpoint"];
      t["directory"] = checkpoint; t["fingerprint"] = tiled.fingerprint;
      t["tiles"] = static_cast<uint64_t>(tiled.tiles); t["computed"] = static_cast<uint64_t>(tiled.computed);
      t["reused"] = static_cast<uint64_t>(tiled.tiles - tiled.computed);
      t["tile_targets"] = static_cast<uint64_t>(tiled.tile_targets);
      t["tile_responses"] = static_cast<uint64_t>(tiled.tile_responses);
      return std::move(*merged);
    };
    const bool count_matrix = fit.family == rapidglm::Family::negative_binomial || fit.family == rapidglm::Family::poisson;
    p["response_storage"] = count_matrix ? "CountMatrix" : "SparseCSC";
    auto result = count_matrix ? run(rapidglm::CountMatrix::from(counts)) : run(counts);
    rec.results()["retained_cells_after_assignment_qc"] = static_cast<int64_t>(result.retained_cells);
    rec.results()["samplers_cached"] = static_cast<uint64_t>(result.samplers_cached);
    rec.results()["samplers_rebuilt"] = static_cast<uint64_t>(result.samplers_rebuilt);
    rec.results()["null_fits"] = static_cast<uint64_t>(result.null_fits);
    for (size_t k = 0; k < 3; ++k) {
      rec.results()["pairs_passing_pair_qc"][kind_names[k]] = static_cast<uint64_t>(result.pairs_passing_qc[k]);
      rec.results()["family_size"][kind_names[k]] = static_cast<uint64_t>(result.family_size[k]);
    }
    if (!published) append_rows(result);
  }
  // A pair whose feature is not in the object: in the listed family with p = 1, outside the
  // tested one. Adjusted p-values are the library's alone.
  for (auto& r : missing_rows) {
    r.q = adjustment == "listed" ? 1 : missing;
    if (o.integration == rapidglm::Integration::singleton) {
      for (const auto& g : guides) if (g.target == r.target) { auto rr = r; rr.guide = g.id; rows.push_back(std::move(rr)); }
    } else { r.guide = integration; rows.push_back(std::move(r)); }
  }
  for (size_t k = 0; k < 3; ++k) rec.results()["pairs_requested"][kind_names[k]] = static_cast<uint64_t>(requested[k]);
  if (!listed_request) {
    int64_t few_treatment = 0, few_control = 0;
    tally = "target\tkind\trequested\tpassing\tfew_treatment\tfew_control\n";
    for (const auto& t : counted) {
      tally += t.target + '\t' + kind_names[static_cast<size_t>(t.kind)] + '\t' + std::to_string(t.requested) + '\t' +
               std::to_string(t.passing) + '\t' + std::to_string(t.few_treatment) + '\t' + std::to_string(t.few_control) + '\n';
      few_treatment += static_cast<int64_t>(t.few_treatment); few_control += static_cast<int64_t>(t.few_control);
    }
    auto& r = rec.results();
    r["features_requested"] = static_cast<uint64_t>(grid.responses.size());
    r["pairs_left_out"] = static_cast<uint64_t>(left_out.size());
    r["pairs_failed_pair_qc_by_reason"]["few_treatment"] = few_treatment;
    r["pairs_failed_pair_qc_by_reason"]["few_control"] = few_control;
  }
  return rows;
}
}  // namespace
#endif

int run_differential(const Args& args) {
  // SnapATAC2's tl.diff_test is a path of its own (differential_snapatac2.cpp) and needs no RapidGLM.
  if (args.get("method", "") == "snapatac2-lr") return run_differential_snapatac2(args);
#ifndef MSA_WITH_RAPIDGLM
  fail("RapidGLM is disabled; rebuild with -DMSA_WITH_RAPIDGLM=ON at the manifest pin");
#else
  const std::string input = args.require("input"), out_dir = args.require("out-dir");
  const std::string method = args.require("method"), modality = args.require("modality"), layer = args.get("layer", "counts");
  const bool normalisr = method == "normalisr";
  const bool association = normalisr || method == "sceptre";
  if (normalisr) {
    if (modality != "rna" || args.require("moi") != "high" || layer != "counts")
      fail("Normalisr requires high MOI and the RNA counts layer");
    if (args.has("features")) fail("Normalisr normalizes the full RNA matrix; select tests with --pairs");
    for (const auto* name : {"family", "offset-column", "log-depth", "association-compat"})
      if (args.has(name)) fail(std::string("Normalisr does not accept --") + name);
  }
  if (method != "regression" && method != "da-lr" && method != "pseudobulk-nb" && !association) fail("invalid differential method");
  const std::string id = args.get("test-id", method);
  if (id.empty() || id.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.-") != std::string::npos)
    fail("test ID must contain only letters, numbers, _, . or -");
  if (file_exists(join_path(out_dir, "analysis.h5mu")) || file_exists(join_path(out_dir, "run_record.json")))
    fail("differential output already exists; use a fresh directory");
  const bool write_object = args.get_bool("write-object", true);
  const int threads = static_cast<int>(args.get_int("threads", 8));
  if (threads < 1) fail("threads must be positive");
  const uint64_t seed = static_cast<uint64_t>(args.get_int("seed", 0));
  set_num_threads(threads);
  if (openblas_get_parallel() == 0) fail("RapidGLM requires a thread-safe OpenBLAS build");
  openblas_set_num_threads(1);
  RunRecord rec;
  rec.params()["command_line_options"] = args.as_value();
  auto& p = rec.params()["resolved"];
  p["method"] = method; p["modality"] = modality; p["layer"] = layer; p["seed"] = seed; p["threads"] = threads;
  p["contract"] = normalisr ? "Normalisr 1.0.0 RNA DE" : "RAPIDGLM_CONTRACT_20260927 revision 2";
  p["rapidglm_tag"] = rapidglm_tag(); p["rapidglm_revision"] = MSA_RAPIDGLM_REVISION;
  p["rapidglm_lapack_solves"] = false;
  p["blas"] = std::string(openblas_get_config()); p["blas_internal_threads"] = 1;
  rec.begin_stage("load_inputs");
  rec.add_input("analysis_input", input, true);
  MuData m;
  if (ends_with(input, ".h5mu")) m = read_h5mu(input);
  else { auto a = read_h5ad(input); m.obs = a.obs; m.mods.emplace_back(modality, std::move(a)); }
  auto* response = find_named(m.mods, modality);
  if (!response) fail("response modality not found: " + modality);
  unique_ids(response->obs.index, "response cells"); unique_ids(response->var.index, "response features");
  if (m.obs.index != response->obs.index) fail("global obs and response cell IDs/order differ");
  Frame obs = response->obs;
  for (const auto& c : m.obs.columns) obs.add(c);
  if (const auto* prior = m.uns.find("analysis"))
    if (const auto* diff = prior->find("differential"))
      if (diff->find(id)) fail("test ID already present in input: " + id);
  const CsrMatrix& raw = response_matrix(*response, layer);
  auto depth = row_sums(raw);
  auto feature_names = response->var.index;
  std::map<std::string, std::string> symbols;
  const auto feature_key = args.get("feature-key", "index");
  if (feature_key != "index") {
    if (!association || modality != "rna" || feature_key != "gene_ids" || !args.has("pairs"))
      fail("--feature-key gene_ids needs an RNA association pair list");
    feature_names = labels(response->var, "gene_ids");
    unique_ids(feature_names, "gene_ids");
    const auto* col = response->var.find("gene_symbols");
    const auto names = col ? col->labels() : response->var.index;
    for (size_t j = 0; j < names.size(); ++j) symbols.emplace(feature_names[j], names[j]);
  }
  const auto requested = args.get_list("features");
  CsrMatrix counts;
  if (requested.empty()) counts = raw;
  else {
    std::map<std::string, int64_t> ids;
    for (size_t j = 0; j < feature_names.size(); ++j) ids[feature_names[j]] = static_cast<int64_t>(j);
    std::vector<int64_t> cols;
    unique_ids(requested, "requested features");
    for (const auto& name : requested) {
      if (!ids.count(name)) fail("requested feature missing: " + name + "; missing SCEPTRE targets belong in --pairs");
      cols.push_back(ids[name]);
    }
    counts = select_cols(raw, cols); feature_names = requested;
  }
  std::vector<double> group;
  std::vector<int64_t> selected;
  if (!association) {
    const auto key = args.require("group-column"), treat = args.require("treatment"), control = args.require("control");
    if (treat == control) fail("treatment and control must differ");
    auto lab = labels(obs, key);
    for (size_t i = 0; i < lab.size(); ++i) if (lab[i] == treat || lab[i] == control) {
      selected.push_back(static_cast<int64_t>(i)); group.push_back(lab[i] == treat);
    }
    if (group.empty() || *std::min_element(group.begin(), group.end()) == *std::max_element(group.begin(), group.end()))
      fail("both comparison groups must have cells");
    rec.results()["cells_excluded_other_groups"] = static_cast<int64_t>(obs.rows() - selected.size());
    obs = subset_frame(obs, selected); counts = select_rows(counts, selected);
    std::vector<double> d; for (auto i : selected) d.push_back(depth[i]); depth = std::move(d);
    p["group_column"] = key; p["treatment"] = treat; p["control"] = control;
  }
  rapidglm::FitOptions fit;
  const std::string family = args.get("family", method == "da-lr" ? "binomial" : "nb");
  fit.family = family_from(family);
  if ((method == "da-lr" && family != "binomial") || (method == "pseudobulk-nb" && family != "nb"))
    fail("family conflicts with the selected differential method");
  if (fit.family != rapidglm::Family::gaussian)
    for (float x : counts.data) if (x < 0 || std::floor(x) != x || x >= 16777216.0f)
      fail("count-family input must contain exact nonnegative integer counts below 2^24");
  bool log_depth = args.get_bool("log-depth", method == "da-lr" || method == "sceptre");
  if (method == "da-lr" && !log_depth) fail("DA requires the log-depth covariate");
  if (method == "pseudobulk-nb" && log_depth) fail("pseudobulk uses a library-size offset, not a log-depth covariate");
  std::vector<std::string> design_names;
  auto factor_covariates = args.get_list("factor-covariates");
  // SCEPTRE's default formula sums the covariates, batch among them. The batch of a pooled object
  // is its capture; a --factor-covariates list replaces this choice.
  if ((normalisr || (method == "sceptre" && args.get("association-compat", "none") == "sceptre")) && !args.has("factor-covariates") &&
      obs.find("capture")) {
    const auto captures = labels(obs, "capture");
    if (std::set<std::string>(captures.begin(), captures.end()).size() > 1) {
      factor_covariates.push_back("capture");
      p["batch_covariate"] = "capture";
    }
  }
  auto x = make_design(obs, args, factor_covariates, depth, log_depth, p, design_names);
  if (method == "sceptre") {
    const auto association_compat = args.get("association-compat", "none");
    if (association_compat != "none" && association_compat != "sceptre")
      fail("--association-compat must be none or sceptre");
    const bool sceptre_set = association_compat == "sceptre";
    // A column that is constant, or another column of the design plus a constant (the intercept
    // covers the first case), says nothing more and would make the design singular.
    std::vector<std::string> left_out;
    auto add_column = [&](const std::string& name, const std::vector<double>& column) {
      for (size_t j = 0; j < x.cols; ++j) {
        const double shift = column[0] - x(0, j);
        bool same = true;
        for (size_t i = 1; i < x.rows && same; ++i) same = std::abs(column[i] - x(i, j) - shift) <= 1e-9;
        if (same) {
          left_out.push_back(name);
          return;
        }
      }
      x = rapidglm::append_column(x, column);
      design_names.push_back(name);
    };
    if (args.get_bool("log-detected", sceptre_set)) {
      add_column("log_detected", log_detected(raw));
      p["log_detected"] = "natural log(max(features with a nonzero count in the full assay, 1))";
    }
    if (args.get_bool("log-guide-counts", sceptre_set && args.get("moi", "") == "high")) {
      const auto* guide = find_named(m.mods, args.get("guide-mod", "guide"));
      if (!guide) fail("guide modality not found");
      if (guide->obs.index != response->obs.index) fail("guide and response cell IDs/order differ");
      const CsrMatrix& guide_counts = guide->counts();
      if (std::none_of(guide_counts.data.begin(), guide_counts.data.end(), [](float v) { return v != 0; }))
        fail("--log-guide-counts needs guide counts: the guide modality's count matrix is all zero");
      auto guide_depth = row_sums(guide_counts);
      for (auto& v : guide_depth) v = std::log(std::max(v, 1.0));
      add_column("log_guide_detected", log_detected(guide_counts));
      add_column("log_guide_depth", guide_depth);
      p["log_guide_counts"] = "natural log(max(guides with a nonzero count, 1)) and log(max(guide UMIs, 1))";
    }
    if (!left_out.empty()) p["design_columns_left_out"] = left_out;
    unique_ids(design_names, "design columns");
  }
  if (args.has("offset-column")) {
    if (method == "pseudobulk-nb") fail("pseudobulk computes unit library-size offsets; cell offsets are not accepted");
    fit.offset = numeric(obs, args.get("offset-column", ""));
  }
  auto csc = to_csc(counts);
  if (normalisr) {
    p["family"] = "gaussian";
    p["solver"] = "RapidOLS";
    p["test"] = "two-sided analytic partial correlation";
  } else {
    p["family"] = family; p["dispersion"] = "ml"; p["theta_initial"] = fit.theta;
    p["theta_min"] = fit.theta_min; p["theta_max"] = fit.theta_max; p["tolerance"] = fit.tolerance;
    p["ridge"] = fit.ridge; p["rank_tolerance"] = fit.rank_tolerance;
    p["max_iterations"] = static_cast<int64_t>(fit.max_iterations);
    p["max_dispersion_iterations"] = static_cast<int64_t>(fit.max_dispersion_iterations);
    p["robust"] = fit.robust; p["nb_warm_start"] = fit.nb_warm_start;
    p["solver"] = "automatic"; p["alias_tolerance"] = fit.alias_tolerance;
    p["singular_ok"] = fit.singular_ok; p["cox_reid"] = fit.cox_reid;
    p["retain_observations"] = fit.retain_observations;
    p["start"] = fit.start; p["weights"] = fit.weights;
  }
  p["feature_universe"] = feature_names;
  rec.end_stage();
  rec.begin_stage("differential_" + method);
  std::vector<Row> rows;
  std::string tally;
  const auto table_path = join_path(out_dir, "tables/" + id + ".tsv");
  auto make_table = [&](const std::vector<Row>& data) {
    Frame table = rows_to_frame(data, association);
    std::vector<std::string> display, group_label;
    for (const auto& r : data) {
      display.push_back(symbols.empty() ? r.feature : symbols.at(r.feature));
      group_label.push_back(association ? r.target : args.get("treatment", ""));
    }
    table.add_str("feature_name", std::move(display));
    table.add_str("group", std::move(group_label));
    return table;
  };
  std::optional<Frame> published_table;
  if (association) {
    AnnData view; view.obs = obs; view.var.index = feature_names;
    rows = guide_tests(m, view, csc, x, fit, args, rec, threads, seed, tally, [&](const auto& discovery) {
      const auto unused = args.unused();
      if (!unused.empty()) fail("unmapped/unused differential option: --" + unused.front());
      published_table = make_table(discovery);
      write_results(*published_table, table_path);
    });
  } else {
    if (method == "pseudobulk-nb") {
      const auto key = args.require("replicate-column");
      auto replicates = labels(obs, key);
      std::map<std::pair<std::string, int>, size_t> units;
      std::vector<size_t> unit(obs.rows());
      std::set<std::string> reps[2];
      for (size_t i = 0; i < obs.rows(); ++i) {
        int g = static_cast<int>(group[i]); reps[g].insert(replicates[i]);
        unit[i] = units.emplace(std::make_pair(replicates[i], g), units.size()).first->second;
      }
      if (reps[0].size() < 2 || reps[1].size() < 2) fail("pseudobulk needs at least two biological replicates per group");
      auto aggregated = rapidglm::aggregate_pseudobulk(csc, unit, units.size());
      Matrix ux(units.size(), x.cols);
      std::vector<double> ug(units.size()), totals(units.size());
      std::vector<bool> seen(units.size(), false);
      for (size_t i = 0; i < obs.rows(); ++i) {
        size_t u = unit[i]; totals[u] += depth[i]; ug[u] = group[i];
        for (size_t j = 0; j < x.cols; ++j) {
          if (seen[u] && ux(u, j) != x(i, j)) fail("covariates must be constant within a pseudobulk unit");
          ux(u, j) = x(i, j);
        }
        seen[u] = true;
      }
      fit.offset = totals;
      for (double& t : fit.offset) { if (t <= 0) fail("zero-depth pseudobulk unit"); t = std::log(t); }
      p["pseudobulk"]["replicate_column"] = key;
      p["pseudobulk"]["unit_of_cell"] = std::vector<int64_t>(unit.begin(), unit.end());
      p["pseudobulk"]["cell_ids"] = obs.index;
      std::vector<std::string> unit_names(units.size());
      for (const auto& kv : units) unit_names[kv.second] = kv.first.first + ":" + std::to_string(kv.first.second);
      p["pseudobulk"]["unit_names"] = unit_names;
      p["pseudobulk"]["library_totals"] = totals;
      p["pseudobulk"]["offset_method"] = "natural log of full-assay raw unit totals";
      x = std::move(ux); group = std::move(ug); csc = std::move(aggregated);
    }
    std::vector<rapidglm::FeatureTest> results;
    size_t coefficient;
    const auto test = args.get("test", method == "da-lr" ? "lr" : "wald");
    if (test != "lr" && test != "wald") fail("--test must be wald or lr");
    if (method == "da-lr") {
      if (test != "lr") fail("DA uses the LR test");
      coefficient = x.cols;
      results = glm::da_tests(x, csc, group, fit, threads);
      p["model"] = "group ~ nuisance design + raw peak count";
      p["null_fit_diagnostics"] = "not exposed by differential_accessibility; invalid LR retained";
      p["separated_peaks"] = "count > 0 in one arm only: LR from the limiting likelihood (the reduced model on "
                             "cells with a zero count; 0 when those are one class), fit_status separation_limit, "
                             "valid, coefficient and SE missing; chi-square calibration not asserted";
    } else {
      x = rapidglm::append_column(x, group); coefficient = x.cols - 1;
      design_names.push_back("treatment");
      results = rapidglm::regression_tests(x, csc, fit, coefficient, test == "lr", threads);
      p["model"] = "feature response ~ nuisance design + treatment";
      if (test == "lr") p["null_fit_diagnostics"] = "not exposed by regression_tests; invalid LR retained";
    }
    p["test"] = test; p["tested_coefficient"] = static_cast<int64_t>(coefficient);
    for (size_t j = 0; j < results.size(); ++j) rows.push_back(regression_row(results[j], feature_names[j], coefficient));
    if (method == "da-lr") {
      int64_t limit = 0;  // tested through the limiting likelihood
      std::map<std::string, int64_t> bad;
      for (size_t j = 0; j < results.size(); ++j) {
        rows[j].status = glm::da_status(results[j]);
        if (glm::da_limit(results[j])) { ++limit; rows[j].diagnostics = "limiting_fit"; }
        if (!rows[j].valid) ++bad[rows[j].status];
      }
      rec.results()["n_separation_limit_tests"] = limit;
      auto& by_status = rec.results()["invalid_tests_by_status"] = Value::dict();
      for (const auto& kv : bad) by_status[kv.first] = kv.second;
    }
  }
  p["design_columns"] = design_names; p["offset"] = fit.offset;
  p["design_rows"] = static_cast<int64_t>(x.rows); p["design_values_row_major"] = x.values;
  p["cell_ids"] = obs.index;
  auto unused = args.unused();
  if (!unused.empty()) fail("unmapped/unused differential option: --" + unused.front());
  rec.end_stage();
  const bool saved = published_table.has_value();
  Frame table = saved ? std::move(*published_table) : make_table(rows);
  rec.results()["n_tests"] = static_cast<int64_t>(rows.size());
  int64_t invalid = 0;
  for (const auto& r : rows) invalid += !r.valid && r.status != "not_promoted";
  rec.results()["n_invalid_tests_retained"] = invalid;
  rec.results()["object_written"] = write_object;
  if (write_object) {
    Value output = Value::dict();
    output["table"] = table_value(table); output["record"] = rec.to_value();
    m.uns["analysis"]["differential"][id] = std::move(output);
  }
  make_dirs(out_dir); make_dirs(join_path(out_dir, "tables"));
  rec.begin_stage("write_outputs");
  if (!saved) write_results(table, table_path);
  if (!tally.empty()) {
    const std::string path = join_path(out_dir, "tables/" + id + ".tally.tsv");
    std::ofstream out(path);
    out << tally;
    out.close();
    if (!out) fail("cannot write the tally of untested pairs: " + path);
  }
  if (write_object) write_h5mu(join_path(out_dir, "analysis.h5mu"), m);
  rec.end_stage();
  rec.write_json(join_path(out_dir, "run_record.json"));
  return 0;
#endif
}
}  // namespace msa
