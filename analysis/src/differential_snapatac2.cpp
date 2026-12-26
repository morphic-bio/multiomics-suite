// The differential command's method snapatac2-lr: SnapATAC2 2.8.0's
//
//   snap.tl.diff_test(data, cell_group1, cell_group2, features=None, covariates=None,
//                     direction="both", min_log_fc=0.25, min_pct=0.05)
//
// on a count matrix of the analysis object (the peak matrix), with the cells of --treatment as
// group 1 and those of --control as group 2. The feature filter, the two logistic fits of a
// feature and the P values are the routine of msa/snapatac2_markers.hpp, written from the public
// sources of SnapATAC2 2.8.0 (MIT), scikit-learn and scipy (BSD-3-Clause); this file reads the
// inputs, calls it and writes the table.
#include "msa/differential_snapatac2.hpp"

#include <cmath>
#include <fstream>
#include <map>
#include <set>

#include "msa/analysis_stage.hpp"
#include "msa/common.hpp"
#include "msa/embedded_data.hpp"
#include "msa/h5io.hpp"
#include "msa/record.hpp"
#include "msa/snapatac2_markers.hpp"
#include "msa/textio.hpp"

namespace msa {

std::string differential_snapatac2_usage() {
  return R"(
The two-group test as SnapATAC2 runs it (--method snapatac2-lr; needs no RapidGLM)
  SnapATAC2 2.8.0's tl.diff_test(data, cell_group1, cell_group2, features = None, covariates =
  None, direction = "both", min_log_fc = 0.25, min_pct = 0.05): the cells of --treatment are group
  1 and those of --control group 2 (--group-column). Over all features of the matrix: per group
  the summed counts + 1, per million of their total, and log2 of the ratio, group 1 over group 2.
  A feature is tested when at least --da-min-pct of the cells of either group have a count and
  the absolute log2 ratio is at least --da-min-log-fc. Test: the presence of the feature in a
  cell, two logistic fits as scikit-learn 1.9.1 makes them (no penalty, lbfgs, 1,000 iterations
  at most), the reduced one on log1p(the cell's total count over all features), the full one on
  that and the group; P from twice the difference of the log-likelihoods (chi-square, 1 degree
  of freedom); Benjamini-Hochberg over the tested features; rows by adjusted P value.
  --input PATH --out-dir DIR --modality NAME [atac] --layer counts|X [counts]
  --group-column NAME --treatment LABEL --control LABEL   obs column of the modality or of the object
  --features LIST | --features-file FILE   the features to test (diff_test's features; all
                              features otherwise); the totals stay those of all features
  --da-min-log-fc X [0.25]  --da-min-pct F [0.05]  --da-direction both|positive|negative [both]
  --test-id ID [snapatac2-lr] --threads N [8] --write-object yes|no [yes]
  Outputs: tables/ID.tsv (feature name, log2(fold_change), p-value, adjusted p-value: SnapATAC2's
  columns), run_record.json and, with --write-object yes, analysis.h5mu with the table in
  uns['analysis']['differential'][ID]. The method reads no seed and no covariates.
)";
}

namespace {
std::string g17(double v) { return format_double(v, 17); }
}  // namespace

int run_differential_snapatac2(const Args& args) {
  const std::string input = args.require("input"), out_dir = args.require("out-dir");
  const std::string method = args.require("method");
  const std::string modality = args.get("modality", "atac"), layer = args.get("layer", "counts");
  const std::string id = args.get("test-id", method);
  if (id.empty() || id.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.-") != std::string::npos)
    fail("test ID must contain only letters, numbers, _, . or -");
  if (file_exists(join_path(out_dir, "analysis.h5mu")) || file_exists(join_path(out_dir, "run_record.json")))
    fail("differential output already exists; use a fresh directory");
  const bool write_object = args.get_bool("write-object", true);
  const int threads = static_cast<int>(args.get_int("threads", 8));
  if (threads < 1) fail("threads must be positive");
  const std::string key = args.require("group-column"), treat = args.require("treatment"), control = args.require("control");
  if (treat == control) fail("treatment and control must differ");
  snapatac2::DiffTestOptions o;
  o.min_log_fc = args.get_double("da-min-log-fc", o.min_log_fc);
  o.min_pct = args.get_double("da-min-pct", o.min_pct);
  const std::string direction = args.get("da-direction", "both");
  if (direction != "both" && direction != "positive" && direction != "negative")
    fail("--da-direction must be both, positive or negative");
  o.direction = direction == "both" ? 0 : direction == "positive" ? 1 : -1;
  if (!std::isfinite(o.min_log_fc) || o.min_log_fc < 0) fail("--da-min-log-fc must be 0 or above");
  if (!std::isfinite(o.min_pct) || o.min_pct < 0 || o.min_pct > 1) fail("--da-min-pct must be between 0 and 1");
  std::vector<std::string> requested = args.get_list("features");
  const std::string features_file = args.get("features-file", "");
  if (!requested.empty() && !features_file.empty()) fail("give --features or --features-file, not both");
  const bool seed_given = args.has("seed");
  (void)args.get("seed", "");
  {
    const auto unused = args.unused();
    if (!unused.empty())
      fail("unmapped/unused differential option: --" + unused.front() + " (--method snapatac2-lr reads --group-column, "
           "--treatment, --control, --features or --features-file, --da-min-log-fc, --da-min-pct, --da-direction, --modality, "
           "--layer, --test-id, --threads and --write-object; tl.diff_test's covariates are not implemented, in the package "
           "either)");
  }
  set_num_threads(threads);
  RunRecord rec;
  rec.params()["command_line_options"] = args.as_value();
  Value& p = rec.params()["resolved"];
  p["method"] = method;
  p["modality"] = modality;
  p["layer"] = layer;
  p["threads"] = threads;
  p["group_column"] = key;
  p["treatment"] = treat;
  p["control"] = control;
  p["da_min_log_fc"] = o.min_log_fc;
  p["da_min_pct"] = o.min_pct;
  p["da_direction"] = direction;
  p["seed"] = seed_given ? "given; the method reads no seed" : "none: the method reads no seed";
  p["call"] = "SnapATAC2 2.8.0 tl.diff_test(data, cell_group1 = the cells of --treatment, cell_group2 = the cells of --control, "
              "features, covariates = None, direction, min_log_fc, min_pct), whose fits are scikit-learn 1.9.1's "
              "LogisticRegression(penalty = None, solver = \"lbfgs\", max_iter = 1000)";
  p["not_reproduced"] = std::vector<std::string>{
      "the last digits of the P values: scikit-learn stops each fit at a tolerance (the largest gradient component of the mean loss at most 1e-4), so the log-likelihood depends on the path of scipy's L-BFGS-B iteration, which this command follows with sums in the order of the samples where scikit-learn takes them from the BLAS; SnapATAC2's own P values move in the same way with the BLAS kernel (to about 5e-8, relative)",
      "the order of rows with equal adjusted P values: the function's sort does not keep the order of equal keys; here such rows stay in the order of the features",
      "chi2.sf of scipy is replaced by the C library's erfc",
      "covariates are not implemented (the package raises for them as well)"};

  rec.begin_stage("load_inputs");
  rec.add_input("analysis_input", input, true);
  MuData m;
  if (ends_with(input, ".h5mu")) m = read_h5mu(input);
  else {
    auto a = read_h5ad(input);
    m.obs = a.obs;
    m.mods.emplace_back(modality, std::move(a));
  }
  auto* response = find_named(m.mods, modality);
  if (!response) fail("response modality not found: " + modality);
  if (m.obs.index != response->obs.index) fail("global obs and response cell IDs/order differ");
  if (const auto* prior = m.uns.find("analysis"))
    if (const auto* diff = prior->find("differential"))
      if (diff->find(id)) fail("test ID already present in input: " + id);
  const CsrMatrix& x = stage_layer(*response, layer);
  for (float v : x.data)
    if (!std::isfinite(v) || v < 0) fail("counts must be finite and nonnegative");
  const Column* column = response->obs.find(key);
  if (!column) column = m.obs.find(key);
  if (!column) fail("missing obs column: " + key);
  const std::vector<std::string> labels = column->labels();
  std::vector<int64_t> group1, group2;
  for (size_t i = 0; i < labels.size(); ++i) {
    if (labels[i] == treat) group1.push_back(static_cast<int64_t>(i));
    else if (labels[i] == control) group2.push_back(static_cast<int64_t>(i));
  }
  if (group1.empty() || group2.empty()) fail("both comparison groups must have cells");
  const std::vector<std::string>& feature_names = response->var.index;
  std::vector<int64_t> features;
  if (!features_file.empty()) {
    rec.add_input("features_file", features_file, true);
    requested = read_barcode_list(features_file);
    if (requested.empty()) fail("--features-file names no feature: " + features_file);
  }
  if (!requested.empty()) {
    std::map<std::string, int64_t> ids;
    for (size_t j = 0; j < feature_names.size(); ++j) ids[feature_names[j]] = static_cast<int64_t>(j);
    std::set<int64_t> seen;
    for (const std::string& name : requested) {
      const auto it = ids.find(name);
      if (it == ids.end()) fail("requested feature missing: " + name);
      if (!seen.insert(it->second).second) fail("requested feature given twice: " + name);
    }
    // in the order of the matrix, as a selection of its columns
    features.assign(seen.begin(), seen.end());
  }
  rec.results()["cells_group1"] = static_cast<int64_t>(group1.size());
  rec.results()["cells_group2"] = static_cast<int64_t>(group2.size());
  rec.results()["cells_excluded_other_groups"] = static_cast<int64_t>(labels.size() - group1.size() - group2.size());
  rec.results()["features_of_the_matrix"] = x.n_cols;
  rec.end_stage();

  rec.begin_stage("diff_test");
  const snapatac2::DiffTest d = snapatac2::diff_test(x, group1, group2, features, o, threads);
  rec.end_stage();
  const std::vector<int64_t> order = d.order_by_adjusted_p();
  int64_t below = 0, not_converged = 0;
  for (size_t i = 0; i < d.feature.size(); ++i) {
    below += d.adjusted_p_value[i] < 0.01;
    not_converged += d.iterations_reduced[i] >= o.max_iter || d.iterations_full[i] >= o.max_iter;
  }
  rec.results()["features_given"] = d.features_given;
  rec.results()["features_passing_min_pct"] = d.features_passing_min_pct;
  rec.results()["n_tests"] = static_cast<int64_t>(d.feature.size());
  rec.results()["adjusted_p_below_0.01"] = below;
  rec.results()["fits_at_the_iteration_limit"] = not_converged;
  rec.results()["object_written"] = write_object;

  make_dirs(out_dir);
  make_dirs(join_path(out_dir, "tables"));
  rec.begin_stage("write_outputs");
  {
    const std::string path = join_path(out_dir, "tables/" + id + ".tsv");
    std::ofstream out(path);
    if (!out) fail("cannot write differential table: " + path);
    out << "feature name\tlog2(fold_change)\tp-value\tadjusted p-value\n";
    for (int64_t i : order)
      out << feature_names[static_cast<size_t>(d.feature[static_cast<size_t>(i)])] << '\t' << g17(d.log2_fold_change[static_cast<size_t>(i)])
          << '\t' << g17(d.p_value[static_cast<size_t>(i)]) << '\t' << g17(d.adjusted_p_value[static_cast<size_t>(i)]) << '\n';
    out.close();
    if (!out) fail("failed while writing differential table: " + path);
  }
  if (write_object) {
    std::vector<std::string> names;
    std::vector<double> fc, pv, padj;
    for (int64_t i : order) {
      names.push_back(feature_names[static_cast<size_t>(d.feature[static_cast<size_t>(i)])]);
      fc.push_back(d.log2_fold_change[static_cast<size_t>(i)]);
      pv.push_back(d.p_value[static_cast<size_t>(i)]);
      padj.push_back(d.adjusted_p_value[static_cast<size_t>(i)]);
    }
    Value table = Value::dict();
    table["feature name"] = names;
    table["log2(fold_change)"] = fc;
    table["p-value"] = pv;
    table["adjusted p-value"] = padj;
    Value output = Value::dict();
    output["table"] = table;
    output["record"] = rec.to_value();
    m.uns["analysis"]["differential"][id] = std::move(output);
    write_h5mu(join_path(out_dir, "analysis.h5mu"), m);
  }
  rec.end_stage();
  rec.write_json(join_path(out_dir, "run_record.json"));
  return 0;
}

}  // namespace msa
