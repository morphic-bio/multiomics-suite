#include "mrun/count.hpp"

#include "count_internal.hpp"

#include <boost/property_tree/json_parser.hpp>
#include <unistd.h>

#include <algorithm>
#include <fstream>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>

#include "build_identity.h"
#include "numeric_environment.h"
#include "mrun/experiment.hpp"
#include "mrun/json.hpp"
#include "mrun/plan.hpp"
#include "mrun/reference.hpp"
#include "mrun/runner.hpp"
#include "mrun/util.hpp"

namespace mrun {

namespace detail {

std::string count_usage() {
  return "usage: multiomics count --experiment EXPERIMENT.csv --out-dir DIR\n"
         "                        [--reference REFERENCE.json] [--threads N]\n"
         "                        [--stop-after processing|package|analysis] [--resume] [--dry-run]\n"
         "                        [--verify-reference quick|full]\n"
         "                        [--capture ID] [--captures-from DIR] [--capture-run ID=DIR ...]\n"
         "\n"
         "Runs processing (STAR Suite with the ATAC host), the ATAC fragments file, packaging and analysis\n"
         "as child stages of this executable and records them in DIR/multiomics_run.json. --dry-run checks\n"
         "the inputs, renders every stage's command line into DIR/rendered/ and exits. --resume continues a\n"
         "run in DIR with the same executable, experiment file and reference: complete stages whose records\n"
         "still match are kept, and the first incomplete stage and all later ones run again. --reference\n"
         "overrides [run] reference; --threads overrides [run] threads (default: the CPUs available).\n"
         "[analysis] atac_markers,lr|wilcoxon|none selects peak markers (default lr).\n"
         "[analysis] regulatory_links,yes|no enables peak-gene links (default no).\n"
         "regulatory_marker_missing,complete|finite and regulatory_marker_min_cells,N select motif\n"
         "marker handling (defaults complete and 3). These apply to the regulatory stage.\n"
         "[analysis] report,yes|no writes the report pages as the last stage (default yes);\n"
         "DIR/outs/report links to them.\n"
         "\n"
         "A screen file (an experiment file whose [libraries] has a capture column) lists every capture of\n"
         "a screen. count then runs each capture through packaging in DIR/captures/<capture>/, and one\n"
         "pooled analysis over all of them in DIR/analysis/. --resume keeps finished captures, reruns a\n"
         "failed one, and reruns the pooled stages when any capture's outputs changed.\n"
         "  --capture ID          run one capture of a screen file alone, as a single-capture run in DIR\n"
         "  --captures-from DIR   the pooled command: take every capture's finished run from DIR/<capture>\n"
         "                        and run only the pooled stages\n"
         "  --capture-run ID=DIR  the pooled command: the run directory of one capture\n";
}

namespace {

CountArgs parse_count_args(int argc, char** argv) {
  CountArgs args;
  for (int i = 0; i < argc; ++i) args.argv.push_back(argv[i]);
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto value = [&]() -> std::string {
      if (i + 1 >= argc) usage_error(arg + " needs a value\n" + count_usage());
      return argv[++i];
    };
    if (arg == "--experiment") args.options.experiment_path = value();
    else if (arg == "--out-dir") args.options.out_dir = value();
    else if (arg == "--reference") args.options.reference_path = value();
    else if (arg == "--threads") {
      const std::string text = value();
      size_t end = 0;
      int n = 0;
      try {
        n = std::stoi(text, &end);
      } catch (...) {
        end = std::string::npos;
      }
      if (end != text.size() || n < 1) usage_error("--threads must be a positive integer");
      args.options.threads = n;
    } else if (arg == "--stop-after") {
      args.stop_after = value();
      if (args.stop_after != "processing" && args.stop_after != "package" && args.stop_after != "analysis")
        usage_error("--stop-after must be processing, package or analysis");
    } else if (arg == "--resume") args.options.resume = true;
    else if (arg == "--dry-run") args.dry_run = true;
    else if (arg == "--verify-reference") {
      const std::string mode = value();
      if (mode != "quick" && mode != "full") usage_error("--verify-reference must be quick or full");
      args.options.verify_reference_full = mode == "full";
    } else if (arg == "--capture") {
      args.capture = value();
    } else if (arg == "--captures-from") {
      args.captures_from = value();
    } else if (arg == "--capture-run") {
      const std::string text = value();
      const size_t eq = text.find('=');
      if (eq == std::string::npos || eq == 0 || eq + 1 == text.size()) usage_error("--capture-run is ID=DIR");
      for (const auto& given : args.capture_runs)
        if (given.first == text.substr(0, eq)) usage_error("--capture-run given twice for " + given.first);
      args.capture_runs.emplace_back(text.substr(0, eq), text.substr(eq + 1));
    } else usage_error("unknown argument " + arg + "\n" + count_usage());
  }
  if (args.options.experiment_path.empty() || args.options.out_dir.empty())
    usage_error("--experiment and --out-dir are required\n" + count_usage());
  if (!args.capture.empty() && args.adopts())
    usage_error("--capture runs one capture; --captures-from and --capture-run pool finished ones");
  return args;
}

}  // namespace

// ---------------------------------------------------------------- stages

std::string output_of(const Plan& plan, const std::string& name) {
  for (const auto& kv : plan.outputs)
    if (kv.first == name) return kv.second;
  return "";
}

std::vector<Stage> plan_stages(const Plan& plan, const std::string& exe) {
  std::vector<Stage> stages;
  Stage processing;
  processing.name = processing.group = "processing";
  processing.directories = {plan.processing_dir, plan.tmp_dir};
  for (const auto& command : plan.processing) {
    std::vector<std::string> argv = {exe};
    if (command.name != "processing") argv.push_back(command.name);
    argv.insert(argv.end(), command.argv.begin(), command.argv.end());
    processing.commands.push_back({command.name, argv});
  }
  processing.record_path = plan.processing_dir + "/Log.out";
  stages.push_back(processing);

  const auto fragments = plan.values.find("fragments");
  if (fragments != plan.values.end() && fragments->second.front() == "yes") {
    Stage s;
    s.name = "fragments";
    s.group = "processing";
    const std::string dir = plan.out_dir + "/atac";
    s.directories = {dir};
    const std::string out = dir + "/fragments.tsv.gz";
    s.commands.push_back({"atac-fragments",
                          {exe, "atac-fragments", "--sidecar", output_of(plan, "atac_sidecar"), "--barcode-translate",
                           plan.values.at("atac_to_gex").front(), "--barcode-translate-from-first", "--out", out,
                           "--threads", plan.values.at("threads").front()}});
    s.record_path = out + ".tbi";
    stages.push_back(s);
  }

  Stage package;
  package.name = package.group = "package";
  package.directories = {plan.package_dir};
  std::vector<std::string> argv = {exe, "package"};
  argv.insert(argv.end(), plan.package_argv.begin(), plan.package_argv.end());
  package.commands.push_back({"package", argv});
  package.record_path = plan.package_dir + "/packaging_record.json";
  stages.push_back(package);

  for (const auto& stage : analysis_stages(plan, exe)) stages.push_back(stage);
  return stages;
}

std::vector<Stage> analysis_stages(const Plan& plan, const std::string& exe) {
  std::vector<Stage> stages;
  if (plan.pooled_fragments) {
    Stage s;
    s.name = "pooled_fragments";
    s.group = "analysis";
    const std::string dir = plan.analysis_dir + "/pooled_fragments";
    s.directories = {dir};
    std::vector<std::string> argv = {exe, "pool-fragments", "--out", plan.pooled_fragments_path, "--chrom-sizes",
                                     plan.pooled_fragments_chroms, "--threads", plan.values.at("threads").front()};
    for (const auto& input : plan.pooled_fragment_inputs) argv.push_back(input.first + "=" + input.second);
    s.commands.push_back({"pool-fragments", argv});
    s.record_path = dir + "/pool_fragments_record.json";
    stages.push_back(s);
  }
  for (const auto& command : plan.analysis) {
    Stage s;
    s.name = command.name;
    s.group = "analysis";
    const std::string dir = plan.analysis_dir + "/" + command.name.substr(std::string("analysis_").size());
    s.directories = {dir};
    std::vector<std::string> argv = {exe, "analyze"};
    argv.insert(argv.end(), command.argv.begin(), command.argv.end());
    s.commands.push_back({command.name, argv});
    s.record_path = dir + "/run_record.json";
    stages.push_back(s);
  }
  return stages;
}

// ---------------------------------------------------------------- the run record

void Record::save() const { write_file_atomic(path, root.dump()); }

namespace {

Json command_json(const StageCmd& command, const std::string& log) {
  Json j = Json::object();
  j.set("name", command.name);
  j.set("argv", Json(command.argv));
  j.set("log", log);
  j.set("status", "pending");
  return j;
}

}  // namespace

Json stage_json(const Stage& stage, const std::string& logs_dir) {
  Json j = Json::object();
  j.set("name", stage.name);
  j.set("status", "pending");
  j.set("directories", Json(stage.directories));
  Json commands = Json::array();
  for (const auto& c : stage.commands) commands.push(command_json(c, logs_dir + "/" + stage.name + "." + c.name + ".log"));
  j.set("commands", commands);
  j.set("record", Json::object());
  return j;
}

Json environment_json() {
  Json env = Json::object();
  for (const auto& setting : numericEnvironment()) {
    const char* value = std::getenv(setting.first.c_str());
    env.set(setting.first, value ? std::string(value) : setting.second);
  }
  // A kernel the caller chose reaches the stages even where the suite sets none.
  if (const char* kernel = std::getenv("OPENBLAS_CORETYPE")) env.set("OPENBLAS_CORETYPE", std::string(kernel));
  return env;
}

Json executable_json(const Executable& exe) {
  Json executable = Json::object();
  executable.set("path", exe.path);
  executable.set("sha256", exe.sha256);
  executable.set("version", MULTIOMICS_VERSION);
  executable.set("input_digest", MULTIOMICS_INPUT_DIGEST);
  executable.set("components", Json::raw(MULTIOMICS_COMPONENTS_JSON));
  return executable;
}

Json guide_design_json(const Experiment& e) {
  Json guide_design = Json::object();
  if (const auto* path = e.find_design("guide_to_target")) {
    if (!path->empty()) {
      const auto resolved = resolve_against(e.directory, *path);
      guide_design.set("path", resolved);
      guide_design.set("sha256", sha256_file(resolved));
    }
  }
  return guide_design;
}

Json perturbation_design_json(const Plan& plan) {
  if (plan.guide_control.empty()) return Json();
  const bool high = plan.moi == "high";
  Json j = Json::object();
  j.set("design_type", "pooled");
  if (plan.guide_min_umi) {
    j.set("guide_caller", "min-umi");
    j.set("guide_min_umi", plan.guide_min_umi);
  }
  j.set("moi", plan.moi);
  j.set("control_label", plan.guide_control);
  j.set("guides", static_cast<int64_t>(plan.design_guides));
  j.set("targets", static_cast<int64_t>(plan.design_targets));
  j.set("negative_control_targets", static_cast<int64_t>(plan.design_negative_groups));
  j.set("ineligible_guides", static_cast<int64_t>(plan.design_ineligible_guides));
  Json a = Json::object();
  a.set("status", plan.association ? "planned" : "off");
  if (plan.association) {
    a.set("control_group", high ? "complement" : "nt_cells");
    a.set("control_definition",
          high ? "a target's controls are the cells that carry none of its guides; every cell enters with its full guide set"
               : "the controls are the cells that carry a non-targeting guide");
    a.set("resampling_mechanism", high ? "crt" : "permutations");
    a.set("guides_table", plan.association_guides_path);
    a.set("guides_sha256", sha256_bytes(plan.association_guides_text));
    a.set("targets_table", plan.association_targets_path);
    a.set("targets_sha256", sha256_bytes(plan.association_targets_text));
    if (!plan.association_tests.empty()) a.set("families", plan.association_tests);
    if (!plan.guide_sites.empty()) {
      a.set("guide_sites", plan.guide_sites);
      a.set("guide_sites_sha256", sha256_file(plan.guide_sites));
    }
    if (plan.association_tests.empty()) a.set("modalities", plan.association_modalities.empty() ? Json("every modality present of rna, atac, protein")
                                                             : Json(plan.association_modalities));
    a.set("pairs", plan.association_pairs.empty()
                       ? std::string("written by the stage from the targets table and the tested features, under "
                                     "analysis/association/pairs; their SHA-256 values are in the stage's record")
                       : plan.association_pairs);
    a.set("pairs_sha256", plan.association_pairs.empty() ? std::string() : sha256_file(plan.association_pairs));
  } else {
    a.set("reason", plan.analysis.empty() ? "no analysis stages in this run" : "[analysis] association,no");
  }
  j.set("association", a);
  Json m = Json::object();
  m.set("status", plan.mixscape.empty() ? "off" : plan.mixscape);
  m.set("reason", plan.mixscape.empty() ? "no analysis stages in this run" : plan.mixscape_reason);
  j.set("mixscape", m);
  return j;
}

void write_association_tables(const Plan& plan) {
  if (!plan.association) return;
  write_file_atomic(plan.association_guides_path, plan.association_guides_text);
  write_file_atomic(plan.association_targets_path, plan.association_targets_text);
}

Json association_json(const std::string& analysis_dir) {
  const std::string path = analysis_dir + "/association/association_summary.json";
  if (!is_regular_file(path)) return Json();
  const auto text = trim(read_file(path));
  // Expose the three denominators used by the report in count's summary and run record.
  if (read_json_tree(text, path).get_child_optional("families")) {
    Json accounting = Json::object();
    for (const auto& entry : std::map<std::string, std::string>{
           {"called", "cells_before_qc"}, {"after_qc", "cells_before_doublet_removal"}, {"tested", "cells"}}) {
      const auto table = analysis_dir + "/run/tables/" + entry.second + ".tsv";
      if (!is_regular_file(table)) continue;
      std::ifstream input(table);
      std::string line;
      int64_t n = 0;
      std::getline(input, line);
      while (std::getline(input, line)) if (!line.empty()) ++n;
      if (input.bad()) usage_error("cannot read " + table);
      accounting.set(entry.first, n);
    }
    if (text.size() > 2 && text.front() == '{')
      return Json::raw("{\"cell_accounting\":" + trim(accounting.dump()) + "," + text.substr(1));
  }
  return Json::raw(text);
}

std::vector<std::string> perturbation_statements(const Plan& plan) {
  std::vector<std::string> lines;
  if (plan.guide_control.empty()) return lines;
  if (plan.mixscape == "skipped") lines.push_back("Mixscape was skipped (moi,high): " + plan.mixscape_reason);
  // What the association stage could not evaluate, from its summary.
  const std::string summary = plan.analysis_dir + "/association/association_summary.json";
  if (plan.association && is_regular_file(summary)) {
    Tree tree;
    std::istringstream in(read_file(summary));
    try {
      boost::property_tree::read_json(in, tree);
    } catch (const std::exception&) {
    }
    if (const auto warning = tree.get_optional<std::string>("warning")) lines.push_back(*warning);
    std::vector<std::string> tests, targets;
    if (const auto list = tree.get_child_optional("tests_not_evaluable"))
      for (const auto& item : *list) if (!item.second.data().empty()) tests.push_back(item.second.data());
    if (const auto list = tree.get_child_optional("targets_without_a_tested_pair"))
      for (const auto& item : *list) if (!item.second.data().empty()) targets.push_back(item.second.data());
    if (!tests.empty())
      lines.push_back("association tests that tested no pair (NOT EVALUABLE): " + join(tests, ", ") +
                      " (see association.tests in outs/summary.json)");
    if (!targets.empty())
      lines.push_back(std::to_string(targets.size()) + " target(s) have no tested pair: " + join(targets, ", "));
  }
  if (plan.mixscape == "planned" && is_regular_file(plan.analysis_dir + "/perturbation/run_record.json")) {
    const Json tests = perturbation_tests(plan.analysis_dir);
    const Json* status = tests.kind() == Json::Kind::Object ? tests.find("status") : nullptr;
    if (status && status->dump().find("not_evaluable") != std::string::npos)
      lines.push_back("Mixscape is NOT EVALUABLE: it tested no target against the control (see perturbation_tests in "
                      "outs/summary.json)");
  }
  return lines;
}

void require_same_association(const Tree& prior, const Plan& plan) {
  auto require_equal = [](const std::string& what, const std::string& recorded, const std::string& now) {
    if (recorded != now) resume_refused(what, recorded, now);
  };
  const std::string base = "perturbation_design.association.";
  require_equal("association guide table SHA-256", prior.get<std::string>(base + "guides_sha256", ""),
                plan.association ? sha256_bytes(plan.association_guides_text) : "");
  require_equal("association targets table SHA-256", prior.get<std::string>(base + "targets_sha256", ""),
                plan.association ? sha256_bytes(plan.association_targets_text) : "");
  require_equal("guide sites SHA-256", prior.get<std::string>(base + "guide_sites_sha256", ""),
                plan.guide_sites.empty() ? "" : sha256_file(plan.guide_sites));
  require_equal("association pairs file SHA-256", prior.get<std::string>(base + "pairs_sha256", ""),
                plan.association_pairs.empty() ? "" : sha256_file(plan.association_pairs));
  require_equal("declared MOI", prior.get<std::string>("perturbation_design.moi", ""), plan.moi);
}

std::string guide_design_sha256(const Experiment& e) {
  const auto* guide_design = e.find_design("guide_to_target");
  return guide_design && !guide_design->empty() ? sha256_file(resolve_against(e.directory, *guide_design)) : "";
}

namespace {

// "Name |\tvalue" lines of STAR's Log.final.out.
std::vector<std::pair<std::string, std::string>> star_final_log(const std::string& path) {
  std::vector<std::pair<std::string, std::string>> out;
  if (!is_regular_file(path)) return out;
  std::istringstream in(read_file(path));
  std::string line;
  while (std::getline(in, line)) {
    const size_t bar = line.find('|');
    if (bar == std::string::npos) continue;
    out.emplace_back(trim(line.substr(0, bar)), trim(line.substr(bar + 1)));
  }
  return out;
}

// A count at the start of `text`; null when there is none.
Json leading_count(const std::string& text) {
  size_t end = 0;
  while (end < text.size() && end < 18 && text[end] >= '0' && text[end] <= '9') ++end;
  return end ? Json(static_cast<int64_t>(std::stoll(text.substr(0, end)))) : Json();
}

// The count after the last line of `path` that starts with `key`; null without one.
Json last_count(const std::string& path, const std::string& key) {
  Json found;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line))
    if (starts_with(line, key)) found = leading_count(trim(line.substr(key.size())));
  return found;
}

// The read pairs (or table rows) processing took from a library, as the component that read it
// counted them; null when it left no count.
Json library_count(const Plan& plan, const LibraryInput& lib) {
  if (lib.type == kGeneExpression) {
    for (const auto& kv : star_final_log(plan.processing_dir + "/Log.final.out"))
      if (kv.first == "Number of input reads") return leading_count(kv.second);
    return Json();
  }
  if (lib.type == kChromatinAccessibility) {
    // Chromap counts the two ends of a pair.
    const Json ends = last_count(plan.logs_dir + "/processing.processing.log", "Number of reads: ");
    return ends.kind() == Json::Kind::Int ? Json(static_cast<int64_t>(std::stoll(trim(ends.dump())) / 2)) : Json();
  }
  // STAR Suite's output directory of a feature library.
  const std::string out =
      plan.processing_dir + "/cr_assign/" + star_dir_name(lib.feature_type) + "/" + star_dir_name(lib.star_id) + "/";
  if (lib.table) return last_count(out + "table_feature_import.api_run.txt", "table_rows_read=");
  // Guide reads split over three files pass a capture filter first; its own table has the number before it.
  const Json split = last_count(out + "split_read_metrics.tsv", "total_reads\t");
  return split.kind() == Json::Kind::Int ? split : last_count(out + "assignBarcodes.api_run.txt", "stats.total_reads=");
}

// Every input file of the run, by library, and what processing read from it once it is done.
Json libraries_json(const Plan& plan, bool processed) {
  Json list = Json::array();
  for (const auto& lib : plan.libraries) {
    Json j = Json::object();
    j.set("id", lib.id);
    j.set("library_type", lib.type);
    j.set("feature_type", lib.feature_type);
    j.set("sample", lib.sample);
    j.set("source", lib.source);
    j.set(lib.table ? "table_rows" : "read_pairs", processed ? library_count(plan, lib) : Json());
    Json files = Json::array();
    for (const auto& file : lib.files) {
      Json one = Json::object();
      one.set("path", file.path);
      one.set("read", file.read.empty() ? Json() : Json(file.read));
      one.set("bytes", file.bytes);
      files.push(one);
    }
    j.set("files", files);
    list.push(j);
  }
  return list;
}

}  // namespace

Json reference_json(const Reference& r, const ReferenceCheck& reference_check) {
  Json reference = Json::object();
  reference.set("path", r.manifest_path);
  reference.set("sha256", r.sha256);
  reference.set("copy", "reference.json");
  Json check = Json::object();
  check.set("mode", reference_check.mode);
  check.set("ok", reference_check.ok);
  check.set("bytes_hashed", reference_check.bytes_hashed);
  check.set("notes", Json(reference_check.notes));
  reference.set("check", check);
  return reference;
}

namespace {

Json new_record(const CountArgs& args, const Plan& plan, const Experiment& e, const Reference& r, const Executable& exe,
                const std::vector<Stage>& stages) {
  Json root = Json::object();
  root.set("schema", "multiomics-run/1");
  root.set("id", e.run_value("id", ""));
  root.set("status", "pending");
  root.set("created", utc_now_iso());
  root.set("updated", utc_now_iso());
  root.set("executable", executable_json(exe));
  root.set("argv", Json(args.argv));
  char cwd[4096];
  root.set("cwd", getcwd(cwd, sizeof(cwd)) ? std::string(cwd) : std::string());
  root.set("threads", std::stoi(plan.values.at("threads").front()));
  root.set("environment", environment_json());
  Json experiment = Json::object();
  experiment.set("path", e.path);
  experiment.set("sha256", e.sha256);
  experiment.set("copy", "experiment.csv");
  if (!e.capture_id.empty()) {
    // One capture of a screen file: sha256 is of the derived single-capture file (the copy).
    experiment.set("capture", e.capture_id);
    experiment.set("screen_id", e.screen_id);
    experiment.set("source_sha256", e.source_sha256);
  }
  root.set("experiment", experiment);
  root.set("libraries", libraries_json(plan, false));
  root.set("guide_design", guide_design_json(e));
  if (!plan.guide_control.empty()) root.set("perturbation_design", perturbation_design_json(plan));
  root.set("reference", reference_json(r, plan.reference_check));
  Json profile = Json::object();
  profile.set("name", plan.profile->name);
  profile.set("sha256", plan.profile->sha256);
  root.set("profile", profile);
  root.set("processing_options", Json(plan.overrides));
  Json spec = Json::object();
  spec.set("path", plan.analysis_spec.empty() ? Json() : Json(plan.analysis_spec));
  spec.set("sha256", plan.analysis_spec.empty() ? Json() : Json(sha256_file(plan.analysis_spec)));
  root.set("analysis_spec", spec);
  Json analysis = Json::object();
  analysis.set("atac_markers", plan.atac_markers);
  root.set("analysis", analysis);
  root.set("stop_after", args.stop_after.empty() ? Json() : Json(args.stop_after));
  Json list = Json::array();
  for (const auto& stage : stages) list.push(stage_json(stage, plan.logs_dir));
  root.set("stages", list);
  root.set("outs", Json::array());
  root.set("attempts", Json::array());
  return root;
}

}  // namespace

// ---------------------------------------------------------------- rendering

namespace {

std::string values_json(const Values& values) {
  Json j = Json::object();
  for (const auto& kv : values) j.set(kv.first, kv.second.size() == 1 ? Json(kv.second[0]) : Json(kv.second));
  return j.dump();
}

}  // namespace

void write_stage_commands(const std::string& rendered_dir, const std::vector<Stage>& stages) {
  for (const auto& stage : stages)
    for (const auto& command : stage.commands) {
      const std::string base = rendered_dir + "/" + (command.name == "processing" ? std::string("processing")
                                                                                 : command.name);
      write_file_atomic(base + ".argv", json_string_array(command.argv) + "\n");
      write_file_atomic(base + ".sh", "#!/bin/sh\n# Rendered by multiomics count: the " + command.name +
                                          " command of the " + stage.name + " stage, to run by hand.\nexec " +
                                          shell_join(command.argv) + "\n");
    }
}

void write_rendered(const Plan& plan, const std::vector<Stage>& stages, const Experiment& e, const Reference& r) {
  make_dirs(plan.rendered_dir);
  write_file_atomic(plan.out_dir + "/experiment.csv", e.text);
  write_file_atomic(plan.out_dir + "/reference.json", r.text);
  write_stage_commands(plan.rendered_dir, stages);
  write_association_tables(plan);
  if (plan.has_config) write_file_atomic(plan.config_path, plan.config_text);
  Json j = Json::object();
  j.set("schema", "multiomics-count-plan/1");
  j.set("experiment_sha256", e.sha256);
  j.set("reference_sha256", r.sha256);
  j.set("profile", plan.profile->name);
  j.set("profile_sha256", plan.profile->sha256);
  Json reads = Json::object();
  for (const auto& kv : plan.reads) {
    Json one = Json::object();
    one.set("directory", kv.second.directory);
    one.set("rule", kv.second.rule);
    for (const auto& read : kv.second.reads) one.set(read.first, Json(read.second));
    reads.set(kv.first, one);
  }
  j.set("reads", reads);
  j.set("values", Json::raw(trim(values_json(plan.values))));
  j.set("processing_options", Json(plan.overrides));
  j.set("notes", Json(plan.notes));
  write_file_atomic(plan.rendered_dir + "/plan.json", j.dump());
}

namespace {

// The processing runtime record, in the schema scripts/run_multiomics.py writes.
void write_runtime_record(const Plan& plan, const Executable& exe, const std::vector<std::string>& argv) {
  Json j = Json::object();
  j.set("input_digest", MULTIOMICS_INPUT_DIGEST);
  j.set("binary_sha256", exe.sha256);
  j.set("binary", exe.path);
  const std::string components = json_member(MULTIOMICS_COMPONENTS_JSON, "components");
  j.set("components", components.empty() ? Json() : Json::raw(components));
  j.set("argv", Json(argv));
  j.set("runner", "multiomics count");
  write_file_atomic(plan.processing_dir + "/multiomics_runtime.json", j.dump());
}

// ---------------------------------------------------------------- resume

std::vector<std::string> tree_strings(const Tree& tree) {
  std::vector<std::string> out;
  for (const auto& item : tree) out.push_back(item.second.data());
  return out;
}

}  // namespace

Tree read_json_tree(const std::string& text, const std::string& what) {
  Tree tree;
  std::istringstream in(text);
  try {
    boost::property_tree::read_json(in, tree);
  } catch (const std::exception& error) {
    usage_error(what + ": not a readable run record (" + error.what() + ")");
  }
  return tree;
}

std::vector<PriorStage> prior_stages(const Tree& stages, const std::string& what) {
  std::vector<PriorStage> out;
  try {
    for (const auto& item : stages) {
      PriorStage s;
      s.name = item.second.get<std::string>("name");
      s.status = item.second.get<std::string>("status");
      s.record_path = item.second.get<std::string>("record.path", "");
      s.record_sha256 = item.second.get<std::string>("record.sha256", "");
      for (const auto& c : item.second.get_child("commands")) s.argvs.push_back(tree_strings(c.second.get_child("argv")));
      out.push_back(s);
    }
  } catch (const boost::property_tree::ptree_error& error) {
    usage_error(what + ": not a readable run record (" + error.what() + ")");
  }
  return out;
}

Prior load_prior(const std::string& path) {
  Prior prior;
  prior.text = read_file(path);
  prior.tree = read_json_tree(prior.text, path);
  const auto stages = prior.tree.get_child_optional("stages");
  if (!stages) usage_error(path + ": not a readable run record (no stages)");
  prior.stages = prior_stages(*stages, path);
  return prior;
}

void resume_refused(const std::string& what, const std::string& recorded, const std::string& now) {
  usage_error("--resume refused: the " + what + " differs from the run record (" + recorded + " vs " + now + ")");
}

namespace {
bool association_covariate(const std::string& key) {
  for (const auto* prefix : {"association.", "association_rna.", "association_sites.", "association_peaks."})
    for (const auto* col : {"covariates", "factor-covariates"})
      if (key == std::string(prefix) + col) return true;
  return false;
}

// Keep every byte outside the permitted analysis entries. In particular the
// reference, input reads, processing options and all other test options must match.
std::string without_covariates(const std::string& text) {
  std::istringstream in(text);
  std::string line, kept;
  bool analysis = false;
  while (std::getline(in, line)) {
    const auto s = trim(line);
    if (!s.empty() && s.front() == '[') analysis = s == "[analysis]";
    if (analysis && association_covariate(trim(s.substr(0, s.find(','))))) continue;
    kept += line;
    if (!in.eof()) kept += "\n";
  }
  return kept;
}
std::vector<std::string> fixed_arguments(const std::vector<std::string>& args) {
  std::vector<std::string> kept;
  for (size_t i = 0; i < args.size(); ++i) {
    bool remove = false;
    for (const auto* prefix : {"--", "--rna-", "--sites-", "--peaks-"})
      if (args[i] == std::string(prefix) + "covariates" || args[i] == std::string(prefix) + "factor-covariates")
        remove = true;
    if (remove) ++i;
    else kept.push_back(args[i]);
  }
  return kept;
}
// Kept processing has counted the files the record lists, so they must be the files listed now.
// A record without a libraries block is not compared.
void require_same_inputs(const Tree& prior, const Plan& plan) {
  const auto recorded = prior.get_child_optional("libraries");
  if (!recorded) return;
  size_t n = 0;
  for (const auto& item : *recorded) {
    if (n >= plan.libraries.size()) break;
    const LibraryInput& lib = plan.libraries[n++];
    std::map<std::string, std::string> before, now;  // path -> bytes
    if (const auto files = item.second.get_child_optional("files"))
      for (const auto& file : *files)
        before[file.second.get<std::string>("path", "")] = file.second.get<std::string>("bytes", "");
    for (const auto& file : lib.files) now[file.path] = std::to_string(file.bytes);
    std::vector<std::string> changes;
    for (const auto& file : before) {
      const auto found = now.find(file.first);
      if (found == now.end()) changes.push_back(file.first + " is no longer listed");
      else if (found->second != file.second)
        changes.push_back(file.first + " was " + file.second + " bytes and is now " + found->second);
    }
    for (const auto& file : now)
      if (!before.count(file.first)) changes.push_back(file.first + " is new");
    if (!changes.empty())
      usage_error("--resume refused: the input files of the " + lib.feature_type + " library " + lib.id +
                  " differ from those processing read: " + join(changes, "; "));
  }
}
}  // namespace

bool covariate_change(const Tree& prior, const Plan& plan, const Experiment& e) {
  const auto hash = prior.get<std::string>("experiment.sha256", "");
  if (hash == e.sha256) return false;
  if (plan.association && is_regular_file(plan.out_dir + "/experiment.csv")) {
    const auto old = read_file(plan.out_dir + "/experiment.csv");
    if (sha256_bytes(old) == hash && without_covariates(old) == without_covariates(e.text)) return true;
  }
  resume_refused("experiment file SHA-256", hash, e.sha256);
}
size_t association_index(const std::vector<Stage>& stages) {
  for (size_t i = 0; i < stages.size(); ++i)
    if (stages[i].name == "analysis_association") return i;
  usage_error("cannot rerun covariates without an association stage");
}

void require_same_stages(const std::vector<PriorStage>& prior, const std::vector<Stage>& stages, bool change) {
  if (prior.size() != stages.size()) usage_error("--resume refused: the stage list differs from the run record");
  for (size_t i = 0; i < stages.size(); ++i) {
    if (prior[i].name != stages[i].name || prior[i].argvs.size() != stages[i].commands.size())
      usage_error("--resume refused: stage " + stages[i].name + " differs from the run record");
    for (size_t c = 0; c < stages[i].commands.size(); ++c)
      if (prior[i].argvs[c] != stages[i].commands[c].argv &&
          !(change && stages[i].name == "analysis_association" &&
            fixed_arguments(prior[i].argvs[c]) == fixed_arguments(stages[i].commands[c].argv)))
        usage_error("--resume refused: the rendered command of stage " + stages[i].name +
                    " differs from the run record");
  }
}

bool stage_intact(const PriorStage& p) {
  return p.status == "complete" && !p.record_path.empty() && is_regular_file(p.record_path) &&
         sha256_file(p.record_path) == p.record_sha256;
}

size_t intact_prefix(const std::vector<PriorStage>& prior) {
  size_t first = 0;
  while (first < prior.size() && stage_intact(prior[first])) ++first;
  return first;
}

size_t resume_point(const Prior& prior, const std::vector<Stage>& stages, const Plan& plan, const Experiment& e,
                    const Reference& r, const Executable& exe) {
  auto require_equal = [](const std::string& what, const std::string& recorded, const std::string& now) {
    if (recorded != now) resume_refused(what, recorded, now);
  };
  require_equal("executable SHA-256", prior.tree.get<std::string>("executable.sha256", ""), exe.sha256);
  const bool change = covariate_change(prior.tree, plan, e);
  require_equal("guide design SHA-256", prior.tree.get<std::string>("guide_design.sha256", ""), guide_design_sha256(e));
  require_same_association(prior.tree, plan);
  require_equal("reference manifest SHA-256", prior.tree.get<std::string>("reference.sha256", ""), r.sha256);
  require_equal("analysis spec SHA-256", prior.tree.get<std::string>("analysis_spec.sha256", "null"),
                plan.analysis_spec.empty() ? "null" : sha256_file(plan.analysis_spec));
  require_same_stages(prior.stages, stages, change);
  // Keep complete stages whose record files still match, up to the first that does not.
  const size_t first =
      change ? std::min(intact_prefix(prior.stages), association_index(stages)) : intact_prefix(prior.stages);
  if (first > 0) require_same_inputs(prior.tree, plan);
  return first;
}

// ---------------------------------------------------------------- outs

namespace {

size_t count_lines(const std::string& path) {
  if (!is_regular_file(path)) return 0;
  const std::string text = read_file(path);
  return static_cast<size_t>(std::count(text.begin(), text.end(), '\n'));
}

}  // namespace

// The analysis numbers of a summary: peak markers, and the cells the perturbation stage left out.
void add_analysis_summary(const std::string& analysis_dir, Json& j) {
  const std::string analysis_record = analysis_dir + "/run/run_record.json";
  if (is_regular_file(analysis_record)) {
    Tree tree;
    std::istringstream in(read_file(analysis_record));
    boost::property_tree::read_json(in, tree);
    if (const auto m = tree.get_child_optional("results.markers.atac")) {
      Json markers = Json::object();
      markers.set("test", m->get<std::string>("test"));
      for (const char* key : {"n_groups", "tested", "untested", "invalid",
                              "significant_peaks_bh_0_05", "significant_peak_group_tests_bh_0_05"})
        markers.set(key, static_cast<int64_t>(m->get<long long>(key)));
      j.set("atac_markers", markers);
    }
  }
  // Cells left out of perturbation analysis for want of a label (analyze perturbation
  // --unlabelled-cells drop records them in its run record).
  const std::string perturbation = analysis_dir + "/perturbation/run_record.json";
  if (is_regular_file(perturbation)) {
    Tree tree;
    std::istringstream in(read_file(perturbation));
    boost::property_tree::read_json(in, tree);
    if (const auto u = tree.get_child_optional("results.unlabelled_cells")) {
      Json p = Json::object();
      p.set("label_column", u->get<std::string>("column"));
      p.set("cells_in", static_cast<int64_t>(u->get<long long>("cells_in")));
      p.set("unlabelled_cells_dropped", static_cast<int64_t>(u->get<long long>("cells_dropped")));
      p.set("cells_analysed", static_cast<int64_t>(u->get<long long>("cells_kept")));
      j.set("perturbation", p);
    }
  }
  // The association test of a pooled CRISPR screen, as its stage summarised it.
  const Json association = association_json(analysis_dir);
  if (association.kind() != Json::Kind::Null) j.set("association", association);
}

// outs/summary.json (D19): identity, stage statuses and headline numbers read from the stage outputs.
Json run_summary(const Plan& plan, const Record& record) {
  Json j = Json::object();
  j.set("schema", "multiomics-summary/1");
  j.set("id", plan.values.at("id").front());
  j.set("profile", plan.profile->name);
  j.set("run_record", "multiomics_run.json");
  Json stages = Json::object();
  for (const auto& item : const_cast<Json&>(record.root).find("stages")->items()) {
    if (item.kind() == Json::Kind::Object) {
      stages.set(item.find("name")->string(), item.find("status")->string());
    } else if (item.kind() == Json::Kind::Raw) {  // a stage kept from an earlier attempt
      Tree tree;
      std::istringstream in(item.string());
      boost::property_tree::read_json(in, tree);
      stages.set(tree.get<std::string>("name"), tree.get<std::string>("status"));
    }
  }
  j.set("stages", stages);
  Json star = Json::object();
  for (const auto& kv : star_final_log(plan.processing_dir + "/Log.final.out"))
    if (kv.first == "Number of input reads" || kv.first == "Uniquely mapped reads number" ||
        kv.first == "Uniquely mapped reads %" || kv.first == "Average input read length")
      star.set(kv.first, kv.second);
  j.set("star", star);
  Json atac = Json::object();
  const std::string peaks = output_of(plan, "atac_peaks"), metrics = output_of(plan, "atac_metrics");
  if (is_regular_file(peaks)) atac.set("peaks", count_lines(peaks));
  if (is_regular_file(metrics)) atac.set("barcodes_in_peak_matrix", count_lines(metrics) > 0 ? count_lines(metrics) - 1 : 0);
  j.set("atac", atac);
  const std::string packaging = plan.package_dir + "/packaging_record.json";
  if (is_regular_file(packaging)) {
    Tree tree;
    std::istringstream in(read_file(packaging));
    boost::property_tree::read_json(in, tree);
    Json package = Json::object();
    for (const auto& item : tree.get_child("summary")) {
      const std::string text = item.second.data();
      const size_t eq = text.find('=');
      if (eq != std::string::npos) package.set(text.substr(0, eq), static_cast<int64_t>(std::stoll(text.substr(eq + 1))));
    }
    j.set("package", package);
  }
  add_analysis_summary(plan.analysis_dir, j);
  // A pooled CRISPR screen: the declared design, and what Mixscape tested when it ran.
  if (!plan.guide_control.empty()) {
    j.set("perturbation_design", perturbation_design_json(plan));
    const Json tests = perturbation_tests(plan.analysis_dir);
    if (tests.kind() != Json::Kind::Null) j.set("perturbation_tests", tests);
  }
  return j;
}

void link_outs(const Plan& plan, Record* record) {
  record->root.set("libraries", libraries_json(plan, true));
  if (!plan.guide_control.empty()) {
    const Json association = association_json(plan.analysis_dir);
    if (association.kind() != Json::Kind::Null) record->root.set("association", association);
    const Json tests = perturbation_tests(plan.analysis_dir);
    if (tests.kind() != Json::Kind::Null) record->root.set("perturbation_tests", tests);
  }
  make_dirs(plan.outs_dir);
  std::vector<std::pair<std::string, std::string>> links;  // outs name -> target
  auto add = [&](const std::string& name, const std::string& target) {
    if (!target.empty() && path_exists(target)) links.emplace_back(name, target);
  };
  add("atac_peaks.narrowPeak", output_of(plan, "atac_peaks"));
  add("atac_summits.bed", output_of(plan, "atac_summits"));
  add("atac_peak_bc_matrix", output_of(plan, "atac_peak_mex"));
  add("atac_metrics.tsv", output_of(plan, "atac_metrics"));
  add("atac_fragments.bin", output_of(plan, "atac_sidecar"));
  add("atac_possorted.bam", output_of(plan, "atac_bam"));
  add("fragments.tsv.gz", plan.out_dir + "/atac/fragments.tsv.gz");
  add("fragments.tsv.gz.tbi", plan.out_dir + "/atac/fragments.tsv.gz.tbi");
  add("gex_raw_feature_bc_matrix", plan.processing_dir + "/Solo.out/GeneFull/raw");
  add("gex_filtered_feature_bc_matrix", plan.processing_dir + "/Solo.out/GeneFull/filtered");
  add("raw_feature_bc_matrix", plan.processing_dir + "/outs/raw_feature_bc_matrix");
  add("filtered_feature_bc_matrix", plan.processing_dir + "/outs/filtered_feature_bc_matrix");
  add(plan.values.at("id").front() + ".h5mu", plan.package_dir + "/" + plan.values.at("id").front() + ".h5mu");
  add("cells.tsv", plan.package_dir + "/cells.tsv");
  add("conditions.tsv", plan.package_dir + "/conditions.tsv");
  add("analysis.h5mu", plan.analysis_object);
  add("analysis_tables", plan.analysis_dir + "/run/tables");
  if (plan.association) add("association", plan.analysis_dir + "/association");
  add("report", plan.analysis_dir + "/report");
  Json manifest = Json::array();
  for (const auto& kv : links) {
    const std::string link = plan.outs_dir + "/" + kv.first;
    if (path_exists(link)) std::remove(link.c_str());
    // Relative links, so the output directory can move.
    std::string relative = kv.second.substr(plan.out_dir.size() + 1);
    if (symlink(("../" + relative).c_str(), link.c_str()) != 0) usage_error("cannot link " + link);
    Json item = Json::object();
    item.set("path", "outs/" + kv.first);
    item.set("target", relative);
    if (is_regular_file(kv.second)) {
      item.set("bytes", file_bytes(kv.second));
      item.set("sha256", sha256_file(kv.second));
    } else {
      item.set("directory", true);
    }
    manifest.push(item);
  }
  const std::string summary_path = plan.outs_dir + "/summary.json";
  const std::string summary = run_summary(plan, *record).dump();
  write_file_atomic(summary_path, summary);
  Json item = Json::object();
  item.set("path", "outs/summary.json");
  item.set("bytes", static_cast<uint64_t>(summary.size()));
  item.set("sha256", sha256_bytes(summary));
  manifest.push(item);
  record->root.set("outs", manifest);
}

// ---------------------------------------------------------------- run

namespace {

void set_status(Json& stage, const std::string& status) { stage.set("status", status); }

// The run lock is held until the run returns (a screen runs several captures in one process).
struct RunLock {
  int fd = -1;
  ~RunLock() {
    if (fd >= 0) close(fd);
  }
};

}  // namespace

StageResult run_stage(const Stage& stage, Json& js, Record& record, const Executable& exe,
                      const std::function<void()>& prepare) {
  StageResult result;
  set_status(js, "running");
  js.set("started", utc_now_iso());
  record.root.set("updated", utc_now_iso());
  record.save();
  if (prepare) prepare();
  for (size_t c = 0; c < stage.commands.size(); ++c) {
    const StageCmd& command = stage.commands[c];
    Json& jc = js.find("commands")->items()[c];
    const std::string log = jc.find("log")->string();
    set_status(jc, "running");
    record.save();
    const ChildOutcome outcome = run_child(exe, command.argv, log, missingNumericEnvironment());
    jc.set("started", outcome.started);
    jc.set("ended", outcome.ended);
    jc.set("wall_seconds", outcome.wall_seconds);
    jc.set("max_rss_kib", outcome.max_rss_kib);
    jc.set("exit_status", outcome.signal ? Json() : Json(outcome.exit_status));
    jc.set("signal", outcome.signal ? Json(outcome.signal) : Json());
    if (!outcome.ok()) {
      const std::string status = outcome.interrupted ? "interrupted" : "failed";
      set_status(jc, status);
      set_status(js, status);
      js.set("ended", utc_now_iso());
      js.set("log_tail", Json(tail_lines(log, 20)));
      std::cerr << "multiomics count: stage " << stage.name << " (" << command.name << ") " << status;
      if (outcome.signal) std::cerr << " by signal " << outcome.signal;
      else if (!outcome.interrupted) std::cerr << " with exit status " << outcome.exit_status;
      std::cerr << "; log " << log << "\n";
      result.ok = false;
      result.status = status;
      result.exit_code = outcome.count_exit_code();
      return result;
    }
    set_status(jc, "complete");
    record.save();
  }
  Json rec = Json::object();
  rec.set("path", stage.record_path);
  rec.set("sha256", is_regular_file(stage.record_path) ? Json(sha256_file(stage.record_path)) : Json());
  js.set("record", rec);
  set_status(js, "complete");
  js.set("ended", utc_now_iso());
  record.save();
  return result;
}

int execute(const CountArgs& args, const Plan& plan, const Experiment& e, const Reference& r, const Executable& exe) {
  const std::vector<Stage> stages = plan_stages(plan, exe.path);
  Record record;
  record.path = plan.out_dir + "/multiomics_run.json";

  size_t first_to_run = 0;
  size_t keep = stages.size();
  if (args.options.resume) {
    if (!is_regular_file(record.path)) usage_error("--resume: no run record in " + plan.out_dir);
  } else {
    make_dirs(plan.out_dir);
  }
  RunLock lock;
  lock.fd = acquire_run_lock(plan.out_dir + "/.lock");
  install_signal_forwarding();

  if (args.options.resume) {
    const Prior prior = load_prior(record.path);
    first_to_run = resume_point(prior, stages, plan, e, r, exe);
    if (covariate_change(prior.tree, plan, e)) {
      if (first_to_run == association_index(stages))
        for (size_t i = first_to_run; i < stages.size(); ++i)
          if (stages[i].name == "analysis_perturbation" && stage_intact(prior.stages[i])) keep = i;
      write_rendered(plan, stages, e, r);
    }
    // The new record keeps the earlier one as an attempt; kept records are copied as raw JSON text,
    // so their numbers, nulls and empty arrays keep their types.
    record.root = new_record(args, plan, e, r, exe, stages);
    Json attempts = Json::array();
    for (const auto& earlier : json_array_items(json_member(prior.text, "attempts")))
      attempts.push(Json::raw(trim(earlier)));
    attempts.push(Json::raw(trim(prior.text)));
    record.root.set("attempts", attempts);
    // Earlier stages keep their recorded state.
    Json* list = record.root.find("stages");
    const std::vector<std::string> prior_stages = json_array_items(json_member(prior.text, "stages"));
    if (prior_stages.size() != prior.stages.size()) usage_error("--resume: cannot read the stages of the run record");
    for (size_t i = 0; i < first_to_run; ++i) list->items()[i] = Json::raw(trim(prior_stages[i]));
    if (keep < stages.size()) list->items()[keep] = Json::raw(trim(prior_stages[keep]));
    const std::string stamp = utc_now_compact();
    for (size_t i = first_to_run; i < stages.size(); ++i) if (i != keep)
      for (const auto& dir : stages[i].directories)
        if (path_exists(dir) && std::rename(dir.c_str(), (dir + ".failed-" + stamp).c_str()) != 0)
          usage_error("cannot rename " + dir);
    std::cout << "resume: keeping " << first_to_run << " complete stage(s); running from "
              << (first_to_run < stages.size() ? stages[first_to_run].name : std::string("(none)")) << "\n";
  } else {
    write_rendered(plan, stages, e, r);
    record.root = new_record(args, plan, e, r, exe, stages);
  }
  record.root.set("status", "running");
  record.save();

  auto finish = [&](const std::string& status, int code) {
    record.root.set("status", status);
    record.root.set("updated", utc_now_iso());
    record.save();
    return code;
  };

  for (size_t i = first_to_run; i < stages.size(); ++i) {
    if (i == keep) continue;
    const Stage& stage = stages[i];
    Json& js = record.root.find("stages")->items()[i];
    const StageResult result = run_stage(stage, js, record, exe, [&] {
      if (stage.name == "processing") {
        make_dirs(plan.processing_dir);
        make_dirs(plan.tmp_dir);
        for (const auto& dir : plan.mkdirs) make_dirs(dir);
        write_runtime_record(plan, exe, stage.commands.front().argv);
      }
      for (const auto& dir : stage.directories)
        if (stage.name == "fragments") make_dirs(dir);
    });
    if (!result.ok) return finish(result.status, result.exit_code);
    const bool last_of_group = i + 1 == stages.size() || stages[i + 1].group != stage.group;
    if (last_of_group && args.stop_after == stage.group) {
      link_outs(plan, &record);
      std::cout << "stopped after " << stage.group << " as requested; resume with --resume\n";
      return finish("stopped", 0);
    }
  }
  link_outs(plan, &record);
  for (const auto& line : perturbation_statements(plan)) std::cout << "note: " << line << "\n";
  std::cout << "multiomics count finished: " << plan.out_dir << "\n";
  return finish("complete", 0);
}

}  // namespace detail

int count_main(int argc, char** argv) {
  using namespace detail;
  try {
    if (argc > 1 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
      std::cout << count_usage();
      return 0;
    }
    const CountArgs args = parse_count_args(argc, argv);
    const Executable exe = open_self_executable();
    const Experiment parsed = parse_experiment(args.options.experiment_path);
    std::string reference_path = args.options.reference_path;
    if (reference_path.empty()) {
      reference_path = parsed.run_value("reference", "");
      if (reference_path.empty()) usage_error("no reference: give --reference or [run] reference");
      reference_path = resolve_against(parsed.directory, reference_path);
    }
    const Reference reference = load_reference(reference_path);
    if (!parsed.is_screen() && (!args.capture.empty() || args.adopts()))
      usage_error("--capture, --captures-from and --capture-run need a screen file (a capture column in [libraries])");
    // A screen file: every capture, then the pooled stages (or the pooled stages alone).
    if (parsed.is_screen() && args.capture.empty()) return count_screen(args, parsed, reference, exe);
    // A single-capture file, or one capture of a screen file run alone.
    const Experiment experiment = parsed.is_screen() ? derive_capture(parsed, args.capture) : parsed;
    const Plan plan = make_plan(experiment, reference, args.options);
    // Said on every run that sets it, because the key reads as a limit on the whole experiment.
    const std::string read_limit_note =
        plan.values.count("max_reads") ? "[run] max_reads limits the RNA reads only (STAR --readMapNumber): ATAC and "
                                         "feature-barcode reads are not limited, so give those libraries shortened FASTQ files"
                                       : "";
    if (args.dry_run) {
      make_dirs(plan.out_dir);
      write_rendered(plan, plan_stages(plan, exe.path), experiment, reference);
      std::cout << "profile " << plan.profile->name << "; rendered the stage commands into " << plan.rendered_dir << "\n";
      for (const auto& note : plan.reference_check.notes) std::cout << "note: " << note << "\n";
      for (const auto& note : plan.notes) std::cout << "note: " << note << "\n";
      if (!read_limit_note.empty()) std::cout << "note: " << read_limit_note << "\n";
      return 0;
    }
    if (!read_limit_note.empty()) std::cout << "note: " << read_limit_note << "\n";
    return execute(args, plan, experiment, reference, exe);
  } catch (const UsageError& error) {
    std::cerr << "ERROR: " << error.what() << "\n";
    return 2;
  }
}

}  // namespace mrun
