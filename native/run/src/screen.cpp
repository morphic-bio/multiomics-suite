// `multiomics count` on a screen file: every capture through packaging, each as a single-capture
// run in DIR/captures/<capture>/, then one pooled analysis over all of them. The pooled command
// (--captures-from, --capture-run) takes finished capture runs instead of processing them.
// Design: docs/design/COUNT_CAPTURES_20261007.md.
#include "count_internal.hpp"

#include <boost/property_tree/json_parser.hpp>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <sstream>

#include "build_identity.h"
#include "mrun/guide_design.hpp"
#include "mrun/screen.hpp"
#include "mrun/util.hpp"

namespace mrun {

// ---------------------------------------------------------------- the plan

namespace {

const char* const kScreenSchema = "multiomics-screen-run/1";

std::string guide_feature_ref(const Experiment& capture) {
  for (const auto& lib : capture.libraries)
    if (lib.get(capture.library_header, "library_type") == kCrisprGuideCapture)
      return resolve_against(capture.directory, lib.get(capture.library_header, "star_feature_ref"));
  return "";
}

// Pretty-printed JSON text nested `spaces` deeper (JSON strings hold no line breaks).
std::string nested(const std::string& text, size_t spaces) {
  std::string out;
  for (char c : text) {
    out.push_back(c);
    if (c == '\n') out.append(spaces, ' ');
  }
  return out;
}

// How two canonical descriptions differ: the lines only one of them has.
std::string first_difference(const std::string& theirs, const std::string& ours) {
  const auto a = split(theirs, '\n'), b = split(ours, '\n');
  auto only_in = [](const std::vector<std::string>& x, const std::vector<std::string>& y) {
    std::vector<std::string> out;
    for (const auto& line : x) {
      if (line.empty() || std::find(y.begin(), y.end(), line) != y.end()) continue;
      std::string shown = line;
      std::replace(shown.begin(), shown.end(), '\t', ' ');
      if (out.size() < 3) out.push_back("'" + shown + "'");
    }
    return out.empty() ? std::string("nothing") : join(out, ", ");
  };
  return "only the run has " + only_in(a, b) + "; only the screen file gives " + only_in(b, a);
}

}  // namespace

std::string samplesheet_text(const ScreenPlan& plan, const Reference& reference) {
  const bool protein = plan.captures.front().experiment.has_library(kAntibodyCapture);
  for (const auto& capture : plan.captures)
    if (capture.experiment.has_library(kAntibodyCapture) != protein)
      usage_error("capture " + capture.id + " and capture " + plan.captures.front().id +
                  " must both have an Antibody Capture library, or neither");
  std::string sidecar;
  for (const auto& output : plan.profile->outputs)
    if (output.first == "atac_sidecar") sidecar = output.second;
  if (sidecar.empty()) usage_error("internal error: profile " + plan.profile->name + " names no atac_sidecar output");
  std::string text = std::string("sample\th5mu\tfragments\tbarcode_translate") + (protein ? "\tprotein_raw_mex" : "") + "\n";
  for (const auto& capture : plan.captures) {
    const std::string processing = capture.directory + "/processing";
    Values values;
    values["processing"] = {processing};
    text += capture.id + "\t" + capture.directory + "/package/" + capture.id + ".h5mu\t" +
            substitute(sidecar, values, "profile output") + "\t" + reference.path("atac_to_gex");
    if (protein) text += "\t" + processing + "/outs/raw_feature_bc_matrix";
    text += "\n";
  }
  return text;
}

ScreenPlan make_screen_plan(const Experiment& screen, const Reference& reference, const CountOptions& options,
                            const std::map<std::string, std::string>& adopted) {
  if (!screen.is_screen()) usage_error("internal error: not a screen file");
  ScreenPlan plan;
  plan.out_dir = absolute_path(options.out_dir);
  const std::string* per_capture = screen.find_analysis("per_capture");
  plan.per_capture = per_capture && *per_capture == "yes";

  for (const auto& key : required_reference_keys())
    if (!reference.find(key)) usage_error(reference.manifest_path + ": the reference needs " + key);
  const ReferenceCheck check = check_reference(reference, options.verify_reference_full);
  if (!check.ok) usage_error("reference check failed:\n  " + join(check.problems, "\n  "));

  for (const auto& entry : adopted)
    if (!screen.find_capture(entry.first))
      usage_error("--capture-run " + entry.first + ": the screen file has no capture " + entry.first);
  if (!adopted.empty() && adopted.size() != screen.captures.size()) {
    std::vector<std::string> missing;
    for (const auto& capture : screen.captures)
      if (!adopted.count(capture.id)) missing.push_back(capture.id);
    usage_error("the pooled command needs a finished run of every capture; none given for " + join(missing, ", "));
  }

  // Every capture is planned before anything runs, so a mistake in the last one stops the
  // run at the start. An adopted capture is not planned: its inputs are its finished run.
  for (const auto& capture : screen.captures) {
    CapturePlan cp;
    cp.id = capture.id;
    cp.directory = plan.out_dir + "/captures/" + capture.id;
    cp.experiment = derive_capture(screen, capture.id);
    const Profile& profile = builtin_profile(choose_profile(cp.experiment));
    if (plan.profile && plan.profile != &profile)
      usage_error(screen.path + ": capture " + capture.id + " gives the " + profile.name + " profile, but capture " +
                  plan.captures.front().id + " gives " + plan.profile->name + " (one profile per screen)");
    plan.profile = &profile;
    cp.fingerprint = capture_fingerprint(cp.experiment, profile.name);
    const auto source = adopted.find(capture.id);
    if (source != adopted.end()) {
      cp.adopted = true;
      cp.adopted_from = source->second;
    } else {
      CountOptions capture_options = options;
      capture_options.out_dir = cp.directory;
      try {
        cp.plan = make_plan(cp.experiment, reference, capture_options);
      } catch (const UsageError& error) {
        usage_error("capture " + capture.id + ": " + error.what());
      }
    }
    plan.captures.push_back(std::move(cp));
  }

  // The pooled stages: analyze run on a samplesheet of every capture's packaged object and
  // fragments, then regulatory and perturbation as [analysis] says.
  Plan& pooled = plan.pooled;
  pooled.out_dir = plan.out_dir;
  pooled.rendered_dir = plan.out_dir + "/rendered";
  pooled.logs_dir = plan.out_dir + "/logs";
  pooled.analysis_dir = plan.out_dir + "/analysis";
  pooled.outs_dir = plan.out_dir + "/outs";
  pooled.reference_path = reference.manifest_path;
  pooled.profile = plan.profile;
  pooled.reference_check = check;
  pooled.values["id"] = {screen.run_value("id", "")};
  pooled.values["threads"] = {std::to_string(resolve_threads(screen, options))};
  for (const auto& line : screen.processing_options) pooled.overrides.push_back(join(line, ","));
  const std::string* guide_design = screen.find_design("guide_to_target");
  if (guide_design && !guide_design->empty()) {
    const std::string design = resolve_against(screen.directory, *guide_design);
    for (const auto& capture : plan.captures)
      if (!capture.experiment.has_library(kCrisprGuideCapture))
        usage_error("[design] guide_to_target requires a CRISPR Guide Capture library in capture " + capture.id);
    if (!is_regular_file(design)) usage_error("[design] guide_to_target not found: " + design);
    for (const auto& capture : plan.captures) {
      const std::string control = plan_guide_design(screen, design, guide_feature_ref(capture.experiment), &pooled);
      if (!pooled.guide_control.empty() && control != pooled.guide_control)
        usage_error("capture " + capture.id + ": the guide design gives another control label");
      pooled.guide_control = control;
    }
  } else {
    refuse_moi_without_design(screen);
  }
  plan.samples_path = pooled.rendered_dir + "/samples.tsv";
  plan.samples_text = samplesheet_text(plan, reference);
  pooled.pooled_fragments_path = pooled.analysis_dir + "/pooled_fragments/fragments.tsv.gz";
  pooled.pooled_fragments_chroms = reference.path("chrom_sizes");
  for (const auto& capture : plan.captures)
    pooled.pooled_fragment_inputs.emplace_back(capture.id, capture.directory + "/atac/fragments.tsv.gz");
  plan_analysis(screen, reference, pooled.guide_control, {"--samples", plan.samples_path}, {},
                pooled.values.at("threads").front(), &pooled);
  if (pooled.pooled_fragments)
    for (const auto& capture : plan.captures) {
      const bool present = capture.adopted ? is_regular_file(capture.adopted_from + "/atac/fragments.tsv.gz")
                                           : capture.plan.values.at("fragments").front() == "yes";
      if (!present)
        usage_error("capture " + capture.id + ": the run stage has a step defined on one fragment file, so every "
                    "capture needs its fragments file ([run] fragments,yes)");
    }
  check_output_directory(plan.out_dir, options.resume);
  return plan;
}

namespace detail {

namespace {

// ---------------------------------------------------------------- a capture's run directory

struct CaptureState {
  bool present = false;  // the directory holds a run record
  std::string record_path, text, sha256, schema, status;
  Tree tree;
  std::vector<PriorStage> stages;
};

CaptureState read_capture_state(const std::string& directory) {
  CaptureState state;
  state.record_path = directory + "/multiomics_run.json";
  if (!is_regular_file(state.record_path)) return state;
  state.present = true;
  state.text = read_file(state.record_path);
  state.sha256 = sha256_bytes(state.text);
  state.tree = read_json_tree(state.text, state.record_path);
  state.schema = state.tree.get<std::string>("schema", "");
  state.status = state.tree.get<std::string>("status", "");
  if (const auto stages = state.tree.get_child_optional("stages"))
    state.stages = prior_stages(*stages, state.record_path);
  return state;
}

const PriorStage* find_stage(const CaptureState& state, const std::string& name) {
  for (const auto& stage : state.stages)
    if (stage.name == name) return &stage;
  return nullptr;
}

// Why the pooled stages cannot read this capture yet ("" when they can): processing, the
// fragments file (when the run makes one) and packaging are complete with intact records.
std::string not_ready_reason(const CaptureState& state) {
  if (!state.present) return "it has no run record (multiomics_run.json)";
  for (const char* name : {"processing", "fragments", "package"}) {
    const PriorStage* stage = find_stage(state, name);
    if (!stage) {
      if (std::string(name) == "fragments") continue;
      return std::string("its record has no ") + name + " stage";
    }
    if (stage->status != "complete") return std::string("its ") + name + " stage is " + stage->status;
    if (!stage_intact(*stage)) return std::string("the record file of its ") + name + " stage changed after the run";
  }
  return "";
}

// What the pooled stages read from a capture, and what tells a rerun capture from a kept one.
Json pooled_inputs_json(const CapturePlan& capture, const CaptureState& state, const std::string& sidecar) {
  Json j = Json::object();
  const std::string h5mu = capture.directory + "/package/" + capture.id + ".h5mu";
  j.set("h5mu", h5mu);
  const std::string packaging = capture.directory + "/package/packaging_record.json";
  std::string h5mu_sha256;
  if (is_regular_file(packaging)) h5mu_sha256 = read_json_tree(read_file(packaging), packaging).get<std::string>("h5mu_sha256", "");
  j.set("h5mu_sha256", h5mu_sha256.empty() ? Json() : Json(h5mu_sha256));
  j.set("atac_sidecar", sidecar);
  j.set("atac_sidecar_bytes", is_regular_file(sidecar) ? Json(file_bytes(sidecar)) : Json());
  const PriorStage* processing = find_stage(state, "processing");
  const PriorStage* package = find_stage(state, "package");
  j.set("processing_record_sha256", processing ? Json(processing->record_sha256) : Json());
  j.set("package_record_sha256", package ? Json(package->record_sha256) : Json());
  return j;
}

// The pooled command's checks of a finished capture run (design, section 8).
void verify_adopted(const CapturePlan& capture, const ScreenPlan& plan, const Reference& reference,
                    const Executable& exe) {
  const std::string& source = capture.adopted_from;
  auto refuse = [&](const std::string& why) {
    usage_error("capture " + capture.id + ": cannot use the run in " + source + ": " + why);
  };
  if (!is_directory(source)) refuse("no such directory");
  const CaptureState state = read_capture_state(source);
  if (!state.present) refuse("it has no run record (multiomics_run.json)");
  if (state.schema != "multiomics-run/1") refuse("its record is not a single-capture run record");
  const std::string reason = not_ready_reason(state);
  if (!reason.empty()) refuse(reason + "; finish it with its own count command first");
  const std::string executable = state.tree.get<std::string>("executable.sha256", "");
  if (executable != exe.sha256)
    refuse("it was made by another executable (SHA-256 " + executable + ", this one is " + exe.sha256 + ")");
  if (state.tree.get<std::string>("reference.sha256", "") != reference.sha256)
    refuse("it used another reference manifest");
  if (state.tree.get<std::string>("profile.name", "") != plan.profile->name)
    refuse("its profile is " + state.tree.get<std::string>("profile.name", "") + ", the screen's is " + plan.profile->name);
  const std::string saved = source + "/experiment.csv";
  if (!is_regular_file(saved)) refuse("it has no experiment.csv");
  const std::string text = read_file(saved);
  if (sha256_bytes(text) != state.tree.get<std::string>("experiment.sha256", ""))
    refuse("its experiment.csv differs from its record");
  // Relative paths in the saved file resolve where the file it was copied from lived.
  const std::string recorded = state.tree.get<std::string>("experiment.path", saved);
  Experiment theirs;
  try {
    theirs = parse_experiment_text(text, recorded, parent_dir(recorded));
    if (theirs.is_screen()) refuse("its experiment.csv is a screen file");
    const std::string a = capture_fingerprint_text(theirs, choose_profile(theirs)),
                      b = capture_fingerprint_text(capture.experiment, plan.profile->name);
    if (a != b) refuse("it does not describe this capture as the screen file does: " + first_difference(a, b));
  } catch (const UsageError& error) {
    const std::string what = error.what();
    if (what.rfind("capture " + capture.id + ": cannot use", 0) == 0) throw;
    refuse("its experiment.csv cannot be read: " + what);
  }
  if (state.tree.get<std::string>("guide_design.sha256", "") != guide_design_sha256(capture.experiment))
    refuse("its guide design file differs from the screen's");
}

// DIR/captures/<capture> of an adopted capture is a link to its run directory.
void link_adopted(const CapturePlan& capture) {
  const std::string target = canonical_path(capture.adopted_from);
  make_dirs(parent_dir(capture.directory));
  char buffer[4096];
  const ssize_t length = readlink(capture.directory.c_str(), buffer, sizeof(buffer) - 1);
  if (length >= 0) {
    if (std::string(buffer, static_cast<size_t>(length)) == target) return;
    usage_error(capture.directory + " links to another directory than " + target);
  }
  if (path_exists(capture.directory)) {
    if (canonical_path(capture.directory) == target) return;
    usage_error(capture.directory + " exists and is not the run of capture " + capture.id + " given to the pooled command");
  }
  if (symlink(target.c_str(), capture.directory.c_str()) != 0) usage_error("cannot link " + capture.directory);
}

std::string sidecar_path(const ScreenPlan& plan, const CapturePlan& capture) {
  for (const auto& output : plan.profile->outputs)
    if (output.first == "atac_sidecar") {
      Values values;
      values["processing"] = {capture.directory + "/processing"};
      return substitute(output.second, values, "profile output");
    }
  return "";
}

// ---------------------------------------------------------------- the screen's record

Json capture_json(const CapturePlan& capture) {
  Json j = Json::object();
  j.set("id", capture.id);
  j.set("directory", capture.directory);
  j.set("adopted", capture.adopted);
  j.set("adopted_from", capture.adopted ? Json(capture.adopted_from) : Json());
  j.set("status", "pending");
  j.set("fingerprint", capture.fingerprint);
  j.set("run_record", Json::object());
  j.set("stages", Json::array());
  j.set("pooled_inputs", Json::object());
  return j;
}

Json new_screen_record(const CountArgs& args, const ScreenPlan& plan, const Experiment& screen, const Reference& r,
                       const Executable& exe, const std::vector<Stage>& stages) {
  const Plan& pooled = plan.pooled;
  Json root = Json::object();
  root.set("schema", kScreenSchema);
  root.set("id", screen.run_value("id", ""));
  root.set("status", "pending");
  root.set("created", utc_now_iso());
  root.set("updated", utc_now_iso());
  root.set("executable", executable_json(exe));
  root.set("argv", Json(args.argv));
  char cwd[4096];
  root.set("cwd", getcwd(cwd, sizeof(cwd)) ? std::string(cwd) : std::string());
  root.set("threads", std::stoi(pooled.values.at("threads").front()));
  root.set("environment", environment_json());
  Json experiment = Json::object();
  experiment.set("path", screen.path);
  experiment.set("sha256", screen.sha256);
  experiment.set("copy", "experiment.csv");
  root.set("experiment", experiment);
  root.set("guide_design", guide_design_json(screen));
  if (!pooled.guide_control.empty()) root.set("perturbation_design", perturbation_design_json(pooled));
  root.set("reference", reference_json(r, pooled.reference_check));
  Json profile = Json::object();
  profile.set("name", plan.profile->name);
  profile.set("sha256", plan.profile->sha256);
  root.set("profile", profile);
  root.set("processing_options", Json(pooled.overrides));
  Json spec = Json::object();
  spec.set("path", pooled.analysis_spec.empty() ? Json() : Json(pooled.analysis_spec));
  spec.set("sha256", pooled.analysis_spec.empty() ? Json() : Json(sha256_file(pooled.analysis_spec)));
  root.set("analysis_spec", spec);
  Json analysis = Json::object();
  analysis.set("atac_markers", pooled.atac_markers);
  analysis.set("per_capture", plan.per_capture ? "yes" : "no");
  root.set("analysis", analysis);
  root.set("stop_after", args.stop_after.empty() ? Json() : Json(args.stop_after));
  Json captures = Json::array();
  for (const auto& capture : plan.captures) captures.push(capture_json(capture));
  root.set("captures", captures);
  Json pooled_json = Json::object();
  pooled_json.set("samples", plan.samples_path);
  pooled_json.set("samples_sha256", sha256_bytes(plan.samples_text));
  pooled_json.set("inputs_sha256", Json());
  root.set("pooled", pooled_json);
  Json list = Json::array();
  for (const auto& stage : stages) list.push(stage_json(stage, pooled.logs_dir));
  root.set("stages", list);
  root.set("outs", Json::array());
  root.set("attempts", Json::array());
  return root;
}

void write_screen_rendered(const ScreenPlan& plan, const std::vector<Stage>& stages, const Experiment& screen,
                           const Reference& r) {
  const Plan& pooled = plan.pooled;
  make_dirs(pooled.rendered_dir);
  write_file_atomic(plan.out_dir + "/experiment.csv", screen.text);
  write_file_atomic(plan.out_dir + "/reference.json", r.text);
  write_file_atomic(plan.samples_path, plan.samples_text);
  write_stage_commands(pooled.rendered_dir, stages);
  write_association_tables(pooled);
  Json j = Json::object();
  j.set("schema", "multiomics-count-screen-plan/1");
  j.set("experiment_sha256", screen.sha256);
  j.set("reference_sha256", r.sha256);
  j.set("profile", plan.profile->name);
  j.set("profile_sha256", plan.profile->sha256);
  j.set("threads", std::stoi(pooled.values.at("threads").front()));
  j.set("per_capture_analysis", plan.per_capture);
  Json captures = Json::array();
  for (const auto& capture : plan.captures) {
    Json one = Json::object();
    one.set("id", capture.id);
    one.set("directory", capture.directory);
    one.set("adopted_from", capture.adopted ? Json(capture.adopted_from) : Json());
    one.set("fingerprint", capture.fingerprint);
    one.set("experiment_sha256", capture.experiment.sha256);
    captures.push(one);
  }
  j.set("captures", captures);
  j.set("samples", plan.samples_path);
  j.set("processing_options", Json(pooled.overrides));
  write_file_atomic(pooled.rendered_dir + "/plan.json", j.dump());
}

// A capture's entry after its run ended (or was kept, or adopted): its status, its record's
// identity and its stages as its own record has them.
void record_capture(Json& jc, const CapturePlan& capture, const CaptureState& state, const ScreenPlan& plan) {
  // "complete" once every stage of the capture is; else what its own record says (a capture
  // stopped after packaging with nothing left to run is complete for the screen).
  bool all_complete = state.present && !state.stages.empty();
  for (const auto& stage : state.stages) all_complete = all_complete && stage.status == "complete";
  jc.set("status", !state.present ? "pending" : all_complete ? "complete" : state.status);
  Json run_record = Json::object();
  if (state.present) {
    run_record.set("path", state.record_path);
    run_record.set("sha256", state.sha256);
  }
  jc.set("run_record", run_record);
  const std::string stages = state.present ? trim(json_member(state.text, "stages")) : "";
  jc.set("stages", stages.empty() ? Json::array() : Json::raw(nested(stages, 4)));
  jc.set("pooled_inputs", state.present ? pooled_inputs_json(capture, state, sidecar_path(plan, capture)) : Json::object());
}

// ---------------------------------------------------------------- outs

Tree optional_tree(const std::string& path) {
  if (!is_regular_file(path)) return Tree();
  Tree tree;
  std::istringstream in(read_file(path));
  try {
    boost::property_tree::read_json(in, tree);
  } catch (const std::exception&) {
    return Tree();
  }
  return tree;
}

std::string stage_status(const Json& item, std::string* name) {
  if (item.kind() == Json::Kind::Object) {
    *name = item.find("name")->string();
    return item.find("status")->string();
  }
  const Tree tree = read_json_tree(item.string(), "a kept stage");  // kept from an earlier attempt
  *name = tree.get<std::string>("name");
  return tree.get<std::string>("status");
}

}  // namespace

// What the pooled perturbation stage tested, from its own record, said plainly: a stage that
// ran and tested nothing (for example a high-MOI screen, where almost no cell has a single
// target label) is not a perturbation analysis of the screen and must not read as one.
Json perturbation_tests(const std::string& analysis_dir) {
  const Tree record = optional_tree(analysis_dir + "/perturbation/run_record.json");
  const auto results = record.get_child_optional("results");
  if (!results) return Json();
  Json j = Json::object();
  long long cells_in = -1, dropped = 0, kept = -1;
  if (const auto u = results->get_child_optional("unlabelled_cells")) {
    cells_in = u->get<long long>("cells_in", -1);
    dropped = u->get<long long>("cells_dropped", 0);
    kept = u->get<long long>("cells_kept", -1);
    j.set("label_column", u->get<std::string>("column", ""));
    j.set("cells_in", static_cast<int64_t>(cells_in));
    j.set("cells_without_a_single_label_left_out", static_cast<int64_t>(dropped));
    j.set("cells_analysed", static_cast<int64_t>(kept));
  }
  long long total = 0;
  Json comparisons = Json::object();
  if (const auto effects = results->get_child_optional("effects"))
    for (const auto& modality : *effects) {
      // Only the entries that are modalities carry a comparison count.
      const auto n = modality.second.get_optional<long long>("comparisons");
      if (!n) continue;
      comparisons.set(modality.first, static_cast<int64_t>(*n));
      total += *n;
    }
  j.set("comparisons_against_control", comparisons);
  j.set("tested_nothing", total == 0);
  // Never a silent pass: a stage that tested nothing is marked, with the reason.
  j.set("status", total == 0 ? "not_evaluable" : "evaluated");
  if (total == 0)
    j.set("reason", cells_in > 0 && dropped * 2 > cells_in
                        ? "most cells have no single target label (for example cells carrying guides of several "
                          "targets), and no target was left to compare with the control"
                        : "no target had cells to compare with the control");
  if (total == 0)
    j.set("statement", "The perturbation stage ran and tested no target against the control. This is not a perturbation "
                       "analysis of the screen.");
  else if (cells_in > 0 && dropped * 2 > cells_in)
    j.set("statement", "Most cells have no single label and were left out of this stage (for example cells carrying guides "
                       "of several targets). The stage does not test such cells.");
  return j;
}

namespace {

// outs/summary.json of a screen: each capture's status and its own summary, then the pooled
// analysis's statuses and numbers.
Json screen_summary(const ScreenPlan& plan, const Record& record) {
  Json j = Json::object();
  j.set("schema", "multiomics-screen-summary/1");
  j.set("id", plan.pooled.values.at("id").front());
  j.set("profile", plan.profile->name);
  j.set("run_record", "multiomics_run.json");
  Json captures = Json::array();
  const auto& recorded = const_cast<Json&>(record.root).find("captures")->items();
  for (size_t i = 0; i < plan.captures.size(); ++i) {
    const CapturePlan& capture = plan.captures[i];
    Json one = Json::object();
    one.set("id", capture.id);
    one.set("status", recorded[i].find("status")->string());
    one.set("adopted", capture.adopted);
    const std::string own = capture.directory + "/outs/summary.json";
    one.set("summary", is_regular_file(own) ? Json::raw(nested(trim(read_file(own)), 6)) : Json());
    captures.push(one);
  }
  j.set("captures", captures);
  Json stages = Json::object();
  for (const auto& item : const_cast<Json&>(record.root).find("stages")->items()) {
    std::string name;
    const std::string status = stage_status(item, &name);
    stages.set(name, status);
  }
  j.set("stages", stages);
  const Tree run = optional_tree(plan.pooled.analysis_dir + "/run/run_record.json");
  if (const auto results = run.get_child_optional("results")) {
    Json pooled = Json::object();
    if (const auto n = results->get_optional<long long>("n_cells_input")) pooled.set("cells_input", static_cast<int64_t>(*n));
    if (const auto n = results->get_optional<long long>("cell_filter.n_after"))
      pooled.set("cells_after_qc", static_cast<int64_t>(*n));
    if (const auto n = results->get_optional<long long>("pooled_captures.n_cells_final"))
      pooled.set("cells_final", static_cast<int64_t>(*n));
    if (const auto key = results->get_optional<std::string>("batches.key")) pooled.set("batch_key", *key);
    if (const auto harmony = results->get_optional<bool>("batches.harmony")) pooled.set("batch_correction", *harmony);
    if (const auto by_capture = results->get_child_optional("pooled_captures.captures")) {
      Json cells = Json::object();
      for (const auto& capture : plan.captures) {
        const auto entry = by_capture->get_child_optional(boost::property_tree::path(capture.id, '\x1f'));
        if (!entry) continue;
        Json one = Json::object();
        one.set("cells_input", static_cast<int64_t>(entry->get<long long>("n_cells_input", 0)));
        one.set("cells_final", static_cast<int64_t>(entry->get<long long>("n_cells_final", 0)));
        cells.set(capture.id, one);
      }
      pooled.set("captures", cells);
    }
    j.set("pooled", pooled);
  }
  add_analysis_summary(plan.pooled.analysis_dir, j);
  if (!plan.pooled.guide_control.empty()) j.set("perturbation_design", perturbation_design_json(plan.pooled));
  const Json tests = perturbation_tests(plan.pooled.analysis_dir);
  if (tests.kind() != Json::Kind::Null) j.set("perturbation_tests", tests);
  return j;
}

// True for anything at the path, a dangling link included.
bool link_exists(const std::string& path) {
  struct stat info;
  return lstat(path.c_str(), &info) == 0;
}

void link_screen_outs(const ScreenPlan& plan, Record* record) {
  const Plan& pooled = plan.pooled;
  record->root.find("pooled")->set("perturbation_tests", perturbation_tests(pooled.analysis_dir));
  const Json association = association_json(pooled.analysis_dir);
  if (association.kind() != Json::Kind::Null) record->root.find("pooled")->set("association", association);
  make_dirs(pooled.outs_dir);
  make_dirs(pooled.outs_dir + "/captures");
  struct Link {
    std::string name, target, text;  // outs name; the file or directory; the link's text
  };
  std::vector<Link> links;
  auto add = [&](const std::string& name, const std::string& target, const std::string& up) {
    if (!target.empty() && path_exists(target)) links.push_back({name, target, up + target.substr(plan.out_dir.size() + 1)});
  };
  if (!pooled.analysis.empty())
    add("analysis.h5mu", pooled.analysis_object, "../");
  add("analysis_tables", pooled.analysis_dir + "/run/tables", "../");
  if (pooled.association) add("association", pooled.analysis_dir + "/association", "../");
  add("report", pooled.analysis_dir + "/report", "../");
  add("samples.tsv", plan.samples_path, "../");
  for (const auto& capture : plan.captures) add("captures/" + capture.id, capture.directory + "/outs", "../../");
  Json manifest = Json::array();
  for (const auto& entry : links) {
    const std::string link = pooled.outs_dir + "/" + entry.name;
    if (link_exists(link)) std::remove(link.c_str());
    // Relative links, so the output directory can move.
    if (symlink(entry.text.c_str(), link.c_str()) != 0) usage_error("cannot link " + link);
    Json item = Json::object();
    item.set("path", "outs/" + entry.name);
    item.set("target", entry.target.substr(plan.out_dir.size() + 1));
    if (is_regular_file(entry.target)) {
      item.set("bytes", file_bytes(entry.target));
      item.set("sha256", sha256_file(entry.target));
    } else {
      item.set("directory", true);
    }
    manifest.push(item);
  }
  const std::string summary = screen_summary(plan, *record).dump();
  write_file_atomic(pooled.outs_dir + "/summary.json", summary);
  Json item = Json::object();
  item.set("path", "outs/summary.json");
  item.set("bytes", static_cast<uint64_t>(summary.size()));
  item.set("sha256", sha256_bytes(summary));
  manifest.push(item);
  record->root.set("outs", manifest);
}

// ---------------------------------------------------------------- the run

struct RunLock {
  int fd = -1;
  ~RunLock() {
    if (fd >= 0) close(fd);
  }
};

// The number of leading stages of a capture that this command needs complete.
size_t stages_needed(const std::vector<Stage>& stages, const std::string& stop_after) {
  if (stop_after != "processing" && stop_after != "package") return stages.size();
  size_t needed = 0;
  for (const auto& stage : stages) {
    if (stage.group == "analysis" || (stop_after == "processing" && stage.group == "package")) break;
    ++needed;
  }
  return needed;
}

enum class CaptureAction { Keep, Resume, Fresh, Adopted };

int execute_screen(const CountArgs& args, const ScreenPlan& plan, const Experiment& screen, const Reference& r,
                   const Executable& exe) {
  const Plan& pooled = plan.pooled;
  const std::vector<Stage> stages = analysis_stages(pooled, exe.path);
  const bool stop_before_pooling = args.stop_after == "processing" || args.stop_after == "package";
  Record record;
  record.path = plan.out_dir + "/multiomics_run.json";
  if (args.options.resume) {
    if (!is_regular_file(record.path)) usage_error("--resume: no run record in " + plan.out_dir);
  } else {
    make_dirs(plan.out_dir);
  }
  RunLock lock;
  lock.fd = acquire_run_lock(plan.out_dir + "/.lock");
  install_signal_forwarding();

  // Every capture's stages, and what this command does with each capture. All checks that
  // can refuse a resume run here, before any stage starts.
  std::vector<std::vector<Stage>> capture_stages(plan.captures.size());
  std::vector<CaptureAction> actions(plan.captures.size(), CaptureAction::Fresh);
  for (size_t i = 0; i < plan.captures.size(); ++i) {
    const CapturePlan& capture = plan.captures[i];
    if (capture.adopted) {
      actions[i] = CaptureAction::Adopted;
      continue;
    }
    capture_stages[i] = plan_stages(capture.plan, exe.path);
    if (!args.options.resume) continue;
    const CaptureState state = read_capture_state(capture.directory);
    if (!state.present) continue;
    try {
      if (state.schema != "multiomics-run/1") usage_error("--resume refused: its record is not a single-capture run record");
      Prior prior;
      prior.text = state.text;
      prior.tree = state.tree;
      prior.stages = state.stages;
      const size_t first = resume_point(prior, capture_stages[i], capture.plan, capture.experiment, r, exe);
      actions[i] = first >= stages_needed(capture_stages[i], args.stop_after) ? CaptureAction::Keep : CaptureAction::Resume;
    } catch (const UsageError& error) {
      usage_error("capture " + capture.id + ": " + error.what());
    }
  }

  std::string prior_inputs_sha256;
  std::vector<PriorStage> prior_pooled;
  bool change = false;
  std::vector<std::string> prior_pooled_json;
  if (args.options.resume) {
    Prior prior;
    prior.text = read_file(record.path);
    prior.tree = read_json_tree(prior.text, record.path);
    if (prior.tree.get<std::string>("schema", "") != kScreenSchema)
      usage_error("--resume refused: " + record.path + " is not a screen's run record");
    auto require_equal = [](const std::string& what, const std::string& recorded, const std::string& now) {
      if (recorded != now) resume_refused(what, recorded, now);
    };
    require_equal("executable SHA-256", prior.tree.get<std::string>("executable.sha256", ""), exe.sha256);
    change = covariate_change(prior.tree, plan.pooled, screen);
    require_equal("guide design SHA-256", prior.tree.get<std::string>("guide_design.sha256", ""), guide_design_sha256(screen));
    require_same_association(prior.tree, plan.pooled);
    require_equal("reference manifest SHA-256", prior.tree.get<std::string>("reference.sha256", ""), r.sha256);
    require_equal("analysis spec SHA-256", prior.tree.get<std::string>("analysis_spec.sha256", "null"),
                  pooled.analysis_spec.empty() ? "null" : sha256_file(pooled.analysis_spec));
    const auto recorded_stages = prior.tree.get_child_optional("stages");
    const auto recorded_captures = prior.tree.get_child_optional("captures");
    if (!recorded_stages || !recorded_captures) usage_error(record.path + ": not a readable run record");
    prior_pooled = prior_stages(*recorded_stages, record.path);
    require_same_stages(prior_pooled, stages, change);
    size_t n = 0;
    for (const auto& item : *recorded_captures) {
      if (n >= plan.captures.size() || item.second.get<std::string>("id", "") != plan.captures[n].id)
        usage_error("--resume refused: the captures differ from the run record");
      if (item.second.get<bool>("adopted", false) != plan.captures[n].adopted)
        usage_error("--resume refused: capture " + plan.captures[n].id +
                    (plan.captures[n].adopted ? " was processed by this run, not taken from another directory"
                                              : " was taken from another directory by this run"));
      ++n;
    }
    if (n != plan.captures.size()) usage_error("--resume refused: the captures differ from the run record");
    prior_inputs_sha256 = prior.tree.get<std::string>("pooled.inputs_sha256", "");
    if (prior_inputs_sha256 == "null") prior_inputs_sha256.clear();  // the pooled stages had not started
    prior_pooled_json = json_array_items(json_member(prior.text, "stages"));
    if (prior_pooled_json.size() != prior_pooled.size()) usage_error("--resume: cannot read the stages of the run record");
    // The new record keeps the earlier one as an attempt.
    record.root = new_screen_record(args, plan, screen, r, exe, stages);
    Json attempts = Json::array();
    for (const auto& earlier : json_array_items(json_member(prior.text, "attempts")))
      attempts.push(Json::raw(trim(earlier)));
    attempts.push(Json::raw(trim(prior.text)));
    record.root.set("attempts", attempts);
    if (change) write_screen_rendered(plan, stages, screen, r);
  } else {
    write_screen_rendered(plan, stages, screen, r);
    record.root = new_screen_record(args, plan, screen, r, exe, stages);
  }
  record.root.set("status", "running");
  record.save();

  auto finish = [&](const std::string& status, int code) {
    record.root.set("status", status);
    record.root.set("updated", utc_now_iso());
    record.save();
    return code;
  };

  // ---- the captures, in order
  std::vector<Json>& captures_json = record.root.find("captures")->items();
  for (size_t i = 0; i < plan.captures.size(); ++i) {
    const CapturePlan& capture = plan.captures[i];
    Json& jc = captures_json[i];
    const std::string label = "capture " + capture.id + " (" + std::to_string(i + 1) + " of " +
                              std::to_string(plan.captures.size()) + ")";
    if (actions[i] == CaptureAction::Adopted) {
      try {
        verify_adopted(capture, plan, r, exe);
        link_adopted(capture);
      } catch (const UsageError&) {
        jc.set("status", "failed");
        finish("failed", 2);
        throw;
      }
      record_capture(jc, capture, read_capture_state(capture.directory), plan);
      jc.set("status", "complete");
      std::cout << label << ": using the finished run in " << capture.adopted_from << "\n";
      record.root.set("updated", utc_now_iso());
      record.save();
      continue;
    }
    if (actions[i] == CaptureAction::Keep) {
      record_capture(jc, capture, read_capture_state(capture.directory), plan);
      std::cout << label << ": kept (its stages are complete and their records match)\n";
      record.root.set("updated", utc_now_iso());
      record.save();
      continue;
    }
    std::cout << label << ": " << (actions[i] == CaptureAction::Resume ? "resuming" : "starting") << " in "
              << capture.directory << "\n" << std::flush;
    jc.set("status", "running");
    record.root.set("updated", utc_now_iso());
    record.save();
    CountArgs capture_args = args;
    capture_args.options.out_dir = capture.directory;
    capture_args.options.resume = actions[i] == CaptureAction::Resume;
    capture_args.stop_after = stop_before_pooling ? args.stop_after : std::string();
    capture_args.dry_run = false;
    int code = 0;
    try {
      code = execute(capture_args, capture.plan, capture.experiment, r, exe);
    } catch (const UsageError&) {
      record_capture(jc, capture, read_capture_state(capture.directory), plan);
      jc.set("status", "failed");
      finish("failed", 2);
      throw;
    }
    const CaptureState state = read_capture_state(capture.directory);
    record_capture(jc, capture, state, plan);
    const bool ended_well = code == 0 && (state.status == "complete" || state.status == "stopped");
    if (!ended_well) {
      const std::string status = state.status == "interrupted" ? "interrupted" : "failed";
      jc.set("status", status);
      std::cerr << "multiomics count: " << label << " " << status << "; its record is " << state.record_path << "\n";
      return finish(status, code != 0 ? code : 1);
    }
    record.root.set("updated", utc_now_iso());
    record.save();
  }

  if (stop_before_pooling) {
    link_screen_outs(plan, &record);
    std::cout << "stopped after " << args.stop_after << " of every capture as requested; resume with --resume\n";
    return finish("stopped", 0);
  }

  // ---- the pooled stages
  std::string inputs;
  for (size_t i = 0; i < plan.captures.size(); ++i) {
    const CapturePlan& capture = plan.captures[i];
    const CaptureState state = read_capture_state(capture.directory);
    const std::string reason = not_ready_reason(state);
    if (!reason.empty()) {
      std::cerr << "multiomics count: capture " << capture.id << " cannot be pooled: " << reason << "\n";
      return finish("failed", 1);
    }
    inputs += capture.id + "\n" + pooled_inputs_json(capture, state, sidecar_path(plan, capture)).dump(0) + "\n";
  }
  const std::string inputs_sha256 = sha256_bytes(inputs);
  record.root.find("pooled")->set("inputs_sha256", inputs_sha256);

  size_t first_to_run = 0, keep = stages.size();
  if (args.options.resume) {
    // Kept only when the captures' outputs are the ones the recorded pooled stages read.
    if (!prior_inputs_sha256.empty() && prior_inputs_sha256 == inputs_sha256) first_to_run = intact_prefix(prior_pooled);
    if (change && first_to_run >= association_index(stages)) {
      first_to_run = association_index(stages);
      for (size_t i = first_to_run; i < stages.size(); ++i)
        if (stages[i].name == "analysis_perturbation" && stage_intact(prior_pooled[i])) keep = i;
    }
    Json* list = record.root.find("stages");
    for (size_t i = 0; i < first_to_run; ++i) list->items()[i] = Json::raw(trim(prior_pooled_json[i]));
    const std::string stamp = utc_now_compact();
    if (keep < stages.size()) list->items()[keep] = Json::raw(trim(prior_pooled_json[keep]));
    for (size_t i = first_to_run; i < stages.size(); ++i) if (i != keep)
      for (const auto& dir : stages[i].directories)
        if (path_exists(dir) && std::rename(dir.c_str(), (dir + ".failed-" + stamp).c_str()) != 0)
          usage_error("cannot rename " + dir);
    std::cout << "resume: keeping " << first_to_run << " complete pooled stage(s)"
              << (prior_inputs_sha256.empty() || prior_inputs_sha256 == inputs_sha256
                      ? std::string()
                      : std::string(" (a capture's outputs changed, so every pooled stage runs again)"))
              << "; running from " << (first_to_run < stages.size() ? stages[first_to_run].name : std::string("(none)"))
              << "\n";
  }
  record.save();
  for (size_t i = first_to_run; i < stages.size(); ++i) {
    if (i == keep) continue;
    const Stage& stage = stages[i];
    Json& js = record.root.find("stages")->items()[i];
    const StageResult result = run_stage(stage, js, record, exe, nullptr);
    if (!result.ok) return finish(result.status, result.exit_code);
    const bool last_of_group = i + 1 == stages.size() || stages[i + 1].group != stage.group;
    if (last_of_group && args.stop_after == stage.group) {
      link_screen_outs(plan, &record);
      std::cout << "stopped after " << stage.group << " as requested; resume with --resume\n";
      return finish("stopped", 0);
    }
  }
  link_screen_outs(plan, &record);
  for (const auto& line : perturbation_statements(plan.pooled)) std::cout << "note: " << line << "\n";
  std::cout << "multiomics count finished: " << plan.out_dir << "\n";
  return finish("complete", 0);
}

// The capture runs a pooled command takes, by capture: --capture-run, else PARENT/<capture>.
// On --resume without those options, the ones the run record names.
std::map<std::string, std::string> adopted_runs(const CountArgs& args, const Experiment& screen) {
  std::map<std::string, std::string> adopted;
  if (args.adopts()) {
    for (const auto& capture : screen.captures)
      if (!args.captures_from.empty()) adopted[capture.id] = absolute_path(args.captures_from + "/" + capture.id);
    for (const auto& given : args.capture_runs) adopted[given.first] = absolute_path(given.second);
  }
  if (!args.options.resume) return adopted;
  const std::string record = absolute_path(args.options.out_dir) + "/multiomics_run.json";
  if (!is_regular_file(record)) return adopted;
  const Tree tree = read_json_tree(read_file(record), record);
  const auto captures = tree.get_child_optional("captures");
  if (!captures) return adopted;
  std::map<std::string, std::string> recorded;
  for (const auto& item : *captures)
    if (item.second.get<bool>("adopted", false))
      recorded[item.second.get<std::string>("id", "")] = item.second.get<std::string>("adopted_from", "");
  if (!args.adopts()) return recorded;
  for (const auto& entry : adopted) {
    const auto before = recorded.find(entry.first);
    if (before == recorded.end()) continue;  // execute_screen refuses the change
    if (!is_directory(entry.second) || canonical_path(entry.second) != before->second)
      usage_error("--resume refused: capture " + entry.first + " was taken from " + before->second + ", not " + entry.second);
  }
  return adopted;
}

}  // namespace

int count_screen(const CountArgs& args, const Experiment& screen, const Reference& reference, const Executable& exe) {
  if (args.adopts() && (args.stop_after == "processing" || args.stop_after == "package"))
    usage_error("--stop-after " + args.stop_after + " stops each capture; the pooled command processes none");
  std::map<std::string, std::string> adopted = adopted_runs(args, screen);
  for (auto& entry : adopted) {
    if (!is_directory(entry.second))
      usage_error("capture " + entry.first + ": no run directory " + entry.second);
    entry.second = canonical_path(entry.second);
  }
  const ScreenPlan plan = make_screen_plan(screen, reference, args.options, adopted);
  const std::vector<Stage> stages = analysis_stages(plan.pooled, exe.path);
  // The pooled command checks every capture's finished run before it writes anything.
  for (const auto& capture : plan.captures)
    if (capture.adopted) verify_adopted(capture, plan, reference, exe);
  if (args.dry_run) {
    make_dirs(plan.out_dir);
    for (const auto& capture : plan.captures) {
      if (capture.adopted) continue;
      make_dirs(capture.directory);
      write_rendered(capture.plan, plan_stages(capture.plan, exe.path), capture.experiment, reference);
    }
    write_screen_rendered(plan, stages, screen, reference);
    std::cout << "profile " << plan.profile->name << "; " << plan.captures.size() << " capture(s); rendered each capture's "
              << "commands into " << plan.out_dir << "/captures/<capture>/rendered and the pooled commands into "
              << plan.pooled.rendered_dir << "\n";
    for (const auto& note : plan.pooled.reference_check.notes) std::cout << "note: " << note << "\n";
    for (const auto& capture : plan.captures)
      for (const auto& note : capture.plan.notes) std::cout << "note: capture " << capture.id << ": " << note << "\n";
    return 0;
  }
  return execute_screen(args, plan, screen, reference, exe);
}

}  // namespace detail
}  // namespace mrun
