#include "mrun/plan.hpp"

#include <dirent.h>

#include <algorithm>
#include <regex>
#include <stdexcept>
#include <set>

#include "mrun/util.hpp"
#include "mrun/guide_design.hpp"
#include "msa/spec.hpp"
#include "msa/pipeline.hpp"
#include "msa/regulatory.hpp"
#include "msa/perturbation.hpp"
#include "msa/association.hpp"
#include "msa/report.hpp"

namespace mrun {

std::vector<std::string> list_fastq_files(const std::string& directory) {
  std::vector<std::string> files;
  DIR* dir = opendir(directory.c_str());
  if (dir == nullptr) usage_error("cannot list FASTQ directory " + directory);
  while (dirent* entry = readdir(dir)) {
    const std::string name = entry->d_name;
    if (name.empty() || name[0] == '.') continue;
    const std::string full = directory + "/" + name;
    if (!is_regular_file(full)) continue;
    const std::string l = lower(name);
    if (ends_with(l, ".fastq") || ends_with(l, ".fq") || ends_with(l, ".fastq.gz") || ends_with(l, ".fq.gz"))
      files.push_back(full);
  }
  closedir(dir);
  std::sort(files.begin(), files.end());
  return files;
}

namespace {
// STAR's listing of a directory's BINSEQ files (PfMultiAssign listCbqFilesInDirectory).
std::vector<std::string> list_cbq_files(const std::string& directory) {
  std::vector<std::string> files;
  DIR* dir = opendir(directory.c_str());
  if (dir == nullptr) usage_error("cannot list FASTQ directory " + directory);
  while (dirent* entry = readdir(dir)) {
    const std::string name = entry->d_name;
    if (name.empty() || name[0] == '.') continue;
    const std::string full = directory + "/" + name;
    if (is_regular_file(full) && ends_with(lower(name), ".cbq")) files.push_back(full);
  }
  closedir(dir);
  std::sort(files.begin(), files.end());
  return files;
}
}  // namespace

ReadFiles discover_reads(const std::string& directory, const std::vector<std::string>& reads) {
  ReadFiles out;
  out.directory = directory;
  const auto files = list_fastq_files(directory);
  if (files.empty()) usage_error("no FASTQ files in " + directory);
  struct Rule {
    const char* name;
    std::regex any;
    std::string (*marker)(const std::string& read);
  };
  static const Rule rules[] = {
      {"illumina _R<k>_", std::regex("_R[0-9]_"), [](const std::string& r) { return "_" + r + "_"; }},
      {"_R<k>.", std::regex("_R[0-9]\\."), [](const std::string& r) { return "_" + r + "."; }},
      {"sra _<k>.", std::regex("_[0-9]\\.f"), [](const std::string& r) { return "_" + r.substr(1) + "."; }},
  };
  for (const auto& rule : rules) {
    bool any = false;
    for (const auto& f : files) any = any || std::regex_search(base_name(f), rule.any);
    if (!any) continue;
    out.rule = rule.name;
    for (const auto& read : reads) {
      const std::string marker = rule.marker(read);
      for (const auto& f : files)
        if (base_name(f).find(marker) != std::string::npos) out.reads[read].push_back(canonical_path(f));
    }
    break;
  }
  if (out.rule.empty()) usage_error("no read markers (_R1_, _R1., _1.) in the FASTQ names of " + directory);
  size_t lanes = 0;
  for (const auto& read : reads) {
    const auto& list = out.reads[read];
    if (list.empty()) usage_error("no " + read + " FASTQ in " + directory + " (rule " + out.rule + ")");
    if (lanes == 0) lanes = list.size();
    if (list.size() != lanes)
      usage_error(directory + ": " + read + " has " + std::to_string(list.size()) + " files, " + reads[0] + " has " +
                  std::to_string(lanes));
  }
  return out;
}

std::string choose_profile(const Experiment& e) {
  std::set<std::string> types;
  for (const auto& lib : e.libraries) types.insert(lib.get(e.library_header, "library_type"));
  std::string chosen;
  // Guides with any other feature library have a profile of their own.
  if (types.count(kCrisprGuideCapture) &&
      (types.count(kAntibodyCapture) || types.count(kMultiplexingCapture) || types.count(kCustom)))
    chosen = "multifeature";
  else if (types.count(kMultiplexingCapture)) chosen = "dogmaplex";
  else if (types.count(kCrisprGuideCapture)) chosen = "catatac";
  else if (types.count(kAntibodyCapture)) chosen = "protein";
  else chosen = "multiome";
  const Profile& profile = builtin_profile(chosen);
  const std::set<std::string> allowed(profile.library_types.begin(), profile.library_types.end());
  for (const auto& type : types)
    if (!allowed.count(type))
      usage_error("library type '" + type + "' is not part of the " + chosen + " profile (" +
                  join(profile.library_types, "; ") + ")");
  const std::string named = e.run_value("profile", "");
  if (!named.empty() && named != chosen)
    usage_error("[run] profile " + named + " does not match the library types, which give " + chosen);
  return chosen;
}

std::vector<std::string> runtime_input_options(const std::vector<std::string>& argv) {
  static const std::set<std::string> owned = {"--readFilesCommand", "--readFilesBgzfMode", "--crAssignBgzfMode",
                                              "--bgzfReaderThreads"};
  std::vector<std::string> out;
  bool binseq = false, skipping = false;
  for (size_t i = 0; i < argv.size(); ++i) {
    const std::string& token = argv[i];
    if (starts_with(token, "--")) {
      skipping = owned.count(token) > 0;
      if (token == "--readFilesType" && i + 1 < argv.size() && argv[i + 1] == "Binseq") binseq = true;
    }
    if (!skipping) out.push_back(token);
  }
  // As scripts/run_star_composed.py input_options with its default environment (auto, auto, 0, no
  // decompressor): a readFilesCommand of zcat is dropped, any other is kept.
  for (size_t i = 0; i + 1 < argv.size(); ++i)
    if (argv[i] == "--readFilesCommand" && argv[i + 1] != "zcat")
      usage_error("--readFilesCommand other than zcat is not supported by count");
  if (!binseq) out.insert(out.end(), {"--readFilesBgzfMode", "auto"});
  out.insert(out.end(), {"--crAssignBgzfMode", "auto", "--bgzfReaderThreads", "0"});
  return out;
}

namespace {

// Option spans: [begin, end) of each "--name values..." group.
std::vector<std::pair<size_t, size_t>> option_spans(const std::vector<std::string>& argv) {
  std::vector<std::pair<size_t, size_t>> spans;
  for (size_t i = 0; i < argv.size(); ++i) {
    if (!starts_with(argv[i], "--")) {
      if (spans.empty()) usage_error("argument before the first option: " + argv[i]);
      spans.back().second = i + 1;
      continue;
    }
    spans.emplace_back(i, i + 1);
  }
  return spans;
}

}  // namespace

std::vector<std::string> apply_overrides(const std::vector<std::string>& argv,
                                         const std::vector<std::vector<std::string>>& overrides,
                                         const Values& values) {
  std::vector<std::string> out = argv;
  for (const auto& line : overrides) {
    const bool remove = line[0][0] == '!';
    const std::string name = remove ? line[0].substr(1) : line[0];
    std::vector<std::string> group = {name};
    for (size_t i = 1; i < line.size(); ++i) group.push_back(substitute(line[i], values, "[processing-options]"));
    const auto spans = option_spans(out);
    std::vector<std::pair<size_t, size_t>> hits;
    for (const auto& span : spans)
      if (out[span.first] == name) hits.push_back(span);
    if (hits.size() > 1) usage_error("[processing-options] " + name + " occurs more than once in the rendered argv");
    if (remove) {
      if (hits.empty()) usage_error("[processing-options] !" + name + ": the rendered argv has no " + name);
      out.erase(out.begin() + static_cast<long>(hits[0].first), out.begin() + static_cast<long>(hits[0].second));
    } else if (hits.empty()) {
      out.insert(out.end(), group.begin(), group.end());
    } else {
      out.erase(out.begin() + static_cast<long>(hits[0].first), out.begin() + static_cast<long>(hits[0].second));
      out.insert(out.begin() + static_cast<long>(hits[0].first), group.begin(), group.end());
    }
  }
  return out;
}

namespace {

const std::set<std::string>& kPathColumns = library_path_columns();

void require_choice(const std::string& key, const std::string& value, const std::set<std::string>& choices) {
  if (!choices.count(value)) {
    std::string list;
    for (const auto& c : choices) list += (list.empty() ? "" : ", ") + c;
    usage_error("[run] " + key + " must be one of " + list + " (got " + value + ")");
  }
}

std::string positive_integer(const std::string& key, const std::string& value) {
  size_t end = 0;
  long long n = 0;
  try {
    n = std::stoll(value, &end);
  } catch (...) {
    end = std::string::npos;
  }
  if (end != value.size() || n < 1) usage_error(key + " must be a positive integer (got " + value + ")");
  return std::to_string(n);
}

}  // namespace

void check_output_directory(const std::string& out_dir, bool resume) {
  if (is_directory(out_dir) && !resume) {
    DIR* dir = opendir(out_dir.c_str());
    bool empty = true;
    while (dirent* entry = readdir(dir)) {
      const std::string name = entry->d_name;
      if (name != "." && name != "..") empty = false;
    }
    closedir(dir);
    if (!empty) usage_error(out_dir + " exists and is not empty (use a new directory, or --resume)");
  } else if (path_exists(out_dir) && !is_directory(out_dir)) {
    usage_error(out_dir + " exists and is not a directory");
  }
}

int resolve_threads(const Experiment& e, const CountOptions& options) {
  int threads = options.threads;
  if (threads <= 0 && e.find_run("threads") && !e.find_run("threads")->empty())
    threads = std::stoi(positive_integer("[run] threads", *e.find_run("threads")));
  if (threads <= 0) threads = available_cpus();
  return threads;
}

std::string plan_guide_design(const Experiment& e, const std::string& design_path, const std::string& feature_reference,
                              Plan* plan) {
  const std::string* moi = e.find_design("moi");
  if (!moi || moi->empty())
    usage_error("[design] moi is required with guide_to_target: add moi,low or moi,high. low: the association test "
                "uses the non-targeting cells as controls, and Mixscape runs. high: the association test uses "
                "complement controls on every cell's full guide set, and Mixscape is skipped");
  if (*moi != "low" && *moi != "high") usage_error("[design] moi must be low or high (got " + *moi + ")");
  const auto* caller = e.find_design("guide_caller");
  const auto* threshold = e.find_design("guide_min_umi");
  if (caller && *caller == "min-umi") {
    if (!threshold) usage_error("[design] guide_caller min-umi needs guide_min_umi");
    plan->guide_min_umi = std::stoll(positive_integer("[design] guide_min_umi", *threshold));
  } else {
    if (caller && *caller != "ambient-fdr") usage_error("[design] guide_caller must be ambient-fdr or min-umi");
    if (threshold) usage_error("[design] guide_min_umi requires guide_caller min-umi");
  }
  const GuideTestTables tables = guide_test_tables(design_path, feature_reference);
  if (!plan->association_guides_text.empty() && plan->association_guides_text != tables.guides_text)
    usage_error("the guide design gives different guides or targets for the captures of the screen");
  plan->moi = *moi;
  plan->association_guides_text = tables.guides_text;
  plan->association_targets_text = tables.targets_text;
  plan->design_guides = tables.guides;
  plan->design_targets = tables.targets;
  plan->design_negative_groups = tables.negative_groups;
  plan->design_ineligible_guides = tables.ineligible_guides;
  return tables.control;
}

void refuse_moi_without_design(const Experiment& e) {
  if (e.find_design("guide_caller") || e.find_design("guide_min_umi"))
    usage_error("[design] guide caller options require guide_to_target");
  const std::string* moi = e.find_design("moi");
  if (moi && !moi->empty()) usage_error("[design] moi needs [design] guide_to_target");
}


namespace {
msa::PipelinePlanFacts run_facts(std::vector<std::string> command_line, const std::string& spec) {
  std::vector<char*> argv;
  for (auto& argument : command_line) argv.push_back(argument.data());
  const msa::Args args(static_cast<int>(argv.size()), argv.data(), 1);
  if (spec.empty()) return msa::pipeline_plan_facts(args);
  const auto resolved = msa::resolve_spec(spec, &args);
  if (!resolved.executable) throw std::runtime_error("the specification is not executable");
  return msa::pipeline_plan_facts(msa::Args(resolved.options));
}

// The options of the run stage as the analysis layer resolves them: the peak-marker test for
// the run record, and, for a screen, whether a step is defined on one fragment file, so that
// the captures' fragments are merged first. An option that does not resolve is reported by the
// validation that follows, with its own message.
void resolve_run_facts(Plan& plan) {
  auto run = std::find_if(plan.analysis.begin(), plan.analysis.end(),
                          [](const StageCommand& s) { return s.argv.front() == "run"; });
  if (run == plan.analysis.end()) return;
  const bool screen = !plan.pooled_fragments_path.empty();
  msa::PipelinePlanFacts facts;
  try {
    if (screen) {
      // A whole-input step needs the pooled file, and a run without one refuses it.
      std::vector<std::string> with_file = run->argv;
      with_file.insert(with_file.end(), {"--pooled-fragments", plan.pooled_fragments_path});
      try {
        facts = run_facts(with_file, plan.analysis_spec);
      } catch (const std::exception&) {
        facts = run_facts(run->argv, plan.analysis_spec);
      }
    } else {
      facts = run_facts(run->argv, plan.analysis_spec);
    }
  } catch (const std::exception&) {
    return;
  }
  plan.atac_markers = facts.atac_markers;
  if (screen && facts.reads_whole_fragment_input) {
    plan.pooled_fragments = true;
    run->argv.insert(run->argv.end(), {"--pooled-fragments", plan.pooled_fragments_path});
  }
  // One seed for the experiment: the stages after the run stage take its seed, unless the
  // experiment gives a stage its own. Each of them defaults to 0, so a run at 0 renders as before.
  // The SnapATAC2 enrichment reads no seed and is given none.
  if (facts.seed != 0) {
    for (auto& stage : plan.analysis) {
      const auto& command = stage.argv.front();
      if (command != "regulatory" && command != "perturbation" && command != "association") continue;
      auto value_of = [&](const std::string& flag) {
        const auto at = std::find(stage.argv.begin(), stage.argv.end(), flag);
        return at != stage.argv.end() && at + 1 != stage.argv.end() ? *(at + 1) : std::string();
      };
      if (command == "regulatory" && (value_of("--enrichment") == "snapatac2" ||
                                      (value_of("--enrichment").empty() && value_of("--enrichment-compat") == "snapatac2")))
        continue;
      if (std::find(stage.argv.begin(), stage.argv.end(), "--seed") != stage.argv.end()) continue;
      stage.argv.insert(stage.argv.end(), {"--seed", std::to_string(facts.seed)});
    }
  }
}

// Qualified analysis keys extend the stage CLI without a second catalogue of values.
// Count owns the chain's inputs, outputs and resource budget. Existing experiment keys
// retain their meaning and path handling; they are not duplicated under a new spelling.
void configure_analysis(const Experiment& e, Plan& plan) {
  const std::set<std::string> owned = {"input", "out-dir", "threads", "spec", "write-analysis", "scan-only",
      "input-h5mu", "input-h5ad", "samples", "rna-h5", "rna-mex", "fragments", "barcode-translate",
      "cells", "protein-mex", "protein-raw-mex", "chrom-sizes", "gtf", "fasta", "guides", "targets", "moi"};
  const std::map<std::string, std::string> aliases = {
      {"run.atac-markers", "atac_markers"}, {"regulatory.links", "regulatory_links"},
      {"regulatory.marker-missing", "regulatory_marker_missing"},
      {"regulatory.marker-min-cells", "regulatory_marker_min_cells"},
      {"association.modalities", "association_modalities"}, {"association.pairs", "association_pairs"},
      {"perturbation.target-column", "target_column"}, {"perturbation.control", "control"},
      {"perturbation.unlabelled-cells", "unlabelled_cells"}, {"perturbation.perturbation-type", "perturbation_type"},
      {"perturbation.neighbors", "perturbation_neighbors"}, {"perturbation.signature-split", "signature_split"},
      {"perturbation.effect-compat", "effect_compat"},
      {"association.association-compat", "perturbation.association-compat"}};
  for (const auto& kv : e.analysis) {
    const auto dot = kv.first.find('.');
    if (dot == std::string::npos) continue;
    // The association test's compatibility set: the association stage runs it.
    auto command = kv.first == "perturbation.association-compat" ? std::string("association") : kv.first.substr(0, dot);
    auto flag = kv.first.substr(dot + 1);
    if (command.rfind("association_", 0) == 0) {
      const auto family = command.substr(12);
      if (std::find(plan.association_tests.begin(), plan.association_tests.end(), family) == plan.association_tests.end())
        usage_error("[analysis] " + kv.first + " needs its family in association_tests");
      if (kv.first == "association_rna.pairs") continue;  // resolved against the experiment below
      if (owned.count(flag) || flag == "pairs" || flag == "modalities" || flag == "tests")
        usage_error("[analysis] " + kv.first + ": option is owned by count");
      flag = family + "-" + flag;
      command = "association";
    } else if (command == "association" &&
               (flag == "tests" || flag == "guide-sites" || flag.rfind("rna-", 0) == 0 ||
                flag.rfind("peaks-", 0) == 0 || flag.rfind("sites-", 0) == 0)) {
      usage_error("[analysis] use association_tests and association_FAMILY options");
    }
    const auto alias = aliases.find(kv.first);
    if (alias != aliases.end()) usage_error("[analysis] " + kv.first + ": use " + alias->second);
    if (owned.count(flag)) usage_error("[analysis] " + kv.first + ": option is owned by count");
    auto stage = std::find_if(plan.analysis.begin(), plan.analysis.end(), [&](const StageCommand& s) {
      return s.argv.front() == command;
    });
    if (stage == plan.analysis.end()) usage_error("[analysis] " + kv.first + ": stage is not scheduled");
    if (kv.second.empty()) usage_error("[analysis] " + kv.first + " needs a value");
    const auto existing = std::find(stage->argv.begin(), stage->argv.end(), "--" + flag);
    if (existing != stage->argv.end()) *(existing + 1) = kv.second;
    else stage->argv.insert(stage->argv.end(), {"--" + flag, kv.second});
  }
  if (e.find_analysis("spec") && plan.analysis.empty())
    usage_error("[analysis] spec: run stage is not scheduled");
  resolve_run_facts(plan);
  for (const auto& stage : plan.analysis) {
    auto command_line = stage.argv;
    std::vector<char*> argv;
    for (auto& argument : command_line) argv.push_back(argument.data());
    try {
      const msa::Args args(static_cast<int>(argv.size()), argv.data(), 1);
      const auto& command = stage.argv.front();
      if (command == "run") {
        if (!plan.analysis_spec.empty()) {
          // Validate the effective options, with the same CLI precedence as run_spec.
          const auto spec = msa::resolve_spec(plan.analysis_spec, &args);
          if (!spec.executable) usage_error("[analysis] spec is not executable: " + spec.record.to_json());
        } else msa::validate_pipeline_options(args);
      } else if (command == "regulatory") msa::validate_regulatory_options(args);
      else if (command == "perturbation") msa::validate_perturbation_options(args);
      else if (command == "association") msa::validate_association_options(args, plan.association_targets_text);
      else if (command == "report") msa::validate_report_options(args);
    } catch (const std::exception& error) {
      usage_error("[analysis] " + stage.argv.front() + ": " + error.what());
    }
  }
}
}  // namespace

// The analysis stages (D9): run always (unless [analysis] run is no); regulatory when the
// reference has a FASTA and a GTF (or as [analysis] regulatory says); perturbation when
// [analysis] names a target column and a control (or as [analysis] perturbation says).
void plan_analysis(const Experiment& e, const Reference& reference, const std::string& guide_control,
                   const std::vector<std::string>& run_inputs, const std::vector<std::string>& run_extra,
                   const std::string& threads_text, Plan* plan_out) {
  Plan& plan = *plan_out;
  {
    auto analysis_value = [&e](const std::string& key, const std::string& fallback) {
      const std::string* v = e.find_analysis(key);
      return v && !v->empty() ? *v : fallback;
    };
    const std::string atac_markers = analysis_value("atac_markers", "lr");
    require_choice("[analysis] atac_markers", atac_markers, {"lr", "wilcoxon", "rpkm-zscore", "none"});
    // These presets choose the peak test. A count fallback must not override them.
    bool atac_markers_configured = analysis_value("run.marker-compat", "none") == "seurat5" ||
                                   analysis_value("run.atac-marker-compat", "none") == "snapatac2";
    const std::string regulatory_links = analysis_value("regulatory_links", "no");
    require_choice("[analysis] regulatory_links", regulatory_links, {"yes", "no"});
    const std::string marker_missing = analysis_value("regulatory_marker_missing", "complete");
    require_choice("[analysis] regulatory_marker_missing", marker_missing, {"complete", "finite"});
    const std::string marker_min_cells = positive_integer("[analysis] regulatory_marker_min_cells",
                                                         analysis_value("regulatory_marker_min_cells", "3"));
    const std::string run = analysis_value("run", "yes");
    require_choice("[analysis] run", run, {"yes", "no"});
    if (run == "yes") {
      for (const char* key : {"chrom_sizes", "gtf"})
        if (!reference.find(key))
          usage_error(reference.manifest_path + ": the analysis stage needs " + std::string(key) +
                      " in the reference (or set [analysis] run,no)");
      const std::string spec = analysis_value("spec", "");
      if (!spec.empty()) plan.analysis_spec = resolve_against(e.directory, spec);
      if (!e.find_analysis("atac_markers") && !plan.analysis_spec.empty()) {
        // A specification reaches the same preset as a qualified experiment key.
        // Do not turn count's fallback into an explicit override of that preset.
        const auto resolved = msa::resolve_spec(plan.analysis_spec);
        const auto has_value = [&](const std::string& key, const std::string& value) {
          const auto it = resolved.options.find(key);
          return it != resolved.options.end() && it->second == value;
        };
        atac_markers_configured = atac_markers_configured || resolved.options.count("atac-markers") ||
                                  has_value("marker-compat", "seurat5") ||
                                  has_value("atac-marker-compat", "snapatac2");
      }
      std::vector<std::string> args = {"run"};
      args.insert(args.end(), run_inputs.begin(), run_inputs.end());
      args.insert(args.end(), {"--chrom-sizes", reference.path("chrom_sizes"), "--gtf", reference.path("gtf"),
                               "--out-dir", plan.analysis_dir + "/run", "--threads", threads_text});
      if (e.find_analysis("atac_markers") || !atac_markers_configured)
        args.insert(args.end(), {"--atac-markers", atac_markers});
      args.insert(args.end(), run_extra.begin(), run_extra.end());
      if (!plan.analysis_spec.empty()) args.insert(args.end(), {"--spec", plan.analysis_spec});
      plan.analysis.push_back({"analysis_run", args});
      std::string previous = plan.analysis_dir + "/run/analysis.h5mu";
      const std::string regulatory = analysis_value("regulatory", "auto");
      require_choice("[analysis] regulatory", regulatory, {"yes", "no", "auto"});
      const bool has_fasta_gtf = reference.find("chromap_fasta") && reference.find("gtf");
      const std::string enrichment_compat = analysis_value("regulatory.enrichment-compat", "none");
      const bool snapatac2_enrichment =
          analysis_value("regulatory.enrichment", enrichment_compat == "snapatac2" ? "snapatac2" : "suite") == "snapatac2";
      if ((regulatory == "yes" || (regulatory == "auto" && has_fasta_gtf)) && snapatac2_enrichment) {
        // SnapATAC2's enrichment of groups of regions: a path of its own, on the marker regions
        // of the run stage. It writes tables and a record, no object, so later stages read the
        // object of the stage before it.
        if (e.find_analysis("regulatory_links") || e.find_analysis("regulatory_marker_missing") ||
            e.find_analysis("regulatory_marker_min_cells"))
          usage_error("[analysis] regulatory_links, regulatory_marker_missing and regulatory_marker_min_cells are not "
                      "read by the SnapATAC2 enrichment");
        plan.analysis.push_back({"analysis_regulatory",
                                 {"regulatory", "--input", previous, "--out-dir", plan.analysis_dir + "/regulatory",
                                  "--fasta", reference.path("chromap_fasta"), "--threads", threads_text}});
      } else if (regulatory == "yes" || (regulatory == "auto" && has_fasta_gtf)) {
        std::vector<std::string> argv = {"regulatory", "--input", previous,
                                         "--out-dir", plan.analysis_dir + "/regulatory",
                                         "--fasta", reference.path("chromap_fasta"),
                                         "--group-column", "wnn_leiden", "--threads", threads_text};
        // Keep the default command stable; explicitly configured settings are recorded
        // in the rendered command for both a single capture and a pooled screen.
        if (e.find_analysis("regulatory_links")) argv.insert(argv.end(), {"--links", regulatory_links});
        if (regulatory_links == "yes") argv.insert(argv.end(), {"--gtf", reference.path("gtf")});
        if (e.find_analysis("regulatory_marker_missing"))
          argv.insert(argv.end(), {"--marker-missing", marker_missing});
        if (e.find_analysis("regulatory_marker_min_cells"))
          argv.insert(argv.end(), {"--marker-min-cells", marker_min_cells});
        plan.analysis.push_back({"analysis_regulatory", argv});
        previous = plan.analysis_dir + "/regulatory/analysis.h5mu";
      }
      // The association test of a pooled CRISPR screen, on the object the stage before wrote.
      // It writes tables and records, no object: the stages after it read the same object.
      const bool design = !guide_control.empty();
      const std::string association = analysis_value("association", "auto");
      require_choice("[analysis] association", association, {"yes", "no", "auto"});
      const std::string modalities = analysis_value("association_modalities", ""),
                        pairs = analysis_value("association_pairs", "");
      if (!design && (association == "yes" || !modalities.empty() || !pairs.empty()))
        usage_error("[analysis] association, association_modalities and association_pairs need [design] guide_to_target");
      if (design && association != "no") {
        std::set<std::string> seen;
        for (const auto& name : split(modalities, '|')) {
          if (modalities.empty()) break;
          if ((name != "rna" && name != "atac" && name != "protein") || !seen.insert(name).second)
            usage_error("[analysis] association_modalities lists rna, atac and protein, each once, separated by | (got " +
                        modalities + ")");
          plan.association_modalities.push_back(name);
        }
        if (!pairs.empty()) {
          plan.association_pairs = resolve_against(e.directory, pairs);
          if (!is_regular_file(plan.association_pairs))
            usage_error("[analysis] association_pairs not found: " + plan.association_pairs);
          if (plan.association_modalities.size() != 1)
            usage_error("[analysis] association_pairs applies to one modality: name it with association_modalities");
        }
        plan.association = true;
        plan.association_guides_path = plan.rendered_dir + "/association_guides.tsv";
        plan.association_targets_path = plan.rendered_dir + "/association_targets.tsv";
        std::vector<std::string> argv = {"association", "--input", previous, "--out-dir", plan.analysis_dir + "/association",
                                         "--guides", plan.association_guides_path, "--targets",
                                         plan.association_targets_path, "--moi", plan.moi, "--threads", threads_text};
        if (const auto* names = e.find_analysis("association_tests")) {
          if (!pairs.empty() || !modalities.empty()) usage_error("association_tests replaces association_modalities and association_pairs");
          for (const auto& name : split(*names, '|')) {
            if ((name != "rna" && name != "sites" && name != "peaks") || !seen.insert(name).second)
              usage_error("association_tests lists rna, sites and peaks, each once, separated by |");
            plan.association_tests.push_back(name);
          }
          argv.insert(argv.end(), {"--tests", join(plan.association_tests, ",")});
          if (seen.count("rna")) {
            const auto path = analysis_value("association_rna.pairs", "");
            if (path.empty()) usage_error("rna needs [analysis] association_rna.pairs");
            plan.association_pairs = resolve_against(e.directory, path);
            argv.insert(argv.end(), {"--rna-pairs", plan.association_pairs});
          }
          if (seen.count("sites") || seen.count("peaks")) {
            const auto* path = e.find_design("guide_sites");
            if (!path || path->empty()) usage_error("sites and peaks need [design] guide_sites");
            plan.guide_sites = resolve_against(e.directory, *path);
            argv.insert(argv.end(), {"--guide-sites", plan.guide_sites, "--chrom-sizes", reference.path("chrom_sizes")});
          }
          if (seen.count("sites")) {
            if (!plan.pooled_fragments_path.empty()) {
              plan.pooled_fragments = true;
              argv.insert(argv.end(), {"--fragments", plan.pooled_fragments_path});
            } else {
              for (const auto* key : {"--fragments", "--barcode-translate"}) {
                const auto at = std::find(run_inputs.begin(), run_inputs.end(), key);
                if (at != run_inputs.end()) argv.insert(argv.end(), {key, *(at+1)});
              }
            }
          }
        }
        if (!plan.association_modalities.empty())
          argv.insert(argv.end(), {"--modalities", join(plan.association_modalities, ",")});
        if (plan.association_tests.empty() && !plan.association_pairs.empty()) argv.insert(argv.end(), {"--pairs", plan.association_pairs});
        if (analysis_value("association.atac-positive-controls", "none") == "promoter") {
          if (!reference.find("gtf") || !reference.find("chrom_sizes"))
            usage_error("[analysis] association.atac-positive-controls promoter needs reference gtf and chrom_sizes");
          argv.insert(argv.end(), {"--gtf", reference.path("gtf"), "--chrom-sizes", reference.path("chrom_sizes")});
        }
        plan.analysis.push_back({"analysis_association", argv});
      }
      const std::string perturbation = analysis_value("perturbation", "auto");
      require_choice("[analysis] perturbation", perturbation, {"yes", "no", "auto"});
      const std::string target = analysis_value("target_column", guide_control.empty() ? "" : "guide_target"),
                        control = analysis_value("control", guide_control);
      if (!guide_control.empty() && (target != "guide_target" || control != guide_control))
        usage_error("[analysis] guide design requires target_column=guide_target and its declared control label");
      if (perturbation == "yes" && (target.empty() || control.empty()))
        usage_error("[analysis] perturbation needs target_column and control");
      // Cells without a label in the target column (for example no condition call) are left out
      // of perturbation analysis by default (author's decision, 30 Sep 2026); [analysis]
      // unlabelled_cells,error keeps the analysis layer's stop.
      const std::string unlabelled = analysis_value("unlabelled_cells", "drop");
      require_choice("[analysis] unlabelled_cells", unlabelled, {"drop", "error"});
      const std::string perturbation_type = analysis_value("perturbation_type", "KO");
      require_choice("[analysis] perturbation_type", perturbation_type, {"KO", "KD", "perturbed"});
      const std::string neighbors = positive_integer("[analysis] perturbation_neighbors",
                                                     analysis_value("perturbation_neighbors", "20"));
      // none is the stage's default set; seurat5 and seurat4 are FindMarkers' own parameters.
      const std::string effect_compat = analysis_value("effect_compat", "none");
      require_choice("[analysis] effect_compat", effect_compat, {"none", "seurat5", "seurat4"});
      // Mixscape labels a cell only when all its guides hit one target. At high MOI nearly
      // every cell carries several guides, so it is skipped unless [analysis] asks for it.
      const bool high_moi = design && plan.moi == "high";
      bool mixscape = perturbation == "yes" || (perturbation == "auto" && !target.empty() && !control.empty());
      if (design) {
        if (high_moi && perturbation == "auto") {
          mixscape = false;
          plan.mixscape = "skipped";
          plan.mixscape_reason = "Mixscape is a low-MOI method: it labels a cell only when all its guides hit one target, "
                                 "and at high MOI nearly every cell carries guides of several targets. The association "
                                 "test is the perturbation test of this run. [analysis] perturbation,yes runs Mixscape on "
                                 "the cells with a single target label.";
        } else if (!mixscape) {
          plan.mixscape = "off";
          plan.mixscape_reason = "[analysis] perturbation,no";
        } else {
          plan.mixscape = "planned";
          plan.mixscape_reason = high_moi ? "[analysis] perturbation,yes at high MOI: only the cells with a single "
                                            "target label enter Mixscape"
                                          : "low MOI";
        }
      }
      plan.analysis_object = previous;
      if (mixscape) {
        plan.analysis_object = plan.analysis_dir + "/perturbation/analysis.h5mu";
        plan.analysis.push_back({"analysis_perturbation",
                                 {"perturbation", "--input", previous, "--out-dir",
                                  plan.analysis_dir + "/perturbation", "--target-column", target, "--control",
                                  control, "--unlabelled-cells", unlabelled, "--threads", threads_text,
                                  "--perturbation-type", perturbation_type, "--neighbors", neighbors}});
        const std::string split = analysis_value("signature_split", "");
        if (!split.empty()) plan.analysis.back().argv.insert(plan.analysis.back().argv.end(), {"--signature-split", split});
        // Keep the default command stable; a configured set is recorded in the rendered command.
        if (e.find_analysis("effect_compat"))
          plan.analysis.back().argv.insert(plan.analysis.back().argv.end(), {"--effect-compat", effect_compat});
      }
    }
  }
  // The report is the last stage: pages drawn from what the stages above write, and from the
  // count-level summaries of a single capture.
  if (!plan.analysis.empty()) {
    const std::string* given = e.find_analysis("report");
    const std::string report = given && !given->empty() ? *given : "yes";
    require_choice("[analysis] report", report, {"yes", "no"});
    if (report == "yes") {
      std::vector<std::string> argv = {"report", "--analysis-dir", plan.analysis_dir, "--out-dir", plan.analysis_dir + "/report",
                                       "--base-dir", plan.out_dir, "--title", e.run_value("id", "")};
      if (!plan.processing_dir.empty()) {
        const std::string solo = plan.processing_dir + "/Solo.out/GeneFull";
        argv.insert(argv.end(), {"--rna-barcode-counts", solo + "/UMIperCellSorted.txt", "--rna-library-summary", solo + "/Summary.csv"});
        for (const auto& kv : plan.outputs)
          if (kv.first == "atac_metrics" && !kv.second.empty()) argv.insert(argv.end(), {"--atac-barcode-metrics", kv.second});
        if (!guide_control.empty() && !plan.guide_min_umi) {
          const std::string calls = plan.processing_dir + "/outs/crispr_analysis/ambient_fdr";
          argv.insert(argv.end(), {"--guide-summary", calls + "/guide_fdr_summary.json", "--guide-sweep", calls + "/guide_fdr_threshold_sweep.tsv"});
        }
      }
      plan.analysis.push_back({"analysis_report", argv});
    }
  }
  if (e.find_analysis("association_tests") && plan.association_tests.empty())
    usage_error("[analysis] association_tests needs an enabled association stage, a guide design and at least one family");
  if (e.find_design("guide_sites") && plan.guide_sites.empty())
    usage_error("[design] guide_sites requires sites or peaks in association_tests");
  configure_analysis(e, plan);
  // The enrichment reads the marker regions the run stage writes with this peak test.
  const std::string* compat = e.find_analysis("regulatory.enrichment-compat");
  const std::string* method = e.find_analysis("regulatory.enrichment");
  const bool enrichment = method ? *method == "snapatac2" : compat && *compat == "snapatac2";
  const bool scheduled = std::any_of(plan.analysis.begin(), plan.analysis.end(),
                                     [](const StageCommand& s) { return s.argv.front() == "regulatory"; });
  if (enrichment && scheduled && !e.find_analysis("regulatory.enrichment-regions") && plan.atac_markers != "rpkm-zscore")
    usage_error("[analysis] the SnapATAC2 enrichment reads the marker regions of a run with --atac-markers rpkm-zscore "
                "(set by run.atac-marker-compat,snapatac2), or give regulatory.enrichment-regions");
}

namespace {
LibraryInput library_input(const Experiment& e, const Library& row, const Plan& plan) {
  LibraryInput in;
  const auto& header = e.library_header;
  in.id = row.get(header, "star_library_id");
  in.type = row.get(header, "library_type");
  in.feature_type = row.get(header, "feature_types");
  in.sample = row.get(header, "sample");
  in.source = resolve_against(e.directory, row.get(header, "fastqs"));
  in.star_id = in.id;
  auto add = [&in](const std::string& read, const std::string& path) {
    in.files.push_back({read, path, static_cast<int64_t>(file_bytes(path))});
  };
  const auto reads = plan.reads.find(in.type == kGeneExpression ? "gex" : in.type == kChromatinAccessibility ? "atac" : "");
  if (reads != plan.reads.end()) {
    for (const auto& read : reads->second.reads)
      for (const auto& path : read.second) add(read.first, path);
  } else {
    for (size_t i = 0; i < header.size(); ++i) {
      const std::string column = lower(header[i]);
      if (column == "star_input_format" || column == "starinputformat")
        in.table = lower(row.get(header, header[i])) == "table";
    }
    if (is_directory(in.source)) {
      // STAR reads a directory's .cbq files when it holds any, else its FASTQ files.
      auto files = list_cbq_files(in.source);
      if (files.empty()) files = list_fastq_files(in.source);
      for (const auto& path : files) add("", canonical_path(path));
    } else {
      add("", canonical_path(in.source));
    }
  }
  return in;
}

// The values of an option in a rendered command (none without it).
std::vector<std::string> option_values(const std::vector<std::string>& argv, const std::string& name) {
  std::vector<std::string> values;
  auto at = std::find(argv.begin(), argv.end(), name);
  if (at == argv.end()) return values;
  for (++at; at != argv.end() && !starts_with(*at, "--"); ++at) values.push_back(*at);
  return values;
}

// GEX and ATAC reads that [processing-options] replaced: list what processing is given. A file
// count did not assign has no read name.
void list_replaced_reads(const std::vector<std::string>& argv, const Plan& plan, LibraryInput* in) {
  const bool gex = in->type == kGeneExpression;
  if (!gex && in->type != kChromatinAccessibility) return;
  const auto& found = plan.reads.at(gex ? "gex" : "atac").reads;
  std::string prefix;
  const auto prefixes = option_values(argv, "--readFilesPrefix");
  if (gex && !prefixes.empty() && prefixes[0] != "-") prefix = prefixes[0];
  std::vector<LibraryInput::File> files;
  auto add = [&files](const std::string& read, const std::string& path) {
    if (is_regular_file(path))
      files.push_back({read, canonical_path(path), static_cast<int64_t>(file_bytes(path))});
    else
      files.push_back({read, path, 0});
  };
  const auto manifests = option_values(argv, "--readFilesManifest");
  if (gex && !manifests.empty() && manifests[0] != "-") {
    // One line per read group: read 1, read 2 or -, read group, separated by tabs.
    if (!is_regular_file(manifests[0])) {
      add("", manifests[0]);
    } else {
      for (const auto& line : split(read_file(manifests[0]), '\n')) {
        const auto fields = split(line, '\t');
        for (size_t i = 0; i < fields.size() && i < 2; ++i) {
          const std::string name = trim(fields[i]);
          if (!name.empty() && name != "-") add("", prefix + name);
        }
      }
    }
  } else {
    for (const auto& read : found) {
      // The option (and its value) that the profiles give this read to.
      const std::string option = gex ? "--readFilesIn"
                                     : read.first == "R1" ? "--chromapAtacRead1"
                                     : read.first == "R3" ? "--chromapAtacRead2" : "--chromapAtacBarcode";
      const size_t at = gex && read.first == "R1" ? 1 : 0;
      const auto values = option_values(argv, option);
      if (at >= values.size()) continue;
      if (values[at] == join(read.second, ",")) {
        for (const auto& path : read.second) add(read.first, path);
      } else {
        for (const auto& path : split(values[at], ',')) add("", prefix + path);
      }
    }
  }
  in->files = files;
}
}  // namespace

Plan make_plan(const Experiment& e, const Reference& reference, const CountOptions& options) {
  if (e.is_screen()) usage_error("internal error: a screen file is planned capture by capture");
  Plan plan;
  plan.out_dir = absolute_path(options.out_dir);
  plan.processing_dir = plan.out_dir + "/processing";
  plan.tmp_dir = plan.out_dir + "/tmp";
  plan.rendered_dir = plan.out_dir + "/rendered";
  plan.logs_dir = plan.out_dir + "/logs";
  plan.package_dir = plan.out_dir + "/package";
  plan.analysis_dir = plan.out_dir + "/analysis";
  plan.outs_dir = plan.out_dir + "/outs";
  plan.reference_path = reference.manifest_path;
  plan.profile = &builtin_profile(choose_profile(e));
  const Profile& profile = *plan.profile;

  // Reference: the keys every run needs, then the quick (or full) check.
  for (const auto& key : required_reference_keys())
    if (!reference.find(key)) usage_error(reference.manifest_path + ": the reference needs " + key);
  plan.reference_check = check_reference(reference, options.verify_reference_full);
  if (!plan.reference_check.ok)
    usage_error("reference check failed:\n  " + join(plan.reference_check.problems, "\n  "));

  // Library rows.
  const auto& header = e.library_header;
  const Library* gex = nullptr;
  const Library* atac = nullptr;
  const Library* guide = nullptr;
  std::set<std::string> library_ids;
  for (const auto& lib : e.libraries) {
    const std::string type = lib.get(header, "library_type");
    const std::string where = e.path + ":" + std::to_string(lib.line);
    if (lib.get(header, "fastqs").empty()) usage_error(where + ": fastqs is empty");
    if (lib.get(header, "sample").empty()) usage_error(where + ": sample is empty");
    const std::string id = lib.get(header, "star_library_id");
    if (!id.empty() && !library_ids.insert(id).second) usage_error(where + ": star_library_id " + id + " repeated");
    if (type == kGeneExpression) {
      if (gex) usage_error(where + ": one Gene Expression row per run (one capture per run)");
      gex = &lib;
    } else if (type == kChromatinAccessibility) {
      if (atac) usage_error(where + ": one Chromatin Accessibility row per run (one capture per run)");
      atac = &lib;
    } else if (type == kCrisprGuideCapture) {
      if (guide) usage_error(where + ": one CRISPR Guide Capture row per run");
      guide = &lib;
    }
    for (const auto& column : kPathColumns) {
      const std::string value = lib.get(header, column);
      if (value.empty() || (column == "fastqs" && type == kChromatinAccessibility)) continue;
      if (!path_exists(resolve_against(e.directory, value)))
        usage_error(where + ": " + column + " not found: " + resolve_against(e.directory, value));
    }
  }
  if (!gex) usage_error(e.path + ": a Gene Expression row is required");
  if (!atac) usage_error(e.path + ": a Chromatin Accessibility row is required");
  plan.reads["gex"] = discover_reads(resolve_against(e.directory, gex->get(header, "fastqs")), {"R1", "R2"});
  plan.reads["atac"] = discover_reads(resolve_against(e.directory, atac->get(header, "fastqs")), {"R1", "R2", "R3"});
  size_t config_row = 0;  // the row's index in STAR's library table, which has no ATAC rows
  for (const auto& lib : e.libraries) {
    plan.libraries.push_back(library_input(e, lib, plan));
    LibraryInput& in = plan.libraries.back();
    if (in.type == kChromatinAccessibility) continue;
    if (in.star_id.empty()) {
      // STAR's default ID (PfMultiConfig parseConfig).
      std::string type = in.feature_type;
      std::replace(type.begin(), type.end(), ' ', '_');
      in.star_id = in.sample + "_" + type + "_" + std::to_string(config_row);
    }
    ++config_row;
  }

  // Values for the templates.
  Values& v = plan.values;
  auto set = [&v](const std::string& key, const std::string& value) { v[key] = {value}; };
  auto run_or_default = [&](const std::string& key, const std::string& fallback) {
    const auto it = profile.defaults.find(key);
    return e.run_value(key, it != profile.defaults.end() ? it->second : fallback);
  };
  const int threads = resolve_threads(e, options);
  set("threads", std::to_string(threads));
  set("chromap_threads", e.find_run("chromap_threads") && !e.find_run("chromap_threads")->empty()
                             ? positive_integer("[run] chromap_threads", *e.find_run("chromap_threads"))
                             : std::to_string(threads));
  const std::string atac_output = run_or_default("atac_output", "sidecar");
  require_choice("atac_output", atac_output, {"sidecar", "bam"});
  set("atac_output", atac_output);
  set("atac_format", atac_output == "bam" ? "BAM" : "sidecar");
  const std::string fragments = run_or_default("fragments", "yes");
  require_choice("fragments", fragments, {"yes", "no"});
  set("fragments", fragments);
  const std::string summary = run_or_default("atac_summary", "no");
  require_choice("atac_summary", summary, {"yes", "no"});
  set("atac_summary", summary);
  const std::string gex_bam = run_or_default("gex_bam", "no");
  require_choice("gex_bam", gex_bam, {"no"});
  const std::string cells = run_or_default("cells", "gex-emptydrops");
  require_choice("cells", cells, {"gex-emptydrops"});
  const std::string solo = run_or_default("solo_features", "gene-genefull");
  require_choice("solo_features", solo, {"gene-genefull", "genefull"});
  v["solo_features"] = solo == "genefull" ? std::vector<std::string>{"GeneFull"}
                                          : std::vector<std::string>{"Gene", "GeneFull"};
  set("atac_barcode_sample_limit", run_or_default("atac_barcode_sample_limit", "20000000"));
  // Chromap's barcode read format: the runners' 24-base i5 read (barcode at 8..23, reverse
  // complement) unless the experiment says otherwise (for example bc:0:15:+ for a 16-base read).
  const std::string read_format = run_or_default("atac_read_format", "bc:8:23:-");
  if (!std::regex_match(read_format, std::regex("bc:[0-9]+:-?[0-9]+:[+-]")))
    usage_error("[run] atac_read_format must look like bc:8:23:- (got " + read_format + ")");
  set("atac_read_format", read_format);
  if (e.find_run("max_reads") && !e.find_run("max_reads")->empty())
    set("max_reads", positive_integer("[run] max_reads", *e.find_run("max_reads")));
  if (e.find_run("macs3_qvalue") && !e.find_run("macs3_qvalue")->empty()) set("macs3_qvalue", *e.find_run("macs3_qvalue"));
  for (const auto& key : reference_keys())
    if (reference.find(key)) set(key, reference.path(key));
  set("id", e.run_value("id", ""));
  set("processing", plan.processing_dir);
  set("tmp", plan.tmp_dir);
  set("out", plan.out_dir);
  set("rendered", plan.rendered_dir);
  plan.config_path = plan.rendered_dir + "/pf_multi_config.csv";
  set("config", plan.config_path);
  const auto& g = plan.reads["gex"].reads;
  const auto& a = plan.reads["atac"].reads;
  set("gex_r1", join(g.at("R1"), ","));
  set("gex_r2", join(g.at("R2"), ","));
  set("atac_r1", join(a.at("R1"), ","));
  set("atac_r2", join(a.at("R2"), ","));
  set("atac_r3", join(a.at("R3"), ","));
  if (guide) {
    const std::string ref = guide->get(header, "star_feature_ref");
    if (ref.empty()) usage_error("the CRISPR Guide Capture row needs star_feature_ref");
    set("guide_feature_ref", resolve_against(e.directory, ref));
  }

  // The STAR-facing library table: the [libraries] table without the ATAC rows. Rows are
  // written as given; relative paths become absolute and an empty star_whitelist on a feature
  // row takes the reference's GEX whitelist (those rows are re-serialised).
  bool uses_config = false;
  for (const auto& line : profile.commands.front().lines)
    for (const auto& token : line.tokens) uses_config = uses_config || token.find("{config}") != std::string::npos;
  plan.has_config = uses_config;
  if (uses_config) {
    std::string text = "[libraries]\n" + e.library_header_raw + "\n";
    const int whitelist_column = e.column("star_whitelist");
    for (const auto& lib : e.libraries) {
      const std::string type = lib.get(header, "library_type");
      if (type == kChromatinAccessibility) continue;
      std::vector<std::string> fields = lib.fields;
      bool changed = false;
      for (size_t i = 0; i < fields.size(); ++i) {
        if (!kPathColumns.count(header[i]) || fields[i].empty() || fields[i][0] == '/') continue;
        fields[i] = resolve_against(e.directory, fields[i]);
        changed = true;
      }
      if (type != kGeneExpression && whitelist_column >= 0) {
        const size_t column = static_cast<size_t>(whitelist_column);
        if (fields.size() <= column || fields[column].empty()) {
          if (fields.size() <= column) fields.resize(column + 1);
          fields[column] = reference.path("gex_whitelist");
          changed = true;
          plan.notes.push_back("library " + lib.get(header, "star_library_id") +
                               ": star_whitelist filled from the reference GEX whitelist");
        }
      }
      text += (changed ? format_csv_line(fields) : lib.raw) + "\n";
    }
    plan.config_text = text;
  }

  // [design]: files exist; the condition library is a row's star_library_id.
  for (const char* key : {"hash_sample_attributes", "feature_call_conditions", "guide_to_target"}) {
    const std::string* value = e.find_design(key);
    if (value && !value->empty() && !is_regular_file(resolve_against(e.directory, *value)))
      usage_error("[design] " + std::string(key) + " not found: " + resolve_against(e.directory, *value));
  }
  const std::string* guide_design = e.find_design("guide_to_target");
  std::string guide_control;
  if (guide_design && !guide_design->empty()) {
    if (!guide) usage_error("[design] guide_to_target requires a CRISPR Guide Capture library");
    guide_control = plan_guide_design(e, resolve_against(e.directory, *guide_design),
                                      resolve_against(e.directory, guide->get(header, "star_feature_ref")), &plan);
  } else {
    refuse_moi_without_design(e);
  }
  if (const std::string* library = e.find_design("condition_library"))
    if (!library->empty() && !library_ids.count(*library))
      usage_error("[design] condition_library " + *library + " is not a star_library_id in [libraries]");

  // Commands.
  for (const auto& command : profile.commands) {
    StageCommand stage{command.name, render_lines(command.lines, v, "profile " + profile.name)};
    if (command.name == "processing") {
      stage.argv = runtime_input_options(stage.argv);
      stage.argv = apply_overrides(stage.argv, e.processing_options, v);
      if (!guide_control.empty() && !plan.guide_min_umi) {
        const auto caller = std::find(stage.argv.begin(), stage.argv.end(), "--crGuideCaller");
        if (caller == stage.argv.end() || caller + 1 == stage.argv.end() || *(caller + 1) != "ambient-fdr")
          usage_error("guide_to_target requires [processing-options] --crGuideCaller,ambient-fdr");
      }
    }
    plan.processing.push_back(stage);
  }
  if (!e.processing_options.empty())
    for (const auto& command : plan.processing)
      if (command.name == "processing")
        for (auto& in : plan.libraries) list_replaced_reads(command.argv, plan, &in);
  for (const auto& line : e.processing_options) plan.overrides.push_back(join(line, ","));
  for (const auto& dir : profile.mkdirs) plan.mkdirs.push_back(substitute(dir, v, "profile mkdir"));
  for (const auto& output : profile.outputs)
    plan.outputs.emplace_back(output.first, substitute(output.second, v, "profile output"));
  for (const auto& output : plan.outputs)
    if (output.first == "atac_sidecar") set("atac_sidecar_path", output.second);

  // The package stage: the profile's arms from the [libraries] rows and, for DOGMA-plex, the
  // condition decode from [design].
  {
    auto output = [&plan](const std::string& name) {
      for (const auto& kv : plan.outputs)
        if (kv.first == name) return kv.second;
      usage_error("internal error: profile output " + name + " missing");
    };
    auto& pa = plan.package_argv;
    pa = {"--profile", profile.name, "--processing", plan.processing_dir, "--out-dir", plan.package_dir,
          "--id", e.run_value("id", ""), "--atac-peak-mex", output("atac_peak_mex"), "--atac-metrics",
          output("atac_metrics")};
    auto rows_of = [&](const std::string& type) {
      std::vector<const Library*> rows;
      for (const auto& lib : e.libraries)
        if (lib.get(header, "library_type") == type) rows.push_back(&lib);
      return rows;
    };
    auto library = [&](const std::string& modality, const std::string& feature_type, const Library& row) {
      const std::string ref = row.get(header, "star_feature_ref");
      if (ref.empty())
        usage_error("the " + modality + " library (" + row.get(header, "star_library_id") + ") needs star_feature_ref");
      pa.push_back("--library");
      pa.push_back(modality + "=" + feature_type + "=" + resolve_against(e.directory, ref));
    };
    auto one = [&](const std::string& type) -> const Library& {
      const auto rows = rows_of(type);
      if (rows.size() != 1) usage_error("the " + profile.name + " profile needs exactly one " + type + " row");
      return *rows.front();
    };
    const bool multifeature = profile.name == "multifeature";
    if (multifeature)
      for (const char* key : {"condition_library", "hash_sample_attributes", "feature_call_conditions", "lane"})
        if (const std::string* value = e.find_design(key))
          if (!value->empty())
            usage_error(std::string("[design] ") + key + " belongs to the dogmaplex profile, which takes no guides");
    if (profile.name == "protein") {
      library("protein", kAntibodyCapture, one(kAntibodyCapture));
      for (const Library* row : rows_of(kCustom)) library("state", row->get(header, "feature_types"), *row);
    } else if (profile.name == "catatac" || multifeature) {
      library("guide", kCrisprGuideCapture, one(kCrisprGuideCapture));
      if (multifeature) {
        if (e.has_library(kAntibodyCapture)) library("protein", kAntibodyCapture, one(kAntibodyCapture));
        if (e.has_library(kMultiplexingCapture)) library("hash", kMultiplexingCapture, one(kMultiplexingCapture));
        if (e.has_library(kCustom)) library("state", one(kCustom).get(header, "feature_types"), one(kCustom));
      }
      if (guide_design && !guide_design->empty())
        pa.insert(pa.end(), {"--guide-to-target", resolve_against(e.directory, *guide_design)});
      if (plan.guide_min_umi) {
        const auto library_id = one(kCrisprGuideCapture).get(header, "star_library_id");
        if (library_id.empty() || library_id == "." || library_id == ".." || library_id.find('/') != std::string::npos)
          usage_error("guide_caller min-umi requires a guide star_library_id naming a single directory");
        pa.insert(pa.end(), {"--guide-caller", "min-umi", "--guide-min-umi", std::to_string(plan.guide_min_umi),
                             "--guide-library", library_id});
        // STAR names the matrix directory after the row's feature_types.
        const auto feature_type = one(kCrisprGuideCapture).get(header, "feature_types");
        if (!feature_type.empty() && feature_type != kCrisprGuideCapture)
          pa.insert(pa.end(), {"--guide-feature-type", feature_type});
      }
    } else if (profile.name == "dogmaplex") {
      library("protein", kAntibodyCapture, one(kAntibodyCapture));
      const Library& hash = one(kMultiplexingCapture);
      library("hash", kMultiplexingCapture, hash);
      const std::string* condition = e.find_design("condition_library");
      if (!condition || condition->empty()) usage_error("[design] condition_library is required for dogmaplex");
      const Library* celltag = nullptr;
      for (const Library* row : rows_of(kCustom))
        if (row->get(header, "star_library_id") == *condition) celltag = row;
      if (!celltag) usage_error("[design] condition_library " + *condition + " is not a Custom row's star_library_id");
      library("celltag", celltag->get(header, "feature_types"), *celltag);
      for (const char* key : {"hash_sample_attributes", "feature_call_conditions", "lane"}) {
        const std::string* value = e.find_design(key);
        if (!value || value->empty()) usage_error(std::string("[design] ") + key + " is required for dogmaplex");
      }
      const std::string lane = positive_integer("[design] lane", *e.find_design("lane"));
      pa.insert(pa.end(), {"--hash-library", hash.get(header, "star_library_id"), "--condition-library", *condition,
                           "--hash-sample-attributes", resolve_against(e.directory, *e.find_design("hash_sample_attributes")),
                           "--feature-call-conditions",
                           resolve_against(e.directory, *e.find_design("feature_call_conditions")), "--lane", lane});
    }
  }

  // The analysis stages, on this capture's packaged object and its fragments.
  {
    std::vector<std::string> extra;
    if (e.has_library(kAntibodyCapture))
      extra = {"--protein-raw-mex", plan.processing_dir + "/outs/raw_feature_bc_matrix"};
    plan.guide_control = guide_control;
    plan_analysis(e, reference, guide_control,
                  {"--input-h5mu", plan.package_dir + "/" + e.run_value("id", "") + ".h5mu", "--fragments",
                   v.at("atac_sidecar_path").front(), "--barcode-translate", reference.path("atac_to_gex")},
                  extra, v.at("threads").front(), &plan);
  }

  check_output_directory(plan.out_dir, options.resume);
  return plan;
}

}  // namespace mrun
