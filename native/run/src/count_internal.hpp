// Internals of `multiomics count` shared by the single-capture run (count.cpp) and the screen
// run (screen.cpp): stages, the run record, rendering, resume checks and the stage runner.
#pragma once

#define BOOST_BIND_GLOBAL_PLACEHOLDERS
#include <boost/property_tree/ptree.hpp>

#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "mrun/experiment.hpp"
#include "mrun/json.hpp"
#include "mrun/plan.hpp"
#include "mrun/reference.hpp"
#include "mrun/runner.hpp"

namespace mrun {
namespace detail {

std::string count_usage();

struct CountArgs {
  CountOptions options;
  std::string stop_after;
  bool dry_run = false;
  std::vector<std::string> argv;
  // Screen files only.
  std::string capture;                                            // --capture: run this capture alone
  std::string captures_from;                                      // --captures-from: adopt PARENT/<capture>
  std::vector<std::pair<std::string, std::string>> capture_runs;  // --capture-run ID=DIR
  bool adopts() const { return !captures_from.empty() || !capture_runs.empty(); }
};

struct StageCmd {
  std::string name;               // log and rendered file name
  std::vector<std::string> argv;  // argv[0] = the executable path
};

struct Stage {
  std::string name;         // processing, fragments, package, analysis_run, ...
  std::string group;        // processing | package | analysis (for --stop-after)
  std::vector<std::string> directories;  // renamed to <dir>.failed-<time> when the stage reruns
  std::vector<StageCmd> commands;
  std::string record_path;  // the stage's own record, hashed when it completes
};

std::string output_of(const Plan& plan, const std::string& name);
// Every stage of a single-capture run, and the analysis stages alone (a screen's pooled stages).
std::vector<Stage> plan_stages(const Plan& plan, const std::string& exe);
std::vector<Stage> analysis_stages(const Plan& plan, const std::string& exe);

using Tree = boost::property_tree::ptree;

struct Record {
  Json root = Json::object();
  std::string path;
  void save() const;
};

Json stage_json(const Stage& stage, const std::string& logs_dir);
// The linear-algebra settings the stages run with: the caller's values, else the suite's own.
Json environment_json();
Json executable_json(const Executable& exe);
Json reference_json(const Reference& r, const ReferenceCheck& check);
Json guide_design_json(const Experiment& e);
std::string guide_design_sha256(const Experiment& e);  // "" without a design

// A pooled CRISPR screen in the record: the declared MOI, the association test's controls and
// tables, and whether Mixscape runs (with the reason). Null without a guide design.
Json perturbation_design_json(const Plan& plan);
// The association test's tables of a guide design, under rendered/ (nothing without the stage).
void write_association_tables(const Plan& plan);
// The association stage's own summary (analysis/association/association_summary.json), as
// it wrote it; Null when the stage has not written one.
Json association_json(const std::string& analysis_dir);
// What the Mixscape stage tested, from its own record, with a status: a stage that tested
// nothing is not evaluable. Null when the stage has no record (screen.cpp).
Json perturbation_tests(const std::string& analysis_dir);
// The lines `count` prints at the end for perturbation stages that were skipped or not evaluable.
std::vector<std::string> perturbation_statements(const Plan& plan);

// The .argv and .sh files of every stage command, under rendered_dir.
void write_stage_commands(const std::string& rendered_dir, const std::vector<Stage>& stages);
void write_rendered(const Plan& plan, const std::vector<Stage>& stages, const Experiment& e, const Reference& r);

struct PriorStage {
  std::string name, status, record_path, record_sha256;
  std::vector<std::vector<std::string>> argvs;
};

struct Prior {
  Tree tree;
  std::string text;
  std::vector<PriorStage> stages;
};

Tree read_json_tree(const std::string& text, const std::string& what);
std::vector<PriorStage> prior_stages(const Tree& stages, const std::string& what);
Prior load_prior(const std::string& path);
[[noreturn]] void resume_refused(const std::string& what, const std::string& recorded, const std::string& now);
// --resume: the association tables and a supplied pairs file must be the record's.
void require_same_association(const Tree& prior, const Plan& plan);
// --resume: the stage list and every rendered command must equal the record's.
bool covariate_change(const Tree& prior, const Plan& plan, const Experiment& e);
void require_same_stages(const std::vector<PriorStage>& prior, const std::vector<Stage>& stages, bool change = false);
size_t association_index(const std::vector<Stage>& stages);
// The number of leading stages that are complete with their record files intact.
size_t intact_prefix(const std::vector<PriorStage>& prior);
bool stage_intact(const PriorStage& stage);
// A single-capture run's --resume checks; returns the first stage to run.
size_t resume_point(const Prior& prior, const std::vector<Stage>& stages, const Plan& plan, const Experiment& e,
                    const Reference& r, const Executable& exe);

struct StageResult {
  bool ok = true;
  std::string status;  // failed | interrupted when not ok
  int exit_code = 0;
};
// Runs one stage's commands, updating its record entry `js` (and saving the record at each
// transition). `prepare` runs once the stage is marked running, before its first command.
StageResult run_stage(const Stage& stage, Json& js, Record& record, const Executable& exe,
                      const std::function<void()>& prepare);

// The analysis numbers of a summary (peak markers; cells the perturbation stage left out).
void add_analysis_summary(const std::string& analysis_dir, Json& summary);
// outs/summary.json of a single-capture run, and the outs/ links with the record's manifest.
Json run_summary(const Plan& plan, const Record& record);
void link_outs(const Plan& plan, Record* record);

// One single-capture run (a file without captures, or one capture of a screen file).
int execute(const CountArgs& args, const Plan& plan, const Experiment& e, const Reference& r, const Executable& exe);

// A screen file: every capture, then the pooled stages (screen.cpp).
int count_screen(const CountArgs& args, const Experiment& screen, const Reference& reference, const Executable& exe);

}  // namespace detail
}  // namespace mrun
