// A count run's plan: the profile, the rendered stage commands and the
// preflight findings, built from the experiment file and the reference.
#pragma once

#include <map>
#include <string>
#include <utility>
#include <vector>

#include "mrun/experiment.hpp"
#include "mrun/profile.hpp"
#include "mrun/reference.hpp"

namespace mrun {

// FASTQ files of one GEX or ATAC library row, by read (R1, R2, R3), lanes in name order.
struct ReadFiles {
  std::string directory;
  std::map<std::string, std::vector<std::string>> reads;  // "R1" -> files
  std::string rule;                                        // which name marker matched
};

// STAR's listing of a library directory (PfMultiProcess listFastqFilesInDirectory):
// non-hidden regular files (symbolic links followed) with a FASTQ extension, sorted by name.
std::vector<std::string> list_fastq_files(const std::string& directory);
// Assigns files to reads by name marker: _R<k>_ (Illumina, STAR's "_R1_" marker) when any file
// carries such a marker, else _R<k>. , else _<k>. (SRA). Each read must have the same number of files.
// The files are recorded by their resolved paths (symbolic links followed).
ReadFiles discover_reads(const std::string& directory, const std::vector<std::string>& reads);

// The input files of one [libraries] row, for the run record: every FASTQ file its directory holds
// when the run is planned (its .cbq files when it has any), or its single file. GEX and ATAC reads
// that [processing-options] replaces are listed as processing is given them. `read` is R1, R2 or R3
// where count assigns the files to reads (GEX and ATAC), else "".
struct LibraryInput {
  struct File {
    std::string read, path;
    int64_t bytes = 0;
  };
  std::string id, type, feature_type, sample, source;
  std::string star_id;  // the ID STAR files a feature library under: star_library_id, else its default
  bool table = false;   // star_input_format is table
  std::vector<File> files;
};

struct CountOptions {
  std::string experiment_path;
  std::string out_dir;
  std::string reference_path;  // overrides [run] reference
  int threads = 0;             // 0: [run] threads, else CPUs available
  bool verify_reference_full = false;
  bool resume = false;
};

struct StageCommand {
  std::string name;               // processing, atac-peak-mex, ...
  std::vector<std::string> argv;  // without the executable
};

struct Plan {
  std::string out_dir, processing_dir, tmp_dir, rendered_dir, logs_dir, package_dir, analysis_dir, outs_dir;
  std::string reference_path;
  const Profile* profile = nullptr;
  Values values;
  std::vector<StageCommand> processing;   // processing first, then any profile subcommands
  std::vector<std::string> package_argv;  // `multiomics package` arguments
  // Analysis stages in order (run, regulatory, association, perturbation), `multiomics analyze` arguments.
  std::vector<StageCommand> analysis;
  // The object of the last analysis stage that writes one ("" without analysis stages).
  std::string analysis_object;
  std::string analysis_spec;              // resolved spec path, if any
  std::vector<std::string> overrides;     // [processing-options] lines as given
  bool has_config = false;
  std::string config_path, config_text;
  std::vector<std::string> mkdirs;
  std::vector<std::pair<std::string, std::string>> outputs;  // rendered output paths by name
  std::map<std::string, ReadFiles> reads;                     // "gex", "atac"
  std::vector<LibraryInput> libraries;                        // every [libraries] row, in order
  ReferenceCheck reference_check;
  std::vector<std::string> notes;
  std::string guide_control;  // the guide design's control label ("" without a design)
  std::string atac_markers = "lr";  // the peak-marker test of the run stage, as its options resolve
  // A screen whose run stage has a step defined on one fragment file (--peak-compat signac,
  // --qc-compat signac): the captures' fragments are merged first, in the pooled_fragments stage.
  bool pooled_fragments = false;
  std::string pooled_fragments_path, pooled_fragments_chroms;
  std::vector<std::pair<std::string, std::string>> pooled_fragment_inputs;  // capture, fragments.tsv.gz
  // A pooled CRISPR screen (a guide design): its declared MOI and the association test.
  int64_t guide_min_umi = 0;  // zero selects the existing ambient-FDR calls
  std::string moi;                                                 // [design] moi: low | high
  bool association = false;                                        // analysis_association is planned
  std::string association_guides_path, association_guides_text;    // rendered/association_guides.tsv
  std::string association_targets_path, association_targets_text;  // rendered/association_targets.tsv
  std::vector<std::string> association_tests;
  std::string guide_sites;
  std::string association_pairs;                                   // [analysis] association_pairs, resolved
  std::vector<std::string> association_modalities;                 // [analysis] association_modalities
  size_t design_guides = 0, design_targets = 0, design_negative_groups = 0, design_ineligible_guides = 0;
  std::string mixscape, mixscape_reason;                           // planned | skipped | off, and why
};

// Chooses the profile from the set of library types (and [run] profile, which must agree).
std::string choose_profile(const Experiment& experiment);

// Builds the plan and runs the preflight checks; throws UsageError on the first problem.
// The experiment is a single-capture one (a file without captures, or derive_capture's).
Plan make_plan(const Experiment& experiment, const Reference& reference, const CountOptions& options);

// A guide design makes the run a pooled CRISPR screen: validates the design against the counting
// reference, requires [design] moi (low or high) and keeps the tables of the association test in
// the plan. Returns the design's control label. Without a design, [design] moi is refused.
std::string plan_guide_design(const Experiment& experiment, const std::string& design_path,
                              const std::string& feature_reference, Plan* plan);
void refuse_moi_without_design(const Experiment& experiment);

// The thread budget: --threads, else [run] threads, else the CPUs available.
int resolve_threads(const Experiment& experiment, const CountOptions& options);
// A new run needs an absent or empty output directory.
void check_output_directory(const std::string& out_dir, bool resume);
// Appends the analysis stages [analysis] calls for to plan->analysis (and sets
// plan->analysis_spec): `analyze run` on `run_inputs` (a packaged object with its fragments,
// or a samplesheet), then regulatory, the association test of a guide design (after
// plan_guide_design) and perturbation as a single run schedules them.
// plan->analysis_dir and plan->rendered_dir must be set.
void plan_analysis(const Experiment& experiment, const Reference& reference, const std::string& guide_control,
                   const std::vector<std::string>& run_inputs, const std::vector<std::string>& run_extra,
                   const std::string& threads_text, Plan* plan);

// The run_multiomics.py input step: drops the runtime-owned options and appends
// --readFilesBgzfMode auto (unless --readFilesType Binseq), --crAssignBgzfMode auto, --bgzfReaderThreads 0.
std::vector<std::string> runtime_input_options(const std::vector<std::string>& argv);
// Applies [processing-options]: "--name v..." replaces that option in place or appends it;
// "!--name" removes it.
std::vector<std::string> apply_overrides(const std::vector<std::string>& argv,
                                         const std::vector<std::vector<std::string>>& overrides,
                                         const Values& values);

}  // namespace mrun
