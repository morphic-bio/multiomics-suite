#include "msa/association.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <boost/property_tree/json_parser.hpp>
#ifdef MSA_WITH_CUDA
#include <cuda_runtime_api.h>
#endif
#include "msa/association_sites.hpp"

#include "msa/common.hpp"
#include "msa/differential.hpp"
#include "msa/h5io.hpp"
#include "msa/genome.hpp"
#include "msa/record.hpp"
#include "msa/textio.hpp"

namespace msa {

std::string association_usage() {
  return R"(multiomics-analyze association: the guide-target association tests of a pooled CRISPR
screen. One process runs `differential` for each modality and family group
and writes one record. `multiomics count` runs it for a guide design.
  --input PATH --out-dir DIR
  --method sceptre|normalisr [sceptre]  Normalisr uses high MOI and RNA only
  --normalisr-mode covariate|ignore [covariate]  adjust for other targets or omit them
  --covariates LIST --factor-covariates LIST  optional for both methods
  --guides PATH      header TSV: id, target, non_targeting (0|1); every guide of the guide modality
  --targets PATH     header TSV: target, kind (discovery|negative); the targets that may be tested
  --moi low|high     low: non-targeting cells as controls, permutations
                     high: complement controls, conditional resampling for SCEPTRE only
  --modalities LIST  of rna, atac, protein [every one present for SCEPTRE, rna for Normalisr]
  --pairs PATH       header TSV: feature, target, kind; replaces the pairs below (one modality)
  --tests LIST       independent families (rna,sites,peaks) instead of --pairs/--modalities
  --rna-pairs PATH   listed gene IDs. Use --rna-feature-key index for index names
  --guide-sites PATH --chrom-sizes PATH   target, chrom, position (1-based), tab-separated
  --fragments PATH [--barcode-translate PATH] --sites-width N [4001, odd]
  --peaks-window N   inclusive radius in bases [1000000]
  --FAMILY-covariates LIST    numeric columns or log1p(COLUMN)
  --FAMILY-tail-calibration none|non-targeting --FAMILY-calibration-folds N
  --FAMILY-adaptive-empirical yes --FAMILY-prior-m N --FAMILY-prior-r N --FAMILY-confirmation-seed N
  --atac-positive-controls none|promoter [none]
                     promoter: also test target-overlapping promoter peaks as a fixed-budget
                     positive family; needs --gtf PATH and --chrom-sizes PATH (or FASTA .fai).
                     Gene-record TSS, 2000 bp upstream through 500 bp downstream, strand-aware;
                     both end bases included, clipped to the reference chromosome.
  --device cpu|cuda [cpu]  CUDA requires an empirical high-MOI CRT and one visible GPU
  --tail-calibration none|non-targeting [none] --calibration-folds N [5]
  --adaptive-empirical yes --prior-m N --prior-r N --confirmation-seed N  CUDA discovery list
  --log-depth yes|no  include log depth in the SCEPTRE design (off for sites by default)
  --log-detected yes|no  the detected-feature covariate of differential (always off for sites)
  --null-model direct|sceptre --budgets LIST --screen P --confirm-draws N --effect-fits significant|all|none
  For CUDA set --approximation no --sequential-screen no --early-stop-p 0
  --guide-mod NAME [guide] --guide-calls-column NAME [guide_call]
  --min-nonzero N [7] --alpha A [0.1] --seed S [0] --threads N [8]
  --association-compat none|sceptre [none]
                     sceptre: SCEPTRE's documented defaults without its first-stage return, for
                     every family: the SCEPTRE null, one set of resamples per target, its
                     skew-normal acceptance (--fit-check ks), no confirmation draws, no screen
                     or early stop, and its default covariates, with an obs column `capture` of
                     several values as the batch (differential --association-compat)

Requested pairs, for each modality:
  discovery  every target of kind discovery against every tested feature;
  negative   every target of kind negative (non-targeting guides) against every tested feature;
  positive   (rna) a discovery target against the gene of the same name, when there is one; such
             a pair is left out of the discovery family. With --atac-positive-controls promoter,
             each discovery target is also tested against every overlapping ATAC peak; those
             pairs are left out of ATAC discovery. ATAC var must contain chrom, chromStart and
             chromEnd (0-based, half-open). Multiple annotated genes of the same target name
             contribute their promoter windows; a target/peak pair is listed only once.
A tested feature has a nonzero count in at least --min-nonzero cells: fewer can never pass the
test's own requirement. The discovery and negative pairs are requested without a list
(`differential --targets`): the pairs that pass the test's requirement on cells with a nonzero
count (pair QC) are tested, and the others are counted by target, kind and reason. The positive
families are lists (pairs/rna_positive.tsv and, when requested, pairs/atac_positive.tsv).
Normalisr uses a two-sided analytical test for every family without draws or a seed.
For SCEPTRE with the default settings, positive controls run with fixed budgets (--sequential-screen no
--early-stop-p 0 --approximation no). All families use --fit-check strict. Discovery and
negative families use automatic confirmation draws, 10*(last budget+1)-1 (199999 with
the default budgets 499,4999,19999), when a sound fitted tail is beyond the last budget's
reach. Rejected tail fits use empirical p-values; positive families use no approximation.
SCEPTRE keys draws by seed, feature and target (--stream-keys identity).
For both methods adjusted p-values are computed within each family over the pairs that pass pair QC
(--adjustment-family tested).

Outputs, for each test: NAME/tables/NAME.tsv (the pairs that passed pair QC; every pair of a
list), NAME/tables/NAME.tally.tsv (no list: pairs by target and kind, requested, passing and
failing by reason) and NAME/run_record.json; and run_record.json with the command of each test
(results.tests.NAME.argv), pairs requested, tested and failed by reason, the size of each family,
discoveries, cells per target and cells with several guides.
The command fails when no requested pair could be tested.
)";
}

namespace {

struct Guide {
  std::string target;
  bool non_targeting = false;
};

struct Test {
  std::string name, modality, families;
  std::string pairs_path;  // a list of pairs; empty: every target against every tested feature
  bool fixed_budgets = false;
  int64_t pairs = 0;
  std::string not_run;    // the reason, when the test has no pairs
  std::string leave_out{};  // without a list: a pairs file whose pairs are not requested
  int64_t left_out = 0;
};

std::vector<std::vector<std::string>> read_table(const std::string& path, const std::string& header, const std::string& what) {
  LineReader in(path);
  std::string line;
  if (!in.next(line) || trim(line) != header) {
    std::string shown = header;
    std::replace(shown.begin(), shown.end(), '\t', ' ');
    fail(what + " header must be the tab-separated columns: " + shown + " (" + path + ")");
  }
  const size_t width = split(header, '\t').size();
  std::vector<std::vector<std::string>> rows;
  while (in.next(line)) {
    if (trim(line).empty()) continue;
    auto f = split(trim(line), '\t');
    if (f.size() != width) fail("malformed " + what + " row: " + line);
    rows.push_back(std::move(f));
  }
  return rows;
}

std::string join_list(const std::vector<std::string>& items, const std::string& separator) {
  std::string out;
  for (const auto& item : items) out += (out.empty() ? "" : separator) + item;
  return out;
}

struct PairWriter {
  std::ofstream out;
  std::string path;
  int64_t rows = 0;
  explicit PairWriter(const std::string& p) : out(p), path(p) {
    if (!out) fail("cannot write pairs: " + p);
    out << "feature\ttarget\tkind\n";
  }
  void add(const std::string& feature, const std::string& target, const char* kind) {
    out << feature << '\t' << target << '\t' << kind << '\n';
    ++rows;
  }
  void close() {
    out.close();
    if (!out) fail("failed while writing pairs: " + path);
  }
};

// Both a single association request and a named group of families expose
// their child flags. Keep the affected names and any control warning together.
void summarize_warnings(Value& results, int64_t held) {
  bool adaptive = false;
  std::vector<std::string> exceeded;
  for (const auto& test : results.find("tests")->items()) {
    if (const auto* flag = test.second.find("prior_exceeded")) {
      adaptive = true;
      if (flag->as_bool()) exceeded.push_back(test.first);
    }
  }
  if (adaptive) results["prior_exceeded"] = !exceeded.empty();
  std::vector<std::string> warnings;
  if (held) warnings.push_back("WARNING: " + std::to_string(held) + " held-out controls pass after calibration");
  if (!exceeded.empty()) {
    const auto message = "WARNING: The adaptive plan for " + join_list(exceeded, ", ") +
        " may be too small. The pilot cutoff exceeded 1.5 times the planned threshold. "
        "Screening may have missed discoveries. Review prior_r and prior_m before interpreting results.";
    results["prior_warning"] = message;
    warnings.push_back(message);
  }
  if (!warnings.empty()) results["warning"] = join_list(warnings, " ");
}

}  // namespace

static int run_association_impl(const Args& args, bool validate_only, Value* result = nullptr) {
  if (!rapidglm_enabled()) fail("RapidGLM is disabled; rebuild with -DMSA_WITH_RAPIDGLM=ON at the manifest pin");
  const std::string input = args.require("input"), out_dir = args.require("out-dir");
  const std::string guides_path = args.require("guides"), targets_path = args.require("targets");
  const std::string moi = args.require("moi");
  if (moi != "low" && moi != "high") fail("--moi must be low or high");
  const std::string guide_mod = args.get("guide-mod", "guide"), calls_name = args.get("guide-calls-column", "guide_call");
  const std::string supplied_pairs = args.get("pairs", "");
  const std::string atac_positive = args.get("atac-positive-controls", "none");
  const std::string positive_gtf = args.get("gtf", ""), positive_chrom_sizes = args.get("chrom-sizes", "");
  const std::string association_compat = args.get("association-compat", "none");
  if (association_compat != "none" && association_compat != "sceptre")
    fail("--association-compat must be none or sceptre");
  const bool sceptre_set = association_compat == "sceptre";
  if (atac_positive != "none" && atac_positive != "promoter")
    fail("--atac-positive-controls must be none or promoter");
  if (atac_positive == "promoter" && (positive_gtf.empty() || positive_chrom_sizes.empty()))
    fail("--atac-positive-controls promoter needs --gtf and --chrom-sizes");
  if (atac_positive == "none" && (!positive_gtf.empty() || !positive_chrom_sizes.empty()))
    fail("--gtf and --chrom-sizes need --atac-positive-controls promoter");
  if (atac_positive == "promoter" && !supplied_pairs.empty())
    fail("--atac-positive-controls promoter cannot be combined with --pairs");
  const int64_t min_nonzero = args.get_int("min-nonzero", 7);
  if (min_nonzero < 1) fail("--min-nonzero must be positive");
  const std::string alpha_text = args.get("alpha", "0.1");
  const double alpha = args.get_double("alpha", 0.1);
  if (!(alpha > 0 && alpha < 1)) fail("--alpha must be in (0, 1)");
  const int64_t threads = args.get_int("threads", 8), seed = args.get_int("seed", 0);
  if (threads < 1) fail("threads must be positive");
  auto requested_modalities = args.get_list("modalities");
  const auto method = args.get("method", "sceptre");
  const bool normalisr = method == "normalisr";
  if (!normalisr && method != "sceptre") fail("--method must be sceptre or normalisr");
  std::map<std::string, std::string> normalisr_options;
  if (normalisr) {
    if (requested_modalities.empty()) requested_modalities.push_back("rna");
    if (moi != "high" || requested_modalities != std::vector<std::string>{"rna"} ||
        sceptre_set || atac_positive != "none") fail("Normalisr requires high MOI, RNA only and no SCEPTRE preset");
    const auto mode = args.get("normalisr-mode", "covariate");
    if (mode != "covariate" && mode != "ignore") fail("--normalisr-mode must be covariate or ignore");
    normalisr_options["normalisr-mode"] = mode;
    for (const auto* name : {"covariates", "factor-covariates"})
      if (args.has(name)) normalisr_options[name] = args.get(name, "");
  }
  std::map<std::string, std::string> sceptre_options;
  if (!normalisr) {
    for (const auto* name : {"covariates", "factor-covariates", "log-depth", "device", "tail-calibration",
                             "calibration-folds", "null-model", "approximation", "confirm-draws", "budgets",
                             "log-detected", "early-stop-p", "sequential-screen", "screen", "effect-fits", "adaptive-empirical",
                             "prior-m", "prior-r", "confirmation-seed"})
      if (args.has(name)) sceptre_options[name] = args.get(name, "");
  }
  if (args.has("feature-key")) {
    const auto key = args.require("feature-key");
    if (key != "index" && key != "gene_ids") fail("--feature-key must be index or gene_ids");
  }
  const auto unused = args.unused();
  if (!unused.empty()) fail("unmapped/unused association option: --" + unused.front());
  if (validate_only) return 0;  // No inputs or outputs needed for generic option validation.
  if (args.get_bool("adaptive-empirical", false) && supplied_pairs.empty())
    fail("adaptive empirical requires a discovery pair list");
  if (file_exists(join_path(out_dir, "run_record.json"))) fail("association output already exists; use a fresh directory");

  // The controls and the resampling follow from the declared MOI.
  const std::string control_group = moi == "high" ? "complement" : "nt_cells";
  const std::string mechanism = normalisr ? "none" : moi == "high" ? "crt" : "permutations";

  RunRecord rec;
  rec.params()["command_line_options"] = args.as_value();
  auto& p = rec.params()["resolved"];
  p["moi"] = moi;
  p["control_group"] = control_group;
  p["control_definition"] = moi == "high"
      ? "complement: a target's controls are the cells that carry none of its guides; every cell enters with its full guide set"
      : "nt_cells: the controls are the cells that carry a non-targeting guide; cells with more than one guide are left out by the test";
  p["resampling_mechanism"] = mechanism;
  p["min_nonzero"] = min_nonzero;
  p["alpha"] = alpha;
  p["seed"] = seed;
  p["threads"] = threads;
  p["guide_modality"] = guide_mod;
  p["guide_calls_column"] = calls_name;
  p["rapidglm_tag"] = rapidglm_tag();
  p["tested_feature_rule"] = "a feature with a nonzero count in at least min_nonzero cells";
  if (args.has("association-compat")) p["association_compat"] = association_compat;
  if (normalisr) {
    p["method"] = method;
    p["normalisr_mode"] = normalisr_options.at("normalisr-mode");
    p["positive_family"] = "same analytic test, separate adjustment";
  } else {
    if (sceptre_set) p["reuse_draws"] = true;
    p["positive_family"] = sceptre_set ? "the settings of the other families"
                                       : "fixed budgets: --sequential-screen no --early-stop-p 0 --approximation no";
    p["fit_check"] = sceptre_set ? "ks" : "strict";
    p["confirmation_rule"] = sceptre_set ? "none: confirm_draws 0 for every family"
                                         : "automatic: 10*(last budget+1)-1 for discovery and negative families; 0 for fixed-budget positive controls";
    p["stream_keys"] = "identity";
  }
  if (!sceptre_options.empty()) {
    if (sceptre_options.count("confirm-draws"))
      p["confirmation_rule"] = "explicit confirmation draws " + sceptre_options.at("confirm-draws");
    // Without the approximation there is nothing to confirm.
    if (!sceptre_set && sceptre_options.count("approximation") && !args.get_bool("approximation", true))
      p["confirmation_rule"] = "none: confirm_draws 0";
    if (sceptre_options.count("adaptive-empirical") && args.get_bool("adaptive-empirical", false))
      p["confirmation_rule"] = "adaptive empirical screening with an independent confirmation seed";
  }
  p["adjustment_family"] = "tested";
  if (atac_positive == "promoter") {
    p["atac_positive_controls"] = atac_positive;
    p["atac_promoter_definition"] = "gene-record TSS (start on +, end-1 on -), 2000 bp upstream through 500 bp downstream inclusive; 0-based half-open windows clipped to the reference chromosome; any overlapping peak; one pair per target/peak";
    p["atac_promoter_upstream_bp"] = 2000;
    p["atac_promoter_downstream_bp"] = 500;
  }
  p["multiple_testing"] = "Benjamini-Hochberg within each family over the pairs that pass pair QC; a discovery has an "
                          "adjusted p-value at or below alpha";

  rec.begin_stage("load_inputs");
  rec.add_input("analysis_input", input, true);
  rec.add_input("guides", guides_path, true);
  rec.add_input("targets", targets_path, true);
  p["guides_sha256"] = sha256_file(guides_path);
  p["targets_sha256"] = sha256_file(targets_path);

  std::map<std::string, Guide> guides;
  std::map<std::string, std::vector<std::string>> guides_of;  // target -> guides
  for (const auto& row : read_table(guides_path, "id\ttarget\tnon_targeting", "guides")) {
    if (row[0].empty() || row[1].empty() || (row[2] != "0" && row[2] != "1")) fail("malformed guides row for " + row[0]);
    if (!guides.emplace(row[0], Guide{row[1], row[2] == "1"}).second) fail("guide listed twice: " + row[0]);
    guides_of[row[1]].push_back(row[0]);
  }
  std::vector<std::string> discovery_targets, negative_targets;
  std::set<std::string> testable;
  for (const auto& row : read_table(targets_path, "target\tkind", "targets")) {
    const auto it = guides_of.find(row[0]);
    if (it == guides_of.end()) fail("target without guides in the guides table: " + row[0]);
    if (!testable.insert(row[0]).second) fail("target listed twice: " + row[0]);
    if (row[1] != "discovery" && row[1] != "negative") fail("target kind must be discovery or negative: " + row[0]);
    for (const auto& id : it->second)
      if (guides.at(id).non_targeting != (row[1] == "negative"))
        fail("a negative target holds only non-targeting guides and a discovery target none: " + row[0]);
    (row[1] == "negative" ? negative_targets : discovery_targets).push_back(row[0]);
  }
  if (discovery_targets.empty()) fail("the targets table names no discovery target");
  int64_t ineligible_guides = 0;
  for (const auto& guide : guides) ineligible_guides += !testable.count(guide.second.target);

  MuData m = read_h5mu(input);
  const AnnData* g = find_named(m.mods, guide_mod);
  if (!g) fail("guide modality not found: " + guide_mod);
  const Column* calls_column = g->obs.find(calls_name);
  if (!calls_column) calls_column = m.obs.find(calls_name);
  if (!calls_column) fail("guide-call column is absent from the guide modality and the global observations: " + calls_name);
  const auto calls = calls_column->labels();

  // Cells by what they carry. A target's cells are those with any of its guides.
  std::map<std::string, int64_t> cells_of;
  for (const auto& target : testable) cells_of[target] = 0;
  int64_t no_guide = 0, one_guide = 0, several_guides = 0, several_targets = 0, with_ineligible = 0;
  std::map<int64_t, int64_t> guides_per_cell;
  for (const auto& call : calls) {
    std::set<std::string> ids, labels;
    bool ineligible = false;
    if (!call.empty() && call != "none")
      for (const auto& id : split(call, '|')) {
        const auto it = guides.find(id);
        if (it == guides.end() || !ids.insert(id).second) fail("unknown or repeated guide call: " + id);
        labels.insert(it->second.target);
        ineligible = ineligible || !testable.count(it->second.target);
      }
    for (const auto& label : labels)
      if (testable.count(label)) ++cells_of[label];
    ++guides_per_cell[static_cast<int64_t>(ids.size())];
    no_guide += ids.empty();
    one_guide += ids.size() == 1;
    several_guides += ids.size() > 1;
    several_targets += labels.size() > 1;
    with_ineligible += ineligible;
  }
  auto& r = rec.results();
  if (moi == "high") {
    for (const auto& target : discovery_targets) r["target_guides"][target] = guides_of.at(target);
  }
  r["cells"] = static_cast<int64_t>(calls.size());
  r["cells_without_guides"] = no_guide;
  r["cells_with_one_guide"] = one_guide;
  r["cells_with_several_guides"] = several_guides;
  r["cells_with_guides_of_several_targets"] = several_targets;
  r["cells_with_an_ineligible_guide"] = with_ineligible;
  for (const auto& kv : guides_per_cell) r["guides_per_cell"][std::to_string(kv.first)] = kv.second;
  r["guides"] = static_cast<int64_t>(guides.size());
  r["ineligible_guides"] = ineligible_guides;
  r["ineligible_guide_policy"] = "kept in every cell's guide set and in the calls; never the target of a pair";
  r["targets"] = static_cast<int64_t>(discovery_targets.size());
  r["negative_control_targets"] = static_cast<int64_t>(negative_targets.size());
  for (const auto& kv : cells_of) r["cells_per_target"][kv.first] = kv.second;
  // Created here so that no later insertion moves an entry that is being filled.
  for (const char* key : {"features", "positive_controls", "tests", "discoveries", "pairs_tested_by_family"})
    r[key] = Value::dict();

  std::vector<std::string> modalities;
  for (const char* name : {"rna", "atac", "protein"}) {
    const bool present = find_named(m.mods, name) != nullptr;
    if (requested_modalities.empty() ? present : std::count(requested_modalities.begin(), requested_modalities.end(), name) > 0) {
      if (!present) fail(std::string("modality not in the object: ") + name);
      modalities.push_back(name);
    }
  }
  for (const auto& name : requested_modalities)
    if (name != "rna" && name != "atac" && name != "protein") fail("--modalities takes rna, atac and protein (got " + name + ")");
  if (modalities.empty()) fail("the object has none of the modalities rna, atac, protein");
  if (!supplied_pairs.empty() && modalities.size() != 1)
    fail("--pairs applies to one modality: name it with --modalities");
  if (atac_positive == "promoter" && std::find(modalities.begin(), modalities.end(), "atac") == modalities.end())
    fail("--atac-positive-controls promoter needs the atac modality in this request");
  p["modalities"] = modalities;
  p["pairs_source"] = supplied_pairs.empty() ? "every target of the targets table against every tested feature, without a list"
                                             : "supplied file";
  rec.end_stage();

  // The pairs of every test.
  rec.begin_stage("write_pairs");
  make_dirs(out_dir);
  std::vector<Test> tests;
  if (!supplied_pairs.empty()) {
    rec.add_input("pairs", supplied_pairs, true);
    make_dirs(join_path(out_dir, "pairs"));
    p["supplied_pairs_sha256"] = sha256_file(supplied_pairs);
    const std::string modality = modalities.front();
    Test main{"association_" + modality, modality, "discovery,negative", join_path(out_dir, "pairs/" + modality + ".tsv")};
    Test positive{"association_" + modality + "_positive", modality, "positive",
                  join_path(out_dir, "pairs/" + modality + "_positive.tsv"), true};
    PairWriter main_out(main.pairs_path), positive_out(positive.pairs_path);
    const bool by_id = args.get("feature-key", "index") == "gene_ids";
    std::set<std::string> ids;
    if (by_id) {
      if (modality != "rna") fail("--feature-key gene_ids requires RNA");
      const auto* column = find_named(m.mods, modality)->var.find("gene_ids");
      if (!column) fail("RNA object lacks gene_ids");
      for (const auto& id : column->labels())
        if (id.empty() || !ids.insert(id).second) fail("empty or ambiguous gene ID: " + id);
    }
    for (const auto& row : read_table(supplied_pairs, "feature\ttarget\tkind", "pairs")) {
      if (args.get_bool("adaptive-empirical", false) && row[2] != "discovery")
        fail("adaptive empirical accepts discovery pairs only");
      if (by_id && !ids.count(row[0])) fail("unknown gene ID in pair list: " + row[0]);
      if (!testable.count(row[1])) fail("a pair names a target that is not eligible for tests: " + row[1]);
      if (row[2] != "discovery" && row[2] != "negative" && row[2] != "positive") fail("invalid pair kind: " + row[2]);
      (row[2] == "positive" ? positive_out : main_out).add(row[0], row[1], row[2].c_str());
    }
    main_out.close();
    positive_out.close();
    main.pairs = main_out.rows;
    positive.pairs = positive_out.rows;
    if (!main.pairs) main.not_run = "the supplied pairs hold no discovery or negative pair";
    if (!positive.pairs) positive.not_run = "the supplied pairs hold no positive pair";
    tests.push_back(main);
    tests.push_back(positive);
  } else {
    for (const auto& modality : modalities) {
      const AnnData& a = *find_named(m.mods, modality);
      const CsrMatrix& counts = a.counts();
      std::vector<int64_t> nonzero_cells(static_cast<size_t>(a.n_vars()), 0);
      for (size_t k = 0; k < counts.indices.size(); ++k)
        if (counts.data[k] != 0) ++nonzero_cells[static_cast<size_t>(counts.indices[k])];
      std::vector<std::string> features;
      const std::set<std::string> names(a.var.index.begin(), a.var.index.end());
      for (size_t j = 0; j < nonzero_cells.size(); ++j)
        if (nonzero_cells[j] >= min_nonzero) features.push_back(a.var.index[j]);
      auto& f = r["features"][modality];
      f["in_object"] = a.n_vars();
      f["tested"] = static_cast<int64_t>(features.size());
      f["left_out_below_min_nonzero"] = a.n_vars() - static_cast<int64_t>(features.size());

      // Every target against every tested feature, requested without a list of the pairs.
      Test main{"association_" + modality, modality, "discovery,negative", ""};
      if (modality == "rna") {
        make_dirs(join_path(out_dir, "pairs"));
        Test positive{"association_rna_positive", modality, "positive", join_path(out_dir, "pairs/rna_positive.tsv"), true};
        PairWriter positive_out(positive.pairs_path);
        const std::set<std::string> tested(features.begin(), features.end());
        std::vector<std::string> without_gene;
        for (const auto& target : discovery_targets) {
          if (names.count(target)) {
            positive_out.add(target, target, "positive");
            main.left_out += tested.count(target);  // its own gene is a positive control
          } else {
            without_gene.push_back(target);
          }
        }
        positive_out.close();
        positive.pairs = positive_out.rows;
        if (!positive.pairs) positive.not_run = "no target's label is a gene of the rna modality";
        r["positive_controls"]["targets_without_a_gene_of_that_name"] = without_gene;
        // A positive pair is left out of the discovery family: the request names the file.
        if (main.left_out) main.leave_out = positive.pairs_path;
        tests.push_back(positive);
      }
      if (modality == "atac" && atac_positive == "promoter") {
        make_dirs(join_path(out_dir, "pairs"));
        rec.add_input("atac_positive_gtf", positive_gtf, true);
        rec.add_input("atac_positive_chrom_sizes", positive_chrom_sizes, true);
        const ChromSizes chroms = read_chrom_sizes(positive_chrom_sizes);
        const Annotation annotation = read_gtf(positive_gtf, chroms, {});
        const Column* chr = a.var.find("chrom");
        const Column* start = a.var.find("chromStart");
        const Column* end = a.var.find("chromEnd");
        if (!chr || !start || !end)
          fail("ATAC promoter controls need var columns chrom, chromStart and chromEnd (0-based, half-open)");
        if (names.size() != a.var.index.size()) fail("ATAC promoter controls need unique peak feature names");
        auto coordinate = [](const Column& c, size_t j) -> int64_t {
          if (c.type == Column::Type::Int64) return c.i64[j];
          if (c.type == Column::Type::Int32) return c.i32[j];
          const double x = c.type == Column::Type::Float64 ? c.f64[j]
                         : c.type == Column::Type::Float32 ? c.f32[j] : std::numeric_limits<double>::quiet_NaN();
          if (!std::isfinite(x) || x < 0 || x >= static_cast<double>(std::numeric_limits<int64_t>::max()) || x != std::floor(x))
            fail("ATAC promoter peak coordinates must be nonnegative integers");
          return static_cast<int64_t>(x);
        };
        const auto chr_names = chr->labels();
        std::vector<Interval> peaks;
        for (size_t j = 0; j < a.var.index.size(); ++j) {
          Interval iv;
          iv.chrom = chroms.find(chr_names[j]); iv.start = coordinate(*start, j); iv.end = coordinate(*end, j);
          iv.name = a.var.index[j];
          if (iv.chrom < 0 || iv.start < 0 || iv.end <= iv.start || iv.end > chroms.lengths[iv.chrom])
            fail("invalid ATAC promoter peak coordinates: " + iv.name);
          peaks.push_back(std::move(iv));
        }
        Test positive{"association_atac_positive", modality, "positive", join_path(out_dir, "pairs/atac_positive.tsv"), true};
        PairWriter positive_out(positive.pairs_path);
        std::ofstream windows(join_path(out_dir, "pairs/atac_promoters.tsv"));
        if (!windows) fail("cannot write ATAC promoter windows");
        windows << "target\tgene_id\tgene_name\tchrom\tstart\tend\tstrand\ttss\n";
        const std::set<std::string> tested(features.begin(), features.end());
        std::vector<std::string> no_annotation, no_peak;
        for (const auto& target : discovery_targets) {
          std::vector<Interval> promoters;
          for (const auto& gene : annotation.genes) {
            if (gene.name != target && gene.id != target) continue;
            if (gene.strand != '+' && gene.strand != '-') fail("target gene has no strand: " + target);
            const bool reverse = gene.strand == '-';
            const int64_t tss = reverse ? gene.end - 1 : gene.start;
            Interval promoter;
            promoter.chrom = gene.chrom;
            promoter.start = std::max<int64_t>(0, tss - (reverse ? 500 : 2000));
            promoter.end = std::min<int64_t>(chroms.lengths[gene.chrom], tss + (reverse ? 2000 : 500) + 1);
            promoters.push_back(promoter);
            windows << target << '\t' << gene.id << '\t' << gene.name << '\t' << chroms.names[gene.chrom]
                    << '\t' << promoter.start << '\t' << promoter.end << '\t' << gene.strand << '\t' << tss << '\n';
          }
          if (promoters.empty()) no_annotation.push_back(target);
          int64_t n_peaks = 0;
          for (const auto& peak : peaks) {
            bool overlaps = false;
            for (const auto& promoter : promoters)
              if (peak.chrom == promoter.chrom && peak.start < promoter.end && peak.end > promoter.start) { overlaps = true; break; }
            if (!overlaps) continue;
            positive_out.add(peak.name, target, "positive");
            main.left_out += tested.count(peak.name);
            ++n_peaks;
          }
          r["positive_controls"]["atac_promoter_peaks_per_target"][target] = n_peaks;
          if (!promoters.empty() && n_peaks == 0) no_peak.push_back(target);
        }
        windows.close();
        if (!windows) fail("failed while writing ATAC promoter windows");
        positive_out.close(); positive.pairs = positive_out.rows;
        if (!positive.pairs) positive.not_run = "no peak overlaps an annotated target promoter";
        r["positive_controls"]["atac_targets_without_annotation"] = no_annotation;
        r["positive_controls"]["atac_targets_without_overlapping_peak"] = no_peak;
        r["positive_controls"]["atac_promoter_definition"] = p["atac_promoter_definition"];
        if (main.left_out) main.leave_out = positive.pairs_path;
        tests.push_back(positive);
      }
      main.pairs = static_cast<int64_t>((discovery_targets.size() + negative_targets.size()) * features.size()) - main.left_out;
      if (!main.pairs)
        main.not_run = "no feature of " + modality + " has a nonzero count in at least " + std::to_string(min_nonzero) + " cells";
      // The main test of a modality runs before its positive controls.
      if (modality == "rna" || (modality == "atac" && atac_positive == "promoter")) tests.insert(tests.end() - 1, main);
      else tests.push_back(main);
    }
  }
  m = MuData();  // each test reads the object itself
  rec.end_stage();

  // The tests, one `differential` each, and what each table holds.
  int64_t requested = 0, tested = 0, failed = 0;
  std::vector<std::string> not_evaluable;  // tests that tested no pair, said plainly at the top
  std::set<std::string> targets_tested;    // discovery targets with a tested pair in any modality
  r["tests"] = Value::dict();
  for (auto& test : tests) {
    auto& t = r["tests"][test.name];
    t["modality"] = test.modality;
    t["families"] = test.families;
    const bool fixed_budgets = test.fixed_budgets && !sceptre_set && !normalisr;
    t["fixed_budgets"] = fixed_budgets;
    const bool listed = !test.pairs_path.empty();
    if (listed) {
      t["request"] = "a list of pairs";
      t["pairs"] = test.pairs_path;
      t["pairs_sha256"] = sha256_file(test.pairs_path);
    } else {
      t["request"] = "every target of the targets table against every tested feature, without a list";
      t["pairs_left_out"] = test.left_out;
      if (!test.leave_out.empty()) t["leave_out"] = test.leave_out;
    }
    t["pairs_requested"] = test.pairs;
    requested += test.pairs;
    if (result && test.not_run.empty() && !normalisr) {
      // Complement and treatment are disjoint. Neither resampling nor calibration
      // can run when even two groups of the minimum size would exceed all cells.
      if (min_nonzero > static_cast<int64_t>(calls.size()) / 2)
        test.not_run = "fewer than twice min_nonzero cells remain after filtering";
    }
    if (!test.not_run.empty()) {
      if (result) failed += test.pairs;
      t["status"] = "not_run";
      t["evaluable"] = false;
      t["reason"] = test.not_run;
      not_evaluable.push_back(test.name);
      continue;
    }
    std::map<std::string, std::string> options = {
        {"input", input}, {"out-dir", join_path(out_dir, test.name)}, {"method", method}, {"test-id", test.name},
        {"modality", test.modality}, {"guides", guides_path}, {"guide-mod", guide_mod},
        {"guide-calls-column", calls_name}, {"moi", moi}, {"control-group", control_group},
        {"resampling-mechanism", mechanism}, {"min-nonzero", std::to_string(min_nonzero)}, {"alpha", alpha_text},
        {"stream-keys", "identity"}, {"adjustment-family", "tested"},
        {"threads", std::to_string(threads)}, {"seed", std::to_string(seed)}, {"write-object", "no"}};
    if (normalisr) {
      options.erase("resampling-mechanism");
      options.erase("stream-keys");
      options.insert(normalisr_options.begin(), normalisr_options.end());
    } else if (sceptre_set) options["association-compat"] = association_compat;
    else options["fit-check"] = "strict";
    if (args.has("feature-key")) options["feature-key"] = args.require("feature-key");
    if (listed) options["pairs"] = test.pairs_path;
    else options["targets"] = targets_path;
    if (!test.leave_out.empty()) options["leave-out"] = test.leave_out;
    if (fixed_budgets) {
      options["sequential-screen"] = "no";
      options["early-stop-p"] = "0";
      options["approximation"] = "no";
    }
    for (const auto& kv : sceptre_options) {
      // Fixed budgets use no approximation, so these controls take no confirmation draws.
      if (fixed_budgets && kv.first == "confirm-draws" && kv.second != "0") {
        if (args.get_bool("approximation", true))
          p["confirmation_rule"] = "explicit confirmation draws " + kv.second +
                                   " for discovery and negative families; 0 for fixed-budget positive controls";
        continue;
      }
      if (fixed_budgets && options.count(kv.first) && options.at(kv.first) != kv.second)
        fail("incompatible override for fixed-budget positive controls: --" + kv.first);
      options[kv.first] = kv.second;
    }
    std::vector<std::string> argv = {"differential"};
    for (const auto& kv : options) {
      argv.push_back("--" + kv.first);
      argv.push_back(kv.second);
    }
    t["argv"] = argv;
    rec.begin_stage(test.name);
    const Args test_args(options);
    if (run_differential(test_args) != 0) fail("the association test failed: " + test.name);
    rec.end_stage();

    const std::string table = join_path(out_dir, test.name + "/tables/" + test.name + ".tsv");
    t["table"] = table;
    t["table_sha256"] = sha256_file(table);
    t["record"] = join_path(out_dir, test.name + "/run_record.json");
    const bool calibrated = options.count("tail-calibration") && options.at("tail-calibration") == "non-targeting";
    const bool adaptive = test_args.get_bool("adaptive-empirical", false);
    boost::property_tree::ptree detail;
    if (calibrated || adaptive)
      boost::property_tree::read_json(t["record"].as_string(), detail);
    if (adaptive) {
      const auto& plan = detail.get_child("results.adaptive_empirical");
      t["prior_exceeded"] = plan.get<bool>("prior_exceeded");
      t["prior_r"] = plan.get<int64_t>("prior_r");
      t["prior_m"] = plan.get<int64_t>("prior_m");
    }
    if (calibrated) {
      for (const auto* k : {"family_size", "before_bh", "held_out_bh"})
        t[k] = detail.get<int64_t>(std::string("results.tail_calibration.") + k);
      for (const auto* k : {"fixed_held_out_bh", "adaptive_recounts", "held_excluded"})
        if (const auto count = detail.get_optional<int64_t>(std::string("results.tail_calibration.") + k))
          t[k] = *count;
    }
    LineReader in(table);
    std::string line;
    if (!in.next(line)) fail("empty association table: " + table);
    const auto header = split(line, '\t');
    auto column = [&](const std::string& name) {
      const auto it = std::find(header.begin(), header.end(), name);
      if (it == header.end()) fail("association table lacks column " + name);
      return static_cast<size_t>(it - header.begin());
    };
    const size_t c_target = column("target"), c_kind = column("kind"), c_valid = column("test_valid"),
                 c_q = column("p_adj_bh"), c_status = column("fit_status"), c_treated = column("nonzero_treatment");
    // size: the pairs with an adjusted p-value, which are those that passed pair QC.
    struct Family { int64_t requested = 0, size = 0, tested = 0, discoveries = 0; };
    std::map<std::string, Family> families;
    std::map<std::string, int64_t> tested_of, statuses;
    int64_t screened_out = 0;
    int64_t few_treatment = 0, few_control = 0, rows = 0;  // pairs that failed pair QC, by reason
    while (in.next(line)) {
      const auto f = split(line, '\t');
      if (f.size() != header.size()) fail("malformed association table row in " + table);
      auto& family = families[f[c_kind]];
      ++rows;
      ++family.requested;
      family.size += f[c_q] != "NA";
      const bool valid = f[c_valid] == "True";
      // A successful pilot without confirmation has no final P value.
      const bool screened = f[c_status] == "not_promoted";
      if (screened) ++screened_out;
      if (valid || screened) {
        ++family.tested;
        ++tested_of[f[c_target]];
        if (valid && f[c_q] != "NA" && (normalisr ? std::strtod(f[c_q].c_str(), nullptr) : std::stod(f[c_q])) <= alpha) ++family.discoveries;
      } else {
        ++statuses[f[c_status]];
        if (f[c_status] == "failed_pair_qc") ++(std::stod(f[c_treated]) < static_cast<double>(min_nonzero) ? few_treatment : few_control);
      }
    }
    if (!listed) {
      // The table holds the pairs that passed pair QC; the tally counts every requested pair
      // by target and kind.
      const std::string tally = join_path(out_dir, test.name + "/tables/" + test.name + ".tally.tsv");
      t["tally"] = tally;
      t["tally_sha256"] = sha256_file(tally);
      int64_t passing = 0;
      for (auto& kv : families) kv.second.requested = 0;
      for (const auto& row : read_table(tally, "target\tkind\trequested\tpassing\tfew_treatment\tfew_control", "tally")) {
        families[row[1]].requested += std::stoll(row[2]);
        passing += std::stoll(row[3]);
        few_treatment += std::stoll(row[4]);
        few_control += std::stoll(row[5]);
      }
      if (few_treatment + few_control) statuses["failed_pair_qc"] += few_treatment + few_control;
      int64_t counted = 0;
      for (const auto& kv : families) counted += kv.second.requested;
      if (counted != test.pairs || passing != rows) fail("the tally of " + test.name + " does not match its request and table");
    }
    int64_t test_tested = 0, test_rows = 0;
    for (const auto& kv : families) {
      auto& j = t["by_family"][kv.first];
      j["pairs_requested"] = kv.second.requested;
      j["pairs_tested"] = kv.second.tested;
      j["pairs_failed"] = kv.second.requested - kv.second.tested;
      j["family_size"] = kv.second.size;
      j["discoveries"] = kv.second.discoveries;
      j["evaluable"] = kv.second.tested > 0;
      if (!kv.second.tested) j["reason"] = "no pair of this family passed the test's requirements; see pairs_failed_by_status";
      r["discoveries"][test.modality][kv.first] = kv.second.discoveries;
      r["pairs_tested_by_family"][test.modality][kv.first] = kv.second.tested;
      test_tested += kv.second.tested;
      test_rows += kv.second.requested;
    }
    if (adaptive) {
      t["screened_not_promoted"] = screened_out;
      t["confirmed"] = test_tested - screened_out;
    }
    for (const auto& kv : statuses) t["pairs_failed_by_status"][kv.first.empty() ? "unnamed" : kv.first] = kv.second;
    // few_treatment: too few treated cells with a nonzero count; few_control: enough of those,
    // too few control cells with one.
    t["pairs_failed_pair_qc_by_reason"]["few_treatment"] = few_treatment;
    t["pairs_failed_pair_qc_by_reason"]["few_control"] = few_control;
    std::vector<std::string> untested;
    for (const auto& target : test.families == "positive" ? std::vector<std::string>{} : discovery_targets)
      if (!tested_of.count(target)) untested.push_back(target);
    for (const auto& kv : tested_of) t["pairs_tested_per_target"][kv.first] = kv.second;
    if (!test_tested) not_evaluable.push_back(test.name);
    if (test.families != "positive") {
      for (const auto& target : discovery_targets)
        if (tested_of.count(target)) targets_tested.insert(target);
      t["targets_tested"] = static_cast<int64_t>(discovery_targets.size() - untested.size());
      t["targets_without_a_tested_pair"] = untested;
    }
    t["pairs_tested"] = test_tested;
    t["pairs_failed"] = test_rows - test_tested;
    t["status"] = test_tested ? "evaluated" : "not_evaluable";
    t["evaluable"] = test_tested > 0;
    if (!test_tested) t["reason"] = "no pair passed the test's requirements; see pairs_failed_by_status";
    tested += test_tested;
    failed += test_rows - test_tested;
  }
  r["pairs_requested"] = requested;
  r["pairs_tested"] = tested;
  r["pairs_failed"] = failed;
  std::vector<std::string> targets_untested;
  for (const auto& target : discovery_targets)
    if (!targets_tested.count(target)) targets_untested.push_back(target);
  r["targets_with_a_tested_pair"] = static_cast<int64_t>(targets_tested.size());
  r["targets_without_a_tested_pair"] = targets_untested;
  r["tests_not_evaluable"] = not_evaluable;
  const std::string nothing = "The association stage tested no pair: no requested pair passed the test's requirements "
                              "(for example too few cells with a nonzero count for every target). This is not a "
                              "perturbation analysis of the screen.";
  r["status"] = tested ? "evaluated" : "not_evaluable";
  r["evaluable"] = tested > 0;
  if (!tested) r["reason"] = nothing;
  int64_t held = 0;
  for (const auto& test : r.find("tests")->items())
    if (const auto* n = test.second.find("held_out_bh")) held += n->as_int();
  summarize_warnings(r, held);
  // The summary `count` copies into its record and outs/summary.json: the numbers, no paths.
  Value summary = Value::dict();
  for (const char* key : {"status", "evaluable", "reason", "prior_exceeded", "prior_warning", "warning"})
    if (const Value* v = r.find(key)) summary[key] = *v;
  for (const char* key : {"method", "normalisr_mode", "moi", "control_group", "control_definition", "resampling_mechanism", "modalities", "min_nonzero",
                          "alpha", "seed", "rapidglm_tag", "pairs_source", "tested_feature_rule", "positive_family",
                          "stream_keys", "adjustment_family", "association_compat", "reuse_draws", "fit_check",
                          "confirmation_rule", "multiple_testing"})
    if (const Value* v = p.find(key)) summary[key] = *v;
  for (const char* key : {"pairs_requested", "pairs_tested", "pairs_failed", "targets_with_a_tested_pair",
                          "targets_without_a_tested_pair", "tests_not_evaluable", "discoveries", "pairs_tested_by_family", "cells",
                          "cells_without_guides", "cells_with_one_guide", "cells_with_several_guides",
                          "cells_with_guides_of_several_targets", "cells_with_an_ineligible_guide", "guides",
                          "ineligible_guides", "ineligible_guide_policy", "targets", "negative_control_targets",
                          "cells_per_target", "target_guides", "features", "positive_controls"})
    if (const Value* v = r.find(key)) summary[key] = *v;
  summary["tests"] = Value::dict();
  for (const auto& test : tests) {
    const Value* t = r.find("tests")->find(test.name);
    auto& s = summary["tests"][test.name];
    for (const char* key : {"status", "evaluable", "reason", "modality", "families", "fixed_budgets", "request",
                            "prior_exceeded", "prior_r", "prior_m", "screened_not_promoted", "confirmed", "fixed_held_out_bh", "adaptive_recounts", "held_excluded",
                            "family_size", "before_bh", "held_out_bh", "pairs_left_out", "pairs_requested", "pairs_tested", "pairs_failed", "pairs_failed_by_status",
                            "pairs_failed_pair_qc_by_reason", "by_family", "targets_tested",
                            "targets_without_a_tested_pair", "pairs_sha256", "table_sha256", "tally_sha256"})
      if (const Value* v = t->find(key)) s[key] = *v;
  }
  std::ofstream summary_out(join_path(out_dir, "association_summary.json"));
  summary_out << summary.to_json(2) << "\n";
  summary_out.close();
  if (!summary_out) fail("cannot write " + join_path(out_dir, "association_summary.json"));
  rec.write_json(join_path(out_dir, "run_record.json"));
  if (result) *result = summary;
  if (!tested && !result) fail(nothing + " The record is " + join_path(out_dir, "run_record.json") + ".");
  return 0;
}

#include "association_families.hpp"

int run_association(const Args& args) {
  if (args.has("tests")) return run_families(args, false, {});
  return run_association_impl(args, false);
}
void validate_association_options(const Args& args, const std::string& targets_text) {
  if (args.has("tests")) (void)run_families(args, true, targets_text);
  else {
    check_cuda(args);
    (void)run_association_impl(args, true);
  }
}
}  // namespace msa
