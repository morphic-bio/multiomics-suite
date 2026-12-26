#include <algorithm>
#include <fstream>
#include <iomanip>
#include <numeric>

#include "msa/analysis_stage.hpp"
#include "msa/markers.hpp"
#include "msa/normalize.hpp"
#include "msa/perturbation.hpp"
#include "msa/record.hpp"
#include "msa/reduce.hpp"
#include "msa/textio.hpp"
namespace msa {
std::string perturbation_usage() {
  return R"(multiomics-analyze perturbation --input F.h5mu --out-dir DIR
  --layer counts|X [counts; raw nonnegative counts normalized internally]
  --gene-column COLUMN [var index] --threads [8] --seed [0]
  --mixscape yes|no [yes when --target-column is given]
  --target-column COLUMN --control LABEL [NT] --perturbation-type KO|KD|perturbed [KO]
    perturbed labels activation/drug responses without claiming knockdown/knockout;
    this changes the class label only, not the signature, model or threshold.
  --unlabelled-cells error|drop [error]  cells with an empty or missing --target-column label:
                              error stops; drop leaves them out of every step (count recorded)
  --signature-split COLUMN     nearest NT controls restricted within this split
  --classification-split COLUMN  optional; default pooled, as in Seurat vignette
  --embedding KEY|computed [computed]  the embedding in which the control neighbours are found.
                              computed: the stage's own PCA of --hvg variable genes on the labelled
                              cells. KEY: an existing rna.obsm, its first --pcs columns
  --pcs [40] --hvg [2000] --neighbors [20]
  --signature-features de|variable|all [de]  the features the signature object holds. de: the
                              Mixscape genes of the classified targets. variable: the variable genes
                              of the RNA modality (var highly_variable, in the order of
                              highly_variable_rank when present; the stage's own with --embedding
                              computed; every feature when the modality marks none), then the Mixscape
                              genes outside them: what Seurat's CalcPerturbSig(features = NULL) and
                              RunMixscape leave in the signature assay. all: every RNA feature (a
                              dense cells x features matrix). The signature of a gene, and with it
                              the classes, is the same under each
  --min-de-genes [5] --min-cells [5] --iterations [10] --logfc [0.25] --de-pvalue [0.05]
  --mixscape-de-test suite|seurat5 [suite]  the test that selects the differential genes of a target
                              (and of a class for the LDA). suite: Wilcoxon without continuity
                              correction, detection fractions as they are. seurat5: as Seurat's
                              FindMarkers runs it for RunMixscape: continuity correction, its tie
                              correction (see --effect-ties below-largest), fractions rounded to
                              three decimals before the minimum of 0.1
  --mixscape-em-start three|r [three]  start of the two-component fit of a target. three: mixing
                              proportions 0.25, 0.5 and 0.75, the fit with the best likelihood. r: the
                              one start Seurat's RunMixscape has in effect, 0.41640 (control) and
                              0.58360 (perturbed): R's first two uniforms after set.seed(1),
                              normalized (its cell lookup seeds the generator with 1 before each fit)
  --mixscape-em-at-cap unclassified|classify [unclassified]  a fit that reaches 5,000 iterations
                              without meeting its tolerance. unclassified: the cells of the target are
                              Unclassified. classify: they are classified from the fit at the cap, as
                              RunMixscape does (status ..._em_at_cap)
  --mixscape-lda-genes target|class [target]  the genes whose signature gives a class its LDA
                              components. target: the Mixscape genes of the target (all its cells
                              against the controls). class: the differential genes of the classified
                              cells of the target against the controls, recomputed with the same
                              test, as Seurat's PrepLDA does; the components of each class are then
                              also written (X_mixscape_lda_components, tables/mixscape_lda_genes.tsv)
  --mixscape-compat none|seurat5 [none]  seurat5: Seurat 5.3.0 at its own defaults:
                              CalcPerturbSig(ndims = 15, features = NULL; num.neighbors has no
                              default, the Mixscape vignette's 20), RunMixscape(min.de.genes = 5,
                              min.cells = 5, iter.num = 10, logfc.threshold = 0.25) with mixtools
                              2.0.0, and PrepLDA(npcs = 10, logfc.threshold = 0.25) with RunLDA. Sets
                              --embedding X_pca (the RNA PCA of the run) --pcs 15 --neighbors 20
                              --signature-features variable --min-de-genes 5 --min-cells 5
                              --iterations 10 --logfc 0.25 --de-pvalue 0.05 --mixscape-de-test seurat5
                              --mixscape-em-start r --mixscape-em-at-cap classify
                              --mixscape-lda-genes class --lda-pcs 10. Each can be overridden.
                              The earlier reference chain: --pcs 10 --signature-features all
  --lda yes|no [yes] --lda-pcs [10]
  --effects yes|no [yes with Mixscape] --effect-cluster COLUMN [pooled]
  --effect-modalities rna,protein,atac [available modalities]
  Effect tests: each original target vs NT within stratum; RNA shifted-log,
  protein per-cell CLR, ATAC log-TFIDF. A feature is tested when it passes the
  rules below; untested features are not listed. RNA and protein: two-sided
  Wilcoxon. padj is BH over the features that pass the detection rules (those
  under --effect-logfc count as P=1), padj_bonferroni P times all features of
  the modality.
  --effect-compat none|seurat5|seurat4 [none]  the set of the single options below:
                              none: min-pct 0.01, logfc 0.1, fold change log2((sum(expm1)+1)/n), 10
                                detecting cells, fractions as they are, no continuity correction,
                                --min-cells cells per arm (the suite's set)
                              seurat5: Seurat 5.3.0 FindMarkers(ident.1 = target, ident.2 = control,
                                assay) at its defaults, for every modality: Wilcoxon test, min-pct
                                0.01, logfc 0.1, fold change log2((sum(expm1)+1)/n), no floor on
                                detecting cells (0), fractions rounded to three decimals, continuity
                                correction, the tie correction of its test (--effect-ties
                                below-largest), 3 cells per arm (min.cells.group). For accessibility the
                                same call on the log-TF-IDF values of a peak assay: sets
                                --effect-atac-test wilcoxon --effect-atac-min-pct 0.01
                                --effect-atac-min-feature-cells 0 --effect-atac-logfc 0.1
                                --effect-atac-fold-change signac (Signac supplies the fold change of
                                a peak assay)
                              seurat4: the documented FindMarkers defaults of Seurat 4: min-pct 0.1,
                                logfc 0.25, fold change log2(mean(expm1)+1); floor, rounding,
                                continuity and tie correction and cells per arm as under seurat5;
                                accessibility likewise with its thresholds
                              Under seurat5 and seurat4 the accessibility floors and threshold are
                              those of the Wilcoxon options (one call for every modality) unless
                              given; each accessibility option can be overridden.
  --effect-min-pct F [set]     detected in at least this fraction of the cells of either arm
  --effect-min-feature-cells N [set]  detected in at least N cells of either arm (Wilcoxon tests).
                              Seurat has no such rule in its Wilcoxon test (its min.cells.feature is
                              read by its Poisson and negative binomial tests only). Below a few
                              detecting cells the normal approximation of the rank-sum test gives P
                              values far below the exact probability.
  --effect-logfc F [set]       |log2 fold change| at least F (RNA, protein; accessibility has
                              --effect-atac-logfc)
  --effect-pct-round none|3 [set]  3: the fractions of detecting cells of the two arms are rounded to
                              three decimals as R's round does before they are compared with the
                              minimum fraction, and written rounded (every modality; Seurat's
                              FindMarkers: 0.0095 passes a minimum of 0.01)
  --effect-continuity no|yes [set]  yes: the Wilcoxon statistic is moved half a rank towards its
                              expectation before the normal approximation (R's wilcox.test and the
                              test Seurat calls)
  --effect-ties all|below-largest [set]  the groups of equal values that enter the tie correction of
                              the Wilcoxon tests. all: every group (R's wilcox.test). below-largest:
                              every group but that of the largest value among the compared cells,
                              when that value is above zero: the P values Seurat 5.3.0's FindMarkers
                              returns through presto 1.0.0 have this form (they differ from
                              wilcox.test only where several cells share the largest value)
  --effect-min-group-cells N [set]  cells needed in the target and in the control arm for a comparison
                              to be made (none: the value of --min-cells; Seurat's min.cells.group: 3)
  --effect-atac-test lr|wilcoxon [set: lr under none]  lr: in_target ~ log depth + raw peak count,
                              as for peak markers (fit_status, separation_limit). wilcoxon: the
                              Wilcoxon test on the log-TF-IDF values
  --effect-atac-min-pct F [0.05 with lr; --effect-min-pct with wilcoxon or under seurat5/seurat4]
  --effect-atac-min-feature-cells N [3 with lr; --effect-min-feature-cells with wilcoxon or under
                              seurat5/seurat4]
  --effect-atac-logfc F [0: not applied; --effect-logfc under seurat5/seurat4]  |effect| of
                              accessibility at least F (with --effect-atac-fold-change mean-diff
                              the threshold is on |effect| / ln 2)
  --effect-atac-depth log|log1p [log]  the depth covariate of the LR test: log(max(d, 1)) or
                              log(1 + d) of a cell's total peak counts d
  --effect-atac-fold-change mean-diff|signac|seurat5|seurat4 [set: mean-diff under none]  what `effect`
                              holds for accessibility, from the log-TF-IDF values x. mean-diff: the
                              difference of their means. signac: log2(mean(x) + 1e-4) of the target
                              minus that of the control, the avg_log2FC FindMarkers reports for a
                              peak assay that is Signac's ChromatinAssay (Signac's own fold-change
                              method; the reference chain's object). seurat5: log2((sum(expm1(x))+1)/n)
                              likewise, the avg_log2FC of Seurat 5 for the same values in a plain
                              assay (its fold change reads the data layer whatever the test reads).
                              seurat4: log2(mean(expm1(x))+1) likewise. With signac, seurat5 or
                              seurat4 the accessibility values (tested, averaged and counted as
                              detected) are the log-TF-IDF values over every cell of the input,
                              before unlabelled cells are dropped.
  Earlier tables: --effect-compat seurat4 --effect-min-pct 0 --effect-min-feature-cells 0
  --effect-logfc 0 --effect-pct-round none --effect-continuity no --effect-ties all
  --effect-min-group-cells 5 --effect-atac-test wilcoxon --effect-atac-fold-change mean-diff
  The earlier reference chain's accessibility call (FindMarkers(test.use = "LR", slot = "counts",
  latent.vars = log1p depth, min.pct = 0.05, logfc.threshold = 0) on a plain assay): --effect-compat
  seurat5 --effect-atac-test lr --effect-atac-min-pct 0.05 --effect-atac-logfc 0 --effect-atac-depth
  log1p --effect-atac-fold-change seurat5
  --gene-sets FILE.gmt         module scores (name, description, genes; tab separated)
  --module-bins [24] --module-controls [100]
  --control-sets FILE.gmt      optional explicit module controls, same set order/names
  --cell-cycle FILE.gmt        exactly S and G2M sets; default control count=min(set sizes)
  --write-analysis yes|no [yes]
Outputs: cells.tsv, module control lists, mixscape_models.tsv, mixscape_markers.tsv,
perturbation_signature.h5ad (selected DE genes; zero-based NT neighbors in obsm),
LDA in RNA and signature obsm, run_record.json, and analysis.h5mu by default.
All seeds/defaults are recorded. Failed fits are Unclassified, never silently NP.
The perturbation signature uses exact Euclidean neighbors, including NT self-neighbors.
)";
}
static int run_perturbation_impl(const Args& args, bool validate_only) {
  auto input = args.require("input"), outdir = args.require("out-dir"), layer = args.get("layer", "counts"),
       gene_column = args.get("gene-column", "");
  auto target_column = args.get("target-column", ""), control = args.get("control", "NT"),
       signature_split = args.get("signature-split", ""),
       classification_split = args.get("classification-split", "");
  // A compatibility value sets single options; each of them can still be given.
  const auto mixscape_compat = args.get("mixscape-compat", "none");
  if (mixscape_compat != "none" && mixscape_compat != "seurat5") fail("--mixscape-compat must be none or seurat5");
  const bool mixscape_seurat = mixscape_compat == "seurat5";
  // CalcPerturbSig(reduction = "pca", ndims = 15): the RNA PCA of the run, its first 15 components.
  auto embedding_key = args.get("embedding", mixscape_seurat ? "X_pca" : "computed");
  const bool embedding_computed = embedding_key == "computed";
  if (embedding_computed) embedding_key.clear();
  auto sets_path = args.get("gene-sets", ""), control_path = args.get("control-sets", ""),
       cycle_path = args.get("cell-cycle", "");
  bool classify = args.get_bool("mixscape", !target_column.empty()), lda = args.get_bool("lda", true),
       write = args.get_bool("write-analysis", true);
  bool effects = args.get_bool("effects", classify);
  auto effect_cluster = args.get("effect-cluster", "");
  const auto unlabelled = args.get("unlabelled-cells", "error");
  auto effect_modalities = args.get_list("effect-modalities");
  int threads = args.get_int("threads", 8), pcs = args.get_int("pcs", mixscape_seurat ? 15 : 40),
      hvgs = args.get_int("hvg", 2000), neighbors = args.get_int("neighbors", 20), lda_pcs = args.get_int("lda-pcs", 10);
  uint64_t seed = args.get_int("seed", 0);
  ModuleOptions mo;
  mo.bins = args.get_int("module-bins", 24);
  mo.controls = args.get_int("module-controls", 100);
  mo.seed = derive_seed(seed, "module_scores");
  MixscapeOptions opt;
  opt.threads = threads;
  opt.min_genes = args.get_int("min-de-genes", 5);
  opt.min_cells = args.get_int("min-cells", 5);
  opt.iterations = args.get_int("iterations", 10);
  opt.logfc = args.get_double("logfc", .25);
  opt.pvalue = args.get_double("de-pvalue", .05);
  opt.perturbation_type = args.get("perturbation-type", "KO");
  // Recorded when one of these was given; without them the record and tables are those of earlier builds.
  const bool mixscape_conventions_given =
      args.has("mixscape-compat") || args.has("mixscape-em-start") || args.has("mixscape-em-at-cap") ||
      args.has("mixscape-lda-genes") || args.has("mixscape-de-test") || args.has("signature-features");
  const auto signature_features = args.get("signature-features", mixscape_seurat ? "variable" : "de");
  if (signature_features != "de" && signature_features != "variable" && signature_features != "all")
    fail("--signature-features must be de, variable or all");
  const auto mixscape_de_test = args.get("mixscape-de-test", mixscape_seurat ? "seurat5" : "suite");
  if (mixscape_de_test != "suite" && mixscape_de_test != "seurat5") fail("--mixscape-de-test must be suite or seurat5");
  opt.de_seurat = mixscape_de_test == "seurat5";
  const auto mixscape_em_start = args.get("mixscape-em-start", mixscape_seurat ? "r" : "three");
  if (mixscape_em_start != "three" && mixscape_em_start != "r") fail("--mixscape-em-start must be three or r");
  const auto mixscape_em_at_cap = args.get("mixscape-em-at-cap", mixscape_seurat ? "classify" : "unclassified");
  if (mixscape_em_at_cap != "unclassified" && mixscape_em_at_cap != "classify")
    fail("--mixscape-em-at-cap must be unclassified or classify");
  const auto mixscape_lda_genes = args.get("mixscape-lda-genes", mixscape_seurat ? "class" : "target");
  if (mixscape_lda_genes != "target" && mixscape_lda_genes != "class") fail("--mixscape-lda-genes must be target or class");
  opt.em_start_r = mixscape_em_start == "r";
  opt.em_classify_at_cap = mixscape_em_at_cap == "classify";
  // Recorded when one of these was given; without them the record is that of earlier builds.
  const bool effect_conventions_given =
      args.has("effect-compat") || args.has("effect-pct-round") || args.has("effect-continuity") ||
      args.has("effect-min-group-cells") || args.has("effect-atac-depth") || args.has("effect-atac-fold-change") ||
      args.has("effect-atac-logfc") || args.has("effect-ties");
  // A compatibility value sets single options; each of them can still be given.
  auto eo = effect_compat(args.get("effect-compat", "none"));
  const EffectOptions effect_set = eo;
  eo.min_pct = args.get_double("effect-min-pct", eo.min_pct);
  eo.min_feature_cells = args.get_int("effect-min-feature-cells", eo.min_feature_cells);
  eo.logfc = args.get_double("effect-logfc", eo.logfc);
  const auto effect_pct_round = args.get("effect-pct-round", eo.round_pct ? "3" : "none");
  if (effect_pct_round != "none" && effect_pct_round != "3") fail("--effect-pct-round must be none or 3");
  eo.round_pct = effect_pct_round == "3";
  eo.continuity = args.get_bool("effect-continuity", eo.continuity);
  const auto effect_ties = args.get("effect-ties", eo.tie_skip_largest ? "below-largest" : "all");
  if (effect_ties != "all" && effect_ties != "below-largest") fail("--effect-ties must be all or below-largest");
  eo.tie_skip_largest = effect_ties == "below-largest";
  if (args.has("effect-min-group-cells")) {
    eo.min_group_cells = args.get_int("effect-min-group-cells", eo.min_group_cells);
    if (eo.min_group_cells < 1) fail("--effect-min-group-cells must be 1 or more");
  }
  const auto effect_atac_depth = args.get("effect-atac-depth", "log");
  if (effect_atac_depth != "log" && effect_atac_depth != "log1p") fail("--effect-atac-depth must be log or log1p");
  eo.atac_log1p_depth = effect_atac_depth == "log1p";
  const auto effect_atac_fold_change =
      args.get("effect-atac-fold-change", effect_set.atac_fold_change == FoldChange::PeakMean ? "signac" : "mean-diff");
  if (effect_atac_fold_change == "signac")
    eo.atac_fold_change = FoldChange::PeakMean;
  else if (effect_atac_fold_change == "seurat5")
    eo.atac_fold_change = FoldChange::Log1pSum;
  else if (effect_atac_fold_change == "seurat4")
    eo.atac_fold_change = FoldChange::Log1pMean;
  else if (effect_atac_fold_change == "mean-diff")
    eo.atac_fold_change = FoldChange::MeanDiff;
  else
    fail("--effect-atac-fold-change must be mean-diff, signac, seurat5 or seurat4");
  eo.atac_test = args.get("effect-atac-test", eo.atac_test);
  // Under none the accessibility floors follow the test (LR: its own; Wilcoxon: those of the Wilcoxon
  // options) and no threshold is applied. Under a Seurat set one FindMarkers call serves every modality:
  // floors and threshold are those of the Wilcoxon options whatever the test.
  const bool seurat_set = eo.compat != "none";
  const bool atac_as_wilcoxon = seurat_set || eo.atac_test != "lr";
  const double atac_min_pct_default = atac_as_wilcoxon ? eo.min_pct : EffectOptions().atac_min_pct;
  const int64_t atac_min_feature_cells_default =
      atac_as_wilcoxon ? eo.min_feature_cells : EffectOptions().atac_min_feature_cells;
  const double atac_logfc_default = seurat_set ? eo.logfc : 0.0;
  eo.atac_min_pct = args.get_double("effect-atac-min-pct", atac_min_pct_default);
  eo.atac_min_feature_cells = args.get_int("effect-atac-min-feature-cells", atac_min_feature_cells_default);
  eo.atac_logfc = args.get_double("effect-atac-logfc", atac_logfc_default);
  if (!args.unused().empty()) fail("unknown perturbation option: " + args.unused()[0]);
  if (classify && target_column.empty()) fail("Mixscape requires --target-column");
  if (effects && target_column.empty()) fail("effect tables require --target-column");
  if (!classify && !effects && sets_path.empty() && cycle_path.empty())
    fail("request Mixscape, gene sets or cell cycle scoring");
  if (threads < 1 || pcs < 1 || hvgs < 2 || neighbors < 1 || opt.min_cells < 2 || opt.min_genes < 1 ||
      opt.iterations < 1 || !std::isfinite(opt.logfc) || opt.logfc < 0 ||
      !(opt.pvalue > 0 && opt.pvalue < 1) || (opt.perturbation_type != "KO" && opt.perturbation_type != "KD" &&
                                           opt.perturbation_type != "perturbed"))
    fail("invalid perturbation options");
  if (!(eo.min_pct >= 0 && eo.min_pct <= 1) || !(eo.atac_min_pct >= 0 && eo.atac_min_pct <= 1) ||
      eo.min_feature_cells < 0 || eo.atac_min_feature_cells < 0 || !std::isfinite(eo.logfc) || eo.logfc < 0 ||
      !std::isfinite(eo.atac_logfc) || eo.atac_logfc < 0 || (eo.atac_test != "lr" && eo.atac_test != "wilcoxon"))
    fail("invalid effect test options");
  if (args.has("effect-atac-depth") && eo.atac_test != "lr") fail("--effect-atac-depth needs --effect-atac-test lr");
  if (mixscape_conventions_given && !classify) fail("the --mixscape-* options need Mixscape (--target-column, --mixscape yes)");
  if (!control_path.empty() && sets_path.empty()) fail("--control-sets requires --gene-sets");
  if (unlabelled != "error" && unlabelled != "drop") fail("--unlabelled-cells must be error or drop");
  if (unlabelled == "drop" && target_column.empty()) fail("--unlabelled-cells drop requires --target-column");
  if (validate_only) return 0;  // Same option checks; no input/output or thread changes.
  set_num_threads(threads);
  stage_output(outdir);
  RunRecord rec;
  rec.params() = args.as_value();
  rec.params()["seed"] = seed;
  rec.params()["threads"] = threads;
  rec.params()["mixscape"] = classify;
  rec.params()["normalization"] = "log1p(count/full_assay_depth*10000)";
  rec.params()["signature_split"] = signature_split;
  rec.params()["classification_split"] = classification_split;
  rec.params()["module_seed"] = mo.seed;
  rec.params()["pca_seed"] = derive_seed(seed, "perturbation_pca");
  rec.params()["lda_seed"] = derive_seed(seed, "mixscape_lda");
  rec.params()["cell_cycle_seed"] = derive_seed(seed, "cell_cycle");
  rec.params()["pcs"] = pcs;
  rec.params()["hvg"] = hvgs;
  rec.params()["neighbors"] = neighbors;
  rec.params()["lda"] = lda;
  rec.params()["lda_pcs"] = lda_pcs;
  rec.params()["effects"] = effects;
  rec.params()["effect_min_cells"] = opt.min_cells;
  rec.params()["unlabelled_cells"] = unlabelled;
  if (mixscape_conventions_given) {
    rec.params()["mixscape_compat"] = mixscape_compat;
    rec.params()["mixscape_em_start"] = mixscape_em_start;
    rec.params()["mixscape_em_at_cap"] = mixscape_em_at_cap;
    rec.params()["mixscape_lda_genes"] = mixscape_lda_genes;
    rec.params()["mixscape_de_test"] = mixscape_de_test;
    rec.params()["signature_features"] = signature_features;
    rec.params()["embedding"] = embedding_computed ? "computed" : embedding_key;
    if (mixscape_seurat) {
      rec.params()["mixscape_compat_reference"] =
          "Seurat 5.3.0 at its own defaults: CalcPerturbSig(reduction = \"pca\", ndims = 15, features = NULL: the "
          "variable features of the assay; num.neighbors has no default, the Mixscape vignette's 20), "
          "RunMixscape(min.de.genes = 5, min.cells = 5, iter.num = 10, logfc.threshold = 0.25, de.assay = \"RNA\"; "
          "prtb.type describes the data), whose differential genes are FindMarkers(test.use = \"wilcox\", "
          "logfc.threshold, min.pct = 0.1) with p_val_adj < 0.05 and whose mixture fit is mixtools 2.0.0 "
          "normalmixEM(mu, sigma, mean.constr, sd.constr, maxit = 5000, maxrestarts = 100) with no mixing "
          "proportions given; PrepLDA(de.assay = \"RNA\", npcs = 10, logfc.threshold = 0.25) and RunLDA";
      // The values the value sets, beside what this run resolved.
      Value set = Value::dict();
      set["embedding"] = "X_pca";
      set["pcs"] = int64_t(15);
      set["neighbors"] = int64_t(20);
      set["signature_features"] = "variable";
      set["min_de_genes"] = int64_t(5);
      set["min_cells"] = int64_t(5);
      set["iterations"] = int64_t(10);
      set["logfc"] = 0.25;
      set["de_pvalue"] = 0.05;
      set["mixscape_de_test"] = "seurat5";
      set["mixscape_em_start"] = "r";
      set["mixscape_em_at_cap"] = "classify";
      set["mixscape_lda_genes"] = "class";
      set["lda_pcs"] = int64_t(10);
      rec.params()["mixscape_compat_sets"] = set;
      std::vector<std::string> not_reproduced;
      auto given = [&](bool differs, const std::string& what) {
        if (differs) not_reproduced.push_back(what);
      };
      given(embedding_computed || embedding_key != "X_pca",
            "control neighbours: this run was given --embedding " + (embedding_computed ? std::string("computed") : embedding_key) +
                " (the value sets X_pca, the RNA PCA of the run)");
      given(pcs != 15, "control neighbours: this run was given --pcs " + std::to_string(pcs) + " (ndims = 15)");
      given(neighbors != 20, "control neighbours: this run was given --neighbors " + std::to_string(neighbors) +
                                 " (the vignette's 20)");
      given(signature_features != "variable",
            "features of the signature object: this run was given --signature-features " + signature_features);
      given(opt.min_genes != 5 || opt.min_cells != 5 || opt.iterations != 10 || opt.logfc != .25 || opt.pvalue != .05,
            "RunMixscape's numbers: this run was given another --min-de-genes, --min-cells, --iterations, --logfc or "
            "--de-pvalue than the value sets");
      given(lda_pcs != 10, "LDA: this run was given --lda-pcs " + std::to_string(lda_pcs) + " (npcs = 10)");
      given(mixscape_de_test != "seurat5",
            "the differential genes of a target: this run was given --mixscape-de-test suite (Wilcoxon without "
            "continuity correction, unrounded detection fractions)");
      if (mixscape_em_start != "r")
        not_reproduced.push_back("start of the fit: this run was given --mixscape-em-start three");
      if (mixscape_em_at_cap != "classify")
        not_reproduced.push_back("a fit at its iteration cap: this run was given --mixscape-em-at-cap unclassified");
      if (mixscape_lda_genes != "class")
        not_reproduced.push_back("LDA gene sets: this run was given --mixscape-lda-genes target");
      for (const char* item : {
          "restarts: normalmixEM starts again from random values when a fit breaks down (maxrestarts); here the "
          "standard deviation of the perturbed component has a floor of the control SD times 1e-6 and no fit is restarted",
          "the differential genes of a target with fewer than --min-cells cells in an arm: none here; FindMarkers "
          "tests from three cells (min.cells.group)",
          "the LDA follows PrepLDA at its own defaults (de.assay = \"RNA\") and RunLDA, as the Mixscape vignette and the "
          "reference chain call them; MixscapeLDA called with its own default assay = NULL hands PrepLDA no assay, and "
          "the differential genes of a class are then taken from the signature assay (read from Seurat's source, not run)",
          "the components of an LDA class whose gene set is barely larger than --lda-pcs: the converged decomposition "
          "here; Seurat's RunPCA asks its iterative solver for nearly every singular vector there and uses what it "
          "returns, converged or not",
          "the seed: --seed starts the decompositions of the LDA classes (and the stage's own PCA under --embedding "
          "computed), whose converged components do not depend on it; in Seurat the mixture start is fixed by "
          "set.seed(1) inside its cell lookup, and the RunPCA inside PrepLDA keeps its own seed (42), which PrepLDA "
          "does not expose",
          "fewer perturbed cells than the minimum: the cells stay '<target> NP' (status insufficient_perturbed_cells); "
          "RunMixscape compares with min.de.genes and writes the class 'NP' without the target",
          "a posterior probability of exactly 0.5 leaves a cell's class as it was in RunMixscape; here it is not perturbed",
          "values are held in single precision in the expression matrix: posterior probabilities agree to about 1e-6"})
        not_reproduced.push_back(item);
      rec.params()["mixscape_compat_not_reproduced"] = not_reproduced;
    }
  }
  rec.add_input("mudata", input, false);
  rec.begin_stage("read_and_normalize");
  auto m = read_h5mu(input);
  // Seurat's fold change reads the data layer of the object, which the reference chain fills with
  // the TF-IDF values of all its cells before the labelled cells are taken. Under
  // --effect-atac-fold-change signac|seurat5|seurat4 the accessibility values are therefore those of
  // every cell of the input (the inverse document frequency counts the cells dropped below too).
  const bool atac_values_of_input = effects && eo.atac_fold_change != FoldChange::MeanDiff;
  CsrMatrix atac_input_tfidf;
  if (atac_values_of_input)
    if (const auto* a = find_named(m.mods, "atac")) atac_input_tfidf = tfidf(stage_layer(*a, layer), TfIdf::LogTfIdf, 1e4);
  if (unlabelled == "drop") {
    // Cells without a target label (for example DOGMA-plex cells with no condition call) are left
    // out of every step; their number is recorded in the run record, uns and the log.
    const Column* column = m.obs.find(target_column);
    if (!column) fail("missing metadata column: " + target_column);
    const auto labels = column->labels();
    std::vector<int64_t> keep;
    for (size_t i = 0; i < labels.size(); ++i)
      if (!labels[i].empty()) keep.push_back(static_cast<int64_t>(i));
    const int64_t total = static_cast<int64_t>(labels.size()), kept = static_cast<int64_t>(keep.size());
    Value record = Value::dict();
    record["policy"] = "drop";
    record["column"] = target_column;
    record["cells_in"] = total;
    record["cells_dropped"] = total - kept;
    record["cells_kept"] = kept;
    rec.results()["unlabelled_cells"] = record;
    log_info("unlabelled cells: dropped " + std::to_string(total - kept) + " of " + std::to_string(total) +
             " cells with no " + target_column + " label (--unlabelled-cells drop)");
    if (kept == 0) fail("no cell has a label in " + target_column);
    if (kept < total) {
      m = subset_mudata_cells(m, keep);
      if (atac_input_tfidf.n_rows) atac_input_tfidf = select_rows(atac_input_tfidf, keep);
    }
  }
  auto* rna = find_named(m.mods, "rna");
  if (!rna) fail("RNA modality missing");
#ifndef MSA_WITH_RAPIDGLM
  if (effects && eo.atac_test == "lr" && find_named(m.mods, "atac") &&
      (effect_modalities.empty() || std::count(effect_modalities.begin(), effect_modalities.end(), "atac")))
    fail("--effect-atac-test lr requires RapidGLM; rebuild with MSA_WITH_RAPIDGLM=ON or use --effect-atac-test wilcoxon");
#endif
  validate_cell_alignment(m, *rna);
  const auto& counts = stage_layer(*rna, layer);
  counts.validate("RNA counts");
  for (float v : counts.data)
    if (!std::isfinite(v) || v < 0) fail("finite nonnegative RNA counts required");
  auto symbols = feature_symbols(*rna, gene_column);
  auto expression = shifted_log(counts, 1e4);
  rec.end_stage();
  auto score = [&](const std::string& path, const std::string& prefix, bool cycle) {
    auto sets = read_gmt(path);
    rec.add_input(cycle ? "cell_cycle_genes" : "module_genes", path, true);
    ModuleOptions options = mo;
    if (cycle) {
      if (sets.size() != 2 || sets[0].name != "S" || sets[1].name != "G2M")
        fail("cell cycle GMT must contain S then G2M");
      options.controls = std::min(sets[0].genes.size(), sets[1].genes.size());
      options.seed = derive_seed(seed, "cell_cycle");
    }
    std::vector<std::vector<int64_t>> controls;
    if (!cycle && !control_path.empty()) {
      rec.add_input("module_controls", control_path, true);
      auto supplied = read_gmt(control_path);
      if (supplied.size() != sets.size()) fail("module control set count mismatch");
      std::map<std::string, int> lookup;
      for (int j = 0; j < symbols.size(); ++j) lookup[symbols[j]] = j;
      for (int s = 0; s < sets.size(); ++s) {
        if (supplied[s].name != sets[s].name) fail("module control set name/order mismatch");
        std::vector<int64_t> ids;
        for (auto& name : supplied[s].genes) {
          auto it = lookup.find(name);
          if (it == lookup.end()) fail("unknown module control gene: " + name);
          ids.push_back(it->second);
        }
        controls.push_back(ids);
      }
    }
    rec.begin_stage(cycle ? "cell_cycle" : "module_scores");
    auto result = module_scores(expression, symbols, sets, options, controls);
    std::ofstream file(join_path(outdir, "tables/" + prefix + "controls.gmt"));
    for (int j = 0; j < sets.size(); ++j) {
      std::vector<double> values;
      for (int i = 0; i < rna->n_obs(); ++i) values.push_back(result.scores.at(i, j));
      auto name = cycle ? sets[j].name + ".Score" : "module_" + sets[j].name;
      m.obs.add_f64(name, values);
      rna->obs.add_f64(name, values);
      file << sets[j].name << "\tnative matched controls";
      for (auto g : result.controls[j]) file << '\t' << symbols[g];
      file << '\n';
    }
    if (cycle) {
      auto phase = cell_cycle_phase(result.scores, 0, 1);
      m.obs.add_categorical("Phase", phase);
      rna->obs.add_categorical("Phase", phase);
    }
    rec.results()[cycle ? "cell_cycle" : "module_scores"] = result.record;
    rec.end_stage();
  };
  if (!sets_path.empty()) score(sets_path, "module_", false);
  if (!cycle_path.empty()) score(cycle_path, "cell_cycle_", true);
  AnnData signature;
  if (classify) {
    auto targets = frame_labels(m.obs, target_column);
    std::vector<std::string> ss(m.obs.rows(), "all"), cs = ss;
    if (!signature_split.empty()) ss = frame_labels(m.obs, signature_split);
    if (!classification_split.empty()) cs = frame_labels(m.obs, classification_split);
    rec.begin_stage("signature_embedding");
    DenseMatrix embedding;
    std::vector<int64_t> variable_genes;  // of the RNA modality, for --signature-features variable
    std::string variable_source;
    if (embedding_key.empty()) {
      auto hv = hvg_vst(counts, std::min<int64_t>(hvgs, counts.n_cols));
      PcaOptions po;
      po.n_comps = pcs;
      po.seed = derive_seed(seed, "perturbation_pca");
      po.threads = threads;
      po.clip = 10;
      auto p = pca(select_cols(expression, hv.selected), po);
      embedding = std::move(p.cells);
      rec.results()["embedding"] = p.record;
      rec.results()["embedding_hvg_indices"] = hv.selected;
      set_named(rna->obsm, "X_perturbation_pca", embedding);
      variable_genes = hv.selected;
      variable_source = "the variable genes of the stage's own PCA";
    } else {
      const auto* supplied = find_named(rna->obsm, embedding_key);
      if (mixscape_seurat && !args.has("embedding") && (!supplied || supplied->cols < pcs))
        fail("--mixscape-compat seurat5 takes the first " + std::to_string(pcs) + " components of the RNA PCA of the run "
             "(rna obsm X_pca, as CalcPerturbSig(reduction = \"pca\") does): the input has " +
             (supplied ? std::to_string(supplied->cols) + " components" : std::string("no X_pca")) +
             "; run the run stage with at least that many (--rna-n-pcs), or give --pcs or --embedding");
      if (!supplied || supplied->cols < pcs) fail("requested embedding missing or fewer columns than --pcs");
      embedding = DenseMatrix(supplied->rows, pcs);
      for (int i = 0; i < embedding.rows; ++i)
        for (int j = 0; j < pcs; ++j) embedding.at(i, j) = supplied->at(i, j);
      rec.results()["embedding_source"] = embedding_key;
      // The variable genes of the RNA modality as the run stage marked them, in the order of their rank.
      if (const Column* marked = rna->var.find("highly_variable")) {
        const Column* rank = rna->var.find("highly_variable_rank");
        const bool ranked = rank && rank->type == Column::Type::Int64 && rank->i64.size() == marked->size();
        for (size_t j = 0; j < marked->size(); ++j) {
          const std::string text = marked->type == Column::Type::Bool ? "" : marked->text(j);
          if (marked->type == Column::Type::Bool ? marked->b[j] != 0 : (text == "True" || text == "true" || text == "1"))
            variable_genes.push_back(static_cast<int64_t>(j));
        }
        if (ranked)
          std::stable_sort(variable_genes.begin(), variable_genes.end(),
                           [&](int64_t a, int64_t b) { return rank->i64[a] < rank->i64[b]; });
        variable_source = std::string("var highly_variable of the RNA modality") +
                          (ranked ? ", in the order of highly_variable_rank" : ", in the order of the features");
      }
    }
    if (signature_features != "de") {
      Value held = Value::dict();
      if (signature_features == "variable" && !variable_genes.empty()) {
        opt.signature_features = variable_genes;
        held["source"] = variable_source;
        held["variable_genes"] = static_cast<int64_t>(variable_genes.size());
      } else {
        opt.signature_features.resize(counts.n_cols);
        std::iota(opt.signature_features.begin(), opt.signature_features.end(), int64_t(0));
        held["source"] = signature_features == "all"
                             ? "every RNA feature"
                             : "every RNA feature: the RNA modality marks no variable genes (CalcPerturbSig does the "
                               "same for an assay without variable features)";
      }
      held["order"] = "the features above, then the Mixscape genes outside them in the order of the features";
      rec.results()["signature_features"] = held;
    }
    rec.end_stage();
    rec.begin_stage("mixscape");
    auto result = mixscape(expression, embedding, targets, control, ss, cs, opt, neighbors);
    if (signature_features != "de") {
      rec.results()["signature_features"]["features"] = static_cast<int64_t>(result.features.size());
      rec.results()["signature_features"]["mixscape_genes_added"] =
          static_cast<int64_t>(result.features.size() - opt.signature_features.size());
    }
    rec.results()["mixscape"] = result.record;
    rec.results()["mixscape_models"] = stage_table_value(result.models);
    for (const auto& [model, genes] : result.markers) {
      std::vector<std::string> names;
      for (auto j : genes) names.push_back(symbols[j]);
      rec.results()["mixscape_markers"][model] = names;
    }
    m.obs.add_categorical("mixscape_class", result.classes);
    m.obs.add_categorical("mixscape_class.global", result.global);
    m.obs.add_str("mixscape_status", result.status);
    m.obs.add_f64("mixscape_probability", result.probability);
    m.obs.add_f64("mixscape_initial_projection", result.initial_projection);
    for (const auto& key : {"mixscape_class", "mixscape_class.global", "mixscape_status",
                            "mixscape_probability", "mixscape_initial_projection"})
      rna->obs.add(*m.obs.find(key));
    signature.obs = m.obs;
    auto features = result.features;

    for (auto j : features) signature.var.index.push_back(symbols[j]);
    signature.has_x = true;
    signature.X = dense_csr(result.signature.values);
    signature.obsm.emplace_back("control_neighbor_indices", result.signature.neighbors);
    signature.uns["mixscape"] = result.record;
    write_frame_tsv(result.models, "model", join_path(outdir, "tables/mixscape_models.tsv"));
    std::ofstream markers(join_path(outdir, "tables/mixscape_markers.tsv"));
    markers << "model\tgene\n";
    for (auto& [model, genes] : result.markers)
      for (auto j : genes) markers << model << '\t' << symbols[j] << '\n';
    rec.end_stage();
    if (lda) {
      rec.begin_stage("mixscape_lda");
      Value record = Value::dict();
      const bool class_gene_sets = mixscape_lda_genes == "class";
      DenseMatrix components;
      auto values = mixscape_lda(result, targets, control, lda_pcs, derive_seed(seed, "mixscape_lda"),
                                 threads, &record, class_gene_sets ? &expression : nullptr, class_gene_sets ? &opt : nullptr,
                                 class_gene_sets ? &components : nullptr);
      if (class_gene_sets) {
        // The genes of each class by name, in the record and as a table; the components of the classes.
        std::ofstream gene_table(join_path(outdir, "tables/mixscape_lda_genes.tsv"));
        gene_table << "target\tgene\n";
        if (const Value* by_class = record.find("class_genes")) {
          Value named = Value::dict();
          for (const auto& [label, indices] : by_class->items()) {
            std::vector<std::string> names;
            for (int64_t index : indices.as_int_array()) {
              names.push_back(symbols[static_cast<size_t>(index)]);
              gene_table << label << '\t' << names.back() << '\n';
            }
            named[label] = names;
          }
          record["class_genes"] = named;
        }
        if (components.cols) signature.obsm.emplace_back("X_mixscape_lda_components", components);
      }
      rec.results()["lda"] = record;
      if (values.cols) {
        set_named(rna->obsm, "X_mixscape_lda", values);
        signature.obsm.emplace_back("X_mixscape_lda", std::move(values));
      }
      rec.end_stage();
    }
    signature.uns["analysis"] = rec.to_value();
    write_h5ad(join_path(outdir, "perturbation_signature.h5ad"), signature);
  }
  if (effects) {
    rec.begin_stage("perturbation_effects");
    const int64_t effect_group_cells = eo.min_group_cells >= 0 ? eo.min_group_cells : opt.min_cells;
    const std::string v5 = "log2((sum(expm1(x))+1)/n) difference", v4 = "log2(mean(expm1)+1) difference";
    rec.params()["effect_compat"] = eo.compat;
    rec.params()["effect_min_pct"] = eo.min_pct;
    rec.params()["effect_min_feature_cells"] = eo.min_feature_cells;
    rec.params()["effect_logfc"] = eo.logfc;
    rec.params()["effect_fold_change"] = eo.rna_fold_change == FoldChange::Log1pSum ? v5 : v4;
    rec.params()["effect_atac_test"] = eo.atac_test;
    rec.params()["effect_atac_min_pct"] = eo.atac_min_pct;
    rec.params()["effect_atac_min_feature_cells"] = eo.atac_min_feature_cells;
    if (effect_conventions_given) {
      rec.params()["effect_pct_round"] = eo.round_pct ? "3" : "none";
      rec.params()["effect_continuity"] = eo.continuity;
      rec.params()["effect_min_group_cells"] = effect_group_cells;
      rec.params()["effect_atac_depth"] = effect_atac_depth;
      rec.params()["effect_atac_fold_change"] = effect_atac_fold_change;
      rec.params()["effect_atac_logfc"] = eo.atac_logfc;
      rec.params()["effect_ties"] = effect_ties;
      if (eo.compat != "none") {
        const bool s5 = eo.compat == "seurat5";
        rec.params()["effect_compat_reference"] =
            s5 ? "Seurat 5.3.0: FindMarkers(ident.1 = target, ident.2 = control, assay) with its defaults, for every "
                 "modality (test.use = \"wilcox\", min.pct = 0.01, logfc.threshold = 0.1, min.cells.group = 3, "
                 "pseudocount.use = 1; min.cells.feature is read by its Poisson and negative binomial tests only); "
                 "its Wilcoxon test runs through presto 1.0.0, whose P is that of R's wilcox.test(correct = TRUE, exact = "
                 "FALSE) with the tie group of the largest value left out of the tie term; "
                 "p_val_adj is padj_bonferroni. For a peak assay the same call reads the data layer, Signac's "
                 "RunTFIDF(method = 1) values of every cell of the object: test and detection fractions are of those "
                 "values, the threshold applies to peaks too, and the fold change is the one Signac 1.15.0 supplies "
                 "for its ChromatinAssay, log2(mean(x) + 1e-4)"
               : "Seurat 4, from its documentation: FindMarkers(ident.1 = target, ident.2 = control, assay) with its "
                 "defaults, for every modality (test.use = \"wilcox\", min.pct = 0.1, logfc.threshold = 0.25, "
                 "min.cells.group = 3, pseudocount.use = 1 added to the mean; min.cells.feature documented as used by "
                 "the Poisson and negative binomial tests only); a peak assay likewise, on its data layer, with the "
                 "fold change Signac supplies for its ChromatinAssay, log2(mean(x) + 1e-4)";
        // The values the set gives, beside what this run resolved.
        Value set = Value::dict();
        set["effect_min_pct"] = effect_set.min_pct;
        set["effect_min_feature_cells"] = effect_set.min_feature_cells;
        set["effect_logfc"] = effect_set.logfc;
        set["effect_pct_round"] = "3";
        set["effect_continuity"] = true;
        set["effect_ties"] = "below-largest";
        set["effect_min_group_cells"] = effect_set.min_group_cells;
        set["effect_atac_test"] = effect_set.atac_test;
        set["effect_atac_min_pct"] = effect_set.atac_min_pct;
        set["effect_atac_min_feature_cells"] = effect_set.atac_min_feature_cells;
        set["effect_atac_logfc"] = effect_set.atac_logfc;
        set["effect_atac_fold_change"] = "signac";
        rec.params()["effect_compat_sets"] = set;
        std::vector<std::string> not_reproduced;
        auto given = [&](bool differs, const char* option) {
          if (differs)
            not_reproduced.push_back(std::string("this run was given another ") + option + " than the value sets");
        };
        given(eo.min_pct != effect_set.min_pct, "--effect-min-pct");
        given(eo.min_feature_cells != effect_set.min_feature_cells, "--effect-min-feature-cells");
        given(eo.logfc != effect_set.logfc, "--effect-logfc");
        given(eo.round_pct != effect_set.round_pct, "--effect-pct-round");
        given(eo.continuity != effect_set.continuity, "--effect-continuity");
        given(eo.tie_skip_largest != effect_set.tie_skip_largest, "--effect-ties");
        given(eo.min_group_cells != effect_set.min_group_cells, "--effect-min-group-cells");
        given(eo.atac_test != effect_set.atac_test, "--effect-atac-test");
        given(eo.atac_fold_change != effect_set.atac_fold_change, "--effect-atac-fold-change");
        given(eo.atac_min_pct != effect_set.atac_min_pct, "--effect-atac-min-pct (or --effect-min-pct)");
        given(eo.atac_min_feature_cells != effect_set.atac_min_feature_cells,
              "--effect-atac-min-feature-cells (or --effect-min-feature-cells)");
        given(eo.atac_logfc != effect_set.atac_logfc, "--effect-atac-logfc (or --effect-logfc)");
        if (!s5)
          not_reproduced.push_back(
              "Seurat 4 was not run: the rounding of the fractions, the continuity correction and the absence of a "
              "floor on detecting cells are those established for Seurat 5.3.0");
        for (const char* item : {
            "accessibility: the values are the suite's log-TF-IDF over every cell of the input, held in single "
            "precision (Seurat reads the data layer of the peak assay, whatever filled it); values that differ only "
            "beyond single precision are ranked as equal",
            "protein: the values are per-cell CLR and the effect is their mean difference, with the threshold on "
            "|effect| / ln 2; FindMarkers would take the fold change of the assay's data layer by the rule of the "
            "normalization the object records (no protein reference was run)",
            "rows and columns: tested features by decreasing z with the suite's columns; FindMarkers orders by P and "
            "has no z, means or BH column (padj is the suite's BH over the features that pass the detection rules)",
            "a comparison with fewer cells in an arm than the minimum is left out and counted; FindMarkers stops",
            "values are held in single precision: fold changes agree with Seurat's to about 3e-7, so a feature whose "
            "fold change lies that close to the threshold can be listed on one side only; the P values are Seurat's "
            "to the last digits where no two values differ only beyond single precision"})
          not_reproduced.push_back(item);
        rec.params()["effect_compat_not_reproduced"] = not_reproduced;
      }
    }
    auto targets = frame_labels(m.obs, target_column);
    std::vector<std::string> strata(m.obs.rows(), "all");
    if (!effect_cluster.empty()) strata = frame_labels(m.obs, effect_cluster);
    std::set<std::string> levels(strata.begin(), strata.end()), target_levels(targets.begin(), targets.end());
    if (!target_levels.count(control)) fail("effect control label is absent: " + control);
    target_levels.erase(control);
    if (effect_modalities.empty())
      for (const auto& name : {"rna", "protein", "atac"})
        if (find_named(m.mods, name)) effect_modalities.push_back(name);
    for (const auto& modality : effect_modalities) {
      auto* a = find_named(m.mods, modality);
      if (!a) fail("effect modality missing: " + modality);
      if (modality != "rna" && modality != "protein" && modality != "atac")
        fail("effect modality must be rna,protein,atac");
      validate_cell_alignment(m, *a);
      const auto& raw = stage_layer(*a, layer);
      for (float v : raw.data)
        if (!std::isfinite(v) || v < 0) fail("effect table counts must be finite nonnegative");
      CsrMatrix normalized = modality == "rna"       ? expression
                             : modality == "protein" ? clr_per_cell(raw)
                             : atac_values_of_input  ? atac_input_tfidf
                                                     : tfidf(raw, TfIdf::LogTfIdf, 1e4);
      const auto names = modality == "rna" ? symbols : a->var.index;
      const bool atac = modality == "atac";
      const auto test = effect_test(eo, modality, threads);
      const auto depth = test.lr ? row_sums(raw) : std::vector<double>();  // full assay
      std::ofstream table(join_path(outdir, "tables/" + modality + "_perturbation_effects.tsv"));
      table << "stratum\ttarget\tcontrol\tfeature\tn_target\tn_control\tmean_target\tmean_"
               "control\teffect\tz\tpval\tpadj\tpct_target\tpct_control\tpadj_bonferroni"
            << (atac ? "\tcoefficient\tstandard_error\tstatistic\ttest_valid\tfit_status\n" : "\n")
            << std::setprecision(17);
      auto number = [&table](double v) {
        table << '\t';
        if (std::isfinite(v))
          table << v;
        else
          table << "NA";
      };
      int64_t comparisons = 0, skipped = 0, tested = 0, called_bh = 0, called_bonferroni = 0;
      std::vector<std::string> c_stratum, c_target;
      std::map<std::string, std::vector<int64_t>> c;  // per comparison, in table order
      for (const auto& stratum : levels)
        for (const auto& target : target_levels) {
          std::vector<int32_t> codes(m.obs.rows(), -1);
          int n0 = 0, n1 = 0;
          for (int i = 0; i < m.obs.rows(); ++i)
            if (strata[i] == stratum) {
              if (targets[i] == target) {
                codes[i] = 0;
                ++n0;
              } else if (targets[i] == control) {
                codes[i] = 1;
                ++n1;
              }
            }
          if (n0 < effect_group_cells || n1 < effect_group_cells) {
            ++skipped;
            continue;
          }
          const auto result = effect_tests(normalized, codes, test, &raw, &depth);
          ++comparisons;
          for (const auto& r : result.rows) {
            table << stratum << '\t' << target << '\t' << control << '\t' << names[r.feature] << '\t' << n0 << '\t'
                  << n1;
            for (double v : {r.mean_target, r.mean_control, r.effect, r.z, r.pval, r.padj, r.pct_target,
                             r.pct_control, r.padj_bonferroni})
              number(v);
            if (atac) {
              // As in the peak-marker table: under Wilcoxon the statistic is z and there is no coefficient.
              for (double v : {r.coefficient, r.standard_error, test.lr ? r.statistic : r.z}) number(v);
              table << '\t' << (r.valid ? "true" : "false") << '\t' << r.status;
            }
            table << '\n';
          }
          c_stratum.push_back(stratum);
          c_target.push_back(target);
          c["n_target"].push_back(n0);
          c["n_control"].push_back(n1);
          c["dropped_min_pct"].push_back(result.dropped_min_pct);
          c["dropped_min_feature_cells"].push_back(result.dropped_min_feature_cells);
          c["dropped_logfc"].push_back(result.dropped_logfc);
          c["tested"].push_back(result.rows.size());
          c["bh_family"].push_back(result.bh_family);
          c["called_bh_0_05"].push_back(result.called_bh);
          c["called_bonferroni_0_05"].push_back(result.called_bonferroni);
          c["called_bh_0_05_one_arm_only"].push_back(result.called_bh_one_arm);
          c["called_bonferroni_0_05_one_arm_only"].push_back(result.called_bonferroni_one_arm);
          if (test.lr) {
            c["invalid"].push_back(result.invalid);
            c["separation_limit"].push_back(result.separation_limit);
          }
          tested += result.rows.size();
          called_bh += result.called_bh;
          called_bonferroni += result.called_bonferroni;
        }
      auto& er = rec.results()["effects"][modality];
      er["comparisons"] = comparisons;
      er["skipped_insufficient_cells"] = skipped;
      er["normalization"] = modality == "rna" ? "log1p(CP10K)" : modality == "protein" ? "CLR per cell"
                            : atac_values_of_input ? "log-TFIDF (scale 10000) over every cell of the input, before unlabelled cells are dropped"
                                                   : "log-TFIDF (scale 10000)";
      er["effect"] = test.fold_change == FoldChange::MeanDiff ? "normalized mean difference"
                     : test.fold_change == FoldChange::PeakMean
                           ? "log2(mean(x)+1e-4) difference of the log-TF-IDF values x (Signac's fold change of a peak assay)"
                           : std::string(test.fold_change == FoldChange::Log1pSum ? v5 : v4) + (atac ? " of the log-TF-IDF values x" : "");
      er["test"] = test.lr ? std::string("RapidGLM binomial likelihood ratio, target vs control cells of the comparison: in_target ~ "
                                         "intercept + log_depth + raw peak count; depth is ") +
                                 (test.log1p_depth ? "log(1 + the full-assay raw peak total)"
                                                   : "the natural log of the full-assay raw peak total") +
                                 "; z is the signed square root of the LR statistic; peaks with counts in one "
                                 "arm only as for peak markers (fit_status separation_limit)"
                           : std::string("two-sided tie-corrected Wilcoxon on the normalized values, ") +
                                 (test.continuity ? "continuity correction" : "no continuity correction") +
                                 (test.tie_skip_largest ? "; the tie term leaves out the group of the largest value "
                                                          "(the P values FindMarkers returns through presto)"
                                                        : "");
      if (test.round_pct)
        er["pct_round"] = "fractions of detecting cells rounded to three decimals as R's round does, before the "
                          "comparison with min_pct and in the table";
      er["features"] = raw.n_cols;
      er["min_pct"] = test.min_pct;
      er["min_feature_cells"] = test.min_feature_cells;
      er["logfc"] = atac ? (test.logfc > 0 ? (test.logfc_scale == 1 ? Value(test.logfc)
                                                                    : Value("|effect| / ln 2 >= " + format_double(test.logfc)))
                                           : Value("not applied to accessibility"))
                    : modality == "rna" ? Value(test.logfc) : Value("|effect| / ln 2 >= " + format_double(test.logfc));
      er["tested"] = tested;
      er["called_bh_0_05"] = called_bh;
      er["called_bonferroni_0_05"] = called_bonferroni;
      auto& pc = er["per_comparison"];
      pc["stratum"] = c_stratum;
      pc["target"] = c_target;
      std::vector<std::string> keys = {"n_target", "n_control", "dropped_min_pct", "dropped_min_feature_cells",
                                       "dropped_logfc", "tested", "bh_family", "called_bh_0_05",
                                       "called_bonferroni_0_05", "called_bh_0_05_one_arm_only",
                                       "called_bonferroni_0_05_one_arm_only"};
      if (test.lr) keys.insert(keys.end(), {"invalid", "separation_limit"});
      for (const auto& key : keys) pc[key] = c[key];
    }
    rec.results()["effects"]["filters"] =
        std::string("detection rules: value > 0 in at least min_pct of the cells of either arm and in at least "
                    "min_feature_cells cells of either arm; then (RNA, protein") +
        (eo.atac_logfc > 0 ? ", accessibility" : "") +
        ") |log2 fold change| >= logfc; rules apply in "
        "that order and a feature is counted under the first that drops it; untested features are not listed";
    rec.results()["effects"]["p_adjust"] =
        "padj: Benjamini-Hochberg over the features of the comparison that pass the detection rules (bh_family); "
        "features dropped by the fold-change threshold and LR rows without a test count as P=1; "
        "padj_bonferroni: P times the number of features of the modality, capped at 1";
    rec.results()["effects"]["one_arm_only"] = "called features with no detection in the target or in the control cells";
    rec.results()["effects"]["test"] = "per modality (results.effects.<modality>.test); original target labels";
    rec.results()["effects"]["cluster_column"] = effect_cluster;
    rec.end_stage();
  }
  write_frame_tsv(m.obs, "barcode", join_path(outdir, "tables/cells.tsv"));
  if (write) {
    rec.begin_stage("write_analysis");
    if (classify) set_named(m.mods, "perturbation", std::move(signature));
    m.uns["analysis"]["perturbation"] = rec.to_value();
    write_h5mu(join_path(outdir, "analysis.h5mu"), m);
    rec.end_stage();
  }
  rec.write_json(join_path(outdir, "run_record.json"));
  return 0;
}
int run_perturbation(const Args& args) { return run_perturbation_impl(args, false); }
void validate_perturbation_options(const Args& args) { (void)run_perturbation_impl(args, true); }
}  // namespace msa
