#pragma once
#include <limits>
#include <map>

#include "msa/anndata.hpp"
#include "msa/cli_args.hpp"
#include "msa/markers.hpp"
namespace msa {
struct GeneSet {
  std::string name;
  std::vector<std::string> genes;
};
std::vector<GeneSet> read_gmt(const std::string& path);
struct ModuleOptions {
  int bins = 24, controls = 100;
  uint64_t seed = 0;
};
struct ModuleResult {
  DenseMatrix scores;
  std::vector<std::vector<int64_t>> features, controls;
  Value record;
};
ModuleResult module_scores(const CsrMatrix& log_expression, const std::vector<std::string>& symbols,
                           const std::vector<GeneSet>& sets, const ModuleOptions& options = {},
                           const std::vector<std::vector<int64_t>>& supplied_controls = {});
std::vector<std::string> cell_cycle_phase(const DenseMatrix& scores, int s_column, int g2m_column);
struct SignatureResult {
  DenseMatrix values, neighbors;
  Value record;
};
// Seurat 5.3 convention: log1p(mean(expm1(NT log expression))) - cell log expression.
SignatureResult perturbation_signature(const CsrMatrix& expression, const DenseMatrix& embedding,
                                       const std::vector<std::string>& targets, const std::string& control,
                                       const std::vector<std::string>& splits, int neighbors = 20,
                                       int threads = 1);
struct MixscapeOptions {
  int min_genes = 5, min_cells = 5, iterations = 10, threads = 1;
  double logfc = 0.25, pvalue = 0.05;
  std::string perturbation_type = "KO";
  // The start of the mixture fit. false: mixing proportions 0.25, 0.5 and 0.75 for the perturbed
  // component, the fit with the best likelihood. true: the one start that Seurat's RunMixscape has
  // in effect, proportions u1 / (u1 + u2) and u2 / (u1 + u2) of the first two uniforms R draws
  // after set.seed(1) (0.41640 for the control component, 0.58360 for the perturbed one): its
  // cell lookup seeds the generator with 1 before every fit.
  bool em_start_r = false;
  // A mixture fit that reaches 5,000 iterations without meeting its tolerance. false: the cells
  // of the target are Unclassified. true: they are classified from the fit at the cap, as
  // RunMixscape does (the fit returns with a warning and is used).
  bool em_classify_at_cap = false;
  // The test that selects the differential genes of a target (and of a class for the LDA).
  // false: the suite's Wilcoxon test, no continuity correction, detection fractions as they are.
  // true: as Seurat's FindMarkers runs it for TopDEGenesMixscape: the continuity correction of its
  // test, its tie correction (MarkerOptions::ties_below_largest), and the two detection fractions
  // rounded to three decimals before the minimum of 0.1.
  bool de_seurat = false;
  // Features the signature holds besides the Mixscape genes (column indices of the expression
  // matrix, in the order wanted; no index twice). Empty: the Mixscape genes only. The values of
  // the Mixscape genes, and with them the classes, do not depend on it.
  std::vector<int64_t> signature_features;
};
// The two-component fit of Mixscape under em_start_r, as mixtools::normalmixEM returns it when
// RunMixscape calls it (first component fixed at the control mean and SD, start as above, 5,000
// iterations, tolerance 1e-8 on the increase of the log-likelihood). Its iteration is not the
// plain EM update: the proportion and the mean are updated from the posteriors, the posteriors
// are taken again, and the standard deviation and the proportion are updated from those. This
// was established from the documented arguments and the returned values of that function.
// Exposed for tests.
struct MixtureFit {
  double mu = 0, sd = 1, weight = .5, loglik = 0;  // of the free (perturbed) component
  bool converged = false;
  int iterations = 0;
  std::vector<double> first_logliks;  // of the start and the first two updates
};
MixtureFit mixscape_mixture_as_r(const std::vector<double>& x, double control_mean, double control_sd,
                                 double start_mean, double start_sd, int max_iterations = 5000);
struct MixscapeResult {
  std::vector<std::string> classes, global, status;
  std::vector<double> probability, initial_projection;
  std::vector<int64_t> features;
  std::map<std::string, std::vector<int64_t>> markers;
  SignatureResult signature;
  Frame models;
  Value record;
};
MixscapeResult mixscape(const CsrMatrix& log_expression, const DenseMatrix& embedding,
                        const std::vector<std::string>& targets, const std::string& control,
                        const std::vector<std::string>& signature_splits,
                        const std::vector<std::string>& classification_splits,
                        const MixscapeOptions& options = {}, int neighbors = 20);
// Class-specific signature PCs -> within-class-whitened LDA, trained on KO/KD/perturbed + NT cells.
// NP cells are projected but never used to fit the discriminant axes.
// class_gene_expression (with class_gene_options): the genes of a class are recomputed as Seurat's
// PrepLDA does, the differential genes of its classified cells against the control cells by the
// test of the Mixscape step, in place of the Mixscape genes of the target (all its cells); their
// signature is computed from the stored control neighbours. class_components receives the
// projected components of every class (cells x components, the classes in the order of
// record["component_classes"]).
DenseMatrix mixscape_lda(const MixscapeResult& result, const std::vector<std::string>& targets,
                         const std::string& control, int pcs = 10, uint64_t seed = 0, int threads = 1,
                         Value* record = nullptr, const CsrMatrix* class_gene_expression = nullptr,
                         const MixscapeOptions* class_gene_options = nullptr, DenseMatrix* class_components = nullptr);
// Effect tests of a target against its control cells. A feature passes the detection rules when
// it is detected (value > 0) in at least min_pct of the cells of either arm and in at least
// min_feature_cells cells of either arm. It is tested when, for RNA and protein, it also has
// |log2 fold change| >= logfc. Accessibility has its own detection floor and test.
// The defaults are the set named none.
struct EffectOptions {
  std::string compat = "none", atac_test = "lr";
  double min_pct = 0.01, logfc = 0.1, atac_min_pct = 0.05;
  // Fold-change threshold of accessibility on |effect| (0: not applied).
  double atac_logfc = 0;
  int64_t min_feature_cells = 10, atac_min_feature_cells = 3;
  // Cells needed in each arm for a comparison to be made; -1: the Mixscape minimum (--min-cells).
  int64_t min_group_cells = -1;
  FoldChange rna_fold_change = FoldChange::Log1pSum;
  // Continuity correction of the Wilcoxon tests (half a rank towards the expectation).
  bool continuity = false;
  // Detection fractions rounded to three decimals as R's round does before they are compared
  // with the minimum fraction, and written rounded (Seurat's FindMarkers).
  bool round_pct = false;
  // The tie correction of the Wilcoxon tests without the tie group of the largest value (see
  // MarkerOptions::ties_below_largest): the P values FindMarkers returns through presto.
  bool tie_skip_largest = false;
  // Accessibility: the depth covariate of the LR test, log(max(depth, 1)) or log1p(depth) (no
  // set changes it), and what `effect` holds (mean difference under none; Seurat's fold change
  // of the log-TF-IDF values under a Seurat set).
  bool atac_log1p_depth = false;
  FoldChange atac_fold_change = FoldChange::MeanDiff;
};
// none:    the set of the suite: Seurat 5's detection fraction (0.01), fold-change threshold
//          (0.1) and fold change, with a floor of 10 detecting cells for the Wilcoxon tests, no
//          continuity correction and unrounded fractions.
// seurat5: the parameters of Seurat 5.3.0's FindMarkers(test.use = "wilcox") and nothing else:
//          min.pct 0.01 on fractions rounded to three decimals, logfc.threshold 0.1, its fold
//          change, the continuity correction of its test, min.cells.group 3 and no floor on
//          detecting cells (min.cells.feature is read by its Poisson and negative binomial
//          tests only). The same call for a peak assay: the Wilcoxon test on the log-TF-IDF
//          values (its data layer), the same minimum fraction and fold-change threshold, the
//          fold change of those values.
// seurat4: the documented FindMarkers defaults of Seurat 4 (min.pct 0.1, logfc.threshold 0.25,
//          the pseudocount added to the mean; min.cells.feature documented as used by the
//          Poisson and negative binomial tests only), with the rounding, the continuity
//          correction and min.cells.group as under seurat5; accessibility likewise.
// The accessibility floors and threshold of a Seurat set (atac_min_pct, atac_min_feature_cells,
// atac_logfc) are those of the set itself: effect_compat() returns them resolved.
EffectOptions effect_compat(const std::string& name);
struct EffectTest {  // the resolved test of one modality
  FoldChange fold_change = FoldChange::MeanDiff;
  double min_pct = 0, logfc = 0, logfc_scale = 1;  // threshold on |effect| * logfc_scale
  int64_t min_feature_cells = 0;
  bool lr = false;  // LR on raw counts with log depth (glm::da_lr); otherwise Wilcoxon
  bool continuity = false, round_pct = false, log1p_depth = false, tie_skip_largest = false;
  int threads = 1;
};
EffectTest effect_test(const EffectOptions& options, const std::string& modality, int threads);
struct EffectRow {
  int64_t feature = 0;
  double mean_target = 0, mean_control = 0, effect = 0, z = 0, pval = 1, padj = 1, pct_target = 0, pct_control = 0,
         padj_bonferroni = 1, coefficient = std::numeric_limits<double>::quiet_NaN(),
         standard_error = std::numeric_limits<double>::quiet_NaN(),
         statistic = std::numeric_limits<double>::quiet_NaN();
  bool valid = true;
  std::string status = "ok";
  int64_t detecting_target = 0, detecting_control = 0;  // cells with a value above 0 (not written)
};
struct EffectResult {
  std::vector<EffectRow> rows;  // tested features by decreasing z; rows without a test last
  int64_t n_target = 0, n_control = 0, features = 0, dropped_min_pct = 0, dropped_min_feature_cells = 0,
          dropped_logfc = 0, bh_family = 0, invalid = 0, separation_limit = 0, called_bh = 0,
          called_bonferroni = 0, called_bh_one_arm = 0, called_bonferroni_one_arm = 0;
};
// codes: 0 target, 1 control, -1 left out. Means, effect and detection come from the normalized
// values. padj is BH over the features that pass the detection rules (bh_family): a feature
// dropped by the fold-change threshold only is not listed and counts as P = 1, as a row without
// a test does. padj_bonferroni is P times all features. Under LR the test is glm::da_lr on the
// raw counts with depth, the full-assay raw total of each cell.
EffectResult effect_tests(const CsrMatrix& normalized, const std::vector<int32_t>& codes, const EffectTest& test,
                          const CsrMatrix* raw = nullptr, const std::vector<double>* depth = nullptr);
std::string perturbation_usage();
int run_perturbation(const Args& args);
// Validate CLI options without opening biological inputs or creating outputs.
void validate_perturbation_options(const Args& args);
}  // namespace msa
