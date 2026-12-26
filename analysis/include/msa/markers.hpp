// Marker features by the Wilcoxon rank-sum test, one group against all other cells.
// (Regression-based tests come from RapidGLM; see glm_seam.hpp.)
#pragma once

#include <string>
#include <limits>
#include <vector>

#include "msa/sparse.hpp"
#include "msa/value.hpp"

namespace msa {

enum class FoldChange {
  Log1pMean,  // log2(mean(expm1(x_in)) + 1) - log2(mean(expm1(x_out)) + 1); for log1p-scaled values
  MeanDiff,   // mean(x_in) - mean(x_out); for values that are not log-scaled (e.g. dsb)
  Log1pSum,   // log2((sum(expm1(x_in)) + 1) / n_in) - log2((sum(expm1(x_out)) + 1) / n_out); Seurat 5
  ValueSum,   // log2((sum(x_in) + 1) / n_in) - log2((sum(x_out) + 1) / n_out); Seurat 5 for a normalization
              // other than LogNormalize (CLR)
  PeakMean    // log2(mean(x_in) + 1/10000) - log2(mean(x_out) + 1/10000); Signac's fold change of a peak
              // assay (its FoldChange method for a ChromatinAssay), which Seurat's FindMarkers gets for peaks
};

struct MarkerOptions {
  int64_t top = 100;         // rows kept per group, by decreasing z (0 = all)
  bool tie_correct = true;
  bool continuity_correct = false;
  FoldChange fold_change = FoldChange::Log1pMean;
  int threads = 1;
  // Which rows are listed (every default lists what earlier builds listed). These are the rules of
  // Seurat's FindMarkers and FindAllMarkers; P values and padj are computed for every feature
  // before a row is left out.
  double min_pct = 0;          // a row needs a detection fraction of at least this in the group or outside it
  bool round_pct = false;      // the two fractions are rounded to three decimals as R's round does, before
                               // min_pct, and written rounded
  double logfc_threshold = 0;  // a row needs |logfc| of at least this (a fold change that is not a number fails)
  double max_pval = 0;         // > 0: rows with a P value at or above it are not listed
  int64_t min_cells_group = 0; // > 0: a group gets no rows unless it and its complement have this many cells
  // The values of x in double precision, one per stored entry in its order. When given, the ranks,
  // the means and the fold change are taken from these in place of the single-precision values of
  // x (two cells whose values differ only beyond single precision are then not tied).
  // rank_single (with values): the ranks compare each value rounded to the nearest single-precision
  // number, so such cells are tied, while the means and the fold change still read the doubles.
  const std::vector<double>* values = nullptr;
  bool rank_single = false;
  // true: the tie term of the rank-sum variance leaves out the run of cells that share the largest
  // value among the compared cells, when that value is above zero. The P values Seurat 5.3.0's
  // FindMarkers returns for its Wilcoxon test have this form (established on constructed values);
  // false: every run of equal values has its term (R's wilcox.test).
  bool ties_below_largest = false;
  // true: the sums over the cells outside a group, which the fold change reads, are the sums of the
  // other groups added up. false: the total less the group's sum, the arithmetic of earlier builds,
  // which loses the other cells when one cell of the group has a value whose expm1 is many orders
  // of magnitude above theirs (protein values of 60 and more with the Log1pSum fold change).
  bool sum_other_groups = false;
};

struct MarkerRow {
  int32_t group;
  int32_t feature;
  double z, logfc, pct_in, pct_out, mean_in, mean_out, pval, padj;
};

struct MarkerResult {
  std::vector<MarkerRow> rows;  // grouped by group, sorted by decreasing z within a group
  Value record;
};

// x: cells x features (e.g. shifted-log RNA). groups[i] in [0, n_groups) or -1 (excluded).
// z is the normal approximation of the Mann-Whitney U statistic (continuity correction optional);
// p-values are two-sided; padj is Benjamini-Hochberg over all features within a group.
MarkerResult wilcoxon_markers(const CsrMatrix& x, const std::vector<int32_t>& groups, int n_groups,
                              const MarkerOptions& opt);

void write_markers_tsv(const std::string& path, const MarkerResult& m, const std::vector<std::string>& group_names,
                       const std::vector<std::string>& feature_names);

struct FiniteMarkerRow {
  MarkerRow marker;
  int64_t n_group = 0, n_rest = 0;
  bool valid = false;
  std::string status;
};
struct FiniteMarkerResult {
  std::vector<FiniteMarkerRow> rows;
  Value record;
};
// Feature-specific finite-cell subsets, no imputation; tie/continuity correction;
// BH uses valid tests only. Invalid rows retain explicit status and sample sizes.
FiniteMarkerResult finite_wilcoxon_markers(const DenseMatrix& x, const std::vector<int32_t>& groups,
                                         int n_groups, int64_t min_cells, int threads);
void write_finite_markers_tsv(const std::string& path, const FiniteMarkerResult& m,
                             const std::vector<std::string>& groups,
                             const std::vector<std::string>& features);

struct PeakMarkerOptions {
  std::string test = "lr";
  double min_pct = 0.05;
  int64_t top = 100;  // displayed rows per group; the full result always retains all tests
  int threads = 1;
  // The depth covariate of the LR test: false, log(max(depth, 1)); true, log1p(depth).
  bool log1p_depth = false;
  // true: the two detection fractions are rounded to three decimals as R's round does before they
  // are compared with min_pct, and the table holds the rounded values (Seurat's FindMarkers).
  bool round_pct = false;
  // Continuity correction of the Wilcoxon test (test = "wilcoxon").
  bool continuity_correct = false;
  // test = "wilcoxon" only. seurat_fold_change: logfc is the avg_log2FC Seurat's FindMarkers returns
  // for a peak assay, Signac's log2(mean(x_in) + 1/10000) - log2(mean(x_out) + 1/10000) of the
  // normalized values, in place of the fold change of counts per 10,000. logfc_threshold, max_pval
  // and min_cells_group: the row rules of MarkerOptions (a group needs two cells on each side
  // whatever min_cells_group is). normalized_values: the entries of `normalized` in double
  // precision, one per stored entry in its order; the test and the fold change then read these
  // (rank_single: the ranks compare their single-precision rounding, as in MarkerOptions).
  bool seurat_fold_change = false;
  const std::vector<double>* normalized_values = nullptr;
  bool rank_single = false;
  bool ties_below_largest = false;  // test = "wilcoxon": the tie term of MarkerOptions
  double logfc_threshold = 0;
  double max_pval = 0;
  int64_t min_cells_group = 0;
};

// round(x, 3) as R (4.0.0 and later) returns it for 0 <= x <= 1: of the two neighbours with three
// decimals the nearer to x as represented, the one with the even last digit when they are equally near.
double r_round3(double x);

struct PeakMarkerRow {
  MarkerRow marker;
  double coefficient = std::numeric_limits<double>::quiet_NaN();
  double standard_error = std::numeric_limits<double>::quiet_NaN();
  double statistic = std::numeric_limits<double>::quiet_NaN();
  bool valid = true;
  std::string status;
};

struct PeakMarkerResult {
  std::vector<PeakMarkerRow> rows;  // group, ascending P value, feature index for ties
  Value record;
};

PeakMarkerResult peak_markers(const CsrMatrix& raw, const CsrMatrix& normalized,
                              const std::vector<int32_t>& groups, int n_groups,
                              const PeakMarkerOptions& opt);
// top=0 writes every tested peak; .gz suffix selects deterministic gzip output.
void write_peak_markers_tsv(const std::string& path, const PeakMarkerResult& result,
                            const std::vector<std::string>& groups,
                            const std::vector<std::string>& features, int64_t top = 100);

}  // namespace msa
