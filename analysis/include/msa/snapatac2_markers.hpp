// tl.marker_regions and tl.diff_test of SnapATAC2 2.8.0 at their defaults.
//
//   snap.tl.marker_regions(data, groupby, pvalue=0.01)
//   snap.tl.diff_test(data, cell_group1, cell_group2, features=None, covariates=None,
//                     direction="both", min_log_fc=0.25, min_pct=0.05)
//
// Written from the public source of SnapATAC2 2.8.0 (MIT): snapatac2/tools/_diff.py and
// snapatac2/tools/_misc.py (aggregate_X). The z-score is scipy's (scipy/stats/_stats_py.py,
// BSD-3-Clause); the two logistic fits of diff_test are scikit-learn's by scipy's L-BFGS-B
// (msa/sklearn_logistic.hpp). Checked on identical inputs against SnapATAC2
// (validation/snapatac2_compat/export_marker_steps.py, compare_marker_steps.py;
// tests/python/test_snapatac2_steps.py).
//
// The run stage calls marker_regions for --atac-markers rpkm-zscore (set by --atac-marker-compat
// snapatac2; src/pipeline.cpp), and the differential command calls diff_test for --method snapatac2-lr
// (src/differential_snapatac2.cpp).
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "msa/sparse.hpp"

namespace msa {
namespace snapatac2 {

// natsorted(numpy.unique(labels)): the distinct labels in the order of the natsort package at its
// defaults: a label is cut into runs of digits and runs of other characters; runs of digits
// compare as numbers, the others by code point, a label that starts with a digit before one that
// does not at that place ("0", "1", "2", "10", "-1"); labels with equal keys ("01", "1") keep
// their order by code point. ASCII digits only.
std::vector<std::string> natural_order(const std::vector<std::string>& labels);

// The length of a region named chrom:start-end (end - start), as aggregate_X reads it.
std::vector<int64_t> region_lengths(const std::vector<std::string>& names);

struct MarkerRegionsOptions {
  double pvalue = 0.01;
  bool keep_statistics = true;   // hold the three matrices below
};
struct MarkerRegions {
  std::vector<std::string> groups;            // every group, in natural order
  DenseMatrix rpkm;                           // groups x features: aggregate_X(normalize="RPKM")
  DenseMatrix z;                              // zscore(log2(1 + rpkm), axis=0)
  DenseMatrix sf;                             // norm.sf(z)
  std::vector<std::vector<int32_t>> markers;  // per group: the features with sf < pvalue, ascending
  int64_t n_rows = 0;                         // marker rows over all groups
  int64_t features_without_z = 0;             // features whose z is NaN (the same value in every group)
};
// marker_regions: the counts of every feature summed over the cells of a group; a group's sums
// divided by (their total / 1e6) and by (the feature's length / 1000); log2(1 + x); for every
// feature the mean and the standard deviation over the groups (n in the denominator, the groups
// added in natural order), z = (x - mean) / sd, NaN when sd <= |machine epsilon x mean|; a
// feature is a marker of a group when the upper normal tail of its z is below `pvalue`. The
// function returns the groups that have at least one marker; here every group has an entry.
MarkerRegions marker_regions(const CsrMatrix& x, const std::vector<std::string>& group_of_cell,
                             const std::vector<int64_t>& feature_length, const MarkerRegionsOptions& options = MarkerRegionsOptions());

struct DiffTestOptions {
  double min_log_fc = 0.25;
  double min_pct = 0.05;
  int direction = 0;       // 0: "both"; 1: "positive" (enriched in group 1); -1: "negative"
  int max_iter = 1000;     // of each logistic fit
  double tol = 1e-4;
};
struct DiffTest {
  // One entry per tested feature, in the order of the features given. SnapATAC2 returns the rows
  // sorted by the adjusted P value (rows with equal values in no defined order).
  std::vector<int64_t> feature;
  std::vector<double> log2_fold_change;
  std::vector<double> p_value;
  std::vector<double> adjusted_p_value;
  std::vector<double> chi;                     // -2 (log-likelihood of the reduced fit - of the full fit)
  std::vector<double> loglik_reduced, loglik_full;
  std::vector<int32_t> iterations_reduced, iterations_full;
  std::vector<int8_t> status_reduced, status_full;   // of the optimizer, see msa/sklearn_logistic.hpp
  int64_t features_given = 0;
  int64_t features_passing_min_pct = 0;
  // sort_by_adjusted_p(): the row order of a stable sort by adjusted P value.
  std::vector<int64_t> order_by_adjusted_p() const;
};
// diff_test: the cells of the two groups (indices into the rows of x, group 1 first); over ALL
// columns of x: per group the summed counts + 1, per million of their total, and log2 of the ratio
// (group 1 over group 2). A feature is tested when at least min_pct of the cells of either group
// have a count and |log2 ratio| >= min_log_fc (the ratio itself, or its negative, for the two
// one-sided directions). Test: presence (count > 0) of the feature in a cell, two logistic fits
// with an intercept, the reduced one on log1p(the cell's total count over all columns) and the
// full one on that and the group (0 for group 1, 1 for group 2); chi = -2 (log-likelihood reduced
// - full), P = the upper tail of chi-square with 1 degree of freedom; Benjamini-Hochberg over the
// tested features. `features`: the columns to test (empty: all).
DiffTest diff_test(const CsrMatrix& x, const std::vector<int64_t>& cells_group1, const std::vector<int64_t>& cells_group2,
                   const std::vector<int64_t>& features, const DiffTestOptions& options = DiffTestOptions(), int threads = 1);

// _p_adjust_bh: Benjamini-Hochberg as SnapATAC2 computes it (the largest P first, the running
// minimum of P x n / rank, at most 1).
std::vector<double> p_adjust_bh(const std::vector<double>& p);

}  // namespace snapatac2
}  // namespace msa
