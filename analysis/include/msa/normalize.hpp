// Normalization (RNA, ATAC, protein) and feature selection.
#pragma once

#include <string>
#include <vector>

#include "msa/sparse.hpp"
#include "msa/value.hpp"

namespace msa {

// ---- RNA ------------------------------------------------------------------
// Shifted logarithm of counts per `target_sum`: log1p(x / total * target_sum).
CsrMatrix shifted_log(const CsrMatrix& counts, double target_sum);
// The same values in double precision for the stored entries of the given features (ascending
// column indices), in the order of select_cols(shifted_log(counts, target_sum), features): one
// value per entry, log1p(x / total * target_sum) without the rounding to single precision.
std::vector<double> shifted_log_values(const CsrMatrix& counts, double target_sum, const std::vector<int64_t>& features);

// Analytic Pearson residuals (Lause et al. 2021) for the given features, dense cells x features:
// r = (x - mu) / sqrt(mu + mu^2 / theta), mu = total_cell * total_gene / total, clipped to
// +/- clip (clip <= 0 means sqrt(n_cells)).
DenseMatrix pearson_residuals(const CsrMatrix& counts, const std::vector<int64_t>& features, double theta, double clip);

// ---- ATAC -----------------------------------------------------------------
// TF-IDF variants, named by formula (tf = x / cell total; idf = n_cells / feature total):
//   log-tfidf    : log1p(tf * idf * s)             [default; Signac method 1]
//   tf-logidf    : tf * log1p(idf)                  [Signac method 2]
//   logtf-logidf : log1p(tf * s) * log1p(idf)       [Signac method 3; muon's default]
//   idf          : x * idf                           [Signac method 4]
enum class TfIdf { LogTfIdf, TfLogIdf, LogTfLogIdf, Idf };
TfIdf parse_tfidf(const std::string& s);
std::string tfidf_name(TfIdf t);
CsrMatrix tfidf(const CsrMatrix& counts, TfIdf variant, double scale_factor, std::vector<double>* idf_out = nullptr);
// The values of tfidf() before they are rounded to single precision, for the stored entries of the
// features given (ascending), row by row in the order of the entries: the values of
// select_cols(tfidf(counts, ...), features) in double precision. Totals and document frequencies are
// those of the whole matrix, as in tfidf().
std::vector<double> tfidf_values(const CsrMatrix& counts, TfIdf variant, double scale_factor,
                                 const std::vector<int64_t>& features);

// ---- Protein --------------------------------------------------------------
// Centered log-ratio per cell (Seurat margin 2): log1p(x / exp(sum(log1p(x)) / n_features)).
CsrMatrix clr_per_cell(const CsrMatrix& counts);

struct DsbOptions {
  double pseudocount = 10.0;
  bool denoise = true;           // step II: remove the per-cell technical component
  bool use_isotypes = true;
  int gmm_iterations = 200;
  // The two rules of the dsb package (2.0.1) that differ from the defaults above.
  //   scale_noise: the columns of the noise matrix (isotype controls and the per-cell background
  //   mean) are divided by their standard deviations before the first principal component is
  //   taken (prcomp(scale = TRUE)); false leaves them centred only.
  //   mixture_background: the per-cell background mean is the mean dsb takes from
  //   mclust::Mclust(x, G = 2): see mixture2_first_mean.
  bool scale_noise = false;
  bool mixture_background = false;
};
struct DsbResult {
  DenseMatrix normalized;        // cells x proteins
  std::vector<double> technical_component;
  std::vector<double> background_mean;  // per cell mean of the lower GMM component
  Value record;
};
// The mean of the first component of a two-component univariate Gaussian mixture as
// mclust::Mclust(x, G = 2)$parameters$mean[1] reports it (established on the package's documented
// calls, not from its source): the EM starts from the classification that puts the lowest
// floor(n / 2) values in the first component; an iteration is an M-step followed by an E-step;
// it stops when the log likelihood changes by less than 1e-5 relative to 1 + |log likelihood|;
// the reported mean is that of the last M-step, or of one more M-step when the weights of the last
// E-step have moved the mixing proportions by more than sqrt(machine epsilon) (sum of squares over
// the two components). Equal ("E") and unequal ("V") variances are both fitted and the model with
// the higher BIC is taken. *ok is false when neither fit exists (a
// component without weight or variance); the value is then NaN.
double mixture2_first_mean(const std::vector<double>& x, bool* ok = nullptr, bool* unequal_variances = nullptr);
// dsb (Mule, Martins & Tsang, Nat Commun 2022), implemented from the paper: ambient-corrected
// log counts standardized against empty droplets, then the per-cell technical component (first
// principal component of the background mean and isotype controls) regressed out per protein.
DsbResult dsb(const CsrMatrix& cell_counts, const CsrMatrix& empty_counts, const std::vector<int64_t>& isotypes,
              const DsbOptions& opt);

// ---- Feature selection ----------------------------------------------------
struct HvgResult {
  std::vector<int64_t> selected;  // feature indices, in decreasing variability order
  std::vector<double> mean, variance, variance_expected, variance_standardized;
  std::vector<int64_t> rank;      // 0-based rank; -1 = not selected
};
// Variance-stabilized HVG on raw counts (Seurat v3 "vst"): loess (degree 2, span 0.3) of
// log10 variance on log10 mean; counts clipped at mean + sqrt(n) * expected sd; the
// standardized variance ranks genes.
HvgResult hvg_vst(const CsrMatrix& counts, int64_t n_top, double span = 0.3);

// Local quadratic regression (loess, degree 2, tricube weights, direct evaluation at each x).
std::vector<double> loess_fit(const std::vector<double>& x, const std::vector<double>& y, double span);

// Where a cell of the interpolation tree is cut when its median lies in a run of equal x values
// and the two ends of the run are equally far from the median: after the run (Upper, what R's
// loess returns) or before it (Lower, what the DoubletFinder caller was released with).
enum class LoessRunTie { Upper, Lower };
// The same regression evaluated as R's loess does by default (surface = "interpolate", cell =
// 0.2): the x range, widened by 0.5% at each end, is cut at medians until no cell holds more than
// floor(n * span * 0.2) points; the regression gives a value and a slope at each cut and at the
// two ends, and a cubic Hermite polynomial between neighbouring cuts gives the fit at each x.
// Written from the published description of loess and checked against the values and tree R
// returns; no loess source was read.
std::vector<double> loess_fit_interpolated(const std::vector<double>& x, const std::vector<double>& y, double span,
                                           LoessRunTie tie = LoessRunTie::Upper);
// The "vst" selection with the arithmetic of Seurat 5.3.0's FindVariableFeatures: the variance
// and the standardized variance accumulated in Seurat's order, the interpolated fit above, genes
// without counts left out, equal standardized variances in input order. `rank` is filled as in
// hvg_vst. One implementation for the run stage (--rna-hvg-fit interpolated) and the
// DoubletFinder caller.
HvgResult hvg_vst_seurat(const CsrMatrix& counts, int64_t n_top, double span = 0.3,
                         LoessRunTie tie = LoessRunTie::Upper, bool seurat_order = false);

enum class AtacSelect { CountQuantile, MinCount, TopN, All, CountPercentile };
AtacSelect parse_atac_select(const std::string& s);
// count-quantile: keep features whose total count is at least the q-quantile of totals (Signac
// FindTopFeatures 'qN'); min-count: total >= value; top-n: the `value` most accessible features
// after dropping the top and bottom 0.5% by count (SnapATAC2 select_features); all.
// count-percentile: the rule of Signac's FindTopFeatures(min.cutoff = "qN") itself: a feature is
// kept when the share of features with a total at or below its own is above `value` (N / 100).
// It differs from count-quantile when the totals on the two sides of the quantile are not equal,
// and it keeps features without counts when more than `value` of the features have none (the
// other rules never keep a feature without counts).
std::vector<int64_t> select_atac_features(const CsrMatrix& counts, AtacSelect mode, double value);

}  // namespace msa
