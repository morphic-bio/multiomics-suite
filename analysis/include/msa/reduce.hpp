// Dimensionality reduction: PCA, LSI and spectral embedding (truncated SVD by IRLBA).
#pragma once

#include <cstdint>
#include <vector>

#include "msa/sparse.hpp"
#include "msa/value.hpp"

namespace msa {

struct PcaOptions {
  int n_comps = 50;
  bool center = true;
  bool scale = true;      // divide each feature by its standard deviation
  double clip = 0.0;      // > 0: clip z-scores at +/- clip (sparse unless a gene's mean exceeds clip sd); 0 = no clip
  // After the clip: true subtracts each feature's mean of the clipped values, so the decomposed
  // matrix is centred (scanpy's scale-then-pca); false decomposes the clipped z-scores as they
  // are (Seurat's ScaleData and RunPCA with approx = TRUE, which does not centre again).
  bool clip_recenter = true;
  // First right vector of the iterative decomposition, one value per feature; empty: drawn from
  // `seed` by the library's generator.
  std::vector<double> start;
  // Dimensions of the working subspace beyond n_comps; 0: the library's default, the larger of 7
  // and n_comps. R's irlba adds 7.
  int extra_work = 0;
  // pca() only: the values of the matrix in double precision, one per stored entry in its order.
  // When given, the column means and standard deviations, the clip and the decomposition read
  // these in place of the single-precision values of the matrix (Seurat scales and decomposes
  // double-precision values); the variance of a column is then the sum of squared deviations
  // from its mean over every cell, divided by n - 1.
  const std::vector<double>* values = nullptr;
  uint64_t seed = 0;
  int threads = 1;
};

struct Embedding {
  DenseMatrix cells;        // n_cells x k
  DenseMatrix loadings;     // n_features x k
  std::vector<double> singular_values;
  std::vector<double> variance;        // per component
  std::vector<double> variance_ratio;  // of total variance
  Value record;
};

// PCA of a cells x features matrix (e.g. log-normalized counts of highly variable genes).
// Centering and scaling are applied implicitly, so the sparse matrix is never densified unless
// clipping is requested. Cell embeddings are U * D.
Embedding pca(const CsrMatrix& x, const PcaOptions& opt);

// PCA of a dense matrix (e.g. Pearson residuals).
Embedding pca_dense(const DenseMatrix& x, const PcaOptions& opt);

struct LsiOptions {
  int n_comps = 50;
  double depth_cor_max = 0.5;  // drop components with |Pearson r| to log depth >= this
  // >= 0: components are kept by position instead, all after the first drop_first (0 keeps every
  // component); the correlation with depth is recorded and not used.
  int drop_first = -1;
  bool standardize = true;     // scale each kept component to mean 0, sd 1 (as Signac RunSVD)
  // Dimensions of the working subspace beyond n_comps; 0: the library's default, the larger of 7
  // and n_comps. Signac's RunSVD works in 3 * n_comps dimensions: extra_work = 2 * n_comps.
  int extra_work = 0;
  // First right vector of the iterative decomposition, one value per feature (column); empty:
  // drawn from `seed` by the library's generator.
  std::vector<double> start;
  // The values of the matrix in double precision, one per stored entry in its order; when given
  // the decomposition reads these in place of the single-precision values of the matrix.
  const std::vector<double>* values = nullptr;
  uint64_t seed = 0;
  int threads = 1;
};

struct LsiResult {
  Embedding embedding;            // kept components only
  std::vector<double> depth_correlation;  // all components
  std::vector<int64_t> kept;              // indices of kept components
};

// LSI: truncated SVD of a TF-IDF matrix (not centered); components correlated with log
// sequencing depth are dropped.
LsiResult lsi(const CsrMatrix& tfidf, const std::vector<double>& depth, const LsiOptions& opt);

struct SpectralOptions {
  int n_comps = 30;
  bool weight_by_sqrt_eigenvalue = true;
  uint64_t seed = 0;
  int threads = 1;
  int iterations = 12;
  int oversample = 20;
};

// Spectral embedding (as in SnapATAC2): rows IDF-weighted (ln(n / n_cells_with_feature)) and
// L2-normalized, cosine similarity S without self-similarity, leading eigenvectors of
// D^-1/2 (S - I) D^-1/2 computed matrix-free by randomized subspace iteration.
Embedding spectral(const CsrMatrix& counts, const SpectralOptions& opt);

// Largest-first truncated SVD of a sparse matrix (thin wrapper used by the above and by tests).
// extra_work > 0 sets the dimensions of the working subspace beyond k (0: the library's default).
// start, when given and not empty, is the first right vector (one value per column of x).
// values, when given, are the entries of x in double precision (one per stored entry, in order).
void truncated_svd(const CsrMatrix& x, int k, uint64_t seed, int threads, DenseMatrix* u, std::vector<double>* d,
                   DenseMatrix* v, const std::vector<double>* col_center = nullptr,
                   const std::vector<double>* col_scale = nullptr, int extra_work = 0,
                   const std::vector<double>* start = nullptr, const std::vector<double>* values = nullptr);

// Principal angles between the column spaces of two embeddings (same cells): cosines of the
// principal angles, largest first. Used for subspace similarity against reference tools.
std::vector<double> subspace_cosines(const DenseMatrix& a, const DenseMatrix& b);

}  // namespace msa
