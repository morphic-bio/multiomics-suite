// The RNA chain as scanpy 1.11.5 runs it with every function at its defaults, step by step:
// normalize_total, log1p, highly_variable_genes (flavours seurat and seurat_v3), scale, pca,
// neighbors (the exact search and the graph scanpy stores) and rank_genes_groups.
//
// Each routine follows the arithmetic of the package: the precision of every intermediate, the
// order of the sums and the handling of ties. Written from the packages' public sources (scanpy,
// numpy, scipy, scikit-learn, umap-learn, statsmodels: BSD) and, for pandas, from its documentation
// and its results; checked step by step on identical inputs against files written by scanpy
// (validation/scanpy_compat, tests/python/test_scanpy_compat.py). Nothing here needs Python at
// run time and nothing reads a package's output.
//
// The run stage reaches these routines through --rna-compat scanpy, --cluster-compat scanpy,
// --marker-compat scanpy and the single options behind them (src/pipeline.cpp; METHODS.md).
#pragma once

#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "msa/sparse.hpp"

namespace msa {
namespace scanpy {

// ---- sums over cells ----------------------------------------------------------------------
// Per-gene mean and variance (n - 1 in the denominator) of a cells x genes matrix as scanpy's
// _get_mean_var returns them for a CSR matrix. The package accumulates each gene's sum and sum
// of squares in `stripes` partial sums, cells i, i + stripes, i + 2 stripes, ... in one partial
// sum, and adds the partial sums in order; `stripes` is the number of numba threads of the
// Python process (the last digits of scanpy's own means depend on it). squares_single: each
// square is rounded to single precision before it is added, as for a single-precision matrix;
// false: the squares are exact, as for a matrix of integers.
struct MeanVar {
  std::vector<double> mean, var;
};
MeanVar mean_var(const CsrMatrix& x, int stripes = 1, bool squares_single = true);

// ---- normalize_total, log1p ---------------------------------------------------------------
struct NormalizeTotal {
  CsrMatrix x;                 // single precision, the structure of the input
  std::vector<float> factor;   // per cell: total / target (1 where the total is 0)
  float target = 0.f;          // the target used
};
// target_sum <= 0: the median of the cells' totals (scanpy's default, target_sum=None), every
// cell included; totals are sums in double precision rounded to single; the median of an even
// number of cells is the single-precision mean of the two middle totals.
NormalizeTotal normalize_total(const CsrMatrix& counts, double target_sum = 0.0);
// log1p of every stored value in single precision.
void log1p_inplace(CsrMatrix& x);

// ---- highly_variable_genes ----------------------------------------------------------------
struct HvgSeuratOptions {
  int64_t n_top_genes = 0;  // 0: the cutoffs below decide (scanpy's default, n_top_genes=None)
  double min_mean = 0.0125, max_mean = 3.0, min_disp = 0.5;
  double max_disp = std::numeric_limits<double>::infinity();
  int n_bins = 20;
  int stripes = 1;
};
struct HvgSeurat {
  std::vector<double> means;             // log1p of the mean of expm1(x)
  std::vector<double> dispersions;       // log(variance / mean); NaN where the variance is 0
  std::vector<double> dispersions_norm;  // (dispersion - bin mean) / bin sd; scanpy stores it in single precision
  std::vector<uint8_t> highly_variable;
  int64_t n_selected = 0;
};
// flavor="seurat" (the default) on log-normalized values with natural logarithms.
HvgSeurat highly_variable_genes_seurat(const CsrMatrix& lognorm, const HvgSeuratOptions& options = HvgSeuratOptions());

struct HvgSeuratV3Options {
  int64_t n_top_genes = 2000;
  double span = 0.3;
  int stripes = 1;
  bool squares_single = true;  // see mean_var: true for single-precision counts, false for integers
};
struct HvgSeuratV3 {
  std::vector<double> means, variances, variances_norm;
  std::vector<double> rank;              // 0 = most variable; NaN for genes outside the first n_top_genes
  std::vector<uint8_t> highly_variable;
};
// flavor="seurat_v3" on counts, one batch.
HvgSeuratV3 highly_variable_genes_seurat_v3(const CsrMatrix& counts, const HvgSeuratV3Options& options = HvgSeuratV3Options());

// ---- scale --------------------------------------------------------------------------------
struct Scale {
  std::vector<double> mean, std;  // per gene; std is 1 where the variance is 0
};
Scale scale_parameters(const CsrMatrix& lognorm, int stripes = 1);
// The scaled values of the listed genes, cells x genes in double precision:
// (x - mean) / std, no clipping (scale's defaults: zero_center=True, max_value=None).
DenseMatrix scaled_columns(const CsrMatrix& lognorm, const Scale& scale, const std::vector<int64_t>& genes);
// The listed genes without scaling, in double precision (the values pca reads when scale is not called).
DenseMatrix dense_columns(const CsrMatrix& x, const std::vector<int64_t>& genes);

// ---- pca ----------------------------------------------------------------------------------
struct Pca {
  DenseMatrix embedding;   // cells x components: U * S; rounded to single precision when single_output
  DenseMatrix components;  // genes x components
  std::vector<double> singular_values, variance, variance_ratio;
};
// pca's defaults on a dense matrix: columns centred on their means, the first n_comps singular
// triplets, each component's sign chosen so that its loading of largest absolute value is
// positive (scikit-learn's svd_flip with u_based_decision=False), embedding U * S, variance
// S^2 / (n - 1). scikit-learn's ARPACK run starts from uniform(-1, 1) values drawn from
// RandomState(seed) and iterates to machine precision; this routine takes the eigenvectors of
// the smaller of the two cross-product matrices in double precision instead, so the result
// does not depend on a seed and agrees with the package's to rounding.
// Dense reductions use a fixed one-worker BLAS/LAPACK configuration at every
// requested pipeline budget, preserving the accepted one-worker arithmetic.
// Each call restores the caller's BLAS setting; SIMD remains enabled.
Pca pca(const DenseMatrix& x, int n_comps = 50, bool single_output = true, int threads = 1);
// The start vector scikit-learn hands to ARPACK: uniform(-1, 1, size) from RandomState(seed).
std::vector<double> arpack_start(uint32_t seed, int64_t size);

// ---- neighbors ----------------------------------------------------------------------------
// The lists neighbors keeps: for each cell the cell itself and its n_neighbors - 1 nearest
// other cells, nearest first, with Euclidean distances.
struct Neighbors {
  int64_t n = 0;
  int k = 0;                    // n_neighbors: the cell itself is the first item
  std::vector<int32_t> index;   // n x k
  std::vector<double> dist;     // n x k
  std::string method;
};
// scanpy's exact search (below 8,192 cells with the Euclidean metric): brute force over the
// single-precision embedding. Squared distances are |x|^2 + |y|^2 - 2 x.y in double precision,
// negative values set to 0, as scikit-learn computes them, and rank the cells (equal values: the
// lower index first); the distance kept is the single-precision square root of the squared
// distance rounded to single precision, which is what scikit-learn returns for a
// single-precision embedding.
Neighbors neighbors_exact(const std::vector<float>& x, int64_t n, int d, int n_neighbors = 15, int threads = 1);
// n_obs at and above which neighbors() searches approximately (pynndescent) with the Euclidean metric.
constexpr int64_t kApproximateFrom = 8192;

// The weighted graph scanpy stores as `connectivities` (umap-learn's fuzzy_simplicial_set with
// local_connectivity = 1 and set_op_mix_ratio = 1), from lists that hold the cell itself first.
// The precision of each step is umap-learn's as it runs: distances, rho, the kernel width that is
// kept and the weights in single precision (exp is the C library's single-precision routine),
// the search for the width in double precision; the union of the two directions is
// (a + b) - a * b in single precision. The result is symmetric, without a diagonal, indices
// ascending within a row.
CsrMatrix connectivities(const Neighbors& neighbors);
// The matrix scanpy stores as `distances` for the exact search: each cell's n_neighbors - 1
// other cells in list order.
CsrMatrix distances(const Neighbors& neighbors);

// ---- rank_genes_groups --------------------------------------------------------------------
struct RankGenesOptions {
  std::string method = "t-test";   // "t-test" (the default: Welch) or "wilcoxon" (no tie correction, the default)
  int stripes = 1;
};
struct RankGenesGroup {
  std::vector<int32_t> gene;            // every gene, by decreasing score in numpy's sort order
  std::vector<float> score, logfoldchange;
  std::vector<double> pval, pval_adj;
};
struct RankGenes {
  std::vector<RankGenesGroup> groups;   // in the order of the group codes 0 .. n_groups - 1
};
// One group against all other cells (reference="rest") on log-normalized values with natural
// logarithms; Benjamini-Hochberg over all genes within a group. labels[i] in [0, n_groups).
RankGenes rank_genes_groups(const CsrMatrix& lognorm, const std::vector<int32_t>& labels, int n_groups,
                            const RankGenesOptions& options = RankGenesOptions());

// ---- numpy's sorts ------------------------------------------------------------------------
// numpy.argsort(values) with the default kind for double precision on a build without the
// AVX-512 sort (numpy 1.26: every x86-64 processor without AVX-512): the order numpy leaves
// equal values in. NaN sorts last.
std::vector<int64_t> numpy_argsort(const std::vector<double>& values);

}  // namespace scanpy
}  // namespace msa
