// The ATAC chain as SnapATAC2 2.8.0 runs it with every function at its defaults, step by step:
// import_fragments and its per-cell metrics, metrics.tsse, filter_cells, select_features,
// tl.spectral, pp.knn and the graph tl.leiden reads, the pile-up of tl.macs3 (through the options
// of msa/peaks.hpp), tl.merge_peaks, pp.make_gene_matrix and tl.multi_spectral.
//
// Each routine follows the package's rules: which fragments and sequences count, the order of
// the sums, the handling of equal values. Written from the public sources of SnapATAC2 (MIT:
// its Python layer as installed and its Rust source at the tag v2.8.0) and of the Rust rand
// crates it draws from (rand 0.8.5, rand_chacha 0.3.1, rand_core 0.6.4: MIT OR Apache-2.0), and
// checked step by step on identical inputs against files written by SnapATAC2
// (validation/snapatac2_compat, tests/python/test_snapatac2_compat.py). Behaviour that
// SnapATAC2 takes from other crates (interval sets, the k-d tree) was established from its
// results on small inputs (validation/snapatac2_compat/blackbox_points.py). Nothing here needs
// Python at run time and nothing reads a package's output.
//
// The run stage reaches these routines through --qc-compat, --atac-compat, --peak-compat and
// --joint-compat snapatac2 and the single options behind them (src/pipeline.cpp; METHODS.md).
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "msa/fragments.hpp"
#include "msa/genome.hpp"
#include "msa/peaks.hpp"
#include "msa/sparse.hpp"

namespace msa {
namespace snapatac2 {

// ---- the sequence table -------------------------------------------------------------------
// import_fragments holds the sequences of chrom_sizes in byte order of their names, whatever
// order they are given in; tiles, the tags of the peak caller and the rows of merge_peaks follow
// that order. Returns the table in that order.
ChromSizes byte_ordered(const ChromSizes& chroms);

// ---- transcripts --------------------------------------------------------------------------
// One `transcript` record of a GTF, in the order of the file. start is 0-based; end is the
// 0-based position of the last base (the two values SnapATAC2 calls left and right).
struct Transcript {
  std::string chrom, gene_name, gene_id, transcript_id;
  int64_t left = 0, right = 0;
  char strand = '.';  // '+', '-' or '.'
};
// Every record whose third column is `transcript`, of any gene type, on any sequence. Lines
// that start with '#' are skipped. A record without gene_name or transcript_id is an error, as
// it is for make_gene_matrix.
std::vector<Transcript> read_transcripts(const std::string& gtf);

// ---- import_fragments and tsse ------------------------------------------------------------
struct QcOptions {
  int64_t min_num_fragments = 200;                       // import_fragments
  std::vector<std::string> mito = {"chrM", "M"};         // import_fragments chrM
  std::vector<std::string> tss_exclude = {"chrM", "M"};  // metrics.tsse exclude_chroms
  // filter_cells; a bound of 0 is not applied (the function tests `if min_counts:`)
  int64_t min_counts = 1000;
  double min_tsse = 5.0;
  int64_t max_counts = 0;
  double max_tsse = 0.0;
  int64_t max_recorded_size = 1000;                      // metrics.frag_size_distr
};
struct Qc {
  // One value per input cell, in the order of the input.
  std::vector<int64_t> n_fragment;   // records on the table's sequences outside the mitochondrial ones
  std::vector<int64_t> n_mito;       // records on the mitochondrial sequences of the table
  std::vector<int64_t> n_total;      // sum of the fifth column over both
  std::vector<double> frac_dup;      // 1 - (n_fragment + n_mito) / n_total
  std::vector<double> frac_mito;     // n_mito / (n_fragment + n_mito)
  std::vector<uint8_t> imported;     // the cell enters the object
  std::vector<double> tsse;          // NaN for cells that are not imported
  std::vector<uint8_t> pass;         // imported and kept by filter_cells
  // The object's cells: the imported cells in byte order of their barcodes (indices into the input).
  std::vector<int64_t> order;
  // Over the imported cells.
  std::vector<int64_t> tss_profile;        // 4,001 positions
  double library_tsse = 0.0;
  double frac_overlap_tss = 0.0;
  std::vector<int64_t> frag_size_distr;    // index = length; [0] = longer than max_recorded_size
  size_t n_tss = 0;                        // distinct (sequence, position, strand), excluded sequences left out
};
// store: the fragments of `barcodes` read with the table of byte_ordered(chrom_sizes).
// file_records: per cell, the data lines of the fragment file that carry its barcode on any
// sequence (FragmentLengthCounts::records). import_fragments(sorted_by_barcode=False) first
// keeps the barcodes with at least min_num_fragments such lines; pass an empty vector when the
// file is sorted by barcode, where that first count is not made.
Qc qc(const FragmentStore& store, const std::vector<std::string>& barcodes, const std::vector<int64_t>& file_records,
      const std::vector<Transcript>& transcripts, const QcOptions& options = QcOptions(), int threads = 1);

// ---- select_features ----------------------------------------------------------------------
struct SelectFeaturesOptions {
  int64_t n_features = 500000;
  double filter_lower_quantile = 0.005, filter_upper_quantile = 0.005;
};
struct SelectFeatures {
  std::vector<double> count;        // column sums
  std::vector<uint8_t> selected;    // the mask stored as var['selected']
  int64_t n_selected = 0;
  int64_t n_nonzero = 0;            // features with a count above 0
};
// The features with the highest column sums after the features without counts and the lowest and
// highest quantiles are left out. Features are ranked by numpy.argsort at its default kind, so
// which of several features with the same sum fall on either side of a cut is numpy's choice
// (numpy 1.26 on a processor without AVX-512; msa::scanpy::numpy_argsort).
SelectFeatures select_features(const CsrMatrix& x, const SelectFeaturesOptions& options = SelectFeaturesOptions());

// ---- spectral -----------------------------------------------------------------------------
struct SpectralOptions {
  int n_comps = 30;
  bool weighted_by_sd = true;
  // n_vars of the object when the matrix handed in is only its selected columns: spectral takes
  // min(n_comps, n_obs - 1, n_vars - 1) with the object's n_vars. 0: the columns of the matrix.
  int64_t n_vars = 0;
  int ncv = 0;           // size of the Lanczos basis; 0: max(3 * n_comps, n_comps + 40), at most n_obs
  int max_restarts = 2000;
};
struct Spectral {
  std::vector<double> eigenvalues;      // the values kept, descending
  DenseMatrix embedding;                // cells x kept: eigenvectors, times sqrt(eigenvalue) when weighted_by_sd
  std::vector<double> all_eigenvalues;  // the n_comps values of largest magnitude, descending
  DenseMatrix all_vectors;              // their eigenvectors, cells x n_comps, unit length
  std::vector<double> residual;         // |A v - lambda v| of each of them
  int restarts = 0;
  int64_t operator_products = 0;
  bool converged = false;
};
// tl.spectral(features = the columns of x, distance_metric="cosine", feature_weights=None):
// values times ln(n / cells with the feature), rows to unit length, degree d_i = x_i . (sum of
// all rows) - 1, operator D^-1/2 (X X' - I) D^-1/2 applied without forming it, its n_comps
// eigenpairs of largest magnitude; eigenvalues that are not above 0 are dropped and the vectors
// multiplied by sqrt(eigenvalue). SnapATAC2 takes the eigenpairs from ARPACK started at
// numpy.random.rand(n) after numpy.random.seed(random_state); this routine takes them from a
// Lanczos iteration of its own run to machine precision, so they agree with the package's to the
// rounding of a converged decomposition and do not depend on a seed. The sign of a component is
// not defined by the package (it follows ARPACK's start vector); here the entry of largest
// absolute value of each eigenvector is positive.
Spectral spectral(const CsrMatrix& x, const SpectralOptions& options = SpectralOptions(), int threads = 1);

// tl.multi_spectral(adatas, features=None per modality, weights=None): each matrix weighted and
// normalized as in spectral, divided by sqrt of (its norm x the sum of the reciprocal norms),
// columns concatenated in the order given, then the decomposition of spectral. A matrix's norm is
// what the package's call evaluates: with S = X X' the cells' similarities, sqrt(sum of all
// entries of S S - number of cells), which is sqrt(sum over cells of (the cell's summed
// similarity to all cells)^2 - number of cells); over all cells up to 2,000 and over 2,000
// sampled cells above (Rust's StdRng seeded with 2023, whatever the run's seed, the same cells
// for every modality).
struct MultiSpectral {
  Spectral spectral;
  std::vector<double> norm;      // per modality
  std::vector<double> scale;     // per modality: the factor its unit rows were multiplied by
  std::vector<int64_t> sample;   // the sampled cells, in the order drawn (empty up to 2,000 cells)
};
MultiSpectral multi_spectral(const std::vector<const CsrMatrix*>& x, const SpectralOptions& options = SpectralOptions(),
                             int threads = 1);

// ---- Rust's rand, as multi_spectral draws from it ------------------------------------------
// StdRng::seed_from_u64(seed) of rand 0.8: ChaCha with 12 rounds keyed by 32 bytes that a PCG32
// sequence expands from the seed; 32-bit outputs in order.
class RustStdRng {
 public:
  explicit RustStdRng(uint64_t seed);
  explicit RustStdRng(const uint8_t key[32], int rounds = 12);
  uint32_t next_u32();
  uint64_t next_u64();
  // gen_range(low..high) for u32.
  uint32_t gen_range(uint32_t low, uint32_t high);

 private:
  void refill();
  uint32_t key_[8];
  uint64_t counter_ = 0;
  int rounds_ = 12;
  uint32_t buffer_[64];
  int index_ = 64;
};
// rand::seq::index::sample(rng, length, amount) for the sizes multi_spectral uses: the indices in
// the order the routine returns them.
std::vector<int64_t> rust_index_sample(RustStdRng& rng, int64_t length, int64_t amount);

// ---- knn ----------------------------------------------------------------------------------
// pp.knn(method="kdtree"): for each cell its n_neighbors nearest other cells by Euclidean
// distance on the double-precision embedding. The squared distance is the sum of the squared
// differences in the order of the components and the stored distance its square root. The
// result is the matrix SnapATAC2 stores as obsp['distances']: one row per cell, column indices
// ascending. Cells at exactly the same distance at the last place: the lower index is kept
// (SnapATAC2's choice there follows the layout of its k-d tree and is not reproduced;
// `ties_at_cut` counts the cells this concerns).
struct Knn {
  int64_t n = 0;
  int k = 0;
  std::vector<int64_t> indptr;
  std::vector<int32_t> indices;   // ascending within a row
  std::vector<double> dist;
  int64_t ties_at_cut = 0;
};
Knn knn(const DenseMatrix& embedding, int n_neighbors = 50, int threads = 1);
// The graph tl.leiden builds from that matrix: one undirected edge (row, column) per stored entry
// whose distance is not 0, in row order, so that two cells that list each other are joined by two
// edges. The default call does not use weights; clusters under min_cluster_size (5) cells are
// labelled -1 afterwards and the others numbered by decreasing size.
struct LeidenGraph {
  int64_t n = 0;
  std::vector<int32_t> source, target;
  std::vector<double> distance;   // tl.leiden(weighted=True) would use exp(-distance)
};
LeidenGraph leiden_graph(const Knn& knn);

// ---- macs3 --------------------------------------------------------------------------------
// The options of msa::call_peaks_by_group that reproduce tl.macs3(groupby=...) at its defaults:
// both ends of every fragment as tags (start on the forward strand, end - 1 on the reverse),
// each covering 100 bp either side, duplicates kept, q < 0.05, genome size = the sum of the
// table's sequences, minimum length 200, maximum gap 30, a summit for every sub-peak, calls
// with fold enrichment below 1 left out, mitochondrial fragments included.
PeakCallOptions macs3_options(const ChromSizes& chroms);

// ---- merge_peaks --------------------------------------------------------------------------
struct MergedPeaks {
  std::vector<Interval> peaks;                 // in SnapATAC2's row order; score = -log10 P of the kept call
  std::vector<std::vector<uint8_t>> in_group;  // per group: the group's own calls overlap the peak
  size_t n_candidates = 0;
};
// tl.merge_peaks(half_width): every call becomes [summit - half_width, summit + half_width + 1),
// cut at 0; the windows are sorted (sequence names in byte order, then start, then end) and
// windows that overlap or touch form a cluster; within a cluster the window with the highest
// -log10 P is taken (of several with the same value the last in sorted order) and every window
// that overlaps it removed, until none is left; the windows are then cut at the sequence end. Rows:
// clusters in sorted order, within a cluster by decreasing -log10 P. `chroms` must be in byte order.
MergedPeaks merge_peaks(const std::vector<GroupPeaks>& groups, const ChromSizes& chroms, int64_t half_width = 250);

// ---- make_gene_matrix ---------------------------------------------------------------------
struct GeneMatrixOptions {
  int64_t upstream = 2000, downstream = 0;
  bool include_gene_body = true;
};
struct GeneMatrix {
  CsrMatrix counts;                 // cells x genes
  std::vector<std::string> genes;   // gene names in the order of their first transcript in the file
};
// make_gene_matrix(id_type="gene", counting_strategy="paired-insertion"): one region per
// transcript, [left - upstream, right + downstream) on the forward strand and
// [left - downstream, right + upstream) on the reverse (start cut at 0, end not cut at the
// sequence end), so the last base of a forward transcript and the base 2,000 bp upstream of a
// reverse one are outside; a fragment adds 1 to a region that holds its start or its last base;
// a gene's value is the largest of its transcripts' values; transcripts that share a gene name
// are one gene. A transcript without a strand is an error.
GeneMatrix gene_matrix(const FragmentStore& store, const std::vector<Transcript>& transcripts,
                       const GeneMatrixOptions& options = GeneMatrixOptions(), int threads = 1);

}  // namespace snapatac2
}  // namespace msa
