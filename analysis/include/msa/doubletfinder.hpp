#pragma once
#include "msa/graph.hpp"
#include "msa/normalize.hpp"

namespace msa {
struct DoubletFinderOptions {
  int n_features=2000, n_comps=10, threads=1;
  double loess_span=.3, normalization_total=10000, scale_max=10;
  double pca_tolerance=1e-5;
  bool center=true, scale=true, homotypic=true;
  double pN=.25, pK=-1, expected_rate=-1, homotypic_proportion=-1;
  int expected_count=-1, sweep_cells=10000, cluster_k=20;
  int cluster_starts=10, cluster_iterations=10;
  double cluster_resolution=.8;
  // Where the variable-gene fit cuts a cell of its interpolation tree whose median lies in a run
  // of equal means with both ends equally far: false, before the run (what the caller was
  // released with); true, after it (what R's loess returns; the run stage's rule).
  bool loess_cut_after_run=false;
  // Dimensions of the working subspace of the PCA beyond n_comps; 0: the library's default, the
  // larger of 7 and n_comps (what the caller was released with). R's irlba adds 7.
  int pca_extra_work=0;
  // The neighbour search of the annotation clusters behind the homotypic share: false, exact
  // (what the caller was released with); true, Annoy with 50 trees and its default search size,
  // the search of Seurat's FindNeighbors at its defaults (the lists of knn(..., KnnMethod::Annoy)).
  bool annotation_annoy=false;
  // Seurat 5.3.0 FastSparseRowScale: nonzero sums in cell order, then
  // the analytic zero contribution. False preserves the released dense reduction.
  bool seurat_sparse_scale=false;
  // Preserve initial gene order and the classical LOESS numerical operations.
  bool seurat_loess_order=false;
  // Preserve R seq(from, to, by)'s floating-point grid. Replacing this with
  // decimal literals changes half-integer neighborhood rounding (e.g. 4015
  // cells at the sweep's nominal pK=0.1 gives 401 neighbors, not 402).
  // Materialize the product to prevent a compiler from fusing the multiply/add.
  std::vector<double> sweep_pN=[] {
    std::vector<double> v;
    for(int i=0;i<6;++i) {volatile double delta=i*.05;v.push_back(.05+delta);}return v;
  }();
  std::vector<double> sweep_pK=[] {
    std::vector<double> v{.0005,.001,.005};
    for(int i=0;i<30;++i) {volatile double delta=i*.01;v.push_back(.01+delta);}return v;
  }();
  uint64_t seed=0;
};
struct DoubletFinderStep {
  int pca_features=0;
  std::vector<std::pair<int64_t,int64_t>> parents;
  std::vector<int64_t> features;
  std::vector<int64_t> scaled_features;
  HvgResult hvg;
  std::vector<int32_t> annotations;
  DenseMatrix scaled, pcs, scores; // scores: real cells x requested pK values
};
struct DoubletFinderTrace {
  DoubletFinderStep initial, final;
  std::vector<int64_t> sweep_subset;
  std::vector<DoubletFinderStep> sweep;
};
// Validation input only; all indices are zero based. Production draws its own
// parents and subset. Optional annotations isolate the count-adjustment check.
struct DoubletFinderFixed {
  // Diagnostic isolation only: preserve native HVG diagnostics, but scale/PCA
  // the reference feature list to measure propagation from a cutoff tie.
  std::vector<int64_t> scaling_features;
  std::vector<int64_t> sweep_subset;
  std::vector<std::vector<std::pair<int64_t,int64_t>>> sweep_parents;
  std::vector<std::pair<int64_t,int64_t>> final_parents;
  std::vector<int32_t> annotations;
};
struct DoubletFinderResult {
  std::vector<double> score;
  std::vector<bool> predicted;
  // The annotation clusters behind the homotypic share (empty when the share is given or the
  // adjustment is off) and the variable genes of the step in their order (column indices).
  std::vector<int32_t> annotations;
  std::vector<int64_t> features;
  double pK=0, homotypic_proportion=0;
  int n_expected=0, n_adjusted=0;
  Value record;
};
void validate_doubletfinder_options(const DoubletFinderOptions& opt);
Value doubletfinder_resolved_options(const DoubletFinderOptions& opt);
double doubletfinder_bimodality(const std::vector<double>& scores);
std::vector<bool> doubletfinder_calls(const std::vector<double>& scores, int expected);
DoubletFinderResult doubletfinder(const CsrMatrix& counts, const DoubletFinderOptions& opt,
    DoubletFinderTrace* trace=nullptr, const DoubletFinderFixed* fixed=nullptr);
} // namespace msa
