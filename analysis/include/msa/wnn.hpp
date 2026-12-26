// Weighted nearest neighbours (Hao et al., Cell 2021), implemented from the paper.
#pragma once

#include <string>
#include <vector>

#include "msa/graph.hpp"

namespace msa {

// Kernel bandwidth of a cell in a modality. KnnMean: mean distance to its nearest neighbours (the
// suite's default). SnnFar: mean distance to the k cells with the lowest non-zero Jaccard index of
// neighbour sets, the cell's own set included (Seurat's FindModalityWeights with snn.far.nn = TRUE).
enum class WnnBandwidth { KnnMean, SnnFar };
// Modality weights. MeanCross: softmax over modalities of within / (mean cross + epsilon) (default).
// Pairwise: one score per other modality, within / (cross + epsilon) limited to [0, 200]; a
// modality's weight is the sum of exp(score) over its scores divided by the sum over all scores
// (Seurat). With two modalities the two differ only by the limit.
enum class WnnScores { MeanCross, Pairwise };
// Joint graph. Fuzzy: fuzzy union of the two directed weighted affinities (default). Snn:
// shared-neighbour graph of the weighted neighbour lists, Jaccard index, edges below 1/15 dropped;
// the lists do not hold the cell itself (Seurat's wsnn).
enum class WnnGraph { Fuzzy, Snn };
WnnBandwidth parse_wnn_bandwidth(const std::string& s);
WnnScores parse_wnn_scores(const std::string& s);
WnnGraph parse_wnn_graph(const std::string& s);

struct WnnOptions {
  int k = 20;             // neighbours in the output graph and for predictions
  int k_range = 200;      // candidate neighbours per modality
  bool l2_normalize = true;
  double epsilon = 1e-4;
  int threads = 1;
  KnnMethod knn_method = KnnMethod::Auto;
  AnnoyOptions annoy;     // read when knn_method is Annoy
  WnnBandwidth bandwidth = WnnBandwidth::KnnMean;
  WnnScores scores = WnnScores::MeanCross;
  WnnGraph graph = WnnGraph::Fuzzy;
  // Seurat's convention for k.nn and knn.range: the cell itself is one of the k within-modality
  // neighbours and one of the k_range candidates, so k - 1 other cells predict and k_range - 1
  // other cells per modality are candidates. The weighted neighbour list keeps k cells either way.
  // With knn_method Annoy and an option that is not the default, each modality is searched twice
  // as Seurat does: once for the predicting cells and once for the candidates (k and k_range
  // items with k_counts_self, one more of each without), and the first item of every list is
  // left out. The distance to the first neighbour is then the single-precision distance Annoy
  // returns for the second item.
  bool k_counts_self = false;
  bool keep_lists = false;  // validation: return annoy's lists (WnnResult::predicting_lists, candidate_lists)
  bool native() const {
    return bandwidth == WnnBandwidth::KnnMean && scores == WnnScores::MeanCross && graph == WnnGraph::Fuzzy &&
           !k_counts_self;
  }
};

struct WnnResult {
  std::vector<std::vector<double>> weights;  // [modality][cell]
  KnnResult knn;                             // weighted neighbours; dist = 1 - weighted affinity
  CsrMatrix graph;                           // symmetric (fuzzy union of affinities, or shared-neighbour graph)
  Value record;
  // Filled when an option differs from the default: distance to the first neighbour and kernel
  // width, [modality][cell] (for validation).
  std::vector<std::vector<double>> nearest, width;
  // Filled on request (WnnOptions::keep_lists) under annoy with an option that differs from the
  // default: the two lists of each modality as annoy returned them, [modality], row-major,
  // n x (predicting cells + 1) and n x (candidates + 1).
  std::vector<std::vector<int32_t>> predicting_lists, candidate_lists;
};

// `embeddings` are cells x dims for each modality (e.g. RNA PCA, ATAC LSI).
WnnResult wnn(const std::vector<const DenseMatrix*>& embeddings, const std::vector<std::string>& names,
              const WnnOptions& opt);

}  // namespace msa
