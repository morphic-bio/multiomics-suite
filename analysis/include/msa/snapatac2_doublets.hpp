// The doublet step of SnapATAC2 2.8.0 at its defaults: pp.scrublet and pp.filter_doublets.
//
//   snap.pp.scrublet(adata, features="selected", n_comps=15, sim_doublet_ratio=2.0,
//                    expected_doublet_rate=0.1, n_neighbors=None, use_approx_neighbors=False,
//                    random_state=0)
//   snap.pp.filter_doublets(adata, probability_threshold=0.5, score_threshold=None)
//
// Written from the public source of SnapATAC2 2.8.0 (MIT): snapatac2/preprocessing/_scrublet.py
// and, for the neighbour search, snapatac2-core/src/utils/knn.rs. The embedding and the search
// are the routines of msa/snapatac2_atac.hpp; the simulated pairs are numpy's legacy generator
// (msa/numpy_random.hpp); the mixture is scikit-learn's (msa/sklearn_mixture.hpp). Checked piece by
// piece on identical inputs against SnapATAC2 (validation/snapatac2_compat/
// export_doublet_steps.py, compare_doublet_steps.py; tests/python/test_snapatac2_steps.py).
//
// The run stage calls them for --doublets snapatac2 (set by --doublet-compat snapatac2), on the tiles
// pp.select_features chose and the cells that passed the filters (src/pipeline.cpp).
#pragma once

#include <cstdint>
#include <vector>

#include "msa/sklearn_mixture.hpp"
#include "msa/snapatac2_atac.hpp"
#include "msa/sparse.hpp"

namespace msa {
namespace snapatac2 {

struct ScrubletOptions {
  int n_comps = 15;
  double sim_doublet_ratio = 2.0;
  double expected_doublet_rate = 0.1;
  int n_neighbors = 0;          // 0: int(round(0.5 * sqrt(cells))), halves to the even number
  uint32_t random_state = 0;
  // n_vars of the object when `counts` holds only its selected columns: the embedding takes
  // min(n_comps, rows - 1, n_vars - 1) components. 0: the columns of the matrix. (The stacked
  // matrix scrublet embeds is a new object of the selected columns, so 0 is SnapATAC2's value.)
  int64_t n_vars = 0;
  // BayesianGaussianMixture(n_components=2, n_init=10, max_iter=1000, random_state)
  int mixture_n_init = 10;
  int mixture_max_iter = 1000;
};

// simulate_doublets: int(cells * ratio) pairs from numpy.random.seed(random_state);
// numpy.random.randint(0, cells, size=(n_sim, 2)), row-major: two draws per doublet, with
// replacement, so a doublet of a cell with itself occurs. Returns 2 * n_sim cell indices.
std::vector<int64_t> simulate_pairs(int64_t n_cells, double sim_doublet_ratio, uint32_t random_state);

// The matrix scrublet embeds: the rows of `counts`, then one row per pair, the sum of its two rows.
CsrMatrix stack_with_doublets(const CsrMatrix& counts, const std::vector<int64_t>& pairs);

struct DoubletScores {
  int n_neighbors = 0;                 // k
  int k_adj = 0;                       // int(round(k * (1 + n_sim / n_obs)))
  std::vector<int32_t> sim_neighbours; // per row of the stacked embedding: simulated rows among its k_adj neighbours
  std::vector<double> score_obs;       // per cell
  std::vector<double> score_sim;       // per simulated doublet
  int64_t ties_at_cut = 0;             // rows whose k_adj-th and next neighbour are at exactly the same distance
  int64_t ties_between_kinds = 0;      // of these, rows where one of the two is a cell and the other a simulated doublet
};
// calculate_doublet_scores on the embedding of the stacked matrix (the first n_obs rows are the
// cells): the k_adj nearest OTHER rows of every row by the exact search of pp.knn (a row at
// distance 0 that is another row counts); with nd the simulated rows among them, N = k_adj,
// r = n_sim / n_obs and rho the expected rate: q = (nd + 1) / (N + 2) and the score
// q rho / r / (1 - rho - q (1 - rho - rho / r)). A score has at most k_adj + 1 different values.
DoubletScores doublet_scores(const DenseMatrix& embedding, int64_t n_obs, int n_neighbors, double expected_doublet_rate,
                             int threads = 1);

struct DoubletProbability {
  sklearn::BayesianMixture mixture;    // fitted to the simulated scores
  int doublet_component = 0;           // numpy.argmax(means_)
  std::vector<double> probability;     // per cell: predict_proba of that component
};
// get_doublet_probability: the mixture of msa/sklearn_mixture.hpp fitted to the simulated scores
// with the run's seed; a cell's probability is the posterior of the component with the larger mean.
DoubletProbability doublet_probability(const std::vector<double>& score_sim, const std::vector<double>& score_obs,
                                       uint32_t random_state, int n_init = 10, int max_iter = 1000);

struct Scrublet {
  int64_t n_obs = 0, n_sim = 0;
  std::vector<int64_t> pairs;
  Spectral spectral;                   // of the stacked matrix (n_comps 15; always the seed 0 in SnapATAC2, which this embedding does not read)
  DoubletScores scores;
  DoubletProbability mixture;
  const std::vector<double>& probability() const { return mixture.probability; }
};
// pp.scrublet on the matrix adata.X[:, features] (cells in the object's order: the pairs are drawn
// by position).
Scrublet scrublet(const CsrMatrix& counts, const ScrubletOptions& options = ScrubletOptions(), int threads = 1);

struct DoubletFilter {
  std::vector<uint8_t> keep;           // per cell
  int64_t removed = 0;
  double doublet_rate = 0.0;           // uns["doublet_rate"]: removed / cells
};
// pp.filter_doublets: a cell is removed when its probability is ABOVE the threshold (0.5); with
// score_threshold instead, when its score is above that.
DoubletFilter filter_doublets(const std::vector<double>& values, double threshold = 0.5);

}  // namespace snapatac2
}  // namespace msa
