// pp.scrublet and pp.filter_doublets of SnapATAC2 2.8.0 at their defaults. See
// msa/snapatac2_doublets.hpp.
//
// Written from the public source of SnapATAC2 2.8.0 (MIT; Copyright (c) 2022-2024 Kai Zhang):
// snapatac2/preprocessing/_scrublet.py (scrublet, scrub_doublets_core, simulate_doublets,
// calculate_doublet_scores, get_doublet_probability, filter_doublets) and
// snapatac2-core/src/utils/knn.rs (the neighbours of a row leave out the row's own index only).
// Every expression is evaluated in the order of the Python source; this file is compiled without
// fused multiply-add.
#include "msa/snapatac2_doublets.hpp"

#include <algorithm>
#include <cmath>

#include "msa/common.hpp"
#include "msa/numpy_random.hpp"

namespace msa {
namespace snapatac2 {

std::vector<int64_t> simulate_pairs(int64_t n_cells, double sim_doublet_ratio, uint32_t random_state) {
  if (n_cells < 1) fail("snapatac2 scrublet: the matrix is empty");
  const int64_t n_sim = static_cast<int64_t>(static_cast<double>(n_cells) * sim_doublet_ratio);  // int(n_obs * ratio)
  NumpyRandomState rs(random_state);
  std::vector<int64_t> pairs(static_cast<size_t>(2 * n_sim));
  for (int64_t& v : pairs) v = rs.randint(0, n_cells);
  return pairs;
}

CsrMatrix stack_with_doublets(const CsrMatrix& x, const std::vector<int64_t>& pairs) {
  const int64_t n_sim = static_cast<int64_t>(pairs.size() / 2);
  CsrMatrix out;
  out.n_rows = x.n_rows + n_sim;
  out.n_cols = x.n_cols;
  out.indptr.reserve(out.n_rows + 1);
  int64_t nnz = x.nnz();
  for (int64_t s = 0; s < n_sim; ++s) {
    const int64_t a = pairs[2 * s], b = pairs[2 * s + 1];
    nnz += (x.indptr[a + 1] - x.indptr[a]) + (x.indptr[b + 1] - x.indptr[b]);  // an upper bound
  }
  out.indices.reserve(nnz);
  out.data.reserve(nnz);
  out.indptr = x.indptr;
  out.indices.assign(x.indices.begin(), x.indices.end());
  out.data.assign(x.data.begin(), x.data.end());
  for (int64_t s = 0; s < n_sim; ++s) {
    const int64_t a = pairs[2 * s], b = pairs[2 * s + 1];
    int64_t p = x.indptr[a], q = x.indptr[b];
    const int64_t pe = x.indptr[a + 1], qe = x.indptr[b + 1];
    while (p < pe || q < qe) {
      if (q >= qe || (p < pe && x.indices[p] < x.indices[q])) {
        out.indices.push_back(x.indices[p]);
        out.data.push_back(x.data[p]);
        ++p;
      } else if (p >= pe || x.indices[q] < x.indices[p]) {
        out.indices.push_back(x.indices[q]);
        out.data.push_back(x.data[q]);
        ++q;
      } else {
        out.indices.push_back(x.indices[p]);
        out.data.push_back(x.data[p] + x.data[q]);
        ++p;
        ++q;
      }
    }
    out.indptr.push_back(static_cast<int64_t>(out.indices.size()));
  }
  return out;
}

DoubletScores doublet_scores(const DenseMatrix& embedding, int64_t n_obs, int n_neighbors, double rate, int threads) {
  const int64_t n = embedding.rows;
  const int64_t n_sim = n - n_obs;
  if (n_obs < 1 || n_sim < 1) fail("snapatac2 scrublet: cells and simulated doublets are both required");
  DoubletScores r;
  r.n_neighbors = n_neighbors;
  // k_adj = int(round(k * (1 + n_sim / float(n_obs)))), Python's round: halves to the even number
  r.k_adj = static_cast<int>(std::nearbyint(static_cast<double>(n_neighbors) * (1.0 + static_cast<double>(n_sim) / static_cast<double>(n_obs))));
  if (r.k_adj < 1 || r.k_adj >= n) fail("snapatac2 scrublet: too few rows for the number of neighbours");
  const int k_adj = r.k_adj;
  // The search of pp.knn, with one more neighbour so that a tie at the last place is seen.
  const bool one_more = k_adj + 1 < n;
  const Knn nn = knn(embedding, k_adj, threads);
  r.ties_at_cut = nn.ties_at_cut;
  r.sim_neighbours.assign(n, 0);
  for (int64_t i = 0; i < n; ++i) {
    int32_t c = 0;
    for (int64_t p = nn.indptr[i]; p < nn.indptr[i + 1]; ++p) c += nn.indices[p] >= n_obs;
    r.sim_neighbours[i] = c;
  }
  if (nn.ties_at_cut > 0 && one_more) {
    // which of the tied rows are of different kinds: only those can change a score
    const Knn wider = knn(embedding, k_adj + 1, threads);
    for (int64_t i = 0; i < n; ++i) {
      double kth = -1.0;
      for (int64_t p = nn.indptr[i]; p < nn.indptr[i + 1]; ++p) kth = std::max(kth, nn.dist[p]);
      bool cell = false, sim = false;
      int at = 0;
      for (int64_t p = wider.indptr[i]; p < wider.indptr[i + 1]; ++p)
        if (wider.dist[p] == kth) {
          ++at;
          (wider.indices[p] >= n_obs ? sim : cell) = true;
        }
      bool next_is_tie = false;
      {
        double widest = -1.0;
        for (int64_t p = wider.indptr[i]; p < wider.indptr[i + 1]; ++p) widest = std::max(widest, wider.dist[p]);
        next_is_tie = widest == kth;
      }
      if (next_is_tie && at > 1 && cell && sim) ++r.ties_between_kinds;
    }
  }
  const double rho = rate;
  const double ratio = static_cast<double>(n_sim) / static_cast<double>(n_obs);
  const double N = static_cast<double>(k_adj);
  r.score_obs.resize(n_obs);
  r.score_sim.resize(n_sim);
  for (int64_t i = 0; i < n; ++i) {
    const double nd = static_cast<double>(r.sim_neighbours[i]);
    const double q = (nd + 1) / (N + 2);
    const double ld = q * rho / ratio / (1 - rho - q * (1 - rho - rho / ratio));
    if (i < n_obs)
      r.score_obs[i] = ld;
    else
      r.score_sim[i - n_obs] = ld;
  }
  return r;
}

DoubletProbability doublet_probability(const std::vector<double>& score_sim, const std::vector<double>& score_obs,
                                       uint32_t random_state, int n_init, int max_iter) {
  DoubletProbability r;
  sklearn::MixtureOptions o;
  o.n_components = 2;
  o.n_init = n_init;
  o.max_iter = max_iter;
  o.random_state = random_state;
  r.mixture = sklearn::bayesian_gaussian_mixture_1d(score_sim, o);
  r.doublet_component = r.mixture.component_of_largest_mean();
  const std::vector<double> proba = r.mixture.predict_proba(score_obs);
  r.probability.resize(score_obs.size());
  for (size_t i = 0; i < score_obs.size(); ++i) r.probability[i] = proba[i * 2 + r.doublet_component];
  return r;
}

Scrublet scrublet(const CsrMatrix& counts, const ScrubletOptions& options, int threads) {
  if (counts.n_rows < 1 || counts.n_cols < 1) fail("snapatac2 scrublet: the matrix is empty");
  Scrublet r;
  r.n_obs = counts.n_rows;
  r.pairs = simulate_pairs(counts.n_rows, options.sim_doublet_ratio, options.random_state);
  r.n_sim = static_cast<int64_t>(r.pairs.size() / 2);
  // n_neighbors = int(round(0.5 * numpy.sqrt(cells))): numpy's round, halves to the even number
  const int k = options.n_neighbors > 0
                    ? options.n_neighbors
                    : static_cast<int>(std::nearbyint(0.5 * std::sqrt(static_cast<double>(counts.n_rows))));
  {
    const CsrMatrix stacked = stack_with_doublets(counts, r.pairs);
    SpectralOptions so;
    so.n_comps = options.n_comps;
    so.n_vars = options.n_vars;
    r.spectral = spectral(stacked, so, threads);
  }
  r.scores = doublet_scores(r.spectral.embedding, r.n_obs, k, options.expected_doublet_rate, threads);
  r.mixture = doublet_probability(r.scores.score_sim, r.scores.score_obs, options.random_state, options.mixture_n_init,
                                  options.mixture_max_iter);
  return r;
}

DoubletFilter filter_doublets(const std::vector<double>& values, double threshold) {
  DoubletFilter f;
  f.keep.resize(values.size());
  for (size_t i = 0; i < values.size(); ++i) {
    const bool doublet = values[i] > threshold;
    f.keep[i] = !doublet;
    f.removed += doublet;
  }
  f.doublet_rate = values.empty() ? 0.0 : static_cast<double>(f.removed) / static_cast<double>(values.size());
  return f;
}

}  // namespace snapatac2
}  // namespace msa
