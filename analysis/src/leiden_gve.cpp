// Leiden and Louvain with the retained attributed GVE algorithms and suite-owned
// CSR storage. The specialized private module is included in this file only.
#include <omp.h>

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <vector>

#include "gve_kernels.hpp"

#include "msa/common.hpp"
#include "msa/graph.hpp"

namespace msa {

namespace {

using GveGraph = gve::Graph<float>;
using namespace gve;  // private attributed compatibility kernels

// Builds the GVE CSR graph with vertices relabelled by `perm` (old -> new id). The input must
// be symmetric (both directions stored); self-loops are dropped unless `keep_self` is set. A kept
// self-loop is stored once: it adds its weight to the vertex's degree and to twice the total
// weight, and local moving does not scan it.
GveGraph build_gve_graph(const CsrMatrix& g, const std::vector<uint32_t>& perm, bool keep_self = false) {
  const int64_t n = g.n_rows;
  std::vector<int64_t> inv(n);
  for (int64_t i = 0; i < n; ++i) inv[perm[i]] = i;
  size_t n_edges = 0;
  for (int64_t e = 0; e < g.nnz(); ++e) n_edges += 1;
  GveGraph x(static_cast<size_t>(n), n_edges);
  size_t off = 0;
  for (int64_t u = 0; u < n; ++u) {
    const int64_t i = inv[u];
    x.offsets[u] = off;
    uint32_t deg = 0;
    for (int64_t e = g.indptr[i]; e < g.indptr[i + 1]; ++e)
      if (keep_self || g.indices[e] != i) ++deg;
    x.degrees[u] = deg;
    off += deg;
  }
  x.offsets[n] = off;
  x.edgeKeys.resize(off);  // self-loops dropped unless kept
  x.edgeValues.resize(off);
  for (int64_t u = 0; u < n; ++u) {
    const int64_t i = inv[u];
    size_t p = x.offsets[u];
    for (int64_t e = g.indptr[i]; e < g.indptr[i + 1]; ++e) {
      if (!keep_self && g.indices[e] == i) continue;
      x.edgeKeys[p] = perm[g.indices[e]];
      x.edgeValues[p] = g.data[e];
      ++p;
    }
  }
  return x;
}

std::vector<uint32_t> seeded_permutation(int64_t n, uint64_t seed) {
  std::vector<uint32_t> perm(n);
  std::iota(perm.begin(), perm.end(), 0u);
  Rng rng(seed);
  for (int64_t i = n - 1; i > 0; --i) std::swap(perm[i], perm[rng.below(static_cast<uint64_t>(i + 1))]);
  return perm;
}

// Labels in the caller's vertex order, 0 = largest cluster; returns the number of clusters.
int labels_of(const std::vector<uint32_t>& membership, const std::vector<uint32_t>& perm,
              std::vector<int32_t>& labels) {
  labels.resize(perm.size());
  for (size_t i = 0; i < perm.size(); ++i) labels[i] = static_cast<int32_t>(membership[perm[i]]);
  return relabel_by_size(labels);
}

// `graph` is the graph the objective is computed on (clustering_graph of the caller's graph).
template <typename Run>
ClusterResult run_community(const CsrMatrix& graph, double resolution, uint64_t seed, bool parallel, int threads,
                            const char* name, const ClusterGraphOptions& go, Run run) {
  if (graph.n_rows != graph.n_cols) fail(std::string(name) + ": graph must be square");
  const auto perm = seeded_permutation(graph.n_rows, seed);
  GveGraph x = build_gve_graph(graph, perm, go.self_loops);
  if (parallel) omp_set_num_threads(std::max(1, threads));
  Timer t;
  std::vector<uint32_t> membership;
  int passes = 0, iterations = 0;
  run(x, perm, membership, passes, iterations);
  const double secs = t.seconds();
  if (parallel) omp_set_num_threads(num_threads());
  ClusterResult r;
  r.n_clusters = labels_of(membership, perm, r.labels);
  r.quality = modularity(graph, r.labels, resolution);
  r.record["method"] = std::string(name) + " (GVE-Leiden f741a40 with local fixes)";
  r.record["objective"] = go.unit_weights ? "modularity with resolution (RB configuration model), every edge counted 1"
                                          : "modularity with resolution (RB configuration model), weighted";
  if (go.modified()) {
    r.record["edge_weights"] = go.unit_weights ? "unit" : "graph";
    r.record["self_loops"] = go.self_loops;
  }
  r.record["resolution"] = resolution;
  r.record["seed"] = static_cast<int64_t>(seed);
  r.record["seed_role"] = "vertex visiting order (seeded permutation of vertex ids)";
  r.record["parallel"] = parallel;
  r.record["deterministic"] = !parallel;
  r.record["passes"] = static_cast<int64_t>(passes);
  r.record["iterations"] = static_cast<int64_t>(iterations);
  r.record["n_clusters"] = static_cast<int64_t>(r.n_clusters);
  r.record["modularity"] = r.quality;
  r.record["seconds"] = secs;
  return r;
}

// Restarts after the first round are capped; the record says when the cap ended a run.
constexpr int kLeidenRestartCap = 100;

// One sequential Leiden call that starts from the membership `q` (by vertex of `x`). The library
// has no such entry point; this is its leidenStatic with the initial communities replaced.
auto leiden_from(const GveGraph& x, const LeidenOptions& o, const std::vector<uint32_t>& q) {
  auto fi = [&](auto& vcom, auto& vtot, auto& ctot) {
    leidenVertexWeightsW(vtot, x);
    leidenInitializeFromW(vcom, ctot, x, vtot, q);
  };
  auto fm = [](auto& vaff, const auto&, const auto&, const auto&, auto&, auto&) { fillValueU(vaff, char(1)); };
  auto fa = [](auto) { return true; };
  return leidenInvoke<false>(x, o, fi, fm, fa);
}

// One vertex-level sweep from the membership `q` (by vertex of `x`): the library's local moving on
// the original graph, repeated until no vertex moves. A library call moves single vertices only in
// its first pass and returns the refinement of its last pass, and a round is kept only when it
// scores higher, so the partition the rounds end with can still hold vertices that gain from
// changing community. A vertex moves only to a community of one of its neighbours.
std::vector<uint32_t> vertex_sweep(const GveGraph& x, const LeidenOptions& o, const std::vector<uint32_t>& q,
                                   int& iterations) {
  const size_t span = x.span();
  const double m = edgeWeight(x) / 2;
  std::vector<uint32_t> vcom(span), vcob(span), vcs;
  std::vector<double> vtot(span), ctot(span), vcout(span);
  std::vector<char> vaff(span, char(1));
  leidenVertexWeightsW(vtot, x);
  leidenInitializeFromW(vcom, ctot, x, vtot, q);
  auto done = [&](double gain, int) { return gain <= o.tolerance; };
  iterations = leidenMoveW(vcom, ctot, vaff, vcs, vcout, x, vcob, vtot, m, o.resolution, o.maxIterations, done);
  return vcom;
}

}  // namespace

ClusterResult leiden(const CsrMatrix& input, double resolution, uint64_t seed, bool parallel, int threads, int rounds,
                     const ClusterGraphOptions& go) {
  if (rounds != kLeidenUntilStable && rounds != 1) fail("leiden: rounds must be 1 or until-stable");
  CsrMatrix changed;
  if (go.modified()) changed = clustering_graph(input, go);
  const CsrMatrix& graph = go.modified() ? changed : input;
  const bool restart = rounds == kLeidenUntilStable;
  // One round: the library's defaults. Until stable: tolerance 0, so local moving ends only when no
  // vertex moves; the iteration and pass limits are raised so that they are never what ends a pass.
  const LeidenOptions one(1, resolution), converged(1, resolution, 0.0, 1.0, 1.0, 100000, 1000);
  const LeidenOptions& o = restart ? converged : one;
  struct Round {
    std::vector<uint32_t> membership;
    std::vector<int32_t> labels;
    int k = 0, passes = 0, iterations = 0;
    double q = 0;
  };
  std::vector<double> round_q;
  std::vector<int64_t> round_k;
  int64_t kept = 1;
  bool cap_hit = false, floor_kept = false;
  double floor_q = 0;
  int64_t floor_k = 0;
  bool sweep_kept = false;
  double sweep_q_before = 0, sweep_q_after = 0;
  int64_t sweep_k_before = 0, sweep_k_after = 0, sweep_moved = 0;
  int sweep_iterations = 0;
  ClusterResult r = run_community(
      graph, resolution, seed, parallel, threads, "leiden", go,
      [&](const GveGraph& x, const std::vector<uint32_t>& perm, std::vector<uint32_t>& mem, int& passes, int& iters) {
        auto scored = [&](const auto& a) {
          Round w;
          w.membership = a.membership;
          w.passes = a.passes;
          w.iterations = a.iterations;
          w.k = labels_of(w.membership, perm, w.labels);
          w.q = modularity(graph, w.labels, resolution);
          return w;
        };
        auto round_of = [&](const auto& a) {
          Round w = scored(a);
          round_q.push_back(w.q);
          round_k.push_back(w.k);
          return w;
        };
        // With --cluster-parallel the first round is the OpenMP call with the library's defaults,
        // where a tolerance of 0 could oscillate; the restarts below are sequential either way.
        Round best = parallel ? round_of(leidenStaticOmp(x, one)) : round_of(leidenStatic(x, o));
        // A call returns the refinement of its last pass, so a restart that stops in its first pass
        // returns many small clusters: a round is kept only when it raises modularity.
        for (int n = 1; restart; ++n) {
          std::vector<uint32_t> q(perm.size());
          for (size_t i = 0; i < perm.size(); ++i) q[perm[i]] = static_cast<uint32_t>(best.labels[i]);
          Round w = round_of(leiden_from(x, o, q));
          if (!(w.q > best.q + 1e-12)) break;
          best = std::move(w);
          kept = n + 1;
          if (n >= kLeidenRestartCap) {
            cap_hit = true;
            break;
          }
        }
        // The first round above is not the one-round call (its tolerance is 0), and on a small graph
        // that call can score higher than the restarted result. It is made as well and its partition
        // kept in that case, so the default is never below one round on the same graph and seed.
        if (restart && !parallel) {
          Round a = scored(leidenStatic(x, one));
          floor_q = a.q;
          floor_k = a.k;
          if (a.q > best.q + 1e-12) {
            best = std::move(a);
            kept = 0;
            floor_kept = true;
          }
        }
        // Last step: one vertex-level sweep from the kept partition, sequential on either path. Its
        // partition is kept only when it raises modularity, so the result is never below the rounds'.
        if (restart) {
          std::vector<uint32_t> q(perm.size());
          for (size_t i = 0; i < perm.size(); ++i) q[perm[i]] = static_cast<uint32_t>(best.labels[i]);
          Round w;
          w.membership = vertex_sweep(x, o, q, sweep_iterations);
          for (size_t u = 0; u < q.size(); ++u) sweep_moved += w.membership[u] != q[u];
          w.passes = best.passes;
          w.iterations = best.iterations;
          w.k = labels_of(w.membership, perm, w.labels);
          w.q = modularity(graph, w.labels, resolution);
          sweep_q_before = best.q;
          sweep_k_before = best.k;
          sweep_q_after = w.q;
          sweep_k_after = w.k;
          if (w.q > best.q + 1e-12) {
            best = std::move(w);
            sweep_kept = true;
          }
        }
        mem = std::move(best.membership);
        passes = best.passes;
        iters = best.iterations;
      });
  r.record["rounds_mode"] = restart ? "until-stable" : "1";
  r.record["rounds"] = static_cast<int64_t>(round_q.size());
  r.record["round_kept"] = kept;
  r.record["round_modularity"] = round_q;
  r.record["round_n_clusters"] = round_k;
  r.record["restart_cap"] = static_cast<int64_t>(kLeidenRestartCap);
  r.record["restart_cap_hit"] = cap_hit;
  if (restart && !parallel) {
    r.record["one_round_modularity"] = floor_q;
    r.record["one_round_n_clusters"] = floor_k;
    r.record["one_round_kept"] = floor_kept;
  }
  if (restart) {
    // The sweep's own figures; `passes` and `iterations` above stay those of the kept library call.
    Value& sw = r.record["vertex_sweep"];
    sw["kept"] = sweep_kept;
    sw["cells_moved"] = sweep_moved;
    sw["modularity_before"] = sweep_q_before;
    sw["modularity_after"] = sweep_q_after;
    sw["n_clusters_before"] = sweep_k_before;
    sw["n_clusters_after"] = sweep_k_after;
    sw["iterations"] = static_cast<int64_t>(sweep_iterations);
  }
  Value& st = r.record["settings"];
  st["tolerance"] = o.tolerance;
  st["tolerance_drop"] = o.toleranceDrop;
  st["aggregation_tolerance"] = o.aggregationTolerance;
  st["max_iterations"] = static_cast<int64_t>(o.maxIterations);
  st["max_passes"] = static_cast<int64_t>(o.maxPasses);
  if (parallel && restart) st["first_round"] = "OpenMP call with the library's defaults; restarts are sequential";
  return r;
}

ClusterResult louvain(const CsrMatrix& input, double resolution, uint64_t seed, bool parallel, int threads,
                      const ClusterGraphOptions& go) {
  CsrMatrix changed;
  if (go.modified()) changed = clustering_graph(input, go);
  const CsrMatrix& graph = go.modified() ? changed : input;
  return run_community(graph, resolution, seed, parallel, threads, "louvain", go,
                       [&](const GveGraph& x, const std::vector<uint32_t>&, std::vector<uint32_t>& mem, int& passes,
                           int& iters) {
                         LouvainOptions o(1, resolution);
                         if (parallel) {
                           auto a = louvainStaticOmp(x, o);
                           mem = a.membership;
                           passes = a.passes;
                           iters = a.iterations;
                         } else {
                           auto a = louvainStatic(x, o);
                           mem = a.membership;
                           passes = a.passes;
                           iters = a.iterations;
                         }
                       });
}

}  // namespace msa
