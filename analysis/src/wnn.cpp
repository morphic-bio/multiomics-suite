#include "msa/wnn.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <unordered_map>

#include "msa/common.hpp"

namespace msa {

namespace {
DenseMatrix l2_rows(const DenseMatrix& x) {
  DenseMatrix out = x;
  for (int64_t i = 0; i < x.rows; ++i) {
    double s = 0;
    for (int64_t j = 0; j < x.cols; ++j) s += x.at(i, j) * x.at(i, j);
    s = std::sqrt(s);
    if (s > 0)
      for (int64_t j = 0; j < x.cols; ++j) out.at(i, j) /= s;
  }
  return out;
}

inline double dist(const DenseMatrix& a, int64_t i, const double* v) {
  double s = 0;
  const double* r = a.row(i);
  for (int64_t j = 0; j < a.cols; ++j) s += (r[j] - v[j]) * (r[j] - v[j]);
  return std::sqrt(s);
}

inline double dist_rows(const DenseMatrix& a, int64_t i, int64_t j) { return dist(a, i, a.row(j)); }

// Symmetric graph: fuzzy union of the directed affinities of the weighted neighbour lists.
CsrMatrix fuzzy_union_graph(const KnnResult& knn) {
  const int64_t n = knn.n;
  const int k = knn.k;
  std::vector<std::unordered_map<int32_t, double>> dir(n);
  for (int64_t i = 0; i < n; ++i)
    for (int j = 0; j < k; ++j) dir[i][knn.index[i * k + j]] = 1.0 - knn.dist[i * k + j];
  std::vector<Triplet> trip;
  for (int64_t i = 0; i < n; ++i)
    for (const auto& kv : dir[i]) {
      const int32_t j = kv.first;
      auto it = dir[j].find(static_cast<int32_t>(i));
      const double b = it == dir[j].end() ? 0.0 : it->second;
      const double a = kv.second;
      const double w = a + b - a * b;
      if (it != dir[j].end() && j < i) continue;  // pair already emitted from j
      trip.push_back({i, j, static_cast<float>(w)});
      trip.push_back({j, static_cast<int32_t>(i), static_cast<float>(w)});
    }
  return csr_from_triplets(n, n, std::move(trip));
}

// Neighbour lists of one modality in the path below.
struct ModalityLists {
  std::vector<int32_t> pred;  // n x kp: the cells that predict, nearest first
  std::vector<int32_t> cand;  // n x kc: the candidates for the weighted neighbours
  std::vector<int32_t> sets;  // n x (kp + 1): the neighbour set of the snn-far bandwidth
  std::string method;
  std::string pred_search, cand_search;  // annoy only: the two searches
  std::vector<int32_t> cand_list;        // annoy only, on request: the second list as returned
};

// The path for any option that is not the default. Distances are recomputed in double precision,
// except the distance to the first neighbour under annoy, which is the one annoy returns.
WnnResult wnn_configured(const std::vector<const DenseMatrix*>& embeddings, const std::vector<std::string>& names,
                         const WnnOptions& opt) {
  const size_t M = embeddings.size();
  const int64_t n = embeddings[0]->rows;
  const int threads = std::max(1, opt.threads);
  const bool annoy = opt.knn_method == KnnMethod::Annoy;
  const int K = static_cast<int>(std::min<int64_t>(std::max(opt.k, opt.k_range), std::max<int64_t>(1, n - 1)));
  const int k = std::min<int>(opt.k, K);                                                    // weighted neighbours kept
  const int kp = std::max(1, std::min<int>(opt.k_counts_self ? opt.k - 1 : opt.k, K));          // cells that predict
  const int kc = std::max(1, std::min<int>(opt.k_counts_self ? opt.k_range - 1 : opt.k_range, K));  // candidates
  std::vector<DenseMatrix> X(M);
  std::vector<ModalityLists> nn(M);
  // Distance to the first neighbour and kernel width (the denominator of the exponent).
  std::vector<std::vector<double>> d1(M, std::vector<double>(n)), width(M, std::vector<double>(n));
  for (size_t m = 0; m < M; ++m) {
    if (embeddings[m]->rows != n) fail("wnn: modalities have different numbers of cells");
    X[m] = opt.l2_normalize ? l2_rows(*embeddings[m]) : *embeddings[m];
    ModalityLists& L = nn[m];
    L.pred.resize(n * kp);
    L.cand.resize(n * kc);
    L.sets.resize(n * (kp + 1));
    if (annoy) {
      // Seurat's two searches: kp + 1 items, of which the first is left out and the others
      // predict (FindModalityWeights), and kc + 1 items, of which the first is left out and the
      // others are candidates (MultiModalNN). The first item is the cell itself unless an
      // identical cell comes before it. The neighbour set of the bandwidth rule is the first
      // list as returned.
      const AnnoyLists a = annoy_lists(X[m], kp + 1, opt.annoy, opt.threads);
      const AnnoyLists c = annoy_lists(X[m], kc + 1, opt.annoy, opt.threads);
      for (int64_t i = 0; i < n; ++i) {
        for (int j = 0; j < kp; ++j) L.pred[i * kp + j] = a.index[i * a.k + j + 1];
        for (int j = 0; j <= kp; ++j) L.sets[i * (kp + 1) + j] = a.index[i * a.k + j];
        for (int j = 0; j < kc; ++j) L.cand[i * kc + j] = c.index[i * c.k + j + 1];
        d1[m][i] = a.dist[i * a.k + 1];
      }
      L.method = a.method;
      L.pred_search = std::to_string(a.k) + " items, search_k " + std::to_string(a.search_k);
      L.cand_search = std::to_string(c.k) + " items, search_k " + std::to_string(c.search_k);
      if (opt.keep_lists) L.cand_list = c.index;
    } else {
      const KnnResult r = knn(X[m], std::max(opt.k, opt.k_range), opt.knn_method, opt.threads);
      for (int64_t i = 0; i < n; ++i) {
        for (int j = 0; j < kp; ++j) L.pred[i * kp + j] = r.index[i * r.k + j];
        L.sets[i * (kp + 1)] = static_cast<int32_t>(i);
        for (int j = 0; j < kp; ++j) L.sets[i * (kp + 1) + j + 1] = r.index[i * r.k + j];
        for (int j = 0; j < kc; ++j) L.cand[i * kc + j] = r.index[i * r.k + j];
      }
#pragma omp parallel for schedule(static) num_threads(threads)
      for (int64_t i = 0; i < n; ++i) d1[m][i] = dist_rows(X[m], i, r.index[i * r.k]);
      L.method = r.method;
    }
    const ModalityLists& r = nn[m];
    if (opt.bandwidth == WnnBandwidth::KnnMean) {
#pragma omp parallel for schedule(static) num_threads(threads)
      for (int64_t i = 0; i < n; ++i) {
        double s = 0;
        for (int j = 0; j < kp; ++j) s += dist_rows(X[m], i, r.pred[i * kp + j]);
        width[m][i] = std::max(s / kp - d1[m][i], 1e-12);
      }
    } else {
      // Neighbour sets: the cell and the kp cells that predict. For cell i, every cell whose set
      // shares a member with i's is ranked by the number shared, lowest first (the Jaccard index
      // is monotone in it; ties in cell order). The first k are taken, and every cell tied with
      // the k-th; of those, the k with the largest distances are averaged. Distances are reduced
      // by the distance to the first neighbour and floored at 0.
      std::vector<std::vector<int32_t>> sets(n), inv(n);
      for (int64_t i = 0; i < n; ++i)
        for (int j = 0; j <= kp; ++j) sets[i].push_back(r.sets[i * (kp + 1) + j]);
      for (int64_t i = 0; i < n; ++i)
        for (int32_t c : sets[i]) inv[c].push_back(static_cast<int32_t>(i));
#pragma omp parallel num_threads(threads)
      {
        std::vector<int32_t> shared(n, 0), touched;
        std::vector<std::pair<int32_t, int32_t>> ranked;  // (shared, cell)
        std::vector<double> far;
#pragma omp for schedule(dynamic, 256)
        for (int64_t i = 0; i < n; ++i) {
          touched.clear();
          for (int32_t c : sets[i])
            for (int32_t j : inv[c])
              if (shared[j]++ == 0) touched.push_back(j);
          ranked.clear();
          for (int32_t j : touched) ranked.emplace_back(shared[j], j);
          for (int32_t j : touched) shared[j] = 0;
          std::sort(ranked.begin(), ranked.end());
          const size_t ni = std::min<size_t>(static_cast<size_t>(k), ranked.size());
          far.clear();
          for (size_t q = 0; q < ranked.size(); ++q) {
            if (q >= ni && ranked[q].first != ranked[ni - 1].first) break;
            double d = dist_rows(X[m], i, ranked[q].second);
            if (d1[m][i] > 0) d = std::max(d - d1[m][i], 0.0);
            far.push_back(d);
          }
          if (far.size() > ni) {
            std::sort(far.begin(), far.end(), std::greater<double>());
            far.resize(ni);
          }
          double s = 0;
          for (double d : far) s += d;
          width[m][i] = std::max(s / static_cast<double>(far.size()), 1e-12);
        }
      }
    }
  }
  auto affinity = [&](size_t m, int64_t i, double d) { return std::exp(-std::max(d - d1[m][i], 0.0) / width[m][i]); };
  // Within- and cross-modality predictions and their kernels: kernel[m][o][i] is modality m's
  // embedding of cell i predicted from the neighbours of modality o.
  std::vector<std::vector<std::vector<double>>> kernel(M, std::vector<std::vector<double>>(M, std::vector<double>(n)));
  for (size_t m = 0; m < M; ++m) {
#pragma omp parallel for schedule(static) num_threads(threads)
    for (int64_t i = 0; i < n; ++i) {
      std::vector<double> pred(X[m].cols);
      for (size_t o = 0; o < M; ++o) {
        const ModalityLists& r = nn[o];
        std::fill(pred.begin(), pred.end(), 0.0);
        for (int j = 0; j < kp; ++j) {
          const double* row = X[m].row(r.pred[i * kp + j]);
          for (int64_t c = 0; c < X[m].cols; ++c) pred[c] += row[c];
        }
        for (auto& v : pred) v /= kp;
        kernel[m][o][i] = affinity(m, i, dist(X[m], i, pred.data()));
      }
    }
  }
  WnnResult res;
  res.weights.assign(M, std::vector<double>(n, 0.0));
  for (int64_t i = 0; i < n; ++i) {
    if (opt.scores == WnnScores::MeanCross) {
      std::vector<double> ratio(M);
      double mx = -1e300;
      for (size_t m = 0; m < M; ++m) {
        double cross = 0;
        for (size_t o = 0; o < M; ++o)
          if (o != m) cross += kernel[m][o][i];
        cross /= static_cast<double>(M - 1);
        ratio[m] = kernel[m][m][i] / (cross + opt.epsilon);
        mx = std::max(mx, ratio[m]);
      }
      double z = 0;
      for (size_t m = 0; m < M; ++m) z += std::exp(ratio[m] - mx);
      for (size_t m = 0; m < M; ++m) res.weights[m][i] = std::exp(ratio[m] - mx) / z;
    } else {
      double z = 0;
      std::vector<double> part(M, 0.0);
      for (size_t m = 0; m < M; ++m)
        for (size_t o = 0; o < M; ++o) {
          if (o == m) continue;
          const double score = std::min(std::max(kernel[m][m][i] / (kernel[m][o][i] + opt.epsilon), 0.0), 200.0);
          part[m] += std::exp(score);
        }
      for (size_t m = 0; m < M; ++m) z += part[m];
      for (size_t m = 0; m < M; ++m) res.weights[m][i] = part[m] / z;
    }
  }
  // Weighted neighbours from the union of the per-modality candidates, in the order of the
  // modalities and of the neighbour ranks; equal weighted affinities keep that order.
  res.knn.n = n;
  res.knn.k = k;
  res.knn.method = "wnn over union of per-modality " + nn[0].method + " candidates";
  res.knn.index.assign(n * k, 0);
  res.knn.dist.assign(n * k, 1.f);
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads)
  for (int64_t i = 0; i < n; ++i) {
    std::vector<int32_t> cand;
    std::unordered_map<int32_t, char> seen;
    for (size_t m = 0; m < M; ++m)
      for (int j = 0; j < kc; ++j) {
        const int32_t c = nn[m].cand[i * kc + j];
        if (c != i && seen.emplace(c, 1).second) cand.push_back(c);
      }
    std::vector<std::pair<double, int32_t>> scored;
    scored.reserve(cand.size());
    for (int32_t j : cand) {
      double s = 0;
      for (size_t m = 0; m < M; ++m) s += res.weights[m][i] * affinity(m, i, dist_rows(X[m], i, j));
      scored.emplace_back(s, j);
    }
    std::stable_sort(scored.begin(), scored.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    const size_t kk = std::min<size_t>(k, scored.size());
    for (size_t j = 0; j < kk; ++j) {
      res.knn.index[i * k + j] = scored[j].second;
      res.knn.dist[i * k + j] = static_cast<float>(1.0 - scored[j].first);  // 1 - affinity
    }
  }
  res.graph = opt.graph == WnnGraph::Snn ? snn_graph(res.knn, 1.0 / 15.0, false) : fuzzy_union_graph(res.knn);
  res.nearest = d1;
  res.width = width;
  if (annoy && opt.keep_lists)
    for (size_t m = 0; m < M; ++m) {
      res.predicting_lists.push_back(nn[m].sets);
      res.candidate_lists.push_back(nn[m].cand_list);
    }
  res.record["method"] = "weighted nearest neighbours (Hao et al. 2021), implemented from the paper";
  res.record["modalities"] = names;
  res.record["k"] = static_cast<int64_t>(k);
  res.record["k_range"] = static_cast<int64_t>(opt.k_range);
  res.record["l2_normalize"] = opt.l2_normalize;
  res.record["k_counts_self"] = opt.k_counts_self;
  res.record["predicting_cells"] = static_cast<int64_t>(kp);
  res.record["candidates_per_modality"] = static_cast<int64_t>(kc);
  if (annoy) {
    res.record["predicting_search"] = nn[0].pred_search + "; the first item is left out";
    res.record["candidate_search"] = nn[0].cand_search + "; the first item is left out";
    res.record["nearest_distance"] = "the single-precision distance annoy returns for the second item";
  }
  res.record["bandwidth"] = opt.bandwidth == WnnBandwidth::KnnMean
                                ? "mean distance to the predicting within-modality neighbours"
                                : "mean distance to the k cells with the lowest non-zero Jaccard index of neighbour sets";
  res.record["scores"] = opt.scores == WnnScores::MeanCross
                             ? "softmax of within / (mean cross + epsilon)"
                             : "one score per other modality, within / (cross + epsilon) limited to [0, 200]";
  res.record["graph"] = opt.graph == WnnGraph::Snn
                            ? "shared-neighbour graph of the weighted neighbour lists (Jaccard, pruned at 1/15, cell not in its own list)"
                            : "fuzzy union of weighted affinities";
  std::vector<double> mean_w;
  for (size_t m = 0; m < M; ++m) {
    double s = 0;
    for (double w : res.weights[m]) s += w;
    mean_w.push_back(s / n);
  }
  res.record["mean_weight"] = mean_w;
  return res;
}
}  // namespace

WnnBandwidth parse_wnn_bandwidth(const std::string& s) {
  if (s == "knn-mean") return WnnBandwidth::KnnMean;
  if (s == "snn-far") return WnnBandwidth::SnnFar;
  fail("unknown WNN bandwidth: " + s + " (knn-mean|snn-far)");
}

WnnScores parse_wnn_scores(const std::string& s) {
  if (s == "mean-cross") return WnnScores::MeanCross;
  if (s == "pairwise") return WnnScores::Pairwise;
  fail("unknown WNN score rule: " + s + " (mean-cross|pairwise)");
}

WnnGraph parse_wnn_graph(const std::string& s) {
  if (s == "fuzzy") return WnnGraph::Fuzzy;
  if (s == "snn") return WnnGraph::Snn;
  fail("unknown WNN graph: " + s + " (fuzzy|snn)");
}

WnnResult wnn(const std::vector<const DenseMatrix*>& embeddings, const std::vector<std::string>& names,
              const WnnOptions& opt) {
  const size_t M = embeddings.size();
  if (M < 2) fail("wnn needs at least two modalities");
  if (!opt.native()) return wnn_configured(embeddings, names, opt);
  const int64_t n = embeddings[0]->rows;
  std::vector<DenseMatrix> X(M);
  std::vector<KnnResult> nn(M);
  for (size_t m = 0; m < M; ++m) {
    if (embeddings[m]->rows != n) fail("wnn: modalities have different numbers of cells");
    X[m] = opt.l2_normalize ? l2_rows(*embeddings[m]) : *embeddings[m];
    nn[m] = knn(X[m], std::max(opt.k, opt.k_range), opt.knn_method, opt.threads, 100000, opt.annoy);
  }
  const int k = std::min<int>(opt.k, nn[0].k);
  // Kernel parameters per modality and cell: distance to the first neighbour and bandwidth
  // (mean distance to the k nearest neighbours).
  std::vector<std::vector<double>> d1(M, std::vector<double>(n)), sigma(M, std::vector<double>(n));
  for (size_t m = 0; m < M; ++m) {
    const KnnResult& r = nn[m];
    for (int64_t i = 0; i < n; ++i) {
      d1[m][i] = r.dist[i * r.k];
      double s = 0;
      for (int j = 0; j < k; ++j) s += r.dist[i * r.k + j];
      sigma[m][i] = s / k;
    }
  }
  auto affinity = [&](size_t m, int64_t i, double d) {
    const double denom = std::max(sigma[m][i] - d1[m][i], 1e-12);
    return std::exp(-std::max(d - d1[m][i], 0.0) / denom);
  };
  // Within- and cross-modality predictions, affinity ratios, softmax weights.
  std::vector<std::vector<double>> ratio(M, std::vector<double>(n, 0.0));
  for (size_t m = 0; m < M; ++m) {
#pragma omp parallel for schedule(static) num_threads(std::max(1, opt.threads))
    for (int64_t i = 0; i < n; ++i) {
      std::vector<double> pred(X[m].cols);
      auto predict_from = [&](const KnnResult& r) {
        std::fill(pred.begin(), pred.end(), 0.0);
        for (int j = 0; j < k; ++j) {
          const double* row = X[m].row(r.index[i * r.k + j]);
          for (int64_t c = 0; c < X[m].cols; ++c) pred[c] += row[c];
        }
        for (auto& v : pred) v /= k;
        return affinity(m, i, dist(X[m], i, pred.data()));
      };
      const double within = predict_from(nn[m]);
      // Cross-modality prediction: average over the other modalities' neighbourhoods.
      double cross = 0;
      for (size_t o = 0; o < M; ++o)
        if (o != m) cross += predict_from(nn[o]);
      cross /= static_cast<double>(M - 1);
      ratio[m][i] = within / (cross + opt.epsilon);
    }
  }
  WnnResult res;
  res.weights.assign(M, std::vector<double>(n, 0.0));
  for (int64_t i = 0; i < n; ++i) {
    double mx = -1e300;
    for (size_t m = 0; m < M; ++m) mx = std::max(mx, ratio[m][i]);
    double z = 0;
    for (size_t m = 0; m < M; ++m) z += std::exp(ratio[m][i] - mx);
    for (size_t m = 0; m < M; ++m) res.weights[m][i] = std::exp(ratio[m][i] - mx) / z;
  }
  // Weighted neighbours from the union of per-modality candidate lists.
  res.knn.n = n;
  res.knn.k = k;
  res.knn.method = "wnn over union of per-modality " + nn[0].method + " candidates";
  res.knn.index.assign(n * k, 0);
  res.knn.dist.assign(n * k, 1.f);
#pragma omp parallel for schedule(dynamic, 64) num_threads(std::max(1, opt.threads))
  for (int64_t i = 0; i < n; ++i) {
    std::vector<int32_t> cand;
    for (size_t m = 0; m < M; ++m)
      for (int j = 0; j < nn[m].k; ++j) cand.push_back(nn[m].index[i * nn[m].k + j]);
    std::sort(cand.begin(), cand.end());
    cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
    std::vector<std::pair<double, int32_t>> scored;
    scored.reserve(cand.size());
    for (int32_t j : cand) {
      if (j == i) continue;
      double s = 0;
      for (size_t m = 0; m < M; ++m) s += res.weights[m][i] * affinity(m, i, dist_rows(X[m], i, j));
      scored.emplace_back(-s, j);
    }
    const size_t kk = std::min<size_t>(k, scored.size());
    std::partial_sort(scored.begin(), scored.begin() + kk, scored.end());
    for (size_t j = 0; j < kk; ++j) {
      res.knn.index[i * k + j] = scored[j].second;
      res.knn.dist[i * k + j] = static_cast<float>(1.0 + scored[j].first);  // 1 - affinity
    }
  }
  // Symmetric graph: fuzzy union of the directed affinities.
  std::vector<std::unordered_map<int32_t, double>> dir(n);
  for (int64_t i = 0; i < n; ++i)
    for (int j = 0; j < k; ++j) dir[i][res.knn.index[i * k + j]] = 1.0 - res.knn.dist[i * k + j];
  std::vector<Triplet> trip;
  for (int64_t i = 0; i < n; ++i)
    for (const auto& kv : dir[i]) {
      const int32_t j = kv.first;
      auto it = dir[j].find(static_cast<int32_t>(i));
      const double b = it == dir[j].end() ? 0.0 : it->second;
      const double a = kv.second;
      const double w = a + b - a * b;
      if (it != dir[j].end() && j < i) continue;  // pair already emitted from j
      trip.push_back({i, j, static_cast<float>(w)});
      trip.push_back({j, static_cast<int32_t>(i), static_cast<float>(w)});
    }
  res.graph = csr_from_triplets(n, n, std::move(trip));
  res.record["method"] = "weighted nearest neighbours (Hao et al. 2021), implemented from the paper";
  res.record["modalities"] = names;
  res.record["k"] = static_cast<int64_t>(k);
  res.record["k_range"] = static_cast<int64_t>(opt.k_range);
  res.record["l2_normalize"] = opt.l2_normalize;
  res.record["bandwidth"] = "mean distance to the k nearest within-modality neighbours";
  res.record["graph"] = "fuzzy union of weighted affinities";
  std::vector<double> mean_w;
  for (size_t m = 0; m < M; ++m) {
    double s = 0;
    for (double w : res.weights[m]) s += w;
    mean_w.push_back(s / n);
  }
  res.record["mean_weight"] = mean_w;
  return res;
}

}  // namespace msa
