// scanpy's neighbors at its defaults: the exact search and the graph it stores.
// See include/msa/scanpy_rna.hpp. Compiled without fused multiply-add (analysis/CMakeLists.txt).
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <numeric>

#include "msa/common.hpp"
#include "msa/scanpy_rna.hpp"

namespace msa {
namespace scanpy {

Neighbors neighbors_exact(const std::vector<float>& x, int64_t n, int d, int n_neighbors, int threads) {
  if (static_cast<int64_t>(x.size()) != n * d) fail("scanpy::neighbors_exact: embedding size does not match n x d");
  Neighbors r;
  r.n = n;
  // scanpy: more neighbours asked for than cells gives 1 + n / 2.
  int k = n_neighbors;
  if (k > n) k = 1 + static_cast<int>(0.5 * static_cast<double>(n));
  r.k = k;
  r.method = "exact (brute force, scikit-learn's squared-distance expansion)";
  r.index.assign(n * k, -1);
  r.dist.assign(n * k, 0.0);
  std::vector<double> norm(n);
  for (int64_t i = 0; i < n; ++i) {
    double s = 0.0;
    const float* a = x.data() + i * d;
    for (int c = 0; c < d; ++c) s += static_cast<double>(a[c]) * static_cast<double>(a[c]);
    norm[i] = s;
  }
  const int others = k - 1;
#pragma omp parallel num_threads(std::max(1, threads))
  {
    std::vector<std::pair<double, int32_t>> cand(n > 0 ? n - 1 : 0);
#pragma omp for schedule(dynamic, 64)
    for (int64_t i = 0; i < n; ++i) {
      const float* a = x.data() + i * d;
      int64_t m = 0;
      for (int64_t j = 0; j < n; ++j) {
        if (j == i) continue;
        const float* b = x.data() + j * d;
        double dot = 0.0;
        for (int c = 0; c < d; ++c) dot += static_cast<double>(a[c]) * static_cast<double>(b[c]);
        const double middle = -2.0 * dot;
        const double partial = norm[i] + middle;
        double sq = partial + norm[j];
        if (sq < 0.0) sq = 0.0;
        cand[m++] = {sq, static_cast<int32_t>(j)};
      }
      const int64_t take = std::min<int64_t>(others, m);
      std::partial_sort(cand.begin(), cand.begin() + take, cand.begin() + m);
      // The cell itself is the first item, at distance 0 (scanpy sets the diagonal of the
      // distance matrix to 0 before the graph is built).
      r.index[i * k] = static_cast<int32_t>(i);
      r.dist[i * k] = 0.0;
      // scikit-learn ranks by the double-precision squared distance and returns, for a
      // single-precision embedding, the single-precision square root of that value rounded to
      // single precision.
      for (int64_t j = 0; j < take; ++j) {
        r.index[i * k + 1 + j] = cand[j].second;
        r.dist[i * k + 1 + j] = static_cast<double>(std::sqrt(static_cast<float>(cand[j].first)));
      }
    }
  }
  return r;
}

CsrMatrix distances(const Neighbors& nb) {
  CsrMatrix m;
  m.n_rows = m.n_cols = nb.n;
  m.indptr.assign(nb.n + 1, 0);
  for (int64_t i = 0; i < nb.n; ++i) {
    for (int j = 1; j < nb.k; ++j) {
      if (nb.index[i * nb.k + j] < 0) continue;
      m.indices.push_back(nb.index[i * nb.k + j]);
      m.data.push_back(static_cast<float>(nb.dist[i * nb.k + j]));
    }
    m.indptr[i + 1] = static_cast<int64_t>(m.indices.size());
  }
  return m;
}

CsrMatrix connectivities(const Neighbors& nb) {
  const int64_t n = nb.n;
  const int k = nb.k;
  constexpr double kTolerance = 1e-5;   // umap-learn's SMOOTH_K_TOLERANCE
  constexpr double kMinScale = 1e-3;    // umap-learn's MIN_K_DIST_SCALE
  std::vector<float> dist(nb.dist.size());
  for (size_t e = 0; e < dist.size(); ++e) dist[e] = static_cast<float>(nb.dist[e]);
  const double target = std::log2(static_cast<double>(k));  // bandwidth 1
  // Mean of all distances, accumulated in single precision in storage order.
  float all_sum = 0.0f;
  for (float v : dist) all_sum += v;
  const double mean_all = dist.empty() ? 0.0 : static_cast<double>(all_sum) / static_cast<double>(dist.size());

  std::vector<float> rho(n, 0.0f), sigma(n, 0.0f);
  for (int64_t i = 0; i < n; ++i) {
    const float* row = dist.data() + i * k;
    // The bisection runs in double precision: umap-learn declares these variables single
    // precision, but the declaration does not reach the body of its parallel loop (established
    // by running: single-precision sums give other values for about 1% of the cells).
    double lo = 0.0, hi = static_cast<double>(FLT_MAX), mid = 1.0;
    // local_connectivity = 1: rho is the first distance above 0 in list order.
    for (int j = 0; j < k; ++j)
      if (row[j] > 0.0f) {
        rho[i] = row[j];
        break;
      }
    for (int iteration = 0; iteration < 64; ++iteration) {
      double psum = 0.0;
      for (int j = 1; j < k; ++j) {
        const float delta = row[j] - rho[i];
        if (delta > 0.0f) {
          const double ratio = static_cast<double>(delta) / mid;
          psum += std::exp(-ratio);
        } else {
          psum += 1.0;
        }
      }
      if (std::fabs(psum - target) < kTolerance) break;
      if (psum > target) {
        hi = mid;
        mid = (lo + hi) / 2.0;
      } else {
        lo = mid;
        if (hi >= static_cast<double>(FLT_MAX)) {
          mid *= 2.0;
        } else {
          mid = (lo + hi) / 2.0;
        }
      }
    }
    float result = static_cast<float>(mid);
    if (rho[i] > 0.0f) {
      float row_sum = 0.0f;
      for (int j = 0; j < k; ++j) row_sum += row[j];
      const double floor_value = kMinScale * (static_cast<double>(row_sum) / static_cast<double>(k));
      if (static_cast<double>(result) < floor_value) result = static_cast<float>(floor_value);
    } else {
      const double floor_value = kMinScale * mean_all;
      if (static_cast<double>(result) < floor_value) result = static_cast<float>(floor_value);
    }
    sigma[i] = result;
  }

  // Directed membership strengths; the cell itself and strengths of 0 are left out.
  std::vector<std::vector<std::pair<int32_t, float>>> out(n);
  for (int64_t i = 0; i < n; ++i) {
    for (int j = 0; j < k; ++j) {
      const int32_t t = nb.index[i * k + j];
      if (t < 0 || t == i) continue;
      const float delta = dist[i * k + j] - rho[i];
      float value;
      if (delta <= 0.0f || sigma[i] == 0.0f) {
        value = 1.0f;
      } else {
        const float ratio = delta / sigma[i];
        value = std::exp(-ratio);
      }
      if (value != 0.0f) out[i].emplace_back(t, value);
    }
    std::sort(out[i].begin(), out[i].end());
    // The same cell twice in a list: the strengths add (the package sums duplicate entries).
    size_t w = 0;
    for (size_t e = 0; e < out[i].size(); ++e) {
      if (w > 0 && out[i][w - 1].first == out[i][e].first) {
        out[i][w - 1].second += out[i][e].second;
      } else {
        out[i][w++] = out[i][e];
      }
    }
    out[i].resize(w);
  }
  // Fuzzy union: a + b - a * b in single precision, each operation rounded.
  auto find = [&](int64_t row, int32_t col, float* value) {
    const auto& v = out[row];
    auto it = std::lower_bound(v.begin(), v.end(), std::make_pair(col, -FLT_MAX));
    if (it != v.end() && it->first == col) {
      *value = it->second;
      return true;
    }
    return false;
  };
  std::vector<std::vector<std::pair<int32_t, float>>> sym(n);
  for (int64_t i = 0; i < n; ++i)
    for (const auto& e : out[i]) {
      const int32_t j = e.first;
      float back = 0.0f;
      const bool both = find(j, static_cast<int32_t>(i), &back);
      float w;
      if (both) {
        const float sum = e.second + back;
        const float product = e.second * back;
        w = sum - product;
      } else {
        w = e.second;
      }
      if (w == 0.0f) continue;
      sym[i].emplace_back(j, w);
      if (!both) sym[j].emplace_back(static_cast<int32_t>(i), w);
    }
  CsrMatrix m;
  m.n_rows = m.n_cols = n;
  m.indptr.assign(n + 1, 0);
  for (int64_t i = 0; i < n; ++i) {
    std::sort(sym[i].begin(), sym[i].end());
    m.indptr[i + 1] = m.indptr[i] + static_cast<int64_t>(sym[i].size());
  }
  m.indices.reserve(m.indptr[n]);
  m.data.reserve(m.indptr[n]);
  for (int64_t i = 0; i < n; ++i)
    for (const auto& e : sym[i]) {
      m.indices.push_back(e.first);
      m.data.push_back(e.second);
    }
  return m;
}

}  // namespace scanpy
}  // namespace msa
