// scanpy's rank_genes_groups: Welch's t test (the default) and the Wilcoxon rank-sum test, one
// group against the rest. See include/msa/scanpy_rna.hpp. Compiled without fused multiply-add.
#include <algorithm>
#include <cmath>
#include <numeric>

#include <boost/math/distributions/students_t.hpp>

#include "msa/common.hpp"
#include "msa/scanpy_rna.hpp"

namespace msa {
namespace scanpy {

namespace {
// _get_mean_var of the listed rows, in the order given (the rows of X[mask]).
MeanVar mean_var_rows(const CsrMatrix& x, const std::vector<int64_t>& rows, int stripes) {
  const int64_t n = static_cast<int64_t>(rows.size()), g = x.n_cols;
  const int t_count = std::max(1, stripes);
  MeanVar r;
  r.mean.assign(g, 0.0);
  r.var.assign(g, 0.0);
  if (n == 0) return r;
  std::vector<double> sum(g, 0.0), sq(g, 0.0), s(g), q(g);
  for (int t = 0; t < t_count; ++t) {
    std::fill(s.begin(), s.end(), 0.0);
    std::fill(q.begin(), q.end(), 0.0);
    for (int64_t p = t; p < n; p += t_count) {
      const int64_t row = rows[p];
      for (int64_t e = x.indptr[row]; e < x.indptr[row + 1]; ++e) {
        const float value = x.data[e];
        const float square = value * value;
        s[x.indices[e]] += static_cast<double>(value);
        q[x.indices[e]] += static_cast<double>(square);
      }
    }
    for (int64_t c = 0; c < g; ++c) {
      sum[c] += s[c];
      sq[c] += q[c];
    }
  }
  const double nd = static_cast<double>(n);
  const double unbiased = n != 1 ? nd / static_cast<double>(n - 1) : 1.0;
  for (int64_t c = 0; c < g; ++c) {
    const double mean = sum[c] / nd;
    const double mean_sq = sq[c] / nd;
    const double square_of_mean = mean * mean;
    double var = mean_sq - square_of_mean;
    if (n != 1) var *= unbiased;
    r.mean[c] = mean;
    r.var[c] = var;
  }
  return r;
}

// Student's t distribution function with real degrees of freedom.
double student_cdf(double df, double t) {
  if (std::isnan(df) || std::isnan(t)) return std::numeric_limits<double>::quiet_NaN();
  if (std::isinf(t)) return t < 0 ? 0.0 : 1.0;
  if (!(df > 0)) return std::numeric_limits<double>::quiet_NaN();
  if (std::isinf(df)) return 0.5 * std::erfc(-t * M_SQRT1_2);
  return boost::math::cdf(boost::math::students_t_distribution<double>(df), t);
}

// Benjamini-Hochberg as statsmodels' multipletests(method="fdr_bh") computes it:
// p / (rank / n) in ascending order of p, running minimum from the largest, values above 1 set to 1.
std::vector<double> bh_adjust(const std::vector<double>& p) {
  const int64_t n = static_cast<int64_t>(p.size());
  std::vector<int64_t> order(n);
  std::iota(order.begin(), order.end(), int64_t{0});
  std::stable_sort(order.begin(), order.end(), [&](int64_t a, int64_t b) { return p[a] < p[b]; });
  std::vector<double> adjusted(n);
  double running = std::numeric_limits<double>::infinity();
  for (int64_t pos = n - 1; pos >= 0; --pos) {
    const double factor = static_cast<double>(pos + 1) / static_cast<double>(n);
    const double raw = p[order[pos]] / factor;
    running = std::min(running, raw);
    adjusted[order[pos]] = running > 1.0 ? 1.0 : running;
  }
  return adjusted;
}

// The order of rank_genes_groups' rows: numpy.argpartition(scores, -n)[-n:] over all n genes
// (the smallest score changes places with the first gene), numpy.argsort of the scores in that
// order, reversed.
std::vector<int64_t> rows_by_score(const std::vector<double>& scores) {
  const int64_t n = static_cast<int64_t>(scores.size());
  std::vector<int64_t> partition(n);
  std::iota(partition.begin(), partition.end(), int64_t{0});
  if (n == 0) return partition;
  int64_t arg_min = 0;
  double min_value = scores[0];
  for (int64_t k = 1; k < n; ++k)
    if (scores[k] < min_value || (min_value != min_value && scores[k] == scores[k])) {
      arg_min = k;
      min_value = scores[k];
    }
  std::swap(partition[0], partition[arg_min]);
  std::vector<double> permuted(n);
  for (int64_t k = 0; k < n; ++k) permuted[k] = scores[partition[k]];
  const std::vector<int64_t> order = numpy_argsort(permuted);
  std::vector<int64_t> rows(n);
  for (int64_t k = 0; k < n; ++k) rows[k] = partition[order[n - 1 - k]];
  return rows;
}
}  // namespace

RankGenes rank_genes_groups(const CsrMatrix& lognorm, const std::vector<int32_t>& labels, int n_groups,
                            const RankGenesOptions& options) {
  const int64_t n = lognorm.n_rows, g = lognorm.n_cols;
  if (static_cast<int64_t>(labels.size()) != n) fail("scanpy::rank_genes_groups: one label per cell is needed");
  const bool wilcoxon = options.method == "wilcoxon";
  if (!wilcoxon && options.method != "t-test") fail("scanpy::rank_genes_groups: method must be t-test or wilcoxon");
  std::vector<std::vector<int64_t>> members(n_groups);
  for (int64_t i = 0; i < n; ++i) {
    if (labels[i] < 0 || labels[i] >= n_groups) fail("scanpy::rank_genes_groups: label out of range");
    members[labels[i]].push_back(i);
  }
  for (int k = 0; k < n_groups; ++k)
    if (members[k].size() < 2) fail("scanpy::rank_genes_groups: a group with fewer than two cells cannot be tested");

  // Rank sums of every group, all genes (wilcoxon): average ranks over all cells, absent values are 0.
  std::vector<std::vector<int64_t>> twice_rank_sum;
  if (wilcoxon) {
    twice_rank_sum.assign(n_groups, std::vector<int64_t>(g, 0));
    const CsrMatrix by_gene = transpose(lognorm);
    std::vector<std::pair<float, int32_t>> entries;
    std::vector<int64_t> stored_in_group(n_groups);
    for (int64_t c = 0; c < g; ++c) {
      entries.clear();
      std::fill(stored_in_group.begin(), stored_in_group.end(), 0);
      for (int64_t e = by_gene.indptr[c]; e < by_gene.indptr[c + 1]; ++e) {
        entries.emplace_back(by_gene.data[e], by_gene.indices[e]);
        stored_in_group[labels[by_gene.indices[e]]] += 1;
      }
      std::sort(entries.begin(), entries.end());
      const int64_t stored = static_cast<int64_t>(entries.size());
      const int64_t zeros = n - stored;
      int64_t below = 0;  // cells ranked before the current block
      size_t e = 0;
      bool zeros_done = zeros == 0;
      while (e < entries.size() || !zeros_done) {
        // The next block of equal values: stored values below 0, then the zeros (with stored
        // zeros, if any), then stored values above 0.
        const bool zero_block = !zeros_done && (e >= entries.size() || entries[e].first >= 0.0f);
        size_t end = e;
        int64_t block = 0;
        const float value = zero_block ? 0.0f : entries[e].first;
        while (end < entries.size() && entries[end].first == value) ++end;
        block = static_cast<int64_t>(end - e) + (zero_block ? zeros : 0);
        const int64_t twice_rank = 2 * below + block + 1;  // twice the average rank of the block
        if (zero_block) {
          for (int k = 0; k < n_groups; ++k)
            twice_rank_sum[k][c] += twice_rank * (static_cast<int64_t>(members[k].size()) - stored_in_group[k]);
          zeros_done = true;
        }
        for (size_t f = e; f < end; ++f) twice_rank_sum[labels[entries[f].second]][c] += twice_rank;
        below += block;
        e = end;
      }
    }
  }

  RankGenes result;
  result.groups.resize(n_groups);
  std::vector<int64_t> rest;
  for (int k = 0; k < n_groups; ++k) {
    rest.clear();
    for (int64_t i = 0; i < n; ++i)
      if (labels[i] != k) rest.push_back(i);
    const MeanVar in = mean_var_rows(lognorm, members[k], options.stripes);
    const MeanVar out = mean_var_rows(lognorm, rest, options.stripes);
    const int64_t n_in = static_cast<int64_t>(members[k].size());
    const int64_t n_out = n - n_in;
    std::vector<double> scores(g), pvals(g);
    if (wilcoxon) {
      // The products are exact integers in the package (Python integers) before the division.
      const double variance = static_cast<double>(static_cast<__int128>(n_in) * n_out * (n + 1)) / 12.0;
      const double sd = std::sqrt(variance);
      const double expected = static_cast<double>(static_cast<__int128>(n_in) * (n + 1)) / 2.0;
      for (int64_t c = 0; c < g; ++c) {
        const double rank_sum = static_cast<double>(twice_rank_sum[k][c]) / 2.0;
        double z = (rank_sum - expected) / sd;
        if (std::isnan(z)) z = 0.0;
        scores[c] = z;
        pvals[c] = 2.0 * (0.5 * std::erfc(std::fabs(z) * M_SQRT1_2));
      }
    } else {
      const double n1 = static_cast<double>(n_in), n2 = static_cast<double>(n_out);
      for (int64_t c = 0; c < g; ++c) {
        const double s1 = std::sqrt(in.var[c]), s2 = std::sqrt(out.var[c]);
        const double v1 = s1 * s1, v2 = s2 * s2;
        const double vn1 = v1 / n1, vn2 = v2 / n2;
        const double both = vn1 + vn2;
        const double numerator = both * both;
        const double sq1 = vn1 * vn1, sq2 = vn2 * vn2;
        const double part1 = sq1 / (n1 - 1.0), part2 = sq2 / (n2 - 1.0);
        double df = numerator / (part1 + part2);
        if (std::isnan(df)) df = 1.0;
        const double denom = std::sqrt(both);
        const double difference = in.mean[c] - out.mean[c];
        double t = difference / denom;
        double p = 2.0 * student_cdf(df, -std::fabs(t));
        if (std::isnan(t)) t = 0.0;
        if (std::isnan(p)) p = 1.0;
        scores[c] = t;
        pvals[c] = p;
      }
    }
    const std::vector<double> adjusted = bh_adjust(pvals);
    const std::vector<int64_t> rows = rows_by_score(scores);
    RankGenesGroup& out_group = result.groups[k];
    out_group.gene.resize(g);
    out_group.score.resize(g);
    out_group.logfoldchange.resize(g);
    out_group.pval.resize(g);
    out_group.pval_adj.resize(g);
    for (int64_t pos = 0; pos < g; ++pos) {
      const int64_t c = rows[pos];
      const double numerator = std::expm1(in.mean[c]) + 1e-9;
      const double denominator = std::expm1(out.mean[c]) + 1e-9;
      const double fold = numerator / denominator;
      out_group.gene[pos] = static_cast<int32_t>(c);
      out_group.score[pos] = static_cast<float>(scores[c]);
      out_group.logfoldchange[pos] = static_cast<float>(std::log2(fold));
      out_group.pval[pos] = pvals[c];
      out_group.pval_adj[pos] = adjusted[c];
    }
  }
  return result;
}

}  // namespace scanpy
}  // namespace msa
