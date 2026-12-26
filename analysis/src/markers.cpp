#include "msa/markers.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>

#include "msa/common.hpp"

namespace msa {

MarkerResult wilcoxon_markers(const CsrMatrix& x, const std::vector<int32_t>& groups, int n_groups,
                              const MarkerOptions& opt) {
  const int64_t p = x.n_cols;
  std::vector<int64_t> n_g(n_groups, 0);
  std::vector<uint8_t> use(x.n_rows, 0);
  for (int64_t i = 0; i < x.n_rows; ++i) {
    if (groups[i] >= 0) {
      n_g[groups[i]]++;
      use[i] = 1;
    }
  }
  int64_t n = 0;
  for (auto c : n_g) n += c;
  // Feature-major access.
  CsrMatrix t = transpose(x);
  // The double-precision values in the order of t's entries (the row-ordered scatter of transpose()).
  std::vector<double> t_values;
  if (opt.values) {
    if (static_cast<int64_t>(opt.values->size()) != x.nnz()) fail("marker values: one value per stored entry is needed");
    t_values.resize(opt.values->size());
    std::vector<int64_t> next(t.indptr.begin(), t.indptr.end() - 1);
    for (int64_t r = 0; r < x.n_rows; ++r)
      for (int64_t k = x.indptr[r]; k < x.indptr[r + 1]; ++k) t_values[next[x.indices[k]]++] = (*opt.values)[k];
  }
  // Per group, per feature statistics.
  std::vector<std::vector<double>> Z(n_groups, std::vector<double>(p)), LFC = Z, PIN = Z, POUT = Z, MIN = Z, MOUT = Z,
                                                                          PV = Z;
  const double nd = static_cast<double>(n);
#pragma omp parallel num_threads(std::max(1, opt.threads))
  {
    // key: what the ranks compare (the value, or its single-precision rounding with rank_single); value: what the
    // sums read. Without rank_single the two are one number and the order is that of (value, cell).
    struct Ranked {
      double first;
      int32_t second;
      double value;
      bool operator<(const Ranked& o) const {
        return first != o.first ? first < o.first : second != o.second ? second < o.second : value < o.value;
      }
    };
    const bool rank_single = opt.values && opt.rank_single;
    std::vector<Ranked> vals;  // a single-precision value is the same number as a double
    std::vector<double> rank_sum(n_groups), nz(n_groups), sum_val(n_groups), sum_expm1(n_groups);
#pragma omp for schedule(dynamic, 64)
    for (int64_t j = 0; j < p; ++j) {
      vals.clear();
      for (int64_t k = t.indptr[j]; k < t.indptr[j + 1]; ++k) {
        const int32_t c = t.indices[k];
        const double value = opt.values ? t_values[k] : static_cast<double>(t.data[k]);
        if (use[c] && value != 0.0) vals.push_back({rank_single ? static_cast<double>(static_cast<float>(value)) : value, c, value});
      }
      std::sort(vals.begin(), vals.end());
      std::fill(rank_sum.begin(), rank_sum.end(), 0.0);
      std::fill(nz.begin(), nz.end(), 0.0);
      std::fill(sum_val.begin(), sum_val.end(), 0.0);
      std::fill(sum_expm1.begin(), sum_expm1.end(), 0.0);
      const int64_t m = static_cast<int64_t>(vals.size());
      const int64_t n_zero = n - m;
      int64_t n_neg = 0;
      while (n_neg < m && vals[n_neg].first < 0.0) ++n_neg;
      double ties = n_zero > 1 ? static_cast<double>(n_zero) * n_zero * n_zero - n_zero : 0.0;
      // Negative values rank 1..n_neg, zeros next, positives after.
      double top_ties = 0;  // tie term of the group of the largest value, when that value is above zero
      auto assign = [&](int64_t a, int64_t b, double base) {  // [a, b) of vals, ranks start at base+1
        int64_t i = a;
        while (i < b) {
          int64_t e = i;
          while (e < b && vals[e].first == vals[i].first) ++e;
          const double tcount = static_cast<double>(e - i);
          const double r = base + (i - a) + (tcount + 1.0) / 2.0;
          if (tcount > 1) ties += tcount * tcount * tcount - tcount;
          top_ties = e == m && vals[i].first > 0.f && tcount > 1 ? tcount * tcount * tcount - tcount : 0.0;
          for (int64_t q = i; q < e; ++q) {
            const int32_t g = groups[vals[q].second];
            rank_sum[g] += r;
            nz[g] += vals[q].value > 0.0 ? 1.0 : 0.0;
            sum_val[g] += vals[q].value;
            sum_expm1[g] += std::expm1(vals[q].value);
          }
          i = e;
        }
      };
      assign(0, n_neg, 0.0);
      const double zero_rank = n_neg + (n_zero + 1.0) / 2.0;
      assign(n_neg, m, static_cast<double>(n_neg + n_zero));
      // ties_below_largest: no term for the run of cells that share the largest value, when it is above zero.
      if (opt.ties_below_largest) ties -= top_ties;
      double tot_val = 0, tot_expm1 = 0, tot_nz = 0;
      for (int g = 0; g < n_groups; ++g) {
        tot_val += sum_val[g];
        tot_expm1 += sum_expm1[g];
        tot_nz += nz[g];
      }
      // Zeros of each group: n_g minus its non-zero entries (any sign).
      std::vector<double> nonzero_any(n_groups, 0.0);
      for (const auto& v : vals) nonzero_any[groups[v.second]] += 1.0;
      for (int g = 0; g < n_groups; ++g) {
        const double n1 = static_cast<double>(n_g[g]), n2 = nd - n1;
        if (n1 == 0 || n2 == 0) {
          Z[g][j] = 0;
          PV[g][j] = 1;
          continue;
        }
        const double R = rank_sum[g] + (n1 - nonzero_any[g]) * zero_rank;
        const double U = R - n1 * (n1 + 1.0) / 2.0;
        const double mu = n1 * n2 / 2.0;
        double var = n1 * n2 / 12.0 * ((nd + 1.0) - (opt.tie_correct ? ties / (nd * (nd - 1.0)) : 0.0));
        double delta = U - mu;
        if (opt.continuity_correct && delta != 0) delta -= std::copysign(0.5, delta);
        const double z = var > 0 ? delta / std::sqrt(var) : 0.0;
        Z[g][j] = z;
        PV[g][j] = std::erfc(std::fabs(z) / std::sqrt(2.0));
        MIN[g][j] = sum_val[g] / n1;
        MOUT[g][j] = (tot_val - sum_val[g]) / n2;
        PIN[g][j] = nz[g] / n1;
        POUT[g][j] = (tot_nz - nz[g]) / n2;
        // The sums over the other cells for the fold change. sum_other_groups: the sums of the other groups added
        // up, as Seurat and Signac sum the other cells themselves; otherwise the total less the group's sum, which
        // loses the other cells when one cell of the group has a value whose expm1 is many orders above theirs.
        double out_val = tot_val - sum_val[g], out_expm1 = tot_expm1 - sum_expm1[g];
        if (opt.sum_other_groups) {
          out_val = 0;
          out_expm1 = 0;
          for (int h = 0; h < n_groups; ++h)
            if (h != g) {
              out_val += sum_val[h];
              out_expm1 += sum_expm1[h];
            }
        }
        if (opt.fold_change == FoldChange::Log1pMean) {
          LFC[g][j] = std::log2(sum_expm1[g] / n1 + 1.0) - std::log2((tot_expm1 - sum_expm1[g]) / n2 + 1.0);
        } else if (opt.fold_change == FoldChange::Log1pSum) {
          LFC[g][j] = std::log2((sum_expm1[g] + 1.0) / n1) - std::log2((out_expm1 + 1.0) / n2);
        } else if (opt.fold_change == FoldChange::ValueSum) {
          LFC[g][j] = std::log2((sum_val[g] + 1.0) / n1) - std::log2((out_val + 1.0) / n2);
        } else if (opt.fold_change == FoldChange::PeakMean) {
          LFC[g][j] = std::log2(sum_val[g] / n1 + 1.0 / 10000) - std::log2(out_val / n2 + 1.0 / 10000);
        } else {
          LFC[g][j] = MIN[g][j] - MOUT[g][j];
        }
      }
    }
  }
  MarkerResult res;
  const bool row_rules = opt.min_pct > 0 || opt.round_pct || opt.logfc_threshold > 0 || opt.max_pval > 0 ||
                         opt.min_cells_group > 0;
  int64_t groups_without_rows = 0, rows_listed = 0;
  for (int g = 0; g < n_groups; ++g) {
    // Benjamini-Hochberg over all features.
    std::vector<int32_t> ord(p);
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int32_t a, int32_t b) { return PV[g][a] < PV[g][b]; });
    std::vector<double> padj(p);
    double run = 1.0;
    for (int64_t r = p - 1; r >= 0; --r) {
      run = std::min(run, PV[g][ord[r]] * static_cast<double>(p) / static_cast<double>(r + 1));
      padj[ord[r]] = std::min(run, 1.0);
    }
    std::vector<int32_t> byz(p);
    std::iota(byz.begin(), byz.end(), 0);
    std::stable_sort(byz.begin(), byz.end(), [&](int32_t a, int32_t b) { return Z[g][a] > Z[g][b]; });
    const int64_t keep = opt.top > 0 ? std::min<int64_t>(opt.top, p) : p;
    if (!row_rules) {
      for (int64_t r = 0; r < keep; ++r) {
        const int32_t j = byz[r];
        res.rows.push_back({g, j, Z[g][j], LFC[g][j], PIN[g][j], POUT[g][j], MIN[g][j], MOUT[g][j], PV[g][j], padj[j]});
      }
      continue;
    }
    // The row rules, in the order of Seurat's FindMarkers: the group sizes, the detection fractions, the fold
    // change, and FindAllMarkers' P value limit. `keep` counts the rows listed.
    if (opt.min_cells_group > 0 && (n_g[g] < opt.min_cells_group || n - n_g[g] < opt.min_cells_group)) {
      ++groups_without_rows;
      continue;
    }
    int64_t listed = 0;
    for (int64_t r = 0; r < p && listed < keep; ++r) {
      const int32_t j = byz[r];
      const double pin = opt.round_pct ? r_round3(PIN[g][j]) : PIN[g][j];
      const double pout = opt.round_pct ? r_round3(POUT[g][j]) : POUT[g][j];
      if (pin < opt.min_pct && pout < opt.min_pct) continue;
      if (opt.logfc_threshold > 0 && !(std::fabs(LFC[g][j]) >= opt.logfc_threshold)) continue;
      if (opt.max_pval > 0 && !(PV[g][j] < opt.max_pval)) continue;
      res.rows.push_back({g, j, Z[g][j], LFC[g][j], pin, pout, MIN[g][j], MOUT[g][j], PV[g][j], padj[j]});
      ++listed;
    }
    rows_listed += listed;
  }
  res.record["method"] = opt.continuity_correct ?
      "Wilcoxon rank-sum, one group vs all other cells; normal approximation, continuity correction" :
      "Wilcoxon rank-sum, one group vs all other cells; normal approximation, no continuity correction";
  res.record["tie_correction"] = opt.tie_correct;
  if (opt.sum_other_groups) res.record["fold_change_sums"] = "the cells outside a group are summed group by group";
  if (opt.ties_below_largest)
    res.record["tie_term"] = "every run of equal values but that of the largest value among the compared cells, when that "
                             "value is above zero";
  res.record["p_adjust"] = "Benjamini-Hochberg over all features, per group";
  res.record["fold_change"] = opt.fold_change == FoldChange::Log1pMean
                                  ? "log2(mean(expm1(x_in)) + 1) - log2(mean(expm1(x_out)) + 1)"
                                  : opt.fold_change == FoldChange::Log1pSum
                                        ? "log2((sum(expm1(x_in)) + 1) / n_in) - log2((sum(expm1(x_out)) + 1) / n_out)"
                                        : opt.fold_change == FoldChange::ValueSum
                                              ? "log2((sum(x_in) + 1) / n_in) - log2((sum(x_out) + 1) / n_out)"
                                              : opt.fold_change == FoldChange::PeakMean
                                                    ? "log2(mean(x_in) + 1/10000) - log2(mean(x_out) + 1/10000)"
                                                    : "mean(x_in) - mean(x_out)";
  if (opt.values) res.record["values_precision"] = "double";
  if (opt.values && opt.rank_single) res.record["ranks"] = "of the double-precision values rounded to single precision";
  res.record["rows_per_group"] = opt.top;
  res.record["n_features"] = p;
  // Recorded when a row rule is set; without them the record is that of earlier builds.
  if (row_rules) {
    Value& rv = res.record["rows"];
    rv["min_pct"] = opt.min_pct;
    rv["pct_rounded_to_three_decimals"] = opt.round_pct;
    rv["logfc_threshold"] = opt.logfc_threshold;
    rv["max_pval"] = opt.max_pval > 0 ? Value(opt.max_pval) : Value("none");
    rv["min_cells_group"] = opt.min_cells_group;
    rv["rule"] = "a row is listed when the detection fraction in the group or outside it is at least min_pct, |logfc| "
                 "is at least logfc_threshold and the P value is below max_pval; a group gets no rows unless it and "
                 "its complement have min_cells_group cells; P values and padj are computed for every feature first";
    rv["groups_without_rows_for_their_size"] = groups_without_rows;
    rv["rows_listed"] = rows_listed;
  }
  return res;
}

void write_markers_tsv(const std::string& path, const MarkerResult& m, const std::vector<std::string>& group_names,
                       const std::vector<std::string>& feature_names) {
  std::ofstream out(path);
  if (!out) fail("cannot write " + path);
  out << "group\tfeature\trank\tz\tlogfc\tpct_in\tpct_out\tmean_in\tmean_out\tpval\tpadj\n";
  int32_t last = -1;
  int64_t rank = 0;
  for (const auto& r : m.rows) {
    if (r.group != last) {
      last = r.group;
      rank = 0;
    }
    out << group_names[r.group] << '\t' << feature_names[r.feature] << '\t' << ++rank << '\t' << format_double(r.z, 6)
        << '\t' << format_double(r.logfc, 6) << '\t' << format_double(r.pct_in, 4) << '\t'
        << format_double(r.pct_out, 4) << '\t' << format_double(r.mean_in, 6) << '\t' << format_double(r.mean_out, 6)
        << '\t' << format_double(r.pval, 6) << '\t' << format_double(r.padj, 6) << '\n';
  }
}

FiniteMarkerResult finite_wilcoxon_markers(const DenseMatrix& x, const std::vector<int32_t>& groups,
                                         int n_groups, int64_t min_cells, int threads) {
  if (static_cast<int64_t>(groups.size()) != x.rows || n_groups < 2 || min_cells < 1 || threads < 1)
    fail("invalid finite-cell marker dimensions/options");
  for (auto g : groups) if (g < -1 || g >= n_groups) fail("invalid finite-cell marker group");
  FiniteMarkerResult out;
  out.rows.resize(n_groups * x.cols);
  const double na = std::numeric_limits<double>::quiet_NaN();
#pragma omp parallel for num_threads(threads) schedule(dynamic, 8)
  for (int64_t j = 0; j < x.cols; ++j) {
    CsrMatrix column;
    column.n_cols = 1;
    column.indptr.push_back(0);
    std::vector<int32_t> labels;
    std::vector<int64_t> sizes(n_groups, 0);
    float low = std::numeric_limits<float>::infinity(), high = -low;
    for (int64_t i = 0; i < x.rows; ++i) {
      if (groups[i] < 0 || !std::isfinite(x.at(i, j))) continue;
      const float value = static_cast<float>(x.at(i, j));
      if (!std::isfinite(value)) continue;
      labels.push_back(groups[i]);
      ++sizes[groups[i]];
      low = std::min(low, value); high = std::max(high, value);
      if (value != 0.f) { column.indices.push_back(0); column.data.push_back(value); }
      column.indptr.push_back(column.data.size());
    }
    column.n_rows = labels.size();
    MarkerOptions options;
    options.top = 0;
    options.fold_change = FoldChange::MeanDiff;
    options.continuity_correct = true;
    auto result = wilcoxon_markers(column, labels, n_groups, options);
    for (auto row : result.rows) {
      const int g = row.group;
      row.feature = j;
      FiniteMarkerRow r;
      r.marker = row; r.n_group = sizes[g]; r.n_rest = labels.size() - sizes[g];
      r.valid = r.n_group >= min_cells && r.n_rest >= min_cells && low < high;
      r.status = r.n_group < min_cells || r.n_rest < min_cells ? "insufficient_finite_cells" :
                 low < high ? "ok" : "zero_variance";
      if (!r.valid) {
        r.marker.z = r.marker.pval = r.marker.padj = na;
        r.marker.logfc = r.marker.mean_in = r.marker.mean_out = na;
        r.marker.pct_in = r.marker.pct_out = na;
      }
      out.rows[g * x.cols + j] = r;
    }
  }
  int64_t valid = 0;
  for (int g = 0; g < n_groups; ++g) {
    std::vector<int64_t> order;
    for (int64_t j = 0; j < x.cols; ++j)
      if (out.rows[g*x.cols+j].valid) order.push_back(g*x.cols+j);
    valid += order.size();
    std::stable_sort(order.begin(), order.end(), [&](int64_t a, int64_t b) {
      return out.rows[a].marker.pval < out.rows[b].marker.pval;
    });
    double running = 1;
    for (int64_t i = static_cast<int64_t>(order.size()) - 1; i >= 0; --i) {
      auto& row = out.rows[order[i]].marker;
      running = std::min(running, row.pval * order.size() / (i + 1.0));
      row.padj = running;
    }
  }
  std::stable_sort(out.rows.begin(), out.rows.end(), [](const FiniteMarkerRow& a, const FiniteMarkerRow& b) {
    if (a.marker.group != b.marker.group) return a.marker.group < b.marker.group;
    if (a.valid != b.valid) return a.valid > b.valid;
    return a.valid && a.marker.z > b.marker.z;
  });
  out.record["method"] = "Wilcoxon rank-sum on each feature's finite cells; two-sided normal approximation, tie and continuity correction (R wilcox.test exact=FALSE)";
  out.record["missing_policy"] = "omit per feature; never impute";
  out.record["min_cells_per_group"] = min_cells;
  out.record["p_adjust"] = "Benjamini-Hochberg over valid tests, per group";
  out.record["n_features"] = x.cols;
  out.record["valid_tests"] = valid;
  out.record["invalid_tests"] = static_cast<int64_t>(out.rows.size()) - valid;
  return out;
}

void write_finite_markers_tsv(const std::string& path, const FiniteMarkerResult& m,
                             const std::vector<std::string>& groups,
                             const std::vector<std::string>& features) {
  std::ofstream out(path);
  if (!out) fail("cannot write " + path);
  out << "group\tfeature\trank\tz\tlogfc\tpct_in\tpct_out\tmean_in\tmean_out\tpval\tpadj\tn_group\tn_rest\ttest_valid\tstatus\n";
  int last = -1; int64_t rank = 0;
  for (const auto& r : m.rows) {
    const auto& v = r.marker;
    if (v.group != last) { last = v.group; rank = 0; }
    out << groups[v.group] << '\t' << features[v.feature] << '\t' << ++rank << '\t'
        << format_double(v.z, 6) << '\t' << format_double(v.logfc, 6) << '\t'
        << format_double(v.pct_in, 4) << '\t' << format_double(v.pct_out, 4) << '\t'
        << format_double(v.mean_in, 6) << '\t' << format_double(v.mean_out, 6) << '\t'
        << format_double(v.pval, 6) << '\t' << format_double(v.padj, 6) << '\t'
        << r.n_group << '\t' << r.n_rest << '\t' << (r.valid ? "true" : "false") << '\t' << r.status << '\n';
  }
}

}  // namespace msa
