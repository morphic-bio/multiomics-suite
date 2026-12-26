#include "msa/markers.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <zlib.h>

#include "msa/common.hpp"
#include "msa/glm_seam.hpp"
#include "msa/normalize.hpp"

namespace msa {

double r_round3(double x) {
  const double scaled = x * 1000.0;
  const double below = std::floor(scaled), above = std::ceil(scaled);
  if (below == above) return below / 1000.0;
  const double lower = below / 1000.0, upper = above / 1000.0;
  const double to_lower = x - lower, to_upper = upper - x;
  if (to_lower < to_upper) return lower;
  if (to_upper < to_lower) return upper;
  return std::fmod(below, 2.0) == 0.0 ? lower : upper;
}

PeakMarkerResult peak_markers(const CsrMatrix& raw, const CsrMatrix& normalized,
                              const std::vector<int32_t>& groups, int n_groups,
                              const PeakMarkerOptions& opt) {
  raw.validate("peak marker counts");
  if (opt.test != "lr" && opt.test != "wilcoxon") fail("peak marker test must be lr or wilcoxon");
  if (!std::isfinite(opt.min_pct) || opt.min_pct < 0 || opt.min_pct > 1)
    fail("--atac-marker-min-pct must be between 0 and 1");
  if (opt.top < 0) fail("--marker-top must be nonnegative");
  if (opt.threads < 1 || n_groups < 0 || groups.size() != static_cast<size_t>(raw.n_rows))
    fail("peak markers: invalid groups or thread budget");
  for (float v : raw.data)
    if (!std::isfinite(v) || v < 0 || std::floor(v) != v || v >= 16777216.0f)
      fail("peak markers require exact nonnegative integer counts below 2^24");
  std::vector<int64_t> cells, size(n_groups, 0);
  std::vector<int32_t> labels;
  for (size_t i = 0; i < groups.size(); ++i) {
    if (groups[i] < -1 || groups[i] >= n_groups) fail("peak markers: group index out of range");
    if (groups[i] >= 0) { cells.push_back(i); labels.push_back(groups[i]); ++size[groups[i]]; }
  }
  const auto counts = select_rows(raw, cells);
  const auto depth = row_sums(counts);  // full assay, before any peak filtering
  const auto t = transpose(counts);
  const auto log_counts = transpose(shifted_log(counts, 1e4));
  MarkerResult wilcoxon;
  if (opt.test == "wilcoxon") {
    if (normalized.n_rows != raw.n_rows || normalized.n_cols != raw.n_cols)
      fail("peak markers: normalized layer shape differs from counts");
    MarkerOptions wo; wo.top = 0; wo.threads = opt.threads; wo.continuity_correct = opt.continuity_correct;
    wo.ties_below_largest = opt.ties_below_largest;
    wo.sum_other_groups = opt.seurat_fold_change;
    if (opt.seurat_fold_change) wo.fold_change = FoldChange::PeakMean;
    // The double-precision values of the cells that have a group, in the order of their rows.
    std::vector<double> values;
    if (opt.normalized_values) {
      if (static_cast<int64_t>(opt.normalized_values->size()) != normalized.nnz()) fail("peak markers: one normalized value per stored entry is needed");
      for (int64_t r : cells)
        values.insert(values.end(), opt.normalized_values->begin() + normalized.indptr[r], opt.normalized_values->begin() + normalized.indptr[r + 1]);
      wo.values = &values;
      wo.rank_single = opt.rank_single;
    }
    wilcoxon = wilcoxon_markers(select_rows(normalized, cells), labels, n_groups, wo);
    std::sort(wilcoxon.rows.begin(), wilcoxon.rows.end(), [](const MarkerRow& a, const MarkerRow& b) {
      return a.group != b.group ? a.group < b.group : a.feature < b.feature;
    });
  }
  PeakMarkerResult result;
  auto& rec = result.record;
  rec["test"] = opt.test;
  rec["method"] = opt.test == "lr" ? "RapidGLM binomial likelihood ratio, one group vs rest"
                  : opt.continuity_correct ? "Wilcoxon rank-sum, one group vs rest; continuity correction"
                                           : "Wilcoxon rank-sum, one group vs rest";
  rec["min_pct"] = opt.min_pct;
  rec["filter"] = opt.round_pct ? "raw count > 0 in at least min_pct of cells in either group, each fraction rounded to three "
                                  "decimals as R's round does before the comparison (Seurat's FindMarkers); pct_in and "
                                  "pct_out are the rounded fractions"
                                : "raw count > 0 in at least min_pct of cells in either group";
  rec["depth"] = opt.log1p_depth ? "natural log(1 + full-assay raw peak total before feature selection)"
                                 : "natural log(max(full-assay raw peak total before feature selection, 1))";
  rec["fold_change"] = "log2(mean(expm1(log1p(CP10K)_in)) + 1) - log2(mean(expm1(log1p(CP10K)_out)) + 1)";
  // The rules of the Wilcoxon tables (test = "wilcoxon"); recorded when one is set.
  const bool wilcoxon_rules = opt.test == "wilcoxon" &&
                              (opt.seurat_fold_change || opt.logfc_threshold > 0 || opt.max_pval > 0 || opt.min_cells_group > 0 ||
                               opt.ties_below_largest);
  const int64_t min_cells = std::max<int64_t>(2, opt.test == "wilcoxon" ? opt.min_cells_group : 0);
  if (wilcoxon_rules) {
    if (opt.seurat_fold_change)
      rec["fold_change"] = "log2(mean(x_in) + 1/10000) - log2(mean(x_out) + 1/10000) of the normalized values (the avg_log2FC "
                           "of Seurat's FindMarkers for a peak assay: Signac's fold change of a ChromatinAssay)";
    if (opt.normalized_values) rec["values_precision"] = "double";
    if (opt.normalized_values && opt.rank_single) rec["ranks"] = "of the double-precision values rounded to single precision";
    if (opt.ties_below_largest)
      rec["tie_term"] = "every run of equal values but that of the largest value among the compared cells, when that "
                        "value is above zero";
    Value& rv = rec["rows"];
    rv["logfc_threshold"] = opt.logfc_threshold;
    rv["max_pval"] = opt.max_pval > 0 ? Value(opt.max_pval) : Value("none");
    rv["min_cells_group"] = min_cells;
    rv["rule"] = "a peak is tested when it passes the detection filter and |logfc| is at least logfc_threshold; padj is "
                 "over the tested peaks; rows with a P value at or above max_pval are then left out of both tables; a "
                 "group is tested when it and its complement have min_cells_group cells";
  }
  rec["p_adjust"] = "Benjamini-Hochberg over tested peaks per group; invalid tests count as p=1";
  rec["threads"] = opt.threads;
  rec["blas_internal_threads"] = 1;
  rec["n_groups"] = n_groups;
  rec["n_features"] = raw.n_cols;
  rec["cells_excluded_missing_group"] = raw.n_rows - static_cast<int64_t>(cells.size());
  rec["minimum_cells_per_arm"] = 2;
  rec["rows_per_group"] = opt.top;
  rec["full_rows_per_group"] = 0;  // all tested peaks
  if (opt.test == "lr") {
    rec["model"] = "in_group ~ intercept + log_depth + raw peak count";
    rec["reduced_model"] = "in_group ~ intercept + log_depth; fitted once per group";
    rec["null_fit_diagnostics"] = "not exposed by differential_accessibility; invalid LR retained";
    rec["coefficient"] = "log odds per raw peak count; boundary estimates are diagnostics only";
    rec["separated_peaks"] = "count > 0 in one arm only: LR from the limiting likelihood (the reduced model on "
                             "cells with a zero count; 0 when those are one class), fit_status separation_limit, "
                             "valid, coefficient and SE missing, z signed by the arm; chi-square calibration not asserted";
  }
  int64_t tested = 0, untested = 0, invalid = 0, significant = 0, separation_limit = 0;
  std::map<std::string, int64_t> invalid_by_status;
  std::set<int32_t> significant_features;
  for (int g = 0; g < n_groups; ++g) {
    auto& gr = rec["per_group"][std::to_string(g)];
    const int64_t n1 = size[g], n2 = cells.size() - n1;
    gr["n_in"] = n1; gr["n_out"] = n2;
    std::vector<int64_t> features;
    std::vector<PeakMarkerRow> rows;
    if (n1 >= min_cells && n2 >= min_cells) {
      for (int64_t j = 0; j < raw.n_cols; ++j) {
        int64_t in = 0, out = 0;
        for (int64_t k = t.indptr[j]; k < t.indptr[j + 1]; ++k)
          if (t.data[k] > 0) (labels[t.indices[k]] == g ? in : out)++;
        double pin = static_cast<double>(in) / n1, pout = static_cast<double>(out) / n2;
        if (opt.round_pct) {
          pin = r_round3(pin);
          pout = r_round3(pout);
        }
        if (pin < opt.min_pct && pout < opt.min_pct) continue;
        double sum_in = 0, sum_out = 0, mean_in = 0, mean_out = 0;
        for (int64_t k = log_counts.indptr[j]; k < log_counts.indptr[j + 1]; ++k) {
          const double v = log_counts.data[k];
          if (labels[log_counts.indices[k]] == g) { sum_in += std::expm1(v); mean_in += v; }
          else { sum_out += std::expm1(v); mean_out += v; }
        }
        PeakMarkerRow row;
        row.marker = {g, static_cast<int32_t>(j), 0,
                      std::log2(sum_in / n1 + 1) - std::log2(sum_out / n2 + 1),
                      pin, pout, mean_in / n1, mean_out / n2, 1, 1};
        if (opt.test == "wilcoxon") {
          const auto& w = wilcoxon.rows[g * raw.n_cols + j];
          row.marker.z = w.z; row.marker.pval = w.pval;
          row.statistic = w.z; row.status = "ok";
          if (opt.seurat_fold_change) row.marker.logfc = w.logfc;
          if (opt.logfc_threshold > 0 && !(std::fabs(row.marker.logfc) >= opt.logfc_threshold)) continue;
        }
        features.push_back(j); rows.push_back(std::move(row));
      }
    }
    int64_t limit = 0;  // tested through the limiting likelihood
    std::map<std::string, int64_t> bad_status;
    if (opt.test == "lr" && !features.empty()) {
      std::vector<double> group(labels.size());
      for (size_t i = 0; i < labels.size(); ++i) group[i] = labels[i] == g;
      const auto tests = glm::da_lr(select_cols(counts, features), depth, group, opt.threads, opt.log1p_depth);
      for (size_t i = 0; i < rows.size(); ++i) {
        auto& r = rows[i]; const auto& t = tests[i];
        r.coefficient = t.coefficient; r.standard_error = t.standard_error;
        r.statistic = t.statistic; r.valid = t.valid; r.status = t.status;
        r.marker.pval = t.pval; r.marker.padj = t.padj;
        r.marker.z = std::copysign(std::sqrt(std::max(0.0, t.statistic)), t.limit ? t.limit : t.coefficient);
        if (!t.valid) { r.marker.z = std::numeric_limits<double>::quiet_NaN(); ++bad_status[t.status]; }
        limit += t.limit != 0;
      }
    }
    std::stable_sort(rows.begin(), rows.end(), [](const PeakMarkerRow& a, const PeakMarkerRow& b) {
      const double pa = std::isfinite(a.marker.pval) ? a.marker.pval : 1.0;
      const double pb = std::isfinite(b.marker.pval) ? b.marker.pval : 1.0;
      return pa != pb ? pa < pb : a.marker.feature < b.marker.feature;
    });
    if (opt.test == "wilcoxon") {
      double q = 1;
      for (size_t i = rows.size(); i > 0; --i) {
        q = std::min(q, rows[i - 1].marker.pval * rows.size() / i);
        rows[i - 1].marker.padj = q;
      }
    }
    int64_t bad = 0, sig = 0;
    for (const auto& r : rows) {
      bad += !r.valid;
      if (r.valid && r.marker.padj < 0.05) { ++sig; significant_features.insert(r.marker.feature); }
    }
    const size_t n_tested = rows.size();
    if (opt.test == "wilcoxon" && opt.max_pval > 0) {
      // FindAllMarkers' return.thresh: rows with a P value at or above the limit are not returned.
      rows.erase(std::remove_if(rows.begin(), rows.end(),
                                [&](const PeakMarkerRow& r) { return !(r.marker.pval < opt.max_pval); }),
                 rows.end());
      gr["listed"] = static_cast<int64_t>(rows.size());
    }
    gr["status"] = n1 < min_cells || n2 < min_cells ? "insufficient_cells" : "tested";
    gr["tested"] = static_cast<int64_t>(n_tested);
    gr["untested"] = raw.n_cols - static_cast<int64_t>(n_tested);
    gr["invalid"] = bad; gr["significant_bh_0_05"] = sig;
    if (opt.test == "lr") {
      gr["separation_limit"] = limit; separation_limit += limit;
      gr["invalid_by_status"] = Value::dict();
      for (const auto& kv : bad_status) { gr["invalid_by_status"][kv.first] = kv.second; invalid_by_status[kv.first] += kv.second; }
    }
    tested += n_tested; untested += raw.n_cols - n_tested; invalid += bad; significant += sig;
    result.rows.insert(result.rows.end(), rows.begin(), rows.end());
  }
  rec["tested"] = tested; rec["untested"] = untested; rec["invalid"] = invalid;
  if (opt.test == "lr") {
    rec["separation_limit"] = separation_limit;
    rec["invalid_by_status"] = Value::dict();
    for (const auto& kv : invalid_by_status) rec["invalid_by_status"][kv.first] = kv.second;
  }
  rec["significant_peak_group_tests_bh_0_05"] = significant;
  rec["significant_peaks_bh_0_05"] = static_cast<int64_t>(significant_features.size());
  return result;
}

void write_peak_markers_tsv(const std::string& path, const PeakMarkerResult& result,
                            const std::vector<std::string>& groups,
                            const std::vector<std::string>& features, int64_t top) {
  const bool compressed = ends_with(path, ".gz");
  gzFile gz = compressed ? gzopen(path.c_str(), "wb") : nullptr;
  std::ofstream out;
  if (!compressed) out.open(path);
  if ((compressed && !gz) || (!compressed && !out)) fail("cannot write " + path);
  auto write = [&](const std::string& text) {
    if (compressed) {
      if (gzwrite(gz, text.data(), static_cast<unsigned>(text.size())) != static_cast<int>(text.size())) {
        gzclose(gz); fail("cannot write " + path);
      }
    } else out << text;
  };
  write("group\tfeature\trank\tz\tlogfc\tpct_in\tpct_out\tmean_in\tmean_out\tpval\tpadj\tcoefficient\tstandard_error\tstatistic\ttest_valid\tfit_status\n");
  int32_t last = -1; int64_t rank = 0;
  for (const auto& row : result.rows) {
    const auto& r = row.marker;
    if (r.group != last) { last = r.group; rank = 0; }
    if (++rank > top && top > 0) continue;
    std::ostringstream line;
    line << std::setprecision(17) << groups.at(r.group) << '\t' << features.at(r.feature) << '\t' << rank;
    for (double v : {r.z, r.logfc, r.pct_in, r.pct_out, r.mean_in, r.mean_out, r.pval, r.padj,
                     row.coefficient, row.standard_error, row.statistic}) {
      line << '\t'; if (std::isfinite(v)) line << v; else line << "NA";
    }
    line << '\t' << (row.valid ? "true" : "false") << '\t' << row.status << '\n';
    write(line.str());
  }
  if (compressed) { if (gzclose(gz) != Z_OK) fail("cannot close " + path); }
  else { out.close(); if (!out) fail("cannot close " + path); }
}
}  // namespace msa
