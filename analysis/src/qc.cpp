#include "msa/qc.hpp"

#include <algorithm>
#include <cmath>
#include <map>

#include "msa/common.hpp"

namespace msa {
namespace {
double median(std::vector<double> x) {
  const size_t mid = x.size() / 2;
  std::nth_element(x.begin(), x.begin() + mid, x.end());
  const double hi = x[mid];
  return x.size() % 2 ? hi : (hi + *std::max_element(x.begin(), x.begin() + mid)) / 2;
}
}  // namespace

MitoFilterResult mitochondrial_filter(const std::vector<double>& percent,
                                      const std::vector<std::string>& samples, double fixed_cutoff) {
  if (percent.size() != samples.size()) fail("mitochondrial filter: sample labels are not aligned");
  if (!std::isfinite(fixed_cutoff) || (fixed_cutoff != -1 && (fixed_cutoff < 0 || fixed_cutoff > 100)))
    fail("mitochondrial filter: fixed cutoff must be between 0 and 100");
  std::map<std::string, std::vector<size_t>> groups;
  for (size_t i = 0; i < percent.size(); ++i) {
    if (!std::isfinite(percent[i]) || percent[i] < 0 || percent[i] > 100)
      fail("mitochondrial filter: percentages must be finite and between 0 and 100");
    if (samples[i].empty()) fail("mitochondrial filter: missing sample label");
    groups[samples[i]].push_back(i);
  }
  MitoFilterResult out;
  out.remove.assign(percent.size(), false);
  out.record["method"] = fixed_cutoff < 0 ? "median-plus-3mad" : "fixed";
  out.record["mad_scale"] = 1.4826;
  out.record["mad_multiplier"] = 3;
  out.record["population"] = "all input cells per sample, before any QC removal";
  out.record["comparison"] = "strictly greater than threshold";
  int64_t total = 0;
  for (const auto& kv : groups) {
    std::vector<double> x;
    for (auto i : kv.second) x.push_back(percent[i]);
    const double med = median(x);
    for (auto& v : x) v = std::abs(v - med);
    const double raw_mad = median(x), mad = 1.4826 * raw_mad;
    const double threshold = fixed_cutoff < 0 ? med + 3 * mad : fixed_cutoff;
    int64_t removed = 0;
    for (auto i : kv.second) {
      out.remove[i] = percent[i] > threshold;
      removed += out.remove[i];
    }
    auto& r = out.record["per_sample"][kv.first];
    r["n_cells"] = static_cast<int64_t>(x.size());
    r["median"] = med;
    r["mad_raw"] = raw_mad;
    r["mad"] = mad;
    r["threshold"] = threshold;
    r["n_above_threshold"] = removed;
    total += removed;
  }
  out.record["n_above_threshold"] = total;
  return out;
}
}  // namespace msa
