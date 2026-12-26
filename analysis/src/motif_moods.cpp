// Motif scoring by the rules of MOODS 1.9.4.1 (--motif-scoring moods), the scanner behind motifmatchr.
// The threshold and boundary rules follow MOODS, Copyright (C) 2007-2015 Pasi Rastas, Janne H. Korhonen,
// Petri Martinmäki, used under the Biopython License. See licenses/MOODS-Biopython.txt.
#include "msa/motif_moods.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace msa {
namespace {
constexpr double kPrecision = 2000.0;

int base_code(char c) {
  switch (c) {
    case 'A':
    case 'a':
      return 0;
    case 'C':
    case 'c':
      return 1;
    case 'G':
    case 'g':
      return 2;
    case 'T':
    case 't':
      return 3;
    default:
      return -1;
  }
}
}  // namespace

MoodsProfile moods_profile(const Motif& motif, const std::array<double, 4>& bg, double pseudocount, double pvalue) {
  MoodsProfile out;
  const long n = static_cast<long>(motif.counts.size());
  out.score.resize(n);
  std::vector<std::array<long, 4>> scaled(n);
  double best_total = 0, worst_total = 0, smallest_gap = std::numeric_limits<double>::infinity();
  long best_scaled = 0, lowest_scaled = std::numeric_limits<long>::max();
  for (long i = 0; i < n; ++i) {
    const auto& row = motif.counts[i];
    const double total = row[0] + row[1] + row[2] + row[3];
    double best = -std::numeric_limits<double>::infinity(), second = best, worst = std::numeric_limits<double>::infinity();
    long high = std::numeric_limits<long>::min(), low = std::numeric_limits<long>::max();
    for (int b = 0; b < 4; ++b) {
      const double v = std::log2((row[b] + pseudocount * bg[b]) / (total + pseudocount) / bg[b]);
      out.score[i][b] = v;
      scaled[i][b] = static_cast<long>(kPrecision * v + (v > 0.0 ? 0.5 : -0.5));
      high = std::max(high, scaled[i][b]);
      low = std::min(low, scaled[i][b]);
      worst = std::min(worst, v);
      if (v > best) {
        second = best;
        best = v;
      } else if (v < best && v > second) {
        second = v;
      }
    }
    best_total += best;
    worst_total += worst;
    smallest_gap = std::min(smallest_gap, best - second);
    best_scaled += high;
    lowest_scaled = std::min(lowest_scaled, low);
  }

  const long range = best_scaled - n * lowest_scaled;
  std::vector<double> now(range + 1, 0.0), next(range + 1, 0.0);
  long lo = range, hi = 0;
  for (int b = 0; b < 4; ++b) {
    const long slot = scaled[0][b] - lowest_scaled;
    now[slot] += bg[b];
    lo = std::min(lo, slot);
    hi = std::max(hi, slot);
  }
  for (long i = 1; i < n; ++i) {
    long next_lo = range, next_hi = 0;
    for (int b = 0; b < 4; ++b) {
      const long shift = scaled[i][b] - lowest_scaled, first = shift + lo, last = std::min(range, shift + hi);
      for (long r = first; r <= last; ++r) next[r] += bg[b] * now[r - shift];
      next_lo = std::min(next_lo, first);
      next_hi = std::max(next_hi, last);
    }
    std::fill(now.begin() + lo, now.begin() + hi + 1, 0.0);
    now.swap(next);
    lo = next_lo;
    hi = next_hi;
  }

  double tail = now[range];
  out.minimum_tail = tail;
  if (tail > pvalue) {
    out.unattainable = true;
    out.threshold = best_total - smallest_gap / 2;
    out.threshold_tail = tail;
    return out;
  }
  for (long r = range - 1; r >= 0; --r) {
    const double wider = tail + now[r];
    if (wider > pvalue) {
      out.threshold = static_cast<double>(r + n * lowest_scaled + 1) / kPrecision;
      out.threshold_tail = tail;
      return out;
    }
    tail = wider;
  }
  out.threshold = worst_total - 1.0;
  out.threshold_tail = tail;
  return out;
}

void moods_scan_strand(const std::vector<std::array<double, 4>>& score, double threshold,
                       const std::vector<std::string>& seqs, const std::vector<std::vector<uint64_t>>& index, int k,
                       const std::array<double, 4>& bg, std::vector<uint8_t>& hit) {
  const int length = static_cast<int>(score.size());
  const auto check = [&](size_t i, int64_t pos) {
    const auto& s = seqs[i];
    if (hit[i] || pos < 0 || pos + length > static_cast<int64_t>(s.size())) return;
    double total = 0;
    for (int j = 0; j < length; ++j) {
      const int b = base_code(s[pos + j]);
      if (b < 0) return;
      total += score[j][b];
    }
    if (total >= threshold) hit[i] = 1;
  };
  if (length < k) {
    for (size_t i = 0; i < seqs.size(); ++i)
      for (size_t pos = 0; pos + length < seqs[i].size() && !hit[i]; ++pos)
        if (base_code(seqs[i][pos + length]) >= 0) check(i, static_cast<int64_t>(pos));
    return;
  }
  // The k columns with the largest gap between their best and expected score filter the sites.
  std::vector<double> gain(length), best(length);
  for (int j = 0; j < length; ++j) {
    best[j] = *std::max_element(score[j].begin(), score[j].end());
    gain[j] = best[j];
    for (int b = 0; b < 4; ++b) gain[j] -= bg[b] * score[j][b];
  }
  int offset = 0;
  double top = -std::numeric_limits<double>::infinity();
  for (int start = 0; start <= length - k; ++start) {
    double v = 0;
    for (int j = start; j < start + k; ++j) v += gain[j];
    if (v > top) {
      top = v;
      offset = start;
    }
  }
  double rest = 0;
  for (int j = 0; j < length; ++j)
    if (j < offset || j >= offset + k) rest += best[j];
  const int words = 1 << (2 * k);
  for (int word = 0; word < words; ++word) {
    double v = rest;
    for (int t = 0; t < k; ++t) v += score[offset + t][(word >> (2 * (k - 1 - t))) & 3];
    if (v >= threshold - 1e-9)  // the filter allows for rounding; check() applies the exact comparison
      for (uint64_t packed : index[word]) check(packed >> 32, static_cast<int64_t>(static_cast<uint32_t>(packed)) - offset);
  }
}
}  // namespace msa
