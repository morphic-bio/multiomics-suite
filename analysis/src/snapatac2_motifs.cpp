// tl.motif_enrichment of SnapATAC2 2.8.0 and its motif scanner. See msa/snapatac2_motifs.hpp.
//
// Written from the public source of SnapATAC2 2.8.0 (MIT; Copyright (c) 2022-2024 Kai Zhang):
// snapatac2-core/src/motif.rs (parse_meme, DNAMotif::to_scanner, add_pseudocount,
// optimal_scores_suffix, look_ahead_search, ScoreCDF::new, ScoreCDF::prob_inverse, MotifSites),
// snapatac2-python/src/motif.rs (exist, exists, rev_compl) and snapatac2/tools/_motif.py
// (motif_enrichment). The hypergeometric distribution function is computed here from the ratio
// of successive probabilities; scipy's routine was used through its interface only. Every
// expression of the scanner is evaluated in the order of the Rust source; this file is compiled
// without fused multiply-add.
#include "msa/snapatac2_motifs.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>

#include <omp.h>

#include "msa/common.hpp"
#include "msa/snapatac2_markers.hpp"

namespace msa {
namespace snapatac2 {

namespace {

std::string trim(const std::string& s) {
  size_t a = 0, b = s.size();
  while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
  while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
  return s.substr(a, b - a);
}

inline int base_index(char c) {
  switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    case 'N': case 'n': return 4;
    default: return -1;
  }
}

}  // namespace

std::vector<DnaMotif> read_meme(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  if (!f) fail("cannot open " + path);
  std::stringstream buffer;
  buffer << f.rdbuf();
  const std::string content = buffer.str();
  std::vector<DnaMotif> out;
  // content.split("MOTIF").skip(1): the first line of a piece is the identifier
  size_t at = content.find("MOTIF");
  while (at != std::string::npos) {
    const size_t next = content.find("MOTIF", at + 5);
    std::istringstream piece(content.substr(at + 5, next == std::string::npos ? std::string::npos : next - at - 5));
    DnaMotif m;
    std::string line;
    std::getline(piece, line);
    m.id = trim(line);
    bool found = false;
    while (std::getline(piece, line))
      if (line.rfind("letter-probability matrix", 0) == 0) {
        found = true;
        break;
      }
    if (!found) fail("MEME file: a motif without a letter-probability matrix: " + m.id);
    // the width: the text after the last "w=" up to "nsites="
    const size_t w = line.rfind("w=");
    if (w == std::string::npos) fail("MEME file: no width for motif " + m.id);
    std::string width = line.substr(w + 2);
    const size_t ns = width.find("nsites=");
    if (ns != std::string::npos) width = width.substr(0, ns);
    const int64_t n = std::stoll(trim(width));
    for (int64_t i = 0; i < n; ++i) {
      if (!std::getline(piece, line)) fail("MEME file: motif " + m.id + " has fewer rows than its width");
      std::istringstream row(line);
      std::array<double, 4> p{};
      std::string tok;
      for (int k = 0; k < 4; ++k) {
        if (!(row >> tok)) fail("MEME file: a row of motif " + m.id + " has fewer than four values");
        p[k] = std::strtod(tok.c_str(), nullptr);
      }
      if (row >> tok) fail("MEME file: a row of motif " + m.id + " has more than four values");
      m.probability.push_back(p);
    }
    out.push_back(std::move(m));
    at = next;
  }
  return out;
}

DnaMotif motif_from_counts(const std::string& id, const std::vector<std::array<double, 4>>& counts) {
  DnaMotif m;
  m.id = id;
  for (const auto& row : counts) {
    const double s = ((row[0] + row[1]) + row[2]) + row[3];  // numpy's sum of four values
    std::array<double, 4> p{};
    for (int k = 0; k < 4; ++k) {
      char buf[64];
      std::snprintf(buf, sizeof(buf), "%.6f", row[k] / s);
      p[k] = std::strtod(buf, nullptr);
    }
    m.probability.push_back(p);
  }
  return m;
}

MotifScanner::MotifScanner(const DnaMotif& motif, const std::array<double, 4>& bg) {
  if (motif.probability.empty()) fail("motif scanner: empty motif " + motif.id);
  // add_pseudocount(0.0001)
  std::vector<std::array<double, 4>> prob = motif.probability;
  for (auto& ps : prob) {
    for (double& p : ps)
      if (p == 0.0) p = 0.0001;
    double s = 0.0;
    for (double p : ps) s += p;
    if (s != 1.0)
      for (double& p : ps) p /= s;
  }
  const size_t n = prob.size();
  score_.resize(n);
  for (size_t i = 0; i < n; ++i)
    for (int k = 0; k < 4; ++k) score_[i][k] = std::log(prob[i][k] / bg[k]);
  // optimal_scores_suffix: the base of the largest probability at each position (the last of
  // equal ones), its score added up; then the total minus the running sum
  {
    remaining_best_.resize(n);
    double state = 0.0;
    for (size_t i = 0; i < n; ++i) {
      int best = 0;
      for (int k = 1; k < 4; ++k)
        if (!(prob[i][k] < prob[i][best])) best = k;
      state = state + std::log(prob[i][best] / bg[best]);
      remaining_best_[i] = state;
    }
    const double max = remaining_best_[n - 1];
    for (double& x : remaining_best_) x = max - x;
  }
  // ScoreCDF::new
  const double precision = 1e-5;
  std::vector<double> accum(1, 1.0);
  double lowest_sc = 0.0, step_sc = 0.0;
  auto get_sc = [&](size_t i) { return (static_cast<double>(i) + 0.5) * step_sc + lowest_sc; };
  for (size_t pos = 0; pos < n; ++pos) {
    const std::array<double, 4>& norm = score_[pos];
    double min_prob = norm[0], max_prob = norm[0];
    for (int k = 1; k < 4; ++k) {
      min_prob = std::min(min_prob, norm[k]);
      max_prob = std::max(max_prob, norm[k]);
    }
    size_t first = 0, last = accum.size() - 1;
    while (first < accum.size() && accum[first] == 0.0) ++first;
    while (last > 0 && accum[last] == 0.0) --last;
    const double lowest = get_sc(first) + min_prob;
    const double highest = get_sc(last) + max_prob;
    if (lowest < highest) {
      const size_t num_bins = static_cast<size_t>(std::min(std::ceil((highest - lowest) / precision), 200000.0));
      const double step = (highest - lowest) / static_cast<double>(num_bins);
      std::vector<double> next(num_bins, 0.0);
      for (size_t i = 0; i < accum.size(); ++i) {
        const double v = accum[i];
        if (v == 0.0) continue;
        const double sc = get_sc(i);
        for (int k = 0; k < 4; ++k) {
          const double where = std::floor((sc + norm[k] - lowest) / step);
          size_t idx = where > 0.0 ? static_cast<size_t>(where) : 0;  // a cast of a negative value is 0 in Rust
          if (idx > num_bins - 1) idx = num_bins - 1;
          next[idx] += v * bg[k];
        }
      }
      accum.swap(next);
      lowest_sc = lowest;
      step_sc = step;
    }
  }
  // the cumulative sums with their scores; of every run of equal sums the first and the last
  {
    double state = 0.0;
    size_t i = 0;
    const size_t m = accum.size();
    std::vector<double> cum(m);
    for (size_t j = 0; j < m; ++j) {
      state += accum[j];
      cum[j] = state;
    }
    while (i < m) {
      size_t j = i;
      while (j + 1 < m && cum[j + 1] == cum[i]) ++j;
      cdf_.emplace_back(get_sc(i), cum[i]);
      if (j > i) cdf_.emplace_back(get_sc(j), cum[j]);
      i = j + 1;
    }
  }
}

double MotifScanner::threshold(double pvalue) const {
  const double p = 1.0 - pvalue;
  if (p > 1.0 || p < 0.0) fail("motif scanner: the P value must be between 0 and 1");
  const size_t n = cdf_.size();
  // the first entry whose cumulative probability is not below p
  size_t i = 0;
  {
    size_t lo = 0, hi = n;
    while (lo < hi) {
      const size_t mid = lo + (hi - lo) / 2;
      if (cdf_[mid].second < p)
        lo = mid + 1;
      else
        hi = mid;
    }
    i = lo;
  }
  if (i >= n) fail("motif scanner: the score distribution does not reach 1 - P");
  if (i == 0) {
    if (p == cdf_[0].second) return cdf_[0].first;
    fail("motif scanner: 1 - P is below the score distribution");
  }
  const double ix_a = cdf_[i - 1].first, p_a = cdf_[i - 1].second;
  const double ix_b = cdf_[i].first, p_b = cdf_[i].second;
  const double w1 = (p_b - p) / (p_b - p_a);
  const double w2 = (p - p_a) / (p_b - p_a);
  return w1 * ix_a + w2 * ix_b;
}

std::vector<std::pair<size_t, double>> MotifScanner::find(const std::string& seq, double thres) const {
  std::vector<std::pair<size_t, double>> out;
  const size_t n = score_.size();
  for (size_t start = 0; start + n < seq.size() + 1; ++start) {
    double cur_match = 0.0;
    for (size_t pos = 0;; ++pos) {
      const int b = base_index(seq[start + pos]);
      if (b < 0) fail(std::string("motif scanner: invalid nucleotide: ") + seq[start + pos]);
      cur_match += b == 4 ? 0.0 : score_[pos][b];
      const double cur_best = cur_match + remaining_best_[pos];
      if (cur_best < thres) break;
      if (pos >= n - 1) {
        out.emplace_back(start, cur_best);
        break;
      }
    }
  }
  return out;
}

bool MotifScanner::any_site(const char* seq, size_t length, double thres) const {
  const size_t n = score_.size();
  for (size_t start = 0; start + n < length + 1; ++start) {
    double cur_match = 0.0;
    for (size_t pos = 0;; ++pos) {
      const int b = base_index(seq[start + pos]);
      cur_match += b == 4 ? 0.0 : score_[pos][b];
      const double cur_best = cur_match + remaining_best_[pos];
      if (cur_best < thres) break;
      if (pos >= n - 1) return true;
    }
  }
  return false;
}

bool MotifScanner::exists(const std::string& seq, double thres, bool rc) const {
  for (char c : seq)
    if (base_index(c) < 0) fail(std::string("motif scanner: invalid nucleotide: ") + c);
  if (any_site(seq.data(), seq.size(), thres)) return true;
  if (!rc) return false;
  std::string r(seq.rbegin(), seq.rend());
  for (char& c : r) {
    switch (c) {
      case 'A': case 'a': c = 'T'; break;
      case 'C': case 'c': c = 'G'; break;
      case 'G': case 'g': c = 'C'; break;
      case 'T': case 't': c = 'A'; break;
      default: break;
    }
  }
  return any_site(r.data(), r.size(), thres);
}

double hypergeom_cdf(int64_t k, int64_t M, int64_t n, int64_t N) {
  if (M < 0 || n < 0 || N < 0 || n > M || N > M) return std::numeric_limits<double>::quiet_NaN();
  const int64_t lo = std::max<int64_t>(0, N + n - M), hi = std::min(n, N);
  if (k < lo) return 0.0;
  if (k >= hi) return 1.0;
  // probabilities relative to the one at the mode, outward on both sides
  int64_t mode = static_cast<int64_t>(std::floor(static_cast<double>(N + 1) * static_cast<double>(n + 1) / static_cast<double>(M + 2)));
  mode = std::min(std::max(mode, lo), hi);
  std::vector<double> w(static_cast<size_t>(hi - lo + 1), 0.0);
  w[mode - lo] = 1.0;
  for (int64_t j = mode; j < hi; ++j) {  // P(j + 1) / P(j)
    const double ratio = (static_cast<double>(n - j) * static_cast<double>(N - j)) /
                         (static_cast<double>(j + 1) * static_cast<double>(M - n - N + j + 1));
    w[j + 1 - lo] = w[j - lo] * ratio;
    if (w[j + 1 - lo] == 0.0) break;
  }
  for (int64_t j = mode; j > lo; --j) {  // P(j - 1) / P(j)
    const double ratio = (static_cast<double>(j) * static_cast<double>(M - n - N + j)) /
                         (static_cast<double>(n - j + 1) * static_cast<double>(N - j + 1));
    w[j - 1 - lo] = w[j - lo] * ratio;
    if (w[j - 1 - lo] == 0.0) break;
  }
  // the two tails, each added from its far end
  double lower = 0.0, upper = 0.0;
  for (int64_t j = lo; j <= k; ++j) lower += w[j - lo];
  for (int64_t j = hi; j > k; --j) upper += w[j - lo];
  const double total = lower + upper;
  return lower <= upper ? lower / total : 1.0 - upper / total;
}

MotifEnrichment motif_enrichment(const std::vector<DnaMotif>& motifs, const std::vector<std::string>& sequences,
                                 const std::vector<std::pair<std::string, std::vector<int64_t>>>& groups,
                                 const MotifEnrichmentOptions& options) {
  const int64_t S = static_cast<int64_t>(sequences.size());
  const int64_t Mn = static_cast<int64_t>(motifs.size());
  for (const std::string& s : sequences)
    for (char c : s)
      if (base_index(c) < 0) fail(std::string("motif_enrichment: invalid nucleotide: ") + c);
  for (const auto& g : groups)
    for (int64_t i : g.second)
      if (i < 0 || i >= S) fail("motif_enrichment: region index out of range");
  MotifEnrichment r;
  r.n_background = S;
  r.bound_background.assign(Mn, 0);
  r.threshold.assign(Mn, 0.0);
  r.bound_bits.assign(Mn, std::vector<uint8_t>());
  r.groups.resize(groups.size());
  for (size_t g = 0; g < groups.size(); ++g) {
    r.groups[g].group = groups[g].first;
    r.groups[g].n_regions = static_cast<int64_t>(groups[g].second.size());
    r.groups[g].bound.assign(Mn, 0);
    r.groups[g].log2_fold_change.assign(Mn, 0.0);
    r.groups[g].p_value.assign(Mn, 0.0);
  }
  std::vector<MotifScanner> scanners;
  scanners.reserve(Mn);
  for (const DnaMotif& m : motifs) scanners.emplace_back(m);
  for (int64_t m = 0; m < Mn; ++m) r.threshold[m] = scanners[m].threshold(options.pvalue);
#pragma omp parallel for schedule(dynamic, 1) num_threads(std::max(1, options.threads))
  for (int64_t m = 0; m < Mn; ++m) {
    std::vector<uint8_t> bound(S, 0);
    int64_t total = 0;
    for (int64_t s = 0; s < S; ++s) {
      bound[s] = scanners[m].exists(sequences[s], r.threshold[m], true);
      total += bound[s];
    }
    r.bound_background[m] = total;
    std::vector<uint8_t>& bits = r.bound_bits[m];
    bits.assign(static_cast<size_t>((S + 7) / 8), 0);
    for (int64_t s = 0; s < S; ++s)
      if (bound[s]) bits[s / 8] |= static_cast<uint8_t>(0x80u >> (s % 8));
    for (size_t g = 0; g < groups.size(); ++g) {
      int64_t fg = 0;
      for (int64_t i : groups[g].second) fg += bound[i];
      const int64_t total_fg = r.groups[g].n_regions;
      double log_fc;
      if (fg == 0)
        log_fc = total == 0 ? 0.0 : -std::numeric_limits<double>::infinity();
      else
        log_fc = total > 0 ? std::log2((static_cast<double>(fg) / static_cast<double>(total_fg)) /
                                       (static_cast<double>(total) / static_cast<double>(S)))
                           : std::numeric_limits<double>::infinity();
      const double cdf = hypergeom_cdf(fg, S, total, total_fg);
      r.groups[g].bound[m] = fg;
      r.groups[g].log2_fold_change[m] = log_fc;
      r.groups[g].p_value[m] = log_fc >= 0 ? 1 - cdf : cdf;
    }
  }
  for (MotifEnrichmentGroup& g : r.groups) g.adjusted_p_value = p_adjust_bh(g.p_value);
  return r;
}

}  // namespace snapatac2
}  // namespace msa
