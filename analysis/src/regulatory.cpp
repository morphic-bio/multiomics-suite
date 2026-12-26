// Statistical procedures follow chromVAR (MIT, Stanford University, 2017).
// See THIRD_PARTY_LICENSES.md and licenses/chromVAR-Seurat-MIT.txt.
#include "msa/regulatory.hpp"
#include "msa/motif_moods.hpp"
#include "msa/short_motifs.hpp"

#include <htslib/faidx.h>

#include "msa/numerics.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>

#include "msa/common.hpp"
#include "msa/textio.hpp"

namespace msa {
namespace {
constexpr double na = std::numeric_limits<double>::quiet_NaN();
int base(char c) {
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
void bh(std::vector<double>& p) {
  std::vector<size_t> order(p.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return p[a] < p[b]; });
  double prev = 1;
  for (size_t k = p.size(); k > 0; --k) {
    size_t j = order[k - 1];
    prev = std::min(prev, p[j] * p.size() / k);
    p[j] = prev;
  }
}
struct Pwm {
  std::vector<std::array<int, 4>> score;
  int threshold, max_score;
  double threshold_tail = 0, minimum_tail = 0;
};
Pwm pwm(const Motif& m, const std::array<double, 4>& bg, const MotifScanOptions& o) {
  Pwm p;
  std::vector<double> prob{1};
  int low = 0;
  for (const auto& row : m.counts) {
    double total = std::accumulate(row.begin(), row.end(), 0.0);
    std::array<int, 4> s;
    for (int b = 0; b < 4; ++b)
      s[b] = static_cast<int>(std::floor(
          o.precision * std::log((row[b] + o.pseudocount * bg[b]) / (total + o.pseudocount) / bg[b])));
    p.score.push_back(s);
    int mn = *std::min_element(s.begin(), s.end()), mx = *std::max_element(s.begin(), s.end());
    std::vector<double> next(prob.size() + mx - mn, 0);
    for (size_t j = 0; j < prob.size(); ++j)
      for (int b = 0; b < 4; ++b) next[j + s[b] - mn] += prob[j] * bg[b];
    low += mn;
    prob.swap(next);
  }
  double tail = 0;
  p.max_score = low + static_cast<int>(prob.size()) - 1;
  p.minimum_tail = prob.back();
  p.threshold = low + static_cast<int>(prob.size());
  for (int j = static_cast<int>(prob.size()) - 1; j >= 0; --j) {
    tail += prob[j];
    if (tail >= o.pvalue) break;
    p.threshold = low + j;
    p.threshold_tail = tail;
  }
  if ((o.allow_max_score || o.short_policy == "max-score") && p.threshold > p.max_score) {
    p.threshold = p.max_score;
    p.threshold_tail = p.minimum_tail;
  }
  return p;
}
// b is one sparse row unpacked over the columns; its absent entries add exact zeros to the same ordered sum.
double correlation(const CsrMatrix& a, int i, const std::vector<float>& b, double ma, double mb, double sa,
                   double sb) {
  double cross = 0;
  for (int64_t x = a.indptr[i]; x < a.indptr[i + 1]; ++x) cross += double(a.data[x]) * b[a.indices[x]];
  return (cross - a.n_cols * ma * mb) / (sa * sb);
}
}  // namespace
std::vector<Motif> read_jaspar(const std::string& path) {
  LineReader f(path);
  std::string line;
  std::vector<Motif> out;
  std::set<std::string> ids;
  int rows = 0;
  while (f.next(line)) {
    if (line.empty()) continue;
    if (line[0] == '>') {
      if (!out.empty() && rows != 4) fail("incomplete JASPAR motif");
      std::istringstream in(line.substr(1));
      Motif m;
      in >> m.id >> m.name;
      if (m.id.empty() || m.name.empty() || !ids.insert(m.id).second)
        fail("invalid or duplicate JASPAR motif");
      out.push_back(m);
      rows = 0;
    } else {
      if (out.empty() || rows >= 4 || base(line[0]) != rows) fail("JASPAR rows must be A,C,G,T");
      for (char& c : line)
        if (c == '[' || c == ']') c = ' ';
      std::istringstream in(line.substr(1));
      std::vector<double> v;
      double x;
      while (in >> x) {
        if (!std::isfinite(x) || x < 0) fail("invalid motif count");
        v.push_back(x);
      }
      if (v.empty() || (rows && v.size() != out.back().counts.size())) fail("unequal motif row lengths");
      if (!rows) out.back().counts.resize(v.size());
      for (size_t j = 0; j < v.size(); ++j) out.back().counts[j][rows] = v[j];
      ++rows;
    }
  }
  if (out.empty() || rows != 4) fail("empty/incomplete JASPAR file");
  return out;
}
std::vector<std::string> peak_sequences(const std::string& fasta, const std::vector<Interval>& peaks,
                                        const ChromSizes& chroms) {
  std::unique_ptr<faidx_t, decltype(&fai_destroy)> f(fai_load3(fasta.c_str(), nullptr, nullptr, 0),
                                                     fai_destroy);
  if (!f) fail("cannot load indexed FASTA: " + fasta);
  std::vector<std::string> seqs;
  seqs.reserve(peaks.size());
  for (const auto& p : peaks) {
    if (p.chrom < 0 || p.chrom >= chroms.size() || p.start < 0 || p.end <= p.start ||
        p.end > chroms.lengths[p.chrom])
      fail("invalid peak coordinates: " + p.name);
    hts_pos_t n = 0;
    char* s = faidx_fetch_seq64(f.get(), chroms.names[p.chrom].c_str(), p.start, p.end - 1, &n);
    if (!s || n != p.end - p.start) {
      free(s);
      fail("incomplete FASTA sequence: " + p.name);
    }
    seqs.emplace_back(s, n);
    free(s);
  }
  return seqs;
}
MotifMatches scan_motifs(const std::vector<std::string>& seqs, const std::vector<Motif>& motifs,
                         const MotifScanOptions& o) {
  if (!(o.pvalue > 0 && o.pvalue < 1) || !(o.pseudocount > 0) || !std::isfinite(o.pseudocount) ||
      o.precision < 10 || o.precision > 10000 || o.threads < 1 || seqs.empty() || motifs.empty())
    fail("invalid motif scan options");
  const std::string policy=o.allow_max_score ? "max-score" : o.short_policy;
  if (policy!="strict" && policy!="max-score" && policy!="summit" && policy!="cluster" && policy!="summit-or-cluster")
    fail("invalid short motif policy");
  const bool short_mode=policy=="summit" || policy=="cluster" || policy=="summit-or-cluster";
  if(o.summit_window<0 || o.max_mismatches<0) fail("negative short motif parameters");
  if(o.scoring!="native" && o.scoring!="moods") fail("invalid motif scoring");
  const bool moods=o.scoring=="moods";
  if(moods && policy!="max-score") fail("moods scoring has its own rule for unattainable profiles: it needs the max-score policy");
  MotifMatches out;
  out.gc.resize(seqs.size());
  if((o.background!="gc-symmetric" && o.background!="sequence") ||
     (o.gc_denominator!="acgt" && o.gc_denominator!="all")) fail("invalid motif sequence background");
  std::array<double,4> base_counts{};
  double gc = 0, total = 0;
  for (size_t i = 0; i < seqs.size(); ++i) {
    double n = 0, g = 0;
    for (char c : seqs[i]) {
      int b = base(c);
      if (b >= 0) {
        ++n;
        ++base_counts[b];
        if (b == 1 || b == 2) ++g;
      }
    }
    if (!n) fail("peak has no A/C/G/T bases");
    out.gc[i] = g / (o.gc_denominator=="all" ? seqs[i].size() : n);
    gc += g;
    total += n;
  }
  double frac = std::clamp(gc / total, 0.01, 0.99);
  std::array<double, 4> bg{(1 - frac) / 2, frac / 2, frac / 2, (1 - frac) / 2};
  if(o.background=="sequence") {
    for(int b=0;b<4;++b) {
      bg[b]=base_counts[b]/total;
      if(!(bg[b]>0)) fail("sequence background requires all four bases to be present");
    }
  }
  constexpr int k = 7, words = 1 << (2 * k);
  std::vector<std::vector<uint64_t>> index(words);
  for (size_t i = 0; i < seqs.size(); ++i) {
    uint32_t code = 0;
    int valid = 0;
    if (seqs[i].size() > UINT32_MAX || i > UINT32_MAX) fail("sequence index exceeds 32 bits");
    for (size_t j = 0; j < seqs[i].size(); ++j) {
      int b = base(seqs[i][j]);
      if (b < 0) {
        valid = 0;
        code = 0;
        continue;
      }
      code = ((code << 2) | b) & (words - 1);
      ++valid;
      if (valid >= k) index[code].push_back((uint64_t(i) << 32) | (j + 1 - k));
    }
  }
  for (const auto& m : motifs) {
    if (m.counts.empty()) fail("empty motif");
    if(short_mode && o.max_mismatches>m.counts.size()) fail("mismatches exceeds motif width");
    for (auto row : m.counts)
      for (double x : row)
        if (!std::isfinite(x) || x < 0) fail("invalid motif count");
  }
  std::vector<Pwm> prepared;
  bool needs_short=false;
  if(short_mode) {
    prepared.resize(motifs.size());
#pragma omp parallel for num_threads(o.threads) schedule(dynamic)
    for(size_t m=0;m<motifs.size();++m) prepared[m]=pwm(motifs[m],bg,o);
    for(const auto& p:prepared) needs_short|=p.minimum_tail>=o.pvalue;
    if(needs_short) {
      if(o.summits.size()!=seqs.size()) fail("short motif fallback requires aligned summit offsets");
      for(size_t i=0;i<seqs.size();++i)
        if(o.summits[i]<0 || o.summits[i]>=seqs[i].size()) fail("short motif fallback on non-501-bp peaks requires valid --summits BED");
    }
  }
  std::vector<PackedDna> packed;
  if(needs_short) { packed.reserve(seqs.size()); for(const auto& s:seqs) packed.emplace_back(s); }
  std::vector<std::vector<int32_t>> hits(motifs.size());
  std::vector<std::vector<uint8_t>> rules(motifs.size());
  out.short_details.resize(motifs.size());
  std::vector<int64_t> thresholds(motifs.size());
  std::vector<double> tails(motifs.size()), minimum_tails(motifs.size());
  std::vector<std::string> status(motifs.size());
  std::vector<double> moods_thresholds(moods ? motifs.size() : 0);
  int64_t runs_under_window = 0;
  if(moods)
    for(const auto& s:seqs) {
      int run=0;
      for(char c:s) {
        if(base(c)>=0) { ++run; continue; }
        if(run>0 && run<k) ++runs_under_window;
        run=0;
      }
      if(run>0 && run<k) ++runs_under_window;
    }
#pragma omp parallel for num_threads(o.threads) schedule(dynamic)
  for (size_t m = 0; m < motifs.size(); ++m) {
    if(moods) {
      auto q=moods_profile(motifs[m],bg,o.pseudocount,o.pvalue);
      moods_thresholds[m]=q.threshold; tails[m]=q.threshold_tail; minimum_tails[m]=q.minimum_tail;
      status[m]=q.unattainable ? "max_score_fallback_above_requested_pvalue" : "ok";
      std::vector<uint8_t> hit(seqs.size(),0);
      moods_scan_strand(q.score,q.threshold,seqs,index,k,bg,hit);
      // The reverse strand keeps the forward profile's threshold.
      std::reverse(q.score.begin(),q.score.end());
      for(auto& row:q.score) std::reverse(row.begin(),row.end());
      moods_scan_strand(q.score,q.threshold,seqs,index,k,bg,hit);
      for(size_t i=0;i<hit.size();++i)
        if(hit[i]) { hits[m].push_back(i); rules[m].push_back(q.unattainable ? 2:1); }
      continue;
    }
    auto p = short_mode ? prepared[m] : pwm(motifs[m], bg, o);
    thresholds[m] = p.threshold;
    tails[m] = p.threshold_tail;
    minimum_tails[m] = p.minimum_tail;
    const bool unattainable=p.minimum_tail>=o.pvalue;
    status[m] = unattainable ? (policy=="max-score" ? "max_score_fallback_above_requested_pvalue" :
                                short_mode ? "short_"+policy+"_fallback" : "unattainable_pvalue") : "ok";
    if(unattainable && short_mode) {
      auto details=std::make_shared<ShortMotifDetails>(); details->motif=m;
      details->peaks=scan_short_motif(packed,out.gc,motifs[m],o);
      for(size_t i=0;i<details->peaks.size();++i) {
        int rule=details->peaks[i].rule;
        bool accepted=policy=="summit" ? (rule&4) : policy=="cluster" ? (rule&8) : rule;
        if(accepted) { hits[m].push_back(i);rules[m].push_back(rule); }
      }
      out.short_details[m]=std::move(details);
      continue;
    }
    if(unattainable && policy=="strict") continue;
    int length = p.score.size();
    std::vector<uint8_t> hit(seqs.size(), 0);
    for (int strand = 0; strand < 2; ++strand) {
      if (strand) {
        std::reverse(p.score.begin(), p.score.end());
        for (auto& row : p.score) std::reverse(row.begin(), row.end());
      }
      int offset = 0;
      double best = -1;
      for (int start = 0; start <= length - k; ++start) {
        double info = 0;
        for (int j = start; j < start + k; ++j)
          for (int b = 0; b < 4; ++b)
            info += std::exp(double(p.score[j][b]) / o.precision) * bg[b] * p.score[j][b];
        if (info > best) {
          best = info;
          offset = start;
        }
      }
      auto check = [&](size_t i, int64_t pos) {
        if (hit[i] || pos < 0 || pos + length > seqs[i].size()) return;
        int s = 0;
        for (int j = 0; j < length; ++j) {
          int b = base(seqs[i][pos + j]);
          if (b < 0) return;
          s += p.score[j][b];
        }
        if (s >= p.threshold) hit[i] = 1;
      };
      if (length < k) {
        for (size_t i = 0; i < seqs.size(); ++i)
          for (size_t pos = 0; pos + length <= seqs[i].size() && !hit[i]; ++pos) check(i, pos);
      } else {
        int remainder = 0;
        for (int j = 0; j < length; ++j)
          if (j < offset || j >= offset + k)
            remainder += *std::max_element(p.score[j].begin(), p.score[j].end());
        for (int word = 0; word < words; ++word) {
          int code = word, score = remainder;
          for (int j = k - 1; j >= 0; --j) {
            score += p.score[offset + j][code & 3];
            code >>= 2;
          }
          if (score >= p.threshold)
            for (uint64_t packed : index[word]) check(packed >> 32, int64_t(uint32_t(packed)) - offset);
        }
      }
    }
    for (size_t i = 0; i < hit.size(); ++i)
      if (hit[i]) { hits[m].push_back(i); rules[m].push_back(unattainable ? 2:1); }
  }
  std::vector<Triplet> tr, rt;
  for (size_t m = 0; m < hits.size(); ++m)
    for(size_t j=0;j<hits[m].size();++j) {
      tr.push_back({hits[m][j],int32_t(m),1}); rt.push_back({hits[m][j],int32_t(m),float(rules[m][j])});
    }
  out.matrix = csr_from_triplets(seqs.size(), motifs.size(), std::move(tr));
  out.rules = csr_from_triplets(seqs.size(), motifs.size(), std::move(rt));
  out.record["gc_background"] = frac;
  if(o.background!="gc-symmetric" || o.gc_denominator!="acgt") {
    out.record["base_frequencies"]=std::vector<double>(bg.begin(),bg.end());
    out.record["background_method"]=o.background;
    out.record["gc_denominator"]=o.gc_denominator;
  }
  out.record["scoring"] = o.scoring;
  if(moods) out.record["pvalue_at_most"] = o.pvalue;
  else out.record["pvalue_strict_less_than"] = o.pvalue;
  out.record["pseudocount"] = o.pseudocount;
  if(moods) {
    out.record["score"] = "log2 odds in double precision; MOODS 1.9.4.1 threshold from the null of the scores rounded to 1/2000, forward threshold on both strands";
    out.record["precision"] = 2000;
    out.record["thresholds"] = moods_thresholds;
    out.record["acgt_runs_under_window"] = runs_under_window;
  } else {
    out.record["score"] = "floor(precision * natural_log_odds), exact discrete null tail";
    out.record["precision"] = o.precision;
    out.record["thresholds"] = thresholds;
  }
  out.record["actual_null_tail"] = tails;
  out.record["minimum_attainable_tail"] = minimum_tails;
  out.record["motif_status"] = status;
  out.record["short_motif_policy"] = policy;
  out.record["summit_window_bp"] = o.summit_window;
  out.record["max_mismatches"] = o.max_mismatches;
  out.record["annotation_rule_codes"] = "1 PWM, 2 max-score, 4 summit only, 8 cluster only, 12 both short rules; X reflects selected policy";
  out.record["short_null_model"] = "Per-peak iid GC, exact both-strand anchor probability; Poisson count approximation; independent central/distal components. Overlapping anchors may violate calibration.";
  out.record["null_details_file"] = short_mode ? "short_motif_nulls.tsv.gz" : "none";
  for(size_t m=0;m<motifs.size();++m) {
    auto& rec=out.record["per_motif"][motifs[m].id];
    rec["status"]=status[m];rec["policy"]=policy;rec["summit_window_bp"]=o.summit_window;
    rec["max_mismatches"]=o.max_mismatches;rec["minimum_pwm_tail"]=minimum_tails[m];
    if(out.short_details[m]) {
      rec["consensus"]=motif_consensus(motifs[m]);
      double as=0,ak=0,au=0;int64_t lo=INT64_MAX,hi=0;
      for(const auto& p:out.short_details[m]->peaks) {
        as+=p.null.summit;ak+=p.null.cluster;au+=p.null.combined;
        lo=std::min(lo,p.null.threshold);hi=std::max(hi,p.null.threshold);
      }
      rec["mean_expected_summit_false_annotation"]=as/seqs.size();
      rec["mean_expected_cluster_false_annotation"]=ak/seqs.size();
      rec["mean_expected_union_false_annotation"]=au/seqs.size();
      rec["cluster_threshold_min"]=lo;rec["cluster_threshold_max"]=hi;
      rec["per_peak_nulls"]="short_motif_nulls.tsv.gz (q, lambda, k, three expected rates, observed anchors)";
    }
  }
  out.record["strands"] = "both; union per peak";
  return out;
}
DenseMatrix background_peaks(const CsrMatrix& counts, const std::vector<double>& gc,
                             const BackgroundOptions& o) {
  if(o.draw == "chromvar") return chromvar_background_peaks(counts,gc,o);
  if(o.draw != "native") fail("invalid motif background draw");
  counts.validate("chromVAR counts");
  if (gc.size() != counts.n_cols || o.iterations < 2 || o.bins < 2 || o.bins > 200 || !(o.width > 0) ||
      !std::isfinite(o.width))
    fail("invalid chromVAR background options");
  for (float value : counts.data)
    if (!std::isfinite(value) || value < 0) fail("backgrounds require finite nonnegative counts");
  auto sums = col_sums(counts);
  std::vector<int> active;
  for (int j = 0; j < sums.size(); ++j) {
    if (!std::isfinite(gc[j]) || gc[j] < 0 || gc[j] > 1) fail("invalid GC bias");
    if (sums[j] > 0) active.push_back(j);
  }
  if (active.size() < 3) fail("chromVAR requires at least three accessible peaks");
  DenseMatrix x(active.size(), 2);
  for (int i = 0; i < active.size(); ++i) {
    x.at(i, 0) = std::log10(sums[active[i]]);
    x.at(i, 1) = gc[active[i]];
  }
  const auto w = numerics::whiten_two_columns(x, 1e-10);
  std::vector<double> lo(2, std::numeric_limits<double>::infinity()), hi(2, -std::numeric_limits<double>::infinity());
  for (int64_t i = 0; i < x.rows; ++i) for (int d = 0; d < 2; ++d) {
    lo[d] = std::min(lo[d], w.at(i, d)); hi[d] = std::max(hi[d], w.at(i, d));
  }
  std::vector<double> span{hi[0] - lo[0], hi[1] - lo[1]};
  for (int d = 0; d < 2; ++d)
    if (span[d] < 1e-12) span[d] = 1;
  std::vector<std::vector<int>> bins(o.bins * o.bins);
  std::vector<int> membership(counts.n_cols, -1);
  for (int i = 0; i < active.size(); ++i) {
    int a = std::clamp(int(std::round((w.at(i, 0) - lo[0]) / span[0] * (o.bins - 1))), 0, o.bins - 1);
    int b = std::clamp(int(std::round((w.at(i, 1) - lo[1]) / span[1] * (o.bins - 1))), 0, o.bins - 1);
    membership[active[i]] = a * o.bins + b;
    bins[a * o.bins + b].push_back(active[i]);
  }
  DenseMatrix out(counts.n_cols, o.iterations);
  for (int j = 0; j < counts.n_cols; ++j)
    for (int b = 0; b < o.iterations; ++b) out.at(j, b) = j;
  for (int from = 0; from < bins.size(); ++from)
    if (!bins[from].empty()) {
      std::vector<double> cum;
      std::vector<int> to;
      double sum = 0;
      for (int dest = 0; dest < bins.size(); ++dest)
        if (!bins[dest].empty()) {
          double dx = (from / o.bins - dest / o.bins) * span[0] / (o.bins - 1),
                 dy = (from % o.bins - dest % o.bins) * span[1] / (o.bins - 1);
          double weight = std::exp(-(dx * dx + dy * dy) / (2 * o.width * o.width));
          if (weight > 0) {
            sum += weight;
            cum.push_back(sum);
            to.push_back(dest);
          }
        }
      for (int peak : bins[from]) {
        Rng rng(derive_seed(o.seed, "background:" + std::to_string(peak)));
        for (int b = 0; b < o.iterations; ++b) {
          size_t z = std::lower_bound(cum.begin(), cum.end(), rng.uniform() * sum) - cum.begin();
          z = std::min(z, to.size() - 1);
          const auto& pool = bins[to[z]];
          out.at(peak, b) = pool[rng.below(pool.size())];
        }
      }
    }
  return out;
}
ChromvarResult chromvar(const CsrMatrix& counts, const CsrMatrix& matches, const DenseMatrix& bg, int threads,
                        double min_expected) {
  counts.validate("chromVAR counts");
  matches.validate("motif matches");
  if (matches.n_rows != counts.n_cols || bg.rows != counts.n_cols || bg.cols < 2 || threads < 1 ||
      min_expected < 0 || !std::isfinite(min_expected))
    fail("invalid chromVAR dimensions/options");
  for (float v : counts.data)
    if (!std::isfinite(v) || v < 0) fail("chromVAR needs finite nonnegative counts");
  for (float v : matches.data)
    if (v != 0 && v != 1) fail("motif matches must be binary");
  for (double v : bg.values)
    if (!std::isfinite(v) || v < 0 || v >= counts.n_cols || v != std::floor(v))
      fail("background index out of range");
  auto depth = row_sums(counts), expectation = col_sums(counts);
  double total = std::accumulate(depth.begin(), depth.end(), 0.0);
  if (total <= 0) fail("chromVAR counts are empty");
  for (auto& x : expectation) x /= total;
  auto c = transpose(counts), m = transpose(matches);
  ChromvarResult out;
  out.deviations = DenseMatrix(counts.n_rows, matches.n_cols, na);
  out.z = out.deviations;
  out.valid_cells.resize(matches.n_cols);
#pragma omp parallel for num_threads(threads) schedule(dynamic)
  for (int motif = 0; motif < m.n_rows; ++motif) {
    std::vector<double> observed(counts.n_rows, 0), mean(counts.n_rows, 0), m2(counts.n_rows, 0);
    double expected = 0;
    for (int64_t z = m.indptr[motif]; z < m.indptr[motif + 1]; ++z) {
      if (m.data[z] == 0) continue;
      int peak = m.indices[z];
      expected += expectation[peak];
      for (int64_t a = c.indptr[peak]; a < c.indptr[peak + 1]; ++a) observed[c.indices[a]] += c.data[a];
    }
    if (expected <= 0) continue;
    for (int iteration = 0; iteration < bg.cols; ++iteration) {
      std::vector<double> sampled(counts.n_rows, 0);
      double e = 0;
      for (int64_t z = m.indptr[motif]; z < m.indptr[motif + 1]; ++z) {
        if (m.data[z] == 0) continue;
        int peak = bg.at(m.indices[z], iteration);
        e += expectation[peak];
        for (int64_t a = c.indptr[peak]; a < c.indptr[peak + 1]; ++a) sampled[c.indices[a]] += c.data[a];
      }
      for (int i = 0; i < counts.n_rows; ++i) {
        double d = (e > 0 && depth[i] > 0) ? sampled[i] / (e * depth[i]) - 1 : na;
        double delta = d - mean[i];
        mean[i] += delta / (iteration + 1);
        m2[i] += delta * (d - mean[i]);
      }
    }
    for (int i = 0; i < counts.n_rows; ++i)
      if (depth[i] > 0 && expected * depth[i] >= min_expected) {
        double dev = observed[i] / (expected * depth[i]) - 1 - mean[i];
        out.deviations.at(i, motif) = dev;
        if (m2[i] > 0 && std::isfinite(m2[i])) {
          out.z.at(i, motif) = dev / std::sqrt(m2[i] / (bg.cols - 1));
          ++out.valid_cells[motif];
        }
      }
  }
  out.record["min_expected"] = min_expected;
  out.record["background_iterations"] = bg.cols;
  out.record["valid_cells"] = out.valid_cells;
  out.record["missing"] =
      "NaN: empty annotation, expected count below threshold, zero/nonfinite background SD or zero-depth "
      "cell";
  out.record["background_duplicates"] = "retained with multiplicity";
  out.record["background_sd_ddof"] = 1;
  return out;
}
std::vector<int64_t> enrichment_universe(const std::vector<double>& gc,
                                         const std::vector<int64_t>& foreground, int64_t background_size,
                                         uint64_t seed) {
  if (foreground.empty() || background_size < 1) fail("invalid enrichment background size");
  std::set<int64_t> selected(foreground.begin(), foreground.end());
  if (selected.size() != foreground.size()) fail("duplicate foreground peaks");
  constexpr int bins = 100;
  std::array<double, bins> target{}, density{};
  auto bin = [](double value) { return std::min(bins - 1, int(value * bins)); };
  for (double value : gc)
    if (!std::isfinite(value) || value < 0 || value > 1) fail("invalid GC bias");
  for (auto i : foreground) {
    if (i < 0 || i >= gc.size()) fail("foreground peak out of range");
    ++target[bin(gc[i])];
  }
  for (int i = 0; i < gc.size(); ++i)
    if (!selected.count(i)) ++density[bin(gc[i])];
  std::array<double, bins> weights{};
  for (int b = 0; b < bins; ++b)
    for (int j = 0; j < bins; ++j) weights[b] += target[j] * std::exp(-0.5 * std::pow((b - j) / 2.5, 2));
  Rng rng(seed);
  std::vector<std::pair<double, int64_t>> candidates;
  for (int i = 0; i < gc.size(); ++i)
    if (!selected.count(i)) {
      int b = bin(gc[i]);
      double weight = weights[b] / density[b];
      if (weight > 0) candidates.emplace_back(-std::log(std::max(1e-15, rng.uniform())) / weight, i);
    }
  int64_t n = std::min<int64_t>(background_size, candidates.size());
  std::partial_sort(candidates.begin(), candidates.begin() + n, candidates.end());
  for (int64_t i = 0; i < n; ++i) selected.insert(candidates[i].second);
  return {selected.begin(), selected.end()};
}
Frame motif_enrichment(const CsrMatrix& matches, const std::vector<Motif>& motifs,
                       const std::vector<int64_t>& fg, const std::vector<int64_t>& universe,
                       const std::vector<bool>& testable) {
  matches.validate("enrichment matches");
  if (motifs.size() != matches.n_cols || fg.empty() || universe.empty()) fail("invalid enrichment input");
  if (!testable.empty() && testable.size() != motifs.size()) fail("enrichment testable mask size mismatch");
  std::set<int64_t> population(universe.begin(), universe.end()), foreground(fg.begin(), fg.end());
  if (population.size() != universe.size() || foreground.size() != fg.size())
    fail("duplicate enrichment peaks");
  for (auto p : population)
    if (p < 0 || p >= matches.n_rows) fail("enrichment peak out of range");
  for (auto p : foreground)
    if (!population.count(p)) fail("foreground must be a subset of the enrichment universe");
  std::vector<int64_t> hit(motifs.size()), available(motifs.size());
  for (auto p : population)
    for (auto z = matches.indptr[p]; z < matches.indptr[p + 1]; ++z)
      if (matches.data[z] > 0) {
        ++available[matches.indices[z]];
        if (foreground.count(p)) ++hit[matches.indices[z]];
      }
  auto lc = [](int64_t n, int64_t k) -> double {
    if (k < 0 || k > n) return -INFINITY;
    return std::lgamma(n + 1.) - std::lgamma(k + 1.) - std::lgamma(n - k + 1.);
  };
  std::vector<double> p(motifs.size()), fold(p.size());
  std::vector<std::string> names, status;
  std::vector<size_t> tested;
  for (size_t j = 0; j < motifs.size(); ++j) {
    names.push_back(motifs[j].name);
    if (!testable.empty() && !testable[j]) {
      // Never report an unscorable profile as "not enriched": it was not tested.
      p[j] = fold[j] = na;
      status.push_back("unscorable");
      continue;
    }
    double logden = lc(population.size(), foreground.size()), tail = 0;
    for (int64_t k = hit[j]; k <= std::min<int64_t>(available[j], fg.size()); ++k)
      tail += std::exp(lc(available[j], k) + lc(population.size() - available[j], fg.size() - k) - logden);
    p[j] = std::min(1.0, tail);
    fold[j] = available[j] ? double(hit[j]) / fg.size() / (double(available[j]) / universe.size()) : na;
    status.push_back("ok");
    tested.push_back(j);
  }
  std::vector<double> family;
  for (auto j : tested) family.push_back(p[j]);
  bh(family);
  std::vector<double> adj(p.size(), na);
  for (size_t i = 0; i < tested.size(); ++i) adj[tested[i]] = family[i];
  Frame out;
  for (auto& m : motifs) out.index.push_back(m.id);
  out.add_str("motif_name", names);
  out.add_i64("foreground_hits", hit);
  out.add_i64("universe_hits", available);
  out.add_f64("fold_enrichment", fold);
  out.add_f64("pval", p);
  out.add_f64("padj", adj);
  out.add_str("status", status);
  return out;
}
LinkResult peak_gene_links(const CsrMatrix& atac, const CsrMatrix& rna, const std::vector<Interval>& peaks,
                           const std::vector<Gene>& genes, const std::vector<double>& gc,
                           const LinkOptions& o) {
  if(o.window!="midpoint" || o.detection!="at-least" || o.sampler!="native" ||
     o.rng!="native" || o.pcolumn!="two-sided" || o.adjustment!="bh" || o.trans!="chromosome" || o.min_peaks!=1)
    return configured_peak_gene_links(atac,rna,peaks,genes,gc,o);
  atac.validate("link ATAC");
  rna.validate("link RNA");
  if (atac.n_rows < 2 || atac.n_rows != rna.n_rows || peaks.size() != atac.n_cols ||
      genes.size() != rna.n_cols || gc.size() != peaks.size() || o.backgrounds < 2 || o.min_cells < 2 ||
      o.distance < 0 || o.threads < 1 || !(o.min_correlation >= 0 && o.min_correlation < 1) ||
      !(o.pvalue > 0 && o.pvalue <= 1))
    fail("invalid link inputs");
  for (float v : atac.data)
    if (!std::isfinite(v) || v < 0) fail("invalid ATAC link values");
  for (float v : rna.data)
    if (!std::isfinite(v)) fail("invalid RNA link values");
  auto a = transpose(atac), r = transpose(rna);
  auto ac = col_sums(atac), rc = col_sums(rna);
  std::vector<double> as(ac.size()), rs(rc.size());
  for (int j = 0; j < a.n_rows; ++j) {
    for (auto k = a.indptr[j]; k < a.indptr[j + 1]; ++k) as[j] += double(a.data[k]) * a.data[k];
    as[j] = std::sqrt(std::max(0., as[j] - ac[j] * ac[j] / atac.n_rows));
    ac[j] /= atac.n_rows;
  }
  for (int j = 0; j < r.n_rows; ++j) {
    for (auto k = r.indptr[j]; k < r.indptr[j + 1]; ++k) rs[j] += double(r.data[k]) * r.data[k];
    rs[j] = std::sqrt(std::max(0., rs[j] - rc[j] * rc[j] / rna.n_rows));
    rc[j] /= rna.n_rows;
  }
  DenseMatrix bias(peaks.size(), 3);
  for (int p = 0; p < peaks.size(); ++p) {
    if (!std::isfinite(gc[p]) || gc[p] < 0 || gc[p] > 1 || peaks[p].chrom < 0 || peaks[p].start < 0 ||
        peaks[p].end <= peaks[p].start)
      fail("invalid link peak bias");
    bias.at(p, 0) = gc[p];
    bias.at(p, 1) = std::log1p(ac[p] * atac.n_rows);
    bias.at(p, 2) = std::log(double(peaks[p].end - peaks[p].start));
  }
  for (int d = 0; d < 3; ++d) {
    double mean = 0, ss = 0;
    for (int64_t p = 0; p < bias.rows; ++p) mean += bias.at(p, d);
    mean /= bias.rows;
    for (int64_t p = 0; p < bias.rows; ++p) { bias.at(p, d) -= mean; ss += bias.at(p, d) * bias.at(p, d); }
    const double sd = std::sqrt(ss / std::max<int64_t>(1, bias.rows - 1));
    if (sd > 0) for (int64_t p = 0; p < bias.rows; ++p) bias.at(p, d) /= sd;
  }
  std::vector<std::pair<int, int>> pairs;
  for (int g = 0; g < genes.size(); ++g)
    if (genes[g].chrom >= 0 && rs[g] > 0 && r.indptr[g + 1] - r.indptr[g] >= o.min_cells) {
      int64_t tss = genes[g].strand == '-' ? genes[g].end - 1 : genes[g].start;
      for (int p = 0; p < peaks.size(); ++p)
        if (peaks[p].chrom == genes[g].chrom &&
            std::abs((peaks[p].start + peaks[p].end) / 2 - tss) <= o.distance && as[p] > 0 &&
            a.indptr[p + 1] - a.indptr[p] >= o.min_cells)
          pairs.emplace_back(p, g);
    }
  const int64_t n_pairs = pairs.size();
  std::vector<double> cor(n_pairs), z(n_pairs, na), pval(n_pairs, 1), means(n_pairs, na), sds(n_pairs, na);
  std::vector<int64_t> nbg(n_pairs);
  std::vector<uint8_t> screened(n_pairs), ok(n_pairs);
  // Pairs were generated gene by gene: each run of one gene is unpacked once over cells and its peaks read that.
  std::vector<int64_t> runs{0};
  for (int64_t i = 1; i <= n_pairs; ++i)
    if (i == n_pairs || pairs[i].second != pairs[i - 1].second) runs.push_back(i);
  const int64_t n_runs = runs.size() - 1;
  // Pairs are independent and each fills its own row, so the table does not depend on the thread count.
#pragma omp parallel num_threads(o.threads)
  {
    std::vector<float> dense(r.n_cols);
#pragma omp for schedule(dynamic)
    for (int64_t run = 0; run < n_runs; ++run) {
      const int g = pairs[runs[run]].second;
      for (auto k = r.indptr[g]; k < r.indptr[g + 1]; ++k) dense[r.indices[k]] = r.data[k];
      for (int64_t i = runs[run]; i < runs[run + 1]; ++i) {
        const int p = pairs[i].first;
        cor[i] = correlation(a, p, dense, ac[p], rc[g], as[p], rs[g]);
        // As in Signac, only a pair above the cutoff gets a background; a cutoff of 0 keeps every pair.
        screened[i] = o.min_correlation <= 0 || std::abs(cor[i]) > o.min_correlation;
      }
      for (auto k = r.indptr[g]; k < r.indptr[g + 1]; ++k) dense[r.indices[k]] = 0;
    }
  }
  // Reuse one seeded, matched trans-chromosomal background per peak for all cis genes. The seed is the
  // peak's, so a peak's background does not depend on which pairs passed the screen.
  std::vector<std::vector<int>> pools(peaks.size());
  std::vector<uint8_t> needed(peaks.size());
  int64_t n_screened = 0;
  for (int64_t i = 0; i < n_pairs; ++i)
    if (screened[i]) {
      needed[pairs[i].first] = 1;
      ++n_screened;
    }
#pragma omp parallel for num_threads(o.threads) schedule(dynamic)
  for (int p = 0; p < peaks.size(); ++p)
    if (needed[p]) {
      Rng rng(derive_seed(o.seed, "link:" + std::to_string(p)));
      std::vector<std::pair<double, int>> keys;
      for (int q = 0; q < peaks.size(); ++q)
        if (peaks[q].chrom != peaks[p].chrom && as[q] > 0 && a.indptr[q + 1] - a.indptr[q] >= o.min_cells) {
          double dist = 0;
          for (int d = 0; d < 3; ++d) { const double delta = bias.at(q, d) - bias.at(p, d); dist += delta * delta; }
          // Exponential races sample Gaussian similarity weights without replacement in log space.
          double key = std::log(-std::log(std::max(1e-15, rng.uniform()))) + dist / 2;
          keys.emplace_back(key, q);
        }
      int n = std::min<int>(o.backgrounds, keys.size());
      std::partial_sort(keys.begin(), keys.begin() + n, keys.end());
      for (int i = 0; i < n; ++i) pools[p].push_back(keys[i].second);
    }
#pragma omp parallel num_threads(o.threads)
  {
    std::vector<float> dense(r.n_cols);
#pragma omp for schedule(dynamic)
    for (int64_t run = 0; run < n_runs; ++run) {
      if (std::none_of(screened.begin() + runs[run], screened.begin() + runs[run + 1],
                       [](uint8_t s) { return s; }))
        continue;
      const int g = pairs[runs[run]].second;
      for (auto k = r.indptr[g]; k < r.indptr[g + 1]; ++k) dense[r.indices[k]] = r.data[k];
      for (int64_t i = runs[run]; i < runs[run + 1]; ++i) {
        if (!screened[i]) continue;
        const int p = pairs[i].first;
        double mean = 0, var = 0;
        int n = 0;
        for (int q : pools[p]) {
          double b = correlation(a, q, dense, ac[q], rc[g], as[q], rs[g]);
          ++n;
          double delta = b - mean;
          mean += delta / n;
          var += delta * (b - mean);
        }
        double sd = n > 1 ? std::sqrt(var / (n - 1)) : na;
        double score = sd > 0 ? (cor[i] - mean) / sd : na;
        z[i] = score;
        ok[i] = std::isfinite(score);
        if (ok[i]) pval[i] = std::erfc(std::abs(score) / std::sqrt(2.));
        means[i] = mean;
        sds[i] = sd;
        nbg[i] = n;
      }
      for (auto k = r.indptr[g]; k < r.indptr[g + 1]; ++k) dense[r.indices[k]] = 0;
    }
  }
  // BH over every correlated pair: a pair below the cutoff, or with a failed background, counts as p = 1.
  auto adj = pval;
  bh(adj);
  LinkResult result;
  Frame& out = result.table;
  std::vector<std::string> gene_names, peak_names, status;
  std::vector<double> out_cor, out_z, out_pval, out_adj, out_means, out_sds;
  std::vector<int64_t> out_nbg, distance;
  for (int64_t i = 0; i < n_pairs; ++i) {
    // The pval column is two-sided; the cutoff applies to the one-sided value, as in Signac. A cutoff
    // of 1 also keeps a pair whose background failed.
    if (!screened[i] || (o.pvalue < 1 && !(ok[i] && pval[i] / 2 < o.pvalue))) continue;
    const int p = pairs[i].first, g = pairs[i].second;
    out.index.push_back(std::to_string(i));
    gene_names.push_back(genes[g].name);
    peak_names.push_back(peaks[p].name);
    distance.push_back((peaks[p].start + peaks[p].end) / 2 -
                       (genes[g].strand == '-' ? genes[g].end - 1 : genes[g].start));
    out_cor.push_back(cor[i]);
    out_z.push_back(z[i]);
    out_pval.push_back(ok[i] ? pval[i] : na);
    out_adj.push_back(ok[i] ? adj[i] : na);
    out_nbg.push_back(nbg[i]);
    out_means.push_back(means[i]);
    out_sds.push_back(sds[i]);
    status.push_back(ok[i] ? "ok" : "insufficient_or_constant_background");
  }
  out.add_str("gene", gene_names);
  out.add_str("peak", peak_names);
  out.add_i64("distance_to_tss", distance);
  out.add_f64("correlation", out_cor);
  out.add_f64("z", out_z);
  out.add_f64("pval", out_pval);
  out.add_f64("padj", out_adj);
  out.add_i64("background_count", out_nbg);
  out.add_f64("background_mean", out_means);
  out.add_f64("background_sd", out_sds);
  out.add_str("status", status);
  result.record["min_correlation"] = o.min_correlation;
  result.record["pvalue"] = o.pvalue;
  result.record["pairs_correlated"] = n_pairs;
  result.record["pairs_passing_min_correlation"] = n_screened;
  result.record["pairs_returned"] = int64_t(out.rows());
  result.record["bh_family_size"] = n_pairs;
  return result;
}
}  // namespace msa
