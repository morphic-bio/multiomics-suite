#include "msa/peaks.hpp"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <condition_variable>
#include <mutex>
#include <thread>

#include "msa/common.hpp"
#include "msa/textio.hpp"
#include "rapidmacs/fragments.h"
#include "rapidmacs/macs3_bed_callpeak.h"
#include "rapidmacs/macs3_frag_peak_pipeline.h"

namespace msa {

namespace {

// Streams one group's fragments from the store in chromosome/start order. Chromosome ids are
// interned in first-seen order, as RapidMACS's file iterator does.
//
// The count is set here: 1 for every fragment (`once`), or the stored duplicate count. RapidMACS
// has its own cap (frag_pileup_max_count, its --frag-pileup-max-count), which is not used. Before
// RapidMACS v1.0.2 the fragment ends it kept for placing summits were still repeated by the
// uncapped count, and a summit could differ from the one called on the same fragments with a
// count of 1; from v1.0.2 the cap applies to the ends too (METHODS.md).
class StoreGroupIterator final : public macs3::FragmentIterator {
 public:
  StoreGroupIterator(const FragmentStore& store, const std::vector<int32_t>& group_of_cell, int32_t group,
                     bool exclude_mito, bool once)
      : store_(store), group_of_cell_(group_of_cell), group_(group), once_(once),
        local_id_(store.chroms.size(), -1) {
    for (size_t c = 0; c < store.chroms.size(); ++c)
      skip_.push_back(exclude_mito && is_mito_chrom(store.chroms.names[c]));
  }

  bool Next(macs3::FragmentRecord* out) override {
    while (c_ < store_.by_chrom.size()) {
      if (!skip_[c_]) {
        const auto& v = store_.by_chrom[c_];
        while (i_ < v.size()) {
          const StoredFragment& f = v[i_++];
          if (group_of_cell_[f.cell] != group_) continue;
          if (local_id_[c_] < 0) {
            local_id_[c_] = static_cast<int32_t>(names_.size());
            names_.push_back(store_.chroms.names[c_]);
          }
          out->chrom_id = local_id_[c_];
          out->start = f.start;
          out->end = f.end();
          out->count = once_ ? 1 : f.count;
          ++emitted_;
          handed_sum_ += out->count;
          duplicate_sum_ += f.count;
          return true;
        }
      }
      ++c_;
      i_ = 0;
    }
    return false;
  }
  const std::vector<std::string>& ChromNames() const override { return names_; }
  const std::string& Error() const override { return error_; }
  uint64_t emitted() const { return emitted_; }
  uint64_t handed_sum() const { return handed_sum_; }
  uint64_t duplicate_sum() const { return duplicate_sum_; }

 private:
  const FragmentStore& store_;
  const std::vector<int32_t>& group_of_cell_;
  int32_t group_;
  bool once_;
  std::vector<int32_t> local_id_;
  std::vector<bool> skip_;
  std::vector<std::string> names_;
  std::string error_;
  size_t c_ = 0, i_ = 0;
  uint64_t emitted_ = 0, handed_sum_ = 0, duplicate_sum_ = 0;
};

std::string safe_name(const std::string& s) {
  std::string o;
  for (char ch : s) o.push_back(std::isalnum(static_cast<unsigned char>(ch)) || ch == '-' || ch == '.' ? ch : '_');
  return o.empty() ? "group" : o;
}

// Writes one group's fragments as BED rows (chromosome, start, end), one row per fragment of one
// cell, in the order of the store: chromosomes in table order, then start, then length. This is
// the file Signac's SplitFragments writes for the group, without the barcode and count columns,
// which MACS does not read. Returns the number of rows; sums the duplicate counts.
uint64_t write_group_bed(const FragmentStore& store, const std::vector<int32_t>& group_of_cell, int32_t group,
                         bool exclude_mito, const std::string& path, uint64_t* duplicate_sum) {
  FILE* f = std::fopen(path.c_str(), "w");
  if (!f) fail("cannot write " + path);
  std::vector<char> buffer(1 << 20);
  std::setvbuf(f, buffer.data(), _IOFBF, buffer.size());
  uint64_t n = 0, dup = 0;
  bool ok = true;
  for (size_t c = 0; c < store.by_chrom.size() && ok; ++c) {
    const std::string& name = store.chroms.names[c];
    if (exclude_mito && is_mito_chrom(name)) continue;
    for (const StoredFragment& x : store.by_chrom[c]) {
      if (group_of_cell[x.cell] != group) continue;
      if (std::fprintf(f, "%s\t%d\t%d\n", name.c_str(), x.start, x.end()) < 0) {
        ok = false;
        break;
      }
      ++n;
      dup += x.count;
    }
  }
  if (std::fclose(f) != 0) ok = false;
  if (!ok) fail("error writing " + path);
  if (duplicate_sum) *duplicate_sum = dup;
  return n;
}

// Writes one group's fragments as two BED rows each (PeakTagEnds::Both): the start coordinate as a
// tag on the forward strand and the last base as a tag on the reverse strand. The caller takes the
// position of a forward tag from the second column and that of a reverse tag from the third, so
// the rows are (start, start + 1, +) and (end - 2, end - 1, -). Returns the number of fragments.
uint64_t write_group_bed_both_ends(const FragmentStore& store, const std::vector<int32_t>& group_of_cell,
                                   int32_t group, bool exclude_mito, const std::string& path,
                                   uint64_t* duplicate_sum) {
  FILE* f = std::fopen(path.c_str(), "w");
  if (!f) fail("cannot write " + path);
  std::vector<char> buffer(1 << 20);
  std::setvbuf(f, buffer.data(), _IOFBF, buffer.size());
  uint64_t n = 0, dup = 0;
  bool ok = true;
  for (size_t c = 0; c < store.by_chrom.size() && ok; ++c) {
    const std::string& name = store.chroms.names[c];
    if (exclude_mito && is_mito_chrom(name)) continue;
    for (const StoredFragment& x : store.by_chrom[c]) {
      if (group_of_cell[x.cell] != group) continue;
      if (std::fprintf(f, "%s\t%d\t%d\t.\t.\t+\n%s\t%d\t%d\t.\t.\t-\n", name.c_str(), x.start, x.start + 1,
                       name.c_str(), x.end() - 2, x.end() - 1) < 0) {
        ok = false;
        break;
      }
      ++n;
      dup += x.count;
    }
  }
  if (std::fclose(f) != 0) ok = false;
  if (!ok) fail("error writing " + path);
  if (duplicate_sum) *duplicate_sum = dup;
  return n;
}

}  // namespace

std::vector<NarrowPeak> read_narrowpeak(const std::string& path, const ChromSizes& chroms) {
  std::vector<NarrowPeak> out;
  LineReader r(path);
  std::string line;
  while (r.next(line)) {
    if (line.empty() || line[0] == '#' || starts_with(line, "track")) continue;
    auto f = split(line, '\t');
    if (f.size() < 10) continue;
    NarrowPeak p;
    p.chrom = chroms.find(f[0]);
    if (p.chrom < 0) continue;
    p.start = std::strtoll(f[1].c_str(), nullptr, 10);
    p.end = std::strtoll(f[2].c_str(), nullptr, 10);
    p.score = static_cast<int32_t>(std::strtol(f[4].c_str(), nullptr, 10));
    p.fold = std::strtod(f[6].c_str(), nullptr);
    p.neglog10p = std::strtod(f[7].c_str(), nullptr);
    p.neglog10q = std::strtod(f[8].c_str(), nullptr);
    const int64_t off = std::strtoll(f[9].c_str(), nullptr, 10);
    p.summit = off >= 0 ? p.start + off : (p.start + p.end) / 2;
    out.push_back(p);
  }
  return out;
}

std::vector<GroupPeaks> call_peaks_by_group(const FragmentStore& store, const std::vector<int32_t>& group_of_cell,
                                            const std::vector<std::string>& group_names, const PeakCallOptions& opt) {
  const size_t G = group_names.size();
  std::vector<GroupPeaks> out(G);
  std::vector<int64_t> n_cells(G, 0);
  for (int32_t g : group_of_cell)
    if (g >= 0) n_cells[g]++;
  // Fragments per group (mitochondrial excluded when requested), for scheduling.
  std::vector<uint64_t> n_frag(G, 0);
  for (size_t c = 0; c < store.by_chrom.size(); ++c) {
    if (opt.exclude_mito && is_mito_chrom(store.chroms.names[c])) continue;
    for (const auto& f : store.by_chrom[c]) {
      const int32_t g = group_of_cell[f.cell];
      if (g >= 0) n_frag[g]++;
    }
  }
  make_dirs(opt.out_dir);
  if (!opt.temp_dir.empty()) make_dirs(opt.temp_dir);
  std::mutex err_mutex;
  std::string first_error;

  // One tag per fragment (PeakPileup::ShiftedTag): RapidMACS's single-end BED path, which reads a
  // file. The group's fragments are written to the temporary directory and removed after the call.
  auto run_group_tags = [&](size_t g) {
    GroupPeaks& gp = out[g];
    Timer t;
    chromap::peaks::Macs3BedCallPeakParams p;
    if (opt.qvalue > 0) {
      p.threshold_mode = chromap::peaks::Macs3FragThresholdMode::kQValue;
      p.qvalue_cutoff = opt.qvalue;
    } else {
      p.threshold_mode = chromap::peaks::Macs3FragThresholdMode::kPValue;
      p.pvalue_cutoff = opt.pvalue;
    }
    p.effective_genome_size = opt.genome_size;
    p.nomodel = true;
    p.extsize = opt.tag_extsize;
    p.shift = opt.tag_shift;
    p.min_length = opt.min_length;  // 0: the extension size
    p.max_gap = opt.max_gap;        // 0: the detected tag size
    p.keep_dup = opt.tag_keep_duplicates ? "all" : "1";
    p.call_summits = opt.call_summits;
    // The shifted-tag compatibility profile uses MACS3 3.0.3 subpeaks.
    p.macs2_subpeaks = opt.call_summits;
    p.name_prefix = safe_name(gp.group);
    const std::string base = join_path(opt.out_dir, safe_name(gp.group));
    const std::string bed = join_path(opt.temp_dir.empty() ? opt.out_dir : opt.temp_dir, safe_name(gp.group) + ".tags.bed");
    gp.narrowpeak_path = base + ".narrowPeak";
    uint64_t duplicate_sum = 0;
    gp.n_fragments = opt.tag_ends == PeakTagEnds::Both
                         ? write_group_bed_both_ends(store, group_of_cell, static_cast<int32_t>(g), opt.exclude_mito,
                                                     bed, &duplicate_sum)
                         : write_group_bed(store, group_of_cell, static_cast<int32_t>(g), opt.exclude_mito, bed,
                                           &duplicate_sum);
    gp.pileup_count_sum = gp.n_fragments;
    gp.duplicate_count_sum = duplicate_sum;
    chromap::peaks::Macs3BedCallPeakStats stats;
    std::string err;
    const bool ok = chromap::peaks::RunMacs3BedCallPeak(bed, p, gp.narrowpeak_path, base + ".summits.bed", &stats, &err);
    std::remove(bed.c_str());
    gp.seconds = t.seconds();
    gp.threads = 1;
    if (!ok) {
      std::lock_guard<std::mutex> lock(err_mutex);
      if (first_error.empty()) first_error = "RapidMACS failed for group " + gp.group + ": " + err;
      return;
    }
    gp.n_tags = static_cast<uint64_t>(stats.total_tags);
    gp.n_tags_after_duplicates = static_cast<uint64_t>(stats.tags_after_filtering);
    gp.tag_size = stats.detected_tag_size;
    gp.resolved_min_length = stats.resolved_min_length;
    gp.resolved_max_gap = stats.resolved_max_gap;
    gp.peaks = read_narrowpeak(gp.narrowpeak_path, store.chroms);
    if (opt.min_fold > 0) {
      const size_t before = gp.peaks.size();
      gp.peaks.erase(std::remove_if(gp.peaks.begin(), gp.peaks.end(),
                                    [&](const NarrowPeak& pk) { return !(pk.fold >= opt.min_fold); }),
                     gp.peaks.end());
      gp.n_calls_below_min_fold = before - gp.peaks.size();
    }
    log_info("peaks: group " + gp.group + " (" + std::to_string(gp.n_cells) + " cells, " +
             std::to_string(gp.n_fragments) + " fragments, " + std::to_string(gp.n_tags_after_duplicates) +
             " tags after the duplicate rule): " + std::to_string(gp.peaks.size()) + " peaks in " +
             format_double(gp.seconds, 3) + " s");
  };

  auto run_group = [&](size_t g, int threads) {
    if (opt.pileup == PeakPileup::ShiftedTag) {
      run_group_tags(g);
      return;
    }
    GroupPeaks& gp = out[g];
    Timer t;
    chromap::peaks::Macs3FragPeakPipelineParams p;
    if (opt.qvalue > 0) {
      p.threshold_mode = chromap::peaks::Macs3FragThresholdMode::kQValue;
      p.qvalue_cutoff = opt.qvalue;
    } else {
      p.threshold_mode = chromap::peaks::Macs3FragThresholdMode::kPValue;
      p.bdgpeakcall_cutoff = chromap::peaks::BdgPeakCallCutoffFromPValue(opt.pvalue);
    }
    p.min_length = opt.min_length;
    p.max_gap = opt.max_gap;
    p.effective_genome_size = opt.genome_size;
    p.peak_caller_threads = std::max(1, threads);
    p.byte_parity_summits = true;  // MACS3 3.0.3 FRAG rule.
    p.name_prefix = safe_name(gp.group);
    const std::string base = join_path(opt.out_dir, safe_name(gp.group));
    gp.narrowpeak_path = base + ".narrowPeak";
    StoreGroupIterator it(store, group_of_cell, static_cast<int32_t>(g), opt.exclude_mito,
                          opt.fragment_weight == PeakFragmentWeight::Once);
    std::string work_used, err;
    const bool ok = chromap::peaks::RunMacs3FragPeakPipelineFromSortedIterator(
        it, p, chromap::peaks::Macs3FragPeakPipelinePaths(), gp.narrowpeak_path, base + ".summits.bed", "",
        opt.temp_dir, &work_used, &err);
    gp.n_fragments = it.emitted();
    gp.pileup_count_sum = it.handed_sum();
    gp.duplicate_count_sum = it.duplicate_sum();
    gp.seconds = t.seconds();
    gp.threads = threads;
    if (!ok) {
      std::lock_guard<std::mutex> lock(err_mutex);
      if (first_error.empty()) first_error = "RapidMACS failed for group " + gp.group + ": " + err;
      return;
    }
    gp.peaks = read_narrowpeak(gp.narrowpeak_path, store.chroms);
    log_info("peaks: group " + gp.group + " (" + std::to_string(gp.n_cells) + " cells, " +
             std::to_string(gp.n_fragments) + " fragments, " + std::to_string(threads) + " threads): " +
             std::to_string(gp.peaks.size()) + " peaks in " + format_double(gp.seconds, 3) + " s");
  };

  // Largest groups first; each group gets threads in proportion to its share of the fragments
  // still to be processed (at least one), within a total budget of opt.threads.
  std::vector<size_t> order;
  for (size_t g = 0; g < G; ++g) {
    out[g].group = group_names[g];
    out[g].n_cells = n_cells[g];
    if (n_cells[g] == 0 || n_cells[g] < opt.min_cells_per_group) {
      out[g].skipped = true;
      continue;
    }
    // RNA clusters can retain cells with no usable ATAC fragments on shallow
    // inputs. The FRAG caller cannot build tracks from an empty iterator.
    // Keep the group and its cells in the record, without invoking the caller.
    if (n_frag[g] == 0) {
      out[g].skipped = true;
      out[g].skip_reason = "no_usable_fragments";
      log_info("peaks: group " + out[g].group + " skipped: no usable fragments");
      continue;
    }
    order.push_back(g);
  }
  std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return n_frag[a] > n_frag[b]; });
  const int T = std::max(1, opt.threads);
  // The single-end path runs on one thread per group.
  const int threads_per_group = opt.pileup == PeakPileup::ShiftedTag ? 1 : opt.threads_per_group;
  if (threads_per_group > 0) {
    // Fixed threads per group (used by benchmarks): plain work queue.
    std::atomic<size_t> next{0};
    const int workers = std::max(1, T / threads_per_group);
    std::vector<std::thread> pool;
    for (int w = 0; w < workers; ++w)
      pool.emplace_back([&]() {
        for (;;) {
          const size_t k = next++;
          if (k >= order.size()) break;
          run_group(order[k], threads_per_group);
        }
      });
    for (auto& th : pool) th.join();
  } else {
    std::mutex m;
    std::condition_variable cv;
    int free_threads = T;
    uint64_t remaining = 0;
    for (size_t g : order) remaining += n_frag[g];
    std::vector<std::thread> running;
    for (size_t g : order) {
      const double share = remaining > 0 ? static_cast<double>(n_frag[g]) / remaining : 1.0;
      const int want = std::max(1, static_cast<int>(std::lround(T * share)));
      int got = 0;
      {
        std::unique_lock<std::mutex> lock(m);
        cv.wait(lock, [&] { return free_threads > 0; });
        got = std::min(want, free_threads);
        free_threads -= got;
      }
      remaining -= n_frag[g];
      running.emplace_back([&, g, got]() {
        run_group(g, got);
        {
          std::lock_guard<std::mutex> lock(m);
          free_threads += got;
        }
        cv.notify_all();
      });
    }
    for (auto& th : running) th.join();
  }
  if (!first_error.empty()) fail(first_error);
  return out;
}

GroupPeaks call_peaks_all_fragments(const std::string& fragments, const ChromSizes& chroms, const PeakCallOptions& opt,
                                    int64_t* calls_on_unknown_sequences) {
  if (opt.pileup != PeakPileup::ShiftedTag)
    fail("peaks on every fragment of the input read it as MACS reads a BED file: one tag per fragment (shifted-tag)");
  if (opt.exclude_mito) fail("peaks on every fragment of the input cannot leave the mitochondrial fragments out");
  GroupPeaks gp;
  gp.group = "all_fragments";
  Timer t;
  make_dirs(opt.out_dir);
  if (!opt.temp_dir.empty()) make_dirs(opt.temp_dir);
  chromap::peaks::Macs3BedCallPeakParams p;
  if (opt.qvalue > 0) {
    p.threshold_mode = chromap::peaks::Macs3FragThresholdMode::kQValue;
    p.qvalue_cutoff = opt.qvalue;
  } else {
    p.threshold_mode = chromap::peaks::Macs3FragThresholdMode::kPValue;
    p.pvalue_cutoff = opt.pvalue;
  }
  p.effective_genome_size = opt.genome_size;
  p.nomodel = true;
  p.extsize = opt.tag_extsize;
  p.shift = opt.tag_shift;
  p.min_length = opt.min_length;  // 0: the extension size
  p.max_gap = opt.max_gap;        // 0: the detected tag size
  p.keep_dup = "1";
  p.name_prefix = gp.group;
  const std::string base = join_path(opt.out_dir, gp.group);
  gp.narrowpeak_path = base + ".narrowPeak";
  std::string input = fragments, temporary;
  if (is_fragment_sidecar(fragments)) {
    temporary = join_path(opt.temp_dir.empty() ? opt.out_dir : opt.temp_dir, gp.group + ".tags.bed");
    sidecar_to_bed(fragments, temporary);
    input = temporary;
  }
  chromap::peaks::Macs3BedCallPeakStats stats;
  std::string err;
  const bool ok = chromap::peaks::RunMacs3BedCallPeak(input, p, gp.narrowpeak_path, base + ".summits.bed", &stats, &err);
  if (!temporary.empty()) std::remove(temporary.c_str());
  if (!ok) fail("RapidMACS failed on " + fragments + ": " + err);
  gp.n_tags = gp.n_fragments = gp.pileup_count_sum = static_cast<uint64_t>(stats.total_tags);
  gp.n_tags_after_duplicates = static_cast<uint64_t>(stats.tags_after_filtering);
  gp.tag_size = stats.detected_tag_size;
  gp.resolved_min_length = stats.resolved_min_length;
  gp.resolved_max_gap = stats.resolved_max_gap;
  gp.peaks = read_narrowpeak(gp.narrowpeak_path, chroms);
  if (calls_on_unknown_sequences) *calls_on_unknown_sequences = stats.peak_count - static_cast<int64_t>(gp.peaks.size());
  gp.seconds = t.seconds();
  gp.threads = 1;
  log_info("peaks: every fragment of the input (" + std::to_string(gp.n_fragments) + " fragments, " +
           std::to_string(gp.n_tags_after_duplicates) + " tags after the duplicate rule): " +
           std::to_string(gp.peaks.size()) + " peaks in " + format_double(gp.seconds, 3) + " s");
  return gp;
}

std::vector<int32_t> sequence_positions_in_file_order(const GroupPeaks& group, const ChromSizes& chroms) {
  std::vector<int32_t> position(chroms.size(), -1);
  int32_t next = 0;
  for (const auto& pk : group.peaks)
    if (pk.chrom >= 0 && position[pk.chrom] < 0) position[pk.chrom] = next++;
  return position;
}

PeakFragmentWeight parse_peak_fragment_weight(const std::string& s) {
  if (s == "once") return PeakFragmentWeight::Once;
  if (s == "duplicate-count") return PeakFragmentWeight::DuplicateCount;
  fail("unknown peak fragment weight: " + s + " (once|duplicate-count)");
}

std::string peak_fragment_weight_name(PeakFragmentWeight w) {
  return w == PeakFragmentWeight::Once ? "once" : "duplicate-count";
}

PeakPileup parse_peak_pileup(const std::string& s) {
  if (s == "fragment") return PeakPileup::Fragment;
  if (s == "shifted-tag") return PeakPileup::ShiftedTag;
  fail("unknown peak pile-up: " + s + " (fragment|shifted-tag)");
}

std::string peak_pileup_name(PeakPileup p) { return p == PeakPileup::Fragment ? "fragment" : "shifted-tag"; }

PeakTagEnds parse_peak_tag_ends(const std::string& s) {
  if (s == "start") return PeakTagEnds::Start;
  if (s == "both") return PeakTagEnds::Both;
  fail("unknown peak tag ends: " + s + " (start|both)");
}

std::string peak_tag_ends_name(PeakTagEnds e) { return e == PeakTagEnds::Start ? "start" : "both"; }

PeakMerge parse_peak_merge(const std::string& s) {
  if (s == "fixed-width") return PeakMerge::FixedWidth;
  if (s == "union") return PeakMerge::Union;
  fail("unknown peak merge: " + s + " (fixed-width|union)");
}

std::string peak_merge_name(PeakMerge m) { return m == PeakMerge::FixedWidth ? "fixed-width" : "union"; }

PeakRank parse_peak_rank(const std::string& s) {
  if (s == "group-normalized") return PeakRank::GroupNormalized;
  if (s == "pvalue") return PeakRank::PValue;
  fail("unknown peak rank: " + s + " (group-normalized|pvalue)");
}

MergedPeaks merge_fixed_width(const std::vector<GroupPeaks>& groups, const ChromSizes& chroms, const MergeOptions& opt) {
  struct Cand {
    int chrom;
    int64_t start, end;
    double score, p;
    int group;
  };
  std::vector<Cand> cand;
  for (size_t g = 0; g < groups.size(); ++g) {
    double sum = 0;
    for (const auto& pk : groups[g].peaks) sum += pk.neglog10p;
    for (const auto& pk : groups[g].peaks) {
      Cand c;
      c.chrom = pk.chrom;
      c.start = std::max<int64_t>(0, pk.summit - opt.half_width);
      c.end = std::min<int64_t>(chroms.lengths[pk.chrom], pk.summit + opt.half_width + 1);
      if (c.end <= c.start) continue;
      c.p = pk.neglog10p;
      c.score = opt.rank == PeakRank::GroupNormalized ? (sum > 0 ? pk.neglog10p / sum * 1e6 : 0.0) : pk.neglog10p;
      c.group = static_cast<int>(g);
      cand.push_back(c);
    }
  }
  std::sort(cand.begin(), cand.end(), [](const Cand& a, const Cand& b) {
    if (a.score != b.score) return a.score > b.score;
    if (a.p != b.p) return a.p > b.p;
    if (a.chrom != b.chrom) return a.chrom < b.chrom;
    if (a.start != b.start) return a.start < b.start;
    return a.group < b.group;
  });
  std::vector<std::map<int64_t, size_t>> kept_by_chrom(chroms.size());  // start -> index in kept
  std::vector<Cand> kept;
  for (const auto& c : cand) {
    auto& m = kept_by_chrom[c.chrom];
    auto it = m.lower_bound(c.start);
    bool overlap = false;
    if (it != m.end() && kept[it->second].start < c.end) overlap = true;
    if (!overlap && it != m.begin()) {
      auto prev = std::prev(it);
      if (kept[prev->second].end > c.start) overlap = true;
    }
    if (overlap) continue;
    m[c.start] = kept.size();
    kept.push_back(c);
  }
  std::sort(kept.begin(), kept.end(), [](const Cand& a, const Cand& b) {
    return a.chrom != b.chrom ? a.chrom < b.chrom : a.start < b.start;
  });
  MergedPeaks out;
  out.n_candidates = cand.size();
  for (const auto& k : kept) {
    Interval iv;
    iv.chrom = k.chrom;
    iv.start = k.start;
    iv.end = k.end;
    iv.name = interval_name(iv, chroms);
    iv.score = k.score;
    out.peaks.push_back(iv);
    out.source_group.push_back(groups[k.group].group);
    out.neglog10p.push_back(k.p);
  }
  return out;
}

namespace {
struct SequenceKey {
  int cls;
  long long number;
};
SequenceKey sequence_key(const std::string& s) {
  auto digits = [](const std::string& t, size_t from) {
    size_t i = from;
    while (i < t.size() && std::isdigit(static_cast<unsigned char>(t[i]))) ++i;
    return i - from;
  };
  auto special = [](const std::string& rest, bool prefixed) -> int {
    if (rest == "X") return 1;
    if (rest == "Y") return 2;
    if (rest == "M") return prefixed ? 3 : 5;
    if (rest == "MT") return prefixed ? 4 : 6;
    return -1;
  };
  const bool prefixed = s.compare(0, 3, "chr") == 0;
  const size_t from = prefixed ? 3 : 0;
  const std::string rest = s.substr(from);
  const size_t d = digits(s, from);
  if (d > 0 && d <= 9 && d == rest.size()) return {0, std::stoll(rest)};
  const int sp = special(rest, prefixed);
  if (sp >= 0) return {sp, 0};
  if (prefixed) {
    if (d > 0 && d <= 9 && rest[d] == '_') return {7, std::stoll(rest.substr(0, d))};
    if (!rest.empty() && (rest[0] == 'X' || rest[0] == 'Y')) return {8, 0};
    if (rest.compare(0, 2, "Un") == 0) return {9, 0};
    if (!rest.empty() && rest[0] == 'M') return {10, 0};
    return {11, 0};
  }
  if (d > 0) return {12, 0};
  switch (s.empty() ? '\0' : s[0]) {
    case 'W': return {13, 0};
    case 'Z': return {14, 0};
    case 'X': return {15, 0};
    case 'Y': return {16, 0};
    case 'M': return {17, 0};
    default: return {18, 0};
  }
}
}  // namespace

bool sequence_name_before(const std::string& a, const std::string& b) {
  const SequenceKey ka = sequence_key(a), kb = sequence_key(b);
  if (ka.cls != kb.cls) return ka.cls < kb.cls;
  if (ka.number != kb.number) return ka.number < kb.number;
  return a < b;  // std::string compares bytes
}

std::vector<int32_t> signac_sequence_positions(const std::vector<GroupPeaks>& groups,
                                               const std::vector<int32_t>& group_of_cell, const ChromSizes& chroms) {
  std::vector<int32_t> position(chroms.size(), -1);
  std::vector<uint8_t> seen(groups.size(), 0);
  int32_t next = 0;
  for (int32_t g : group_of_cell) {
    if (g < 0 || static_cast<size_t>(g) >= groups.size() || seen[g]) continue;
    seen[g] = 1;
    std::vector<int> with_call;
    for (const auto& pk : groups[g].peaks)
      if (pk.chrom >= 0) with_call.push_back(pk.chrom);
    std::sort(with_call.begin(), with_call.end());
    with_call.erase(std::unique(with_call.begin(), with_call.end()), with_call.end());
    std::sort(with_call.begin(), with_call.end(),
              [&](int a, int b) { return sequence_name_before(chroms.names[a], chroms.names[b]); });
    for (int c : with_call)
      if (position[c] < 0) position[c] = next++;
  }
  return position;
}

MergedPeaks merge_union(const std::vector<GroupPeaks>& groups, const ChromSizes& chroms) {
  struct Call {
    int chrom;
    int64_t start, end;
    double p;
    int group;
  };
  std::vector<Call> calls;
  for (size_t g = 0; g < groups.size(); ++g)
    for (const auto& pk : groups[g].peaks) {
      Call c{pk.chrom, std::max<int64_t>(0, pk.start), std::min<int64_t>(chroms.lengths[pk.chrom], pk.end),
             pk.neglog10p, static_cast<int>(g)};
      if (c.end > c.start) calls.push_back(c);
    }
  std::sort(calls.begin(), calls.end(), [](const Call& a, const Call& b) {
    if (a.chrom != b.chrom) return a.chrom < b.chrom;
    if (a.start != b.start) return a.start < b.start;
    if (a.end != b.end) return a.end < b.end;
    return a.group < b.group;
  });
  MergedPeaks out;
  out.n_candidates = calls.size();
  size_t i = 0;
  while (i < calls.size()) {
    Interval iv;
    iv.chrom = calls[i].chrom;
    iv.start = calls[i].start;
    iv.end = calls[i].end;
    double p = calls[i].p;
    std::vector<int> members = {calls[i].group};
    size_t j = i + 1;
    // Half-open intervals: a call that starts where the interval ends touches it and is joined,
    // as GenomicRanges `reduce` joins adjacent ranges.
    for (; j < calls.size() && calls[j].chrom == iv.chrom && calls[j].start <= iv.end; ++j) {
      iv.end = std::max(iv.end, calls[j].end);
      p = std::max(p, calls[j].p);
      members.push_back(calls[j].group);
    }
    std::sort(members.begin(), members.end());
    members.erase(std::unique(members.begin(), members.end()), members.end());
    std::string names;
    for (int g : members) names += (names.empty() ? "" : ",") + groups[g].group;
    iv.name = interval_name(iv, chroms);
    iv.score = p;
    out.peaks.push_back(iv);
    out.source_group.push_back(names);
    out.neglog10p.push_back(p);
    i = j;
  }
  return out;
}

}  // namespace msa
