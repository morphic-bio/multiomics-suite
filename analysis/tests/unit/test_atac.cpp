#include "msa/atac.hpp"
#include "msa/peaks.hpp"
#include "test.hpp"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <unistd.h>

using namespace msa;

namespace {
FragmentStore make_store() {
  FragmentStore s;
  s.chroms.add("chr1", 10000);
  s.chroms.add("chrM", 1000);
  s.by_chrom.resize(2);
  s.n_cells = 2;
  auto add = [&](int c, int32_t start, int32_t end, uint32_t cell, uint16_t count) {
    StoredFragment f;
    f.start = start;
    f.cell = cell;
    f.length = static_cast<uint16_t>(end - start);
    f.count = count;
    s.by_chrom[c].push_back(f);
  };
  add(0, 100, 200, 0, 2);   // both cut sites in tile 0 (bin 500)
  add(0, 450, 600, 0, 1);   // cut sites in tiles 0 and 1
  add(0, 3000, 3100, 1, 1); // tile 6
  add(0, 5000, 5200, 1, 3); // mono-nucleosome length (200 bp)
  add(1, 10, 60, 0, 1);     // mitochondrial
  return s;
}
}  // namespace

TEST(tile_paired_insertion) {
  FragmentStore s = make_store();
  TileOptions opt;
  opt.bin_size = 500;
  RegionMatrix m = tile_matrix(s, opt, 2);
  CHECK_EQ(m.counts.n_cols, 20);  // chr1 only; chrM excluded
  CHECK_EQ(m.names[1], std::string("chr1:500-1000"));
  // cell 0: tile 0 gets 2 (one per fragment), tile 1 gets 1
  CHECK_EQ(m.counts.indptr[1], 2);
  CHECK_EQ(m.counts.indices[0], 0);
  CHECK_NEAR(m.counts.data[0], 2, 0);
  CHECK_NEAR(m.counts.data[1], 1, 0);
  opt.counting = Counting::Insertion;
  RegionMatrix mi = tile_matrix(s, opt, 1);
  CHECK_NEAR(mi.counts.data[0], 3, 0);  // 2 insertions + 1
}

TEST(qc_metrics) {
  FragmentStore s = make_store();
  Annotation a;
  a.tss.push_back({0, 3050, true});
  AtacQcOptions o;
  AtacQc q = compute_atac_qc(s, a, o, 2);
  CHECK_EQ(q.n_fragment[0], 2);
  CHECK_EQ(q.n_mito[0], 1);
  CHECK_NEAR(q.frac_mito[0], 1.0 / 3.0, 1e-12);
  CHECK_NEAR(q.frac_dup[0], 1.0 - 3.0 / 4.0, 1e-12);
  CHECK_EQ(q.n_mono[1], 1);
  CHECK_EQ(q.n_nfr[1], 1);
  CHECK_NEAR(q.nucleosome_signal[1], 1.0, 1e-12);
  // cell 1 insertion sites at 3000 and 3099: offsets -50 and +49 from TSS 3050, none in the
  // centre or flanks; 5000 is 1950 bp away (inside, not in a flank), 5199 is outside.
  CHECK_EQ(q.tss_center[1], 0);
  CHECK_EQ(q.per_chrom.n_cols, 2);
}

TEST(frip_and_regions) {
  FragmentStore s = make_store();
  std::vector<Interval> peaks = {{0, 150, 160, "", 0}, {0, 3050, 3060, "", 0}};
  FripResult r = compute_frip(s, peaks, 2);
  // cell 0: fragment 100-200 overlaps peak 1 (interval overlap); 450-600 no; mito no -> 1/3
  CHECK_NEAR(r.frip[0], 1.0 / 3.0, 1e-12);
  // cell 1: 3000-3100 overlaps peak 2; 5000-5200 no -> 1/2
  CHECK_NEAR(r.frip[1], 0.5, 1e-12);
  RegionMatrix pm = region_matrix(s, peaks, Counting::Fragment, 2);
  CHECK_EQ(pm.counts.nnz(), 2);
  RegionMatrix pi = region_matrix(s, peaks, Counting::PairedInsertion, 2);
  CHECK_EQ(pi.counts.nnz(), 0);  // no cut site falls inside the 10-bp peaks
}

TEST(merge_fixed_width_iterative) {
  ChromSizes cs;
  cs.add("chr1", 100000);
  GroupPeaks a, b;
  a.group = "a";
  b.group = "b";
  NarrowPeak p;
  p.chrom = 0;
  p.summit = 1000;
  p.neglog10p = 10;
  a.peaks.push_back(p);
  p.summit = 1300;  // overlaps a's peak after +/-250 extension
  p.neglog10p = 50;
  b.peaks.push_back(p);
  p.summit = 5000;
  p.neglog10p = 5;
  b.peaks.push_back(p);
  MergeOptions o;
  o.rank = PeakRank::PValue;
  MergedPeaks m = merge_fixed_width({a, b}, cs, o);
  CHECK_EQ(m.peaks.size(), size_t(2));
  CHECK_EQ(m.peaks[0].start, 1050);  // b's summit 1300 wins by p-value
  CHECK_EQ(m.peaks[0].end - m.peaks[0].start, 501);
  o.rank = PeakRank::GroupNormalized;  // a: 10/10, b: 50/55 -> a wins
  MergedPeaks n = merge_fixed_width({a, b}, cs, o);
  CHECK_EQ(n.peaks[0].start, 750);
}

TEST(peak_groups_without_usable_fragments) {
  FragmentStore s = make_store();
  s.n_cells = 4;  // cell 2 has no fragments; cell 3 has only mitochondrial fragments.
  StoredFragment mito;
  mito.start = 100;
  mito.length = 50;
  mito.cell = 3;
  mito.count = 1;
  s.by_chrom[1].push_back(mito);
  char path[] = "/tmp/msa-empty-peak-groups-XXXXXX";
  CHECK(mkdtemp(path) != nullptr);
  struct Cleanup {
    std::string path;
    ~Cleanup() { std::filesystem::remove_all(path); }
  } cleanup{path};
  for (int threads : {1, 4}) {
    PeakCallOptions opt;
    opt.out_dir = std::string(path) + "/t" + std::to_string(threads);
    opt.threads = threads;
    auto groups = call_peaks_by_group(s, {0, 0, 1, 2}, {"nuclear", "empty", "mito_only"}, opt);
    CHECK_EQ(groups.size(), size_t(3));
    CHECK(!groups[0].skipped);
    CHECK_EQ(groups[0].n_fragments, uint64_t(4));
    for (size_t g : {size_t(1), size_t(2)}) {
      CHECK_EQ(groups[g].n_cells, int64_t(1));
      CHECK(groups[g].skipped);
      CHECK_EQ(groups[g].skip_reason, std::string("no_usable_fragments"));
      CHECK_EQ(groups[g].n_fragments, uint64_t(0));
      CHECK(groups[g].peaks.empty());
      CHECK(groups[g].narrowpeak_path.empty());
    }
  }
}

namespace {
// A constructed fragment set with duplicate counts: a uniform background in which every 40th
// fragment is long and has a duplicate count of 20 to 39, and 40 sites that many fragments share.
FragmentStore make_weight_store() {
  FragmentStore s;
  s.chroms.add("chr1", 5000000);
  s.by_chrom.resize(1);
  s.n_cells = 3;
  uint64_t x = 20261012;
  auto next = [&]() {
    x = x * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<uint32_t>(x >> 33);
  };
  auto add = [&](int32_t start, int32_t length, uint16_t count) {
    StoredFragment f;
    f.start = start;
    f.cell = next() % 3;
    f.length = static_cast<uint16_t>(length);
    f.count = count;
    s.by_chrom[0].push_back(f);
  };
  for (int i = 0; i < 6000; ++i) {
    const int32_t start = static_cast<int32_t>(next() % 4999000);
    if (i % 40 == 0)
      add(start, 250 + static_cast<int32_t>(next() % 100), static_cast<uint16_t>(20 + next() % 20));
    else
      add(start, 80 + static_cast<int32_t>(next() % 300), 1);
  }
  for (int k = 0; k < 40; ++k)
    for (int i = 0; i < 25; ++i)
      add(50000 + 100000 * k - 150 + static_cast<int32_t>(next() % 200), 100 + static_cast<int32_t>(next() % 200),
          static_cast<uint16_t>(1 + next() % 4));
  std::stable_sort(s.by_chrom[0].begin(), s.by_chrom[0].end(),
                   [](const StoredFragment& a, const StoredFragment& b) { return a.start < b.start; });
  return s;
}

std::string file_text(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream o;
  o << in.rdbuf();
  return o.str();
}

// The intervals and summits, without the peak names (which carry the group name).
uint64_t interval_hash(const std::vector<NarrowPeak>& peaks) {
  uint64_t h = 1469598103934665603ULL;
  for (const auto& p : peaks)
    for (int64_t v : {static_cast<int64_t>(p.chrom), p.start, p.end, p.summit})
      for (int b = 0; b < 8; ++b) {
        h ^= static_cast<uint64_t>(v >> (8 * b)) & 0xff;
        h *= 1099511628211ULL;
      }
  return h;
}
}  // namespace

TEST(peak_fragment_weight) {
  CHECK(parse_peak_fragment_weight("once") == PeakFragmentWeight::Once);
  CHECK(parse_peak_fragment_weight("duplicate-count") == PeakFragmentWeight::DuplicateCount);
  CHECK(PeakCallOptions().fragment_weight == PeakFragmentWeight::Once);
  const FragmentStore counted = make_weight_store();
  FragmentStore ones = counted, repeated = counted;
  uint64_t n = 0, sum = 0;
  repeated.by_chrom[0].clear();
  for (size_t i = 0; i < counted.by_chrom[0].size(); ++i) {
    StoredFragment f = counted.by_chrom[0][i];
    ++n;
    sum += f.count;
    ones.by_chrom[0][i].count = 1;
    const int copies = f.count;
    f.count = 1;
    for (int c = 0; c < copies; ++c) repeated.by_chrom[0].push_back(f);
  }
  CHECK_EQ(n, uint64_t(7000));
  CHECK(sum > n + n / 2);
  char path[] = "/tmp/msa-peak-fragment-weight-XXXXXX";
  CHECK(mkdtemp(path) != nullptr);
  struct Cleanup {
    std::string path;
    ~Cleanup() { std::filesystem::remove_all(path); }
  } cleanup{path};
  int run = 0;
  auto call = [&](const FragmentStore& s, PeakFragmentWeight w, int threads) {
    PeakCallOptions opt;
    opt.fragment_weight = w;
    opt.genome_size = 5000000;
    opt.threads = threads;
    opt.out_dir = std::string(path) + "/run" + std::to_string(run++);
    auto groups = call_peaks_by_group(s, {0, 0, 0}, {"all"}, opt);
    CHECK_EQ(groups.size(), size_t(1));
    return groups[0];
  };
  // Each fragment once: the peaks of the same set with every count set to 1, under either value.
  const GroupPeaks once = call(counted, PeakFragmentWeight::Once, 2);
  const GroupPeaks once_ones = call(ones, PeakFragmentWeight::Once, 2);
  const GroupPeaks counted_ones = call(ones, PeakFragmentWeight::DuplicateCount, 2);
  const std::string once_text = file_text(once.narrowpeak_path);
  CHECK(!once_text.empty());
  CHECK(once_text == file_text(once_ones.narrowpeak_path));
  CHECK(once_text == file_text(counted_ones.narrowpeak_path));
  CHECK(once_text == file_text(call(counted, PeakFragmentWeight::Once, 1).narrowpeak_path));
  // The caller is handed the same fragments under either value, with a count of 1 or the stored count.
  CHECK_EQ(once.n_fragments, n);
  CHECK_EQ(once.pileup_count_sum, n);
  CHECK_EQ(once.duplicate_count_sum, sum);
  CHECK_EQ(once_ones.duplicate_count_sum, n);
  // Duplicate counts: the peaks of the set in which a fragment is repeated as many times as its count.
  const GroupPeaks dup = call(counted, PeakFragmentWeight::DuplicateCount, 2);
  const GroupPeaks dup_repeated = call(repeated, PeakFragmentWeight::DuplicateCount, 2);
  const std::string dup_text = file_text(dup.narrowpeak_path);
  CHECK(dup_text == file_text(dup_repeated.narrowpeak_path));
  CHECK(dup_text != once_text);
  CHECK_EQ(dup.n_fragments, n);
  CHECK_EQ(dup.pileup_count_sum, sum);
  CHECK_EQ(dup.duplicate_count_sum, sum);
  CHECK_EQ(dup_repeated.n_fragments, sum);
  // Recorded from the parent commit, whose caller had the duplicate-count behaviour only, on this set.
  CHECK_EQ(dup.peaks.size(), size_t(187));
  CHECK_EQ(interval_hash(dup.peaks), uint64_t(9621069952978698669ULL));
  // The sites shared by many fragments are called either way; the single fragments with a high
  // count are called only when the count is used.
  CHECK_EQ(once.peaks.size(), size_t(40));
  CHECK(dup.peaks.size() > once.peaks.size() + 100);
}

TEST(merge_union_joins_overlapping_and_touching_intervals) {
  CHECK(parse_peak_merge("fixed-width") == PeakMerge::FixedWidth);
  CHECK(parse_peak_merge("union") == PeakMerge::Union);
  CHECK_EQ(peak_merge_name(PeakMerge::Union), std::string("union"));
  ChromSizes cs;
  cs.add("chr1", 10000);
  cs.add("chr2", 500);
  auto peak = [](int chrom, int64_t start, int64_t end, double p) {
    NarrowPeak x;
    x.chrom = chrom;
    x.start = start;
    x.end = end;
    x.summit = (start + end) / 2;
    x.neglog10p = p;
    return x;
  };
  GroupPeaks a, b, c;
  a.group = "a";
  b.group = "b";
  c.group = "c";  // no peaks
  a.peaks = {peak(0, 100, 200, 6), peak(0, 1000, 1300, 9), peak(1, 100, 700, 7)};
  b.peaks = {peak(0, 200, 250, 8), peak(0, 251, 300, 5), peak(0, 1100, 1200, 30), peak(0, 1250, 1500, 4)};
  for (const auto& order : {std::vector<GroupPeaks>{a, b, c}, std::vector<GroupPeaks>{c, a, b}}) {
    MergedPeaks m = merge_union(order, cs);
    CHECK_EQ(m.n_candidates, size_t(7));
    CHECK_EQ(m.peaks.size(), size_t(4));
    // 100-200 and 200-250 touch and are joined; 251-300 starts one base later and stays apart.
    CHECK_EQ(m.peaks[0].name, std::string("chr1:100-250"));
    CHECK_EQ(m.source_group[0], std::string("a,b"));
    CHECK_EQ(m.neglog10p[0], 8.0);
    CHECK_EQ(m.peaks[1].name, std::string("chr1:251-300"));
    CHECK_EQ(m.source_group[1], std::string("b"));
    // A call inside another and one that overlaps its end: one interval, the largest -log10 p.
    CHECK_EQ(m.peaks[2].name, std::string("chr1:1000-1500"));
    CHECK_EQ(m.source_group[2], std::string("a,b"));
    CHECK_EQ(m.neglog10p[2], 30.0);
    CHECK_EQ(m.peaks[2].score, 30.0);
    // Clipped to the chromosome.
    CHECK_EQ(m.peaks[3].name, std::string("chr2:100-500"));
    CHECK_EQ(m.source_group[3], std::string("a"));
  }
}

TEST(peak_pileup_shifted_tag) {
  CHECK(parse_peak_pileup("fragment") == PeakPileup::Fragment);
  CHECK(parse_peak_pileup("shifted-tag") == PeakPileup::ShiftedTag);
  CHECK_EQ(peak_pileup_name(PeakPileup::ShiftedTag), std::string("shifted-tag"));
  CHECK(PeakCallOptions().pileup == PeakPileup::Fragment);
  // The set of the fragment-weight test, with a mitochondrial chromosome holding one shared site.
  FragmentStore base = make_weight_store();
  base.chroms.add("chrM", 16569);
  base.by_chrom.resize(2);
  for (int i = 0; i < 90; ++i) {
    StoredFragment f;
    f.start = 8000 + (i * 7) % 60;
    f.cell = static_cast<uint32_t>(i % 3);
    f.length = static_cast<uint16_t>(70 + (i * 13) % 150);
    f.count = 1;
    base.by_chrom[1].push_back(f);
  }
  auto by_start_length = [](const StoredFragment& a, const StoredFragment& b) {
    if (a.start != b.start) return a.start < b.start;
    if (a.length != b.length) return a.length < b.length;
    return a.cell < b.cell;
  };
  for (auto& v : base.by_chrom) std::sort(v.begin(), v.end(), by_start_length);
  // Other ends and duplicate counts, and every fragment once more in another cell: the same
  // start positions, so the same tags once tags at one position are counted once.
  FragmentStore changed = base;
  uint64_t n_all = 0, n_nuclear = 0, positions = 0, first_ten = 0;
  for (size_t c = 0; c < base.by_chrom.size(); ++c) {
    changed.by_chrom[c].clear();
    int32_t previous = -1;
    for (const StoredFragment& f : base.by_chrom[c]) {
      ++n_all;
      if (c == 0) ++n_nuclear;
      if (c == 0 && n_all <= 10) first_ten += f.length;
      if (f.start != previous) ++positions;
      previous = f.start;
      StoredFragment g = f;
      g.length = static_cast<uint16_t>(f.length + 33);
      g.count = static_cast<uint16_t>(f.count + 5);
      changed.by_chrom[c].push_back(g);
      g.length = static_cast<uint16_t>(f.length + 61);
      g.cell = (f.cell + 1) % 3;
      changed.by_chrom[c].push_back(g);
    }
    std::sort(changed.by_chrom[c].begin(), changed.by_chrom[c].end(), by_start_length);
  }
  CHECK(positions < n_all);
  char path[] = "/tmp/msa-peak-shifted-tag-XXXXXX";
  CHECK(mkdtemp(path) != nullptr);
  struct Cleanup {
    std::string path;
    ~Cleanup() { std::filesystem::remove_all(path); }
  } cleanup{path};
  int run = 0;
  auto call = [&](const FragmentStore& s, PeakPileup pileup, bool exclude_mito, int32_t min_length, int32_t max_gap,
                  int threads) {
    PeakCallOptions opt;
    opt.pileup = pileup;
    opt.exclude_mito = exclude_mito;
    opt.min_length = min_length;
    opt.max_gap = max_gap;
    opt.genome_size = 5000000;
    opt.threads = threads;
    opt.out_dir = std::string(path) + "/run" + std::to_string(run);
    opt.temp_dir = std::string(path) + "/tmp" + std::to_string(run++);
    auto groups = call_peaks_by_group(s, {0, 0, 0}, {"all"}, opt);
    CHECK_EQ(groups.size(), size_t(1));
    if (pileup == PeakPileup::ShiftedTag) CHECK(std::filesystem::is_empty(opt.temp_dir));  // the tag file is removed
    return groups[0];
  };
  // MACS's own defaults (0): minimum length = extension size, maximum gap = tag size, the mean
  // length of the group's first ten fragments.
  const GroupPeaks tags = call(base, PeakPileup::ShiftedTag, false, 0, 0, 2);
  CHECK_EQ(tags.n_fragments, n_all);
  CHECK_EQ(tags.n_tags, n_all);
  CHECK_EQ(tags.pileup_count_sum, n_all);
  CHECK_EQ(tags.n_tags_after_duplicates, positions);
  CHECK_EQ(tags.tag_size, static_cast<int32_t>(first_ten / 10));
  CHECK_EQ(tags.resolved_max_gap, tags.tag_size);
  CHECK_EQ(tags.resolved_min_length, 200);
  CHECK_EQ(tags.threads, 1);
  // Every shared site is called, the mitochondrial one included; each call is at least 200 bp.
  for (int k = 0; k < 40; ++k) {
    const int64_t site = 50000 + 100000 * k - 50;
    CHECK(std::any_of(tags.peaks.begin(), tags.peaks.end(),
                      [&](const NarrowPeak& p) { return p.chrom == 0 && p.start < site && site < p.end; }));
  }
  CHECK(std::any_of(tags.peaks.begin(), tags.peaks.end(), [](const NarrowPeak& p) { return p.chrom == 1; }));
  CHECK(std::all_of(tags.peaks.begin(), tags.peaks.end(), [](const NarrowPeak& p) { return p.end - p.start >= 200; }));
  // Without the mitochondrial fragments.
  const GroupPeaks nuclear = call(base, PeakPileup::ShiftedTag, true, 0, 0, 2);
  CHECK_EQ(nuclear.n_fragments, n_nuclear);
  CHECK(std::none_of(nuclear.peaks.begin(), nuclear.peaks.end(), [](const NarrowPeak& p) { return p.chrom == 1; }));
  // Given lengths are used as given, and the thread budget does not change the file.
  const GroupPeaks given = call(base, PeakPileup::ShiftedTag, false, 250, 40, 1);
  CHECK_EQ(given.resolved_min_length, 250);
  CHECK_EQ(given.resolved_max_gap, 40);
  CHECK(std::all_of(given.peaks.begin(), given.peaks.end(), [](const NarrowPeak& p) { return p.end - p.start >= 250; }));
  const std::string given_text = file_text(given.narrowpeak_path);
  CHECK(!given_text.empty());
  CHECK(given_text == file_text(call(base, PeakPileup::ShiftedTag, false, 250, 40, 4).narrowpeak_path));
  // One end of each fragment, and tags at one position counted once.
  const GroupPeaks given_changed = call(changed, PeakPileup::ShiftedTag, false, 250, 40, 2);
  CHECK_EQ(given_changed.n_tags, 2 * n_all);
  CHECK_EQ(given_changed.n_tags_after_duplicates, positions);
  CHECK(given_text == file_text(given_changed.narrowpeak_path));
  // The fragment pile-up reads both ends and every fragment.
  const GroupPeaks frag = call(base, PeakPileup::Fragment, false, 200, 30, 2);
  const GroupPeaks frag_changed = call(changed, PeakPileup::Fragment, false, 200, 30, 2);
  CHECK_EQ(frag.n_tags, uint64_t(0));
  CHECK(file_text(frag.narrowpeak_path) != file_text(frag_changed.narrowpeak_path));
  CHECK(file_text(frag.narrowpeak_path) != file_text(tags.narrowpeak_path));
}
