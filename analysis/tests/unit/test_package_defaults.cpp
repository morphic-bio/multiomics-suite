// The single options behind the run stage's compatibility values at the packages' own defaults:
// the fragment lines Signac's nucleosome signal reads, peaks on every fragment of the input,
// FindTopFeatures' percentile rule and the row rules of FindAllMarkers.
#include "msa/atac.hpp"
#include "msa/common.hpp"
#include "msa/fragments.hpp"
#include "msa/markers.hpp"
#include "msa/normalize.hpp"
#include "msa/peaks.hpp"
#include "msa/pipeline.hpp"
#include "test.hpp"

#include <htslib/bgzf.h>
#include <htslib/tbx.h>

#include <algorithm>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <unistd.h>

using namespace msa;

namespace {
struct TempDir {
  std::string path;
  TempDir() {
    char name[] = "/tmp/msa-package-defaults-XXXXXX";
    if (mkdtemp(name) == nullptr) throw msatest::Failure{"mkdtemp failed"};
    path = name;
  }
  ~TempDir() { std::filesystem::remove_all(path); }
};

std::string text_of(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream o;
  o << in.rdbuf();
  return o.str();
}

struct Row {
  std::string chrom;
  int32_t start, end;
  std::string barcode;
  uint32_t count;
};

void write_tsv(const std::string& path, const std::vector<Row>& rows, const std::vector<std::string>& header = {}) {
  std::ofstream out(path);
  for (const auto& h : header) out << h << '\n';
  for (const auto& r : rows) out << r.chrom << '\t' << r.start << '\t' << r.end << '\t' << r.barcode << '\t' << r.count << '\n';
}

// A sidecar of the suite (magic AEV1) holding `rows` in their order; barcodes are DNA words of one length.
void write_sidecar(const std::string& path, const std::vector<Row>& rows) {
  std::vector<std::string> chroms;
  for (const auto& r : rows)
    if (std::find(chroms.begin(), chroms.end(), r.chrom) == chroms.end()) chroms.push_back(r.chrom);
  const uint32_t length = static_cast<uint32_t>(rows.at(0).barcode.size());
  std::ofstream out(path, std::ios::binary);
  auto put32 = [&](uint32_t v) { out.write(reinterpret_cast<const char*>(&v), 4); };
  auto put64 = [&](uint64_t v) { out.write(reinterpret_cast<const char*>(&v), 8); };
  out.write("AEV1", 4);
  put32(1);
  put32(24);
  put32(length);
  put32(static_cast<uint32_t>(chroms.size()));
  put32(0);
  put64(rows.size());
  for (const auto& r : rows) {
    uint64_t key = 0;
    for (char c : r.barcode) key = (key << 2) | static_cast<uint64_t>(std::string("ACGT").find(c));
    put32(static_cast<uint32_t>(std::find(chroms.begin(), chroms.end(), r.chrom) - chroms.begin()));
    put32(static_cast<uint32_t>(r.start));
    put32(static_cast<uint32_t>(r.end));
    put32(r.count);
    put64(key);
  }
  std::ofstream names(path + ".chroms.tsv");
  for (size_t i = 0; i < chroms.size(); ++i) names << i << '\t' << chroms[i] << '\n';
}

template <typename F>
bool throws(F f) {
  try {
    f();
  } catch (const Error&) {
    return true;
  }
  return false;
}
}  // namespace

TEST(fragment_lines_as_signac_reads_them) {
  // The ten rows of validation/package_defaults/nucleosome_lines_probe.R and what Signac 1.15.0's
  // CountFragments(cells = c("a", "b"), max_lines = k) returned for them (frequency_count,
  // mononucleosomal, nucleosome_free of a and of b), k = 1..11: exactly the first k data lines are
  // read, whatever their barcode; a length of 147 or of 294 is in neither class.
  const std::vector<Row> rows = {{"chr1", 100, 200, "AA", 1}, {"chr1", 200, 346, "TT", 1}, {"chr1", 300, 447, "AA", 1},
                                 {"chr1", 400, 548, "CC", 1}, {"chr1", 500, 793, "AA", 3}, {"chr1", 600, 894, "CC", 1},
                                 {"chr1", 700, 995, "TT", 1}, {"chr2", 100, 246, "CC", 1}, {"chr2", 200, 400, "AA", 1},
                                 {"chr2", 300, 350, "CC", 2}};
  const int expected[11][6] = {{1, 0, 1, 0, 0, 0}, {1, 0, 1, 0, 0, 0}, {2, 0, 1, 0, 0, 0}, {2, 0, 1, 1, 1, 0},
                               {3, 1, 1, 1, 1, 0}, {3, 1, 1, 2, 1, 0}, {3, 1, 1, 2, 1, 0}, {3, 1, 1, 3, 1, 1},
                               {4, 2, 1, 3, 1, 1}, {4, 2, 1, 4, 1, 2}, {4, 2, 1, 4, 1, 2}};
  TempDir dir;
  const std::string plain = dir.path + "/plain.tsv", header = dir.path + "/header.tsv", sidecar = dir.path + "/fragments.bin";
  write_tsv(plain, rows);
  write_tsv(header, rows, {"# id=probe", "# description=two header lines"});
  write_sidecar(sidecar, rows);
  const std::vector<std::string> cells = {"AA", "CC"};
  for (const std::string& input : {plain, header, sidecar}) {
    FragmentInputOptions fo;
    fo.path = input;
    for (int k = 1; k <= 11; ++k) {
      const FragmentLengthCounts c = count_fragment_lengths(fo, cells, static_cast<uint64_t>(k));
      for (int cell = 0; cell < 2; ++cell) {
        CHECK_EQ(c.records[cell], expected[k - 1][3 * cell]);
        CHECK_EQ(c.mononucleosomal[cell], expected[k - 1][3 * cell + 1]);
        CHECK_EQ(c.nucleosome_free[cell], expected[k - 1][3 * cell + 2]);
      }
      CHECK_EQ(c.records_read, static_cast<uint64_t>(std::min(k, 10)));  // comment lines are not counted
      CHECK(c.input_ended == (k >= 10));
    }
    const FragmentLengthCounts all = count_fragment_lengths(fo, cells, 0);
    CHECK_EQ(all.records_read, uint64_t(10));
    CHECK_EQ(all.records_in_cells, uint64_t(8));
    CHECK(all.input_ended);
    CHECK_EQ(all.mononucleosomal[0], 2);
    CHECK_EQ(all.nucleosome_free[1], 2);
    CHECK_EQ(all.input_format, std::string(input == sidecar ? "sidecar" : "tsv-stream"));
  }
  // A cell list that names the cells as the translation table gives them.
  {
    const std::string table = dir.path + "/translate.tsv";
    std::ofstream(table) << "AA\tcell_one\nCC\tcell_two\n";
    FragmentInputOptions fo;
    fo.path = sidecar;
    fo.translate = table;
    const FragmentLengthCounts c = count_fragment_lengths(fo, {"cell_two", "cell_one"}, 5);
    CHECK_EQ(c.records[1], 3);
    CHECK_EQ(c.records[0], 1);
  }
  // The barcodes of text fragments carry -1 and the cell names of the suite's objects do not.
  {
    const std::string pooled = dir.path + "/pooled.tsv";
    write_tsv(pooled, {{"chr1", 100, 200, "S_AA-1", 1}, {"chr1", 200, 346, "S_CC-1", 1}, {"chr1", 300, 447, "S_AA", 1}, {"chr1", 400, 500, "S_GG-2", 1}});
    FragmentInputOptions fo;
    fo.path = pooled;
    const std::vector<std::string> names = {"S_AA", "S_CC", "S_GG"};
    const FragmentLengthCounts either = count_fragment_lengths(fo, names, 0);
    CHECK_EQ(either.records[0], 2);
    CHECK_EQ(either.records[1], 1);
    CHECK_EQ(either.records[2], 0);  // only the suffix -1
  }
  // The rows of a sidecar as a text file, in its order.
  CHECK(is_fragment_sidecar(sidecar));
  CHECK(!is_fragment_sidecar(plain));
  const std::string bed = dir.path + "/rows.bed";
  CHECK_EQ(sidecar_to_bed(sidecar, bed), uint64_t(10));
  std::string want;
  for (const auto& r : rows) want += r.chrom + "\t" + std::to_string(r.start) + "\t" + std::to_string(r.end) + "\n";
  CHECK(text_of(bed) == want);
}

// Fragments with and without a "-1" suffix give the same cells, in every reader of load_fragments.
TEST(fragment_barcodes_match_cells_with_or_without_suffix) {
  TempDir dir;
  ChromSizes chroms;
  chroms.add("chr1", 1000);
  auto rows = [](const std::string& a, const std::string& c, const std::string& other) {
    return std::vector<Row>{{"chr1", 100, 200, a, 1}, {"chr1", 200, 346, c, 2}, {"chr1", 300, 447, a, 1}, {"chr1", 400, 500, other, 1}};
  };
  // The text as a bgzip file with its tabix index.
  auto write_indexed = [](const std::string& path, const std::string& text) {
    BGZF* f = bgzf_open(path.c_str(), "w");
    CHECK(f != nullptr);
    CHECK(bgzf_write(f, text.data(), text.size()) == static_cast<ssize_t>(text.size()));
    CHECK_EQ(bgzf_close(f), 0);
    CHECK_EQ(tbx_index_build(path.c_str(), 0, &tbx_conf_bed), 0);
  };
  auto check = [&](const std::string& path, const std::vector<std::string>& cells, const std::string& table, const std::string& format) {
    FragmentInputOptions fo;
    fo.path = path;
    fo.translate = table;
    fo.threads = format == "tsv-tabix" ? 2 : 1;
    const FragmentStore s = load_fragments(fo, cells, chroms);
    CHECK_EQ(s.input_format, format);
    CHECK_EQ(s.records_total, uint64_t(4));
    CHECK_EQ(s.records_in_cells, uint64_t(3));
    CHECK_EQ(s.by_chrom[0].size(), size_t(3));
    const uint32_t cell[3] = {0, 1, 0};
    for (int i = 0; i < 3; ++i) CHECK_EQ(s.by_chrom[0][i].cell, cell[i]);
    CHECK_EQ(s.by_chrom[0][1].count, uint16_t(2));
    const FragmentLengthCounts c = count_fragment_lengths(fo, cells, 0);
    CHECK_EQ(c.records[0], 2);
    CHECK_EQ(c.records[1], 1);
  };
  const std::string with = dir.path + "/with.tsv", without = dir.path + "/without.tsv", sidecar = dir.path + "/fragments.bin";
  write_tsv(with, rows("AA-1", "CC-1", "AA-2"));  // -2 is another cell
  write_tsv(without, rows("AA", "CC", "GG"));
  write_sidecar(sidecar, rows("AA", "CC", "GG"));
  write_indexed(with + ".gz", text_of(with));
  write_indexed(without + ".gz", text_of(without));
  const std::string table = dir.path + "/table.tsv", table_suffix = dir.path + "/table_suffix.tsv";
  std::ofstream(table) << "AA\tone\nCC\ttwo\n";
  std::ofstream(table_suffix) << "AA-1\tone-1\nCC-1\ttwo-1\n";
  for (const std::string& name : {with, without}) {
    for (const std::string& suffix : {"", "-1"}) {
      check(name, {"AA" + suffix, "CC" + suffix}, "", "tsv-stream");
      check(name + ".gz", {"AA" + suffix, "CC" + suffix}, "", "tsv-tabix");
      check(name + ".gz", {"one" + suffix, "two" + suffix}, table, "tsv-tabix");
      check(name + ".gz", {"one" + suffix, "two" + suffix}, table_suffix, "tsv-tabix");
      check(sidecar, {"AA" + suffix, "CC" + suffix}, "", "sidecar");
    }
  }
  // An equal name comes first when both forms are cells.
  const BarcodeIndex both({"AA-1", "AA"});
  CHECK_EQ(both.find_either("AA-1", 4), 0);
  CHECK_EQ(both.find_either("AA", 2), 1);
  CHECK_EQ(both.find_either("-1", 2), -1);
  CHECK_EQ(both.find_either("AA-2", 4), -1);
}

TEST(peaks_on_every_fragment_of_the_input) {
  // Three cells with a background and forty shared sites on chr1; the fragment file holds every
  // fragment of the cells and, after each, the same fragment under a barcode that is not a cell,
  // and a strong site on a sequence the chromosome table does not hold.
  ChromSizes chroms;
  chroms.add("chr1", 5000000);
  FragmentStore store;
  store.chroms = chroms;
  store.by_chrom.resize(1);
  store.n_cells = 3;
  uint64_t state = 12345;
  auto next = [&]() {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<uint32_t>(state >> 33);
  };
  auto add = [&](int32_t start, int32_t length) {
    StoredFragment f;
    f.start = start;
    f.cell = next() % 3;
    f.length = static_cast<uint16_t>(length);
    f.count = 1;
    store.by_chrom[0].push_back(f);
  };
  for (int i = 0; i < 6000; ++i) add(static_cast<int32_t>(next() % 4999000), 80 + static_cast<int32_t>(next() % 300));
  for (int k = 0; k < 40; ++k)
    for (int i = 0; i < 25; ++i)
      add(50000 + 100000 * k - 150 + static_cast<int32_t>(next() % 200), 100 + static_cast<int32_t>(next() % 200));
  std::sort(store.by_chrom[0].begin(), store.by_chrom[0].end(), [](const StoredFragment& a, const StoredFragment& b) {
    if (a.start != b.start) return a.start < b.start;
    if (a.length != b.length) return a.length < b.length;
    return a.cell < b.cell;
  });
  const char* barcode[3] = {"AA", "AC", "AG"};
  std::vector<Row> rows, with_other;
  for (const StoredFragment& f : store.by_chrom[0]) {
    rows.push_back({"chr1", f.start, f.end(), barcode[f.cell], 1});
    rows.push_back({"chr1", f.start, f.end(), "TT", 4});
  }
  with_other = rows;
  for (int i = 0; i < 200; ++i) with_other.push_back({"chrOther", 20000 + i, 20000 + i + 120, "TT", 1});
  TempDir dir;
  const std::string tsv = dir.path + "/fragments.tsv", sidecar = dir.path + "/fragments.bin", other = dir.path + "/other.tsv";
  write_tsv(tsv, rows);
  write_sidecar(sidecar, rows);
  write_tsv(other, with_other);
  int run = 0;
  auto options = [&]() {
    PeakCallOptions opt;
    opt.pileup = PeakPileup::ShiftedTag;
    opt.exclude_mito = false;
    opt.min_length = 250;
    opt.max_gap = 40;
    opt.genome_size = 5000000;
    opt.out_dir = dir.path + "/run" + std::to_string(run);
    opt.temp_dir = dir.path + "/tmp" + std::to_string(run++);
    return opt;
  };
  const GroupPeaks cells = call_peaks_by_group(store, {0, 0, 0}, {"all"}, options()).at(0);
  CHECK(cells.peaks.size() >= 40);
  int64_t unknown = -1;
  const GroupPeaks whole = call_peaks_all_fragments(tsv, chroms, options(), &unknown);
  CHECK_EQ(whole.group, std::string("all_fragments"));
  CHECK_EQ(unknown, int64_t(0));
  CHECK_EQ(whole.n_tags, 2 * cells.n_tags);  // every row of the file, also the barcode that is not a cell
  CHECK_EQ(whole.n_fragments, whole.n_tags);
  CHECK_EQ(whole.n_tags_after_duplicates, cells.n_tags_after_duplicates);  // one tag per position
  // The same tags, so the same calls as on the cells alone.
  CHECK_EQ(whole.peaks.size(), cells.peaks.size());
  for (size_t i = 0; i < whole.peaks.size(); ++i) {
    const NarrowPeak& a = whole.peaks[i];
    const NarrowPeak& b = cells.peaks[i];
    CHECK(a.chrom == b.chrom && a.start == b.start && a.end == b.end && a.summit == b.summit);
    CHECK(a.fold == b.fold && a.neglog10p == b.neglog10p && a.neglog10q == b.neglog10q);
  }
  // A sidecar with the same records gives the same file, and its text copy is removed.
  const PeakCallOptions sidecar_options = options();
  const GroupPeaks from_sidecar = call_peaks_all_fragments(sidecar, chroms, sidecar_options);
  CHECK(text_of(from_sidecar.narrowpeak_path) == text_of(whole.narrowpeak_path));
  CHECK(!text_of(whole.narrowpeak_path).empty());
  CHECK(std::filesystem::is_empty(sidecar_options.temp_dir));
  // Calls on a sequence the table does not hold are counted and left out.
  const GroupPeaks more = call_peaks_all_fragments(other, chroms, options(), &unknown);
  CHECK(unknown >= 1);
  CHECK(std::all_of(more.peaks.begin(), more.peaks.end(), [](const NarrowPeak& p) { return p.chrom == 0; }));
  // The rows of the one file, sequences at their first appearance.
  ChromSizes three;
  three.add("a", 1000);
  three.add("b", 1000);
  three.add("c", 1000);
  GroupPeaks file;
  for (int c : {2, 2, 0, 2, 0}) {
    NarrowPeak p;
    p.chrom = c;
    file.peaks.push_back(p);
  }
  const std::vector<int32_t> position = sequence_positions_in_file_order(file, three);
  CHECK(position == (std::vector<int32_t>{1, -1, 0}));
  // The whole input is handed over as tags: another pile-up, or leaving the mitochondrial fragments out, is refused.
  PeakCallOptions bad = options();
  bad.pileup = PeakPileup::Fragment;
  CHECK(throws([&] { call_peaks_all_fragments(tsv, chroms, bad); }));
  bad = options();
  bad.exclude_mito = true;
  CHECK(throws([&] { call_peaks_all_fragments(tsv, chroms, bad); }));
}

TEST(count_percentile_is_the_rule_of_findtopfeatures) {
  CHECK(parse_atac_select("count-percentile") == AtacSelect::CountPercentile);
  auto one_cell = [](const std::vector<float>& totals) {
    std::vector<Triplet> t;
    for (size_t j = 0; j < totals.size(); ++j)
      if (totals[j] != 0) t.push_back({0, static_cast<int32_t>(j), totals[j]});
    return csr_from_triplets(1, static_cast<int64_t>(totals.size()), t);
  };
  // percentile = share of features with a total at or below this one; kept when above the value.
  const CsrMatrix tied = one_cell({0, 0, 1, 1, 1, 2, 3, 5, 8, 13});
  const std::vector<int64_t> upper = {2, 3, 4, 5, 6, 7, 8, 9};
  CHECK(select_atac_features(tied, AtacSelect::CountPercentile, 0.25) == upper);
  CHECK(select_atac_features(tied, AtacSelect::CountQuantile, 0.25) == upper);  // equal totals around the quantile
  // More than the value of the features have no counts: they are kept, as FindTopFeatures keeps them.
  CHECK_EQ(select_atac_features(tied, AtacSelect::CountPercentile, 0.15).size(), size_t(10));
  CHECK_EQ(select_atac_features(tied, AtacSelect::CountQuantile, 0.15).size(), size_t(8));
  // Different totals on the two sides of the quantile: the percentile rule keeps one feature more.
  const CsrMatrix distinct = one_cell({10, 9, 8, 7, 6, 5, 4, 3, 2, 1});
  CHECK(select_atac_features(distinct, AtacSelect::CountPercentile, 0.25) == (std::vector<int64_t>{0, 1, 2, 3, 4, 5, 6, 7}));
  CHECK(select_atac_features(distinct, AtacSelect::CountQuantile, 0.25) == (std::vector<int64_t>{0, 1, 2, 3, 4, 5, 6}));
}

TEST(marker_row_rules_and_seurat_fold_changes) {
  // 43 cells, 8 features: group 0 (13 cells), group 1 (28 cells), group 2 (2 cells).
  std::vector<int32_t> groups(43);
  std::vector<Triplet> t;
  uint64_t state = 99;
  auto next = [&]() {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state >> 11) / 9007199254740992.0;
  };
  for (int i = 0; i < 43; ++i) {
    groups[i] = i < 13 ? 0 : i < 41 ? 1 : 2;
    for (int j = 0; j < 8; ++j) {
      const double detect = j == 0 ? 0.9 : j == 1 ? (groups[i] == 0 ? 0.8 : 0.15) : j == 2 ? 0.02 : j == 3 ? 0.5 : 0.3;
      if (next() >= detect) continue;
      const double shift = (j == 1 || j == 4) && groups[i] == 0 ? 1.5 : j == 5 && groups[i] == 1 ? 0.8 : 0.0;
      t.push_back({i, j, static_cast<float>(0.2 + shift + 1.5 * next())});
    }
  }
  const CsrMatrix x = csr_from_triplets(43, 8, t);
  MarkerOptions plain;
  plain.top = 0;
  plain.continuity_correct = true;
  plain.fold_change = FoldChange::Log1pSum;
  const MarkerResult all = wilcoxon_markers(x, groups, 3, plain);
  CHECK_EQ(all.rows.size(), size_t(24));
  CHECK(all.record.find("rows") == nullptr);  // the record of earlier builds
  MarkerOptions rules = plain;
  rules.min_pct = 0.3;
  rules.round_pct = true;
  rules.logfc_threshold = 0.25;
  rules.max_pval = 0.2;
  rules.min_cells_group = 3;
  const MarkerResult listed = wilcoxon_markers(x, groups, 3, rules);
  std::set<std::pair<int, int>> want;
  for (const auto& r : all.rows) {
    if (r.group == 2) continue;  // two cells
    const double a = r_round3(r.pct_in), b = r_round3(r.pct_out);
    if (a < 0.3 && b < 0.3) continue;
    if (!(std::fabs(r.logfc) >= 0.25) || !(r.pval < 0.2)) continue;
    want.insert({r.group, r.feature});
  }
  CHECK(!want.empty() && want.size() < 16);
  std::set<std::pair<int, int>> got;
  for (const auto& r : listed.rows) {
    got.insert({r.group, r.feature});
    const auto same = std::find_if(all.rows.begin(), all.rows.end(),
                                   [&](const MarkerRow& q) { return q.group == r.group && q.feature == r.feature; });
    CHECK(same != all.rows.end());
    CHECK(r.pval == same->pval && r.padj == same->padj && r.z == same->z && r.logfc == same->logfc);  // computed before the rules
    CHECK(r.pct_in == r_round3(same->pct_in) && r.pct_out == r_round3(same->pct_out));
  }
  CHECK(got == want);
  CHECK(listed.record.find("rows") != nullptr);
  // --marker-top counts the rows listed.
  rules.top = 1;
  const MarkerResult first = wilcoxon_markers(x, groups, 3, rules);
  std::set<int> first_groups;
  for (const auto& r : first.rows) CHECK(first_groups.insert(r.group).second);
  for (const auto& w : want) CHECK(first_groups.count(w.first) == 1);
  // The two fold changes of Seurat 5: of expm1 of the values, and of the values.
  double sum_in = 0, sum_out = 0, raw_in = 0, raw_out = 0;
  for (int64_t i = 0; i < 43; ++i)
    for (int64_t k = x.indptr[i]; k < x.indptr[i + 1]; ++k)
      if (x.indices[k] == 1) {
        (groups[i] == 0 ? sum_in : sum_out) += std::expm1(static_cast<double>(x.data[k]));
        (groups[i] == 0 ? raw_in : raw_out) += x.data[k];
      }
  auto logfc_of = [&](const MarkerResult& m) {
    for (const auto& r : m.rows)
      if (r.group == 0 && r.feature == 1) return r.logfc;
    return std::nan("");
  };
  CHECK(std::fabs(logfc_of(all) - (std::log2((sum_in + 1) / 13) - std::log2((sum_out + 1) / 30))) < 1e-12);
  MarkerOptions values = plain;
  values.fold_change = FoldChange::ValueSum;
  CHECK(std::fabs(logfc_of(wilcoxon_markers(x, groups, 3, values)) - (std::log2((raw_in + 1) / 13) - std::log2((raw_out + 1) / 30))) < 1e-12);
}

TEST(package_default_options_pass_the_run_stage_validation) {
  // The count driver validates forwarded run options through this entry point, without inputs.
  const std::map<std::string, std::string> base = {{"out-dir", "unused"}, {"input-h5mu", "unused.h5mu"}};
  auto run_with = [&](std::map<std::string, std::string> extra) {
    extra.insert(base.begin(), base.end());
    try {
      validate_pipeline_options(Args(extra));
      return true;
    } catch (const Error&) {
      return false;
    }
  };
  // Every compatibility value of the run stage together, as the defaults ladder gives them.
  CHECK(run_with({{"qc-compat", "signac"}, {"doublet-compat", "doubletfinder"}, {"rna-compat", "seurat5"},
                  {"peak-compat", "signac"}, {"atac-compat", "signac"}, {"cluster-compat", "seurat5"},
                  {"joint-compat", "seurat5"}, {"protein-compat", "dsb"}, {"marker-compat", "seurat5"}, {"seed", "3"}}));
  // The components the neighbours read.
  CHECK(run_with({{"neighbor-dims", "10"}}));
  CHECK(run_with({{"neighbor-dims", "all"}}));
  CHECK(!run_with({{"neighbor-dims", "0"}}));
  CHECK(!run_with({{"neighbor-dims", "ten"}}));
  // The lines of the nucleosome signal.
  CHECK(run_with({{"qc-nucleosome-signal", "signac"}, {"qc-nucleosome-lines", "cells:5000"}}));
  CHECK(run_with({{"qc-nucleosome-signal", "signac"}, {"qc-nucleosome-lines", "15055000"}}));
  CHECK(run_with({{"qc-compat", "signac"}, {"qc-nucleosome-lines", "all"}}));
  CHECK(run_with({{"qc-compat", "signac"}, {"qc-nucleosome-signal", "suite"}}));  // the value's limit does not apply
  CHECK(run_with({{"qc-sample-key", "auto-capture"}}));
  CHECK(run_with({{"qc-compat", "signac"}, {"qc-sample-key", "auto"}}));
  CHECK(!run_with({{"qc-sample-key", "captures"}}));
  CHECK(run_with({{"doublet-compat", "doubletfinder"}, {"doublet-sample-key", "auto-capture"}}));
  CHECK(run_with({{"doublet-compat", "doubletfinder"}, {"doublet-sample-key", "auto"}}));
  CHECK(!run_with({{"doublet-compat", "doubletfinder"}, {"doublet-sample-key", "captures"}}));
  CHECK(!run_with({{"qc-nucleosome-lines", "1000"}}));                            // needs Signac's definition
  CHECK(!run_with({{"qc-nucleosome-signal", "signac"}, {"qc-nucleosome-lines", "cells:0"}}));
  CHECK(!run_with({{"qc-compat", "signac"}, {"samples", "sheet.tsv"}, {"input-h5mu", ""}}));
  // Peaks on the whole fragment input, and the earlier call as explicit options beside the value.
  CHECK(run_with({{"peak-calling", "all-fragments"}, {"peak-pileup", "shifted-tag"}, {"peak-mito-fragments", "include"}}));
  CHECK(!run_with({{"peak-calling", "all-fragments"}}));
  CHECK(!run_with({{"peak-compat", "signac"}, {"peak-mito-fragments", "exclude"}}));
  CHECK(run_with({{"peak-compat", "signac"}, {"peak-calling", "cluster"}, {"peak-pvalue", "1e-5"}, {"peak-gsize", "hs"}}));
  CHECK(!run_with({{"peak-calling", "every-fragment"}}));
  // Gene activity.
  CHECK(run_with({{"gene-activity-max-width", "500000"}, {"gene-activity-counting", "fragment"}}));
  CHECK(run_with({{"peak-compat", "signac"}, {"gene-activity-max-width", "none"}, {"gene-activity-counting", "paired-insertion"}}));
  CHECK(!run_with({{"gene-activity-max-width", "0"}}));
  CHECK(!run_with({{"gene-activity-counting", "overlap"}}));
  // The kept peaks and the LSI components.
  CHECK(run_with({{"atac-features", "count-percentile"}, {"atac-feature-value", "0.05"}}));
  CHECK(run_with({{"atac-compat", "signac"}, {"atac-lsi-drop-first", "rule"}, {"lsi-depth-cor-max", "0.5"}}));
  CHECK(!run_with({{"atac-compat", "signac"}, {"lsi-depth-cor-max", "0.5"}}));  // the value keeps components by position
  CHECK(!run_with({{"atac-compat", "signac"}, {"atac-n-comps", "1"}}));
  // The annotation neighbours of the DoubletFinder caller.
  CHECK(run_with({{"doublet-compat", "doubletfinder"}, {"doublet-cluster-knn", "exact"}, {"doublet-loess-cut", "before"},
                  {"doublet-pca-extra-work", "auto"}}));
  CHECK(run_with({{"doublets", "doubletfinder"}, {"doublet-cluster-knn", "annoy"}}));
  CHECK(!run_with({{"doublet-cluster-knn", "annoy"}}));  // needs the DoubletFinder caller
  CHECK(!run_with({{"doublet-compat", "doubletfinder"}, {"doublet-cluster-knn", "hnsw"}}));
  // Protein scaling.
  CHECK(run_with({{"protein-pca-scale", "yes"}, {"protein-pca-clip", "10"}}));
  CHECK(run_with({{"protein-compat", "dsb"}, {"protein-pca-scale", "no"}, {"protein-n-pcs", "30"}}));
  CHECK(!run_with({{"protein-pca-clip", "10"}}));  // clips z-scores
  CHECK(!run_with({{"protein-pca-scale", "yes"}, {"protein-pca-clip", "-1"}}));
  // The rows and the fold change of the marker tables.
  CHECK(run_with({{"marker-min-pct", "0.01"}, {"marker-logfc-threshold", "0.1"}, {"marker-max-pval", "0.01"},
                  {"marker-min-cells-group", "3"}, {"marker-fold-change", "seurat5"}, {"marker-pct-round", "3"}}));
  CHECK(run_with({{"marker-compat", "seurat5"}, {"atac-markers", "lr"}, {"marker-max-pval", "none"}, {"marker-top", "100"}}));
  CHECK(!run_with({{"marker-fold-change", "seurat4"}}));
  CHECK(!run_with({{"marker-pct-round", "2"}}));
  CHECK(!run_with({{"marker-max-pval", "0"}}));
  CHECK(!run_with({{"marker-min-pct", "2"}}));
  CHECK(!run_with({{"marker-logfc-threshold", "-1"}}));
  // Double-precision values for the RNA decomposition and for the marker tests.
  CHECK(run_with({{"rna-pca-precision", "double"}}));
  CHECK(run_with({{"rna-compat", "seurat5"}, {"rna-pca-precision", "single"}}));
  CHECK(!run_with({{"rna-pca-precision", "half"}}));
  CHECK(!run_with({{"rna-pca-precision", "double"}, {"rna-reduction", "none"}}));
  CHECK(run_with({{"rna-compat", "seurat5"}, {"rna-reduction", "none"}}));  // the value's precision does not apply
  CHECK(run_with({{"marker-precision", "double"}}));
  CHECK(run_with({{"marker-precision", "rank-single"}}));
  CHECK(!run_with({{"marker-precision", "quad"}}));
  CHECK(run_with({{"marker-ties", "below-largest"}}));
  CHECK(!run_with({{"marker-ties", "none"}}));
  // The scanpy values and the single options behind them.
  CHECK(run_with({{"rna-compat", "scanpy"}, {"cluster-compat", "scanpy"}, {"marker-compat", "scanpy"}, {"seed", "3"}}));
  CHECK(run_with({{"rna-compat", "scanpy"}, {"rna-n-hvg", "2000"}}));                                 // the tutorial's n_top_genes
  CHECK(run_with({{"rna-compat", "scanpy"}, {"rna-pca-scale", "yes"}}));                              // scale() at its defaults
  CHECK(run_with({{"rna-compat", "scanpy"}, {"rna-pca-scale", "yes"}, {"rna-pca-clip", "10"}}));      // the legacy tutorial's scale(max_value = 10)
  CHECK(!run_with({{"rna-compat", "seurat5"}, {"rna-pca-solver", "exact"}}));                         // the exact solver centres
  CHECK(run_with({{"rna-compat", "scanpy"}, {"rna-hvg", "seurat-v3"}, {"rna-gene-min-cells", "0"}}));
  CHECK(run_with({{"rna-compat", "scanpy"}, {"rna-target-sum", "10000"}, {"rna-sum-stripes", "4"}}));
  CHECK(run_with({{"rna-compat", "scanpy"}, {"rna-norm", "none"}, {"rna-hvg", "vst"}}));              // the value's arithmetic and solver do not apply
  CHECK(run_with({{"rna-compat", "scanpy"}, {"rna-pca-solver", "irlba"}, {"rna-pca-scale", "yes"}, {"rna-pca-clip", "10"}}));
  CHECK(!run_with({{"rna-compat", "scanpy"}, {"rna-pca-clip", "10"}}));                               // the value does not scale, and the clip is of z-scores
  CHECK(!run_with({{"rna-compat", "scanpy"}, {"rna-pca-start", "r"}}));
  CHECK(!run_with({{"rna-compat", "scanpy"}, {"rna-pca-precision", "double"}}));
  CHECK(!run_with({{"rna-compat", "scanpy"}, {"marker-precision", "double"}}));                       // scanpy's arithmetic has no values before rounding
  CHECK(!run_with({{"rna-compat", "scipy"}}));
  CHECK(run_with({{"rna-target-sum", "median"}}));
  CHECK(run_with({{"rna-norm-arith", "scanpy"}, {"rna-gene-min-cells", "3"}}));
  CHECK(!run_with({{"rna-norm-arith", "scanpy"}, {"rna-norm", "none"}, {"rna-hvg", "vst"}}));
  CHECK(!run_with({{"rna-norm-arith", "float"}}));
  CHECK(!run_with({{"rna-gene-min-cells", "-1"}}));
  CHECK(run_with({{"rna-hvg", "seurat"}}));                                                           // 2,000 genes by normalized dispersion
  CHECK(run_with({{"rna-hvg", "seurat"}, {"rna-n-hvg", "0"}, {"rna-hvg-min-mean", "0.02"}, {"rna-hvg-max-mean", "4"}, {"rna-hvg-min-disp", "1"}}));
  CHECK(!run_with({{"rna-hvg", "seurat"}, {"rna-norm", "none"}}));
  CHECK(!run_with({{"rna-hvg-min-disp", "1"}}));                                                      // a cut-off of the seurat flavour
  CHECK(run_with({{"rna-hvg", "seurat-v3"}, {"rna-n-hvg", "3000"}}));
  CHECK(!run_with({{"rna-hvg", "seurat-v3"}, {"rna-n-hvg", "0"}}));
  CHECK(!run_with({{"rna-hvg", "seurat_v3"}}));
  CHECK(!run_with({{"rna-sum-stripes", "0"}}));
  CHECK(run_with({{"rna-pca-scale", "no"}}));                                                         // the suite's clip does not apply
  CHECK(!run_with({{"rna-pca-scale", "no"}, {"rna-pca-clip", "10"}}));
  CHECK(run_with({{"rna-pca-solver", "exact"}, {"rna-pca-clip", "0"}}));
  CHECK(run_with({{"rna-pca-solver", "exact"}}));                                                     // with this command's scaling and clip of 10
  CHECK(!run_with({{"rna-pca-solver", "exact"}, {"rna-pca-center", "no"}}));
  CHECK(!run_with({{"rna-pca-solver", "exact"}, {"rna-pca-clip", "0"}, {"rna-reduction", "none"}}));
  CHECK(!run_with({{"rna-pca-solver", "arpack"}}));
  CHECK(run_with({{"rna-embedding-precision", "single"}}));
  CHECK(!run_with({{"rna-embedding-precision", "half"}}));
  // Neighbours and graph.
  CHECK(run_with({{"knn-method", "scanpy"}, {"knn-k", "14"}, {"pynndescent-trees", "12"}, {"pynndescent-iters", "auto"},
                  {"pynndescent-threads", "4"}, {"graph-fuzzy-arith", "umap-learn"}}));
  CHECK(run_with({{"graph-fuzzy-arith", "umap-learn"}, {"knn-method", "exact"}}));
  CHECK(run_with({{"cluster-compat", "scanpy"}, {"graph", "snn"}}));                                  // the value's arithmetic does not apply
  CHECK(run_with({{"cluster-compat", "scanpy"}, {"knn-method", "exact"}, {"leiden-engine", "reference"}, {"resolution", "0.8"}}));
  CHECK(!run_with({{"graph-fuzzy-arith", "umap-learn"}, {"graph", "snn"}}));
  CHECK(!run_with({{"graph-fuzzy-arith", "umap"}}));
  CHECK(!run_with({{"pynndescent-trees", "12"}}));                                                    // needs the scanpy search
  CHECK(!run_with({{"cluster-compat", "scanpy"}, {"knn-method", "annoy"}, {"pynndescent-threads", "2"}}));
  CHECK(!run_with({{"knn-method", "scanpy"}, {"pynndescent-trees", "0"}}));
  CHECK(!run_with({{"knn-method", "scanpy"}, {"pynndescent-threads", "0"}}));
  CHECK(!run_with({{"cluster-compat", "scanpy"}, {"seed", "4294967296"}}));                           // numpy's seeds end at 2^32 - 1
  CHECK(run_with({{"cluster-compat", "scanpy"}, {"seed", "4294967295"}}));
  CHECK(!run_with({{"cluster-compat", "leidenalg"}}));
  // The Leiden engines of the Python packages and their single options.
  CHECK(run_with({{"leiden-engine", "leidenalg"}}));                                                  // scanpy's default call
  CHECK(run_with({{"leiden-engine", "leidenalg"}, {"leiden-iterations", "2"}, {"resolution", "0.5"}, {"cluster-weights", "unit"}}));
  CHECK(run_with({{"leiden-engine", "leidenalg"}, {"leiden-iterations", "until-stable"}, {"seed", "4294967296"}}));
  CHECK(run_with({{"leiden-engine", "igraph"}}));                                                     // leiden(flavor = "igraph")
  CHECK(run_with({{"cluster-compat", "scanpy"}, {"leiden-engine", "igraph"}, {"leiden-iterations", "2"}}));  // the tutorial's call
  CHECK(run_with({{"leiden-engine", "igraph"}, {"leiden-generator", "python"}, {"leiden-numbering", "size"},
                  {"leiden-min-cluster-size", "5"}, {"cluster-weights", "unit"}, {"seed", "4294967296"}}));  // SnapATAC2's call
  CHECK(run_with({{"leiden-engine", "igraph"}, {"leiden-generator", "numpy"}, {"leiden-numbering", "size"}, {"seed", "4294967295"}}));
  CHECK(run_with({{"cluster-compat", "scanpy"}, {"cluster", "louvain"}}));
  CHECK(run_with({{"cluster-compat", "scanpy"}, {"leiden-engine", "gve"}, {"leiden-rounds", "1"}}));
  CHECK(!run_with({{"leiden-engine", "leidenalg012"}}));
  CHECK(!run_with({{"leiden-iterations", "2"}}));                                                     // read by the two engines only
  CHECK(!run_with({{"leiden-engine", "seurat5"}, {"leiden-iterations", "2"}}));
  CHECK(!run_with({{"cluster-compat", "scanpy"}, {"leiden-engine", "gve"}, {"leiden-iterations", "2"}}));
  CHECK(!run_with({{"leiden-engine", "leidenalg"}, {"leiden-iterations", "0"}}));
  CHECK(!run_with({{"leiden-engine", "leidenalg"}, {"leiden-iterations", "-1"}}));
  CHECK(!run_with({{"leiden-engine", "igraph"}, {"leiden-iterations", "twice"}}));
  CHECK(!run_with({{"leiden-engine", "leidenalg"}, {"leiden-generator", "numpy"}}));                  // options of the igraph engine
  CHECK(!run_with({{"leiden-engine", "leidenalg"}, {"leiden-numbering", "size"}}));
  CHECK(!run_with({{"cluster-compat", "scanpy"}, {"leiden-min-cluster-size", "5"}}));
  CHECK(!run_with({{"leiden-engine", "igraph"}, {"leiden-generator", "mt19937"}}));
  CHECK(!run_with({{"leiden-engine", "igraph"}, {"leiden-numbering", "first"}}));
  CHECK(!run_with({{"leiden-engine", "igraph"}, {"leiden-min-cluster-size", "5"}}));                  // needs the numbering by size
  CHECK(!run_with({{"leiden-engine", "igraph"}, {"leiden-numbering", "size"}, {"leiden-min-cluster-size", "-1"}}));
  CHECK(!run_with({{"leiden-engine", "igraph"}, {"leiden-numbering", "size"}, {"leiden-min-cluster-size", "5"},
                   {"cluster-singletons", "merge"}}));
  CHECK(!run_with({{"leiden-engine", "igraph"}, {"seed", "4294967296"}}));                            // numpy's seeds end at 2^32 - 1
  CHECK(!run_with({{"leiden-engine", "leidenalg"}, {"cluster-self-loops", "yes"}}));                  // no self-edges
  CHECK(!run_with({{"leiden-engine", "igraph"}, {"cluster-self-loops", "yes"}}));
  CHECK(!run_with({{"cluster-compat", "seurat5"}, {"leiden-engine", "leidenalg"}}));                  // the value sets self-edges
  CHECK(run_with({{"cluster-compat", "seurat5"}, {"leiden-engine", "leidenalg"}, {"cluster-self-loops", "no"}}));
  CHECK(!run_with({{"leiden-engine", "leidenalg"}, {"cluster-parallel", "yes"}}));
  // Marker tables.
  CHECK(run_with({{"markers", "t-test"}}));
  CHECK(run_with({{"marker-tie-correct", "no"}, {"marker-order", "numpy"}, {"marker-fold-change", "scanpy"}, {"marker-top", "0"}}));
  CHECK(run_with({{"marker-compat", "scanpy"}, {"markers", "wilcoxon"}}));                            // the tutorial's method
  CHECK(run_with({{"marker-compat", "scanpy"}, {"marker-order", "z"}, {"marker-fold-change", "suite"}, {"marker-top", "100"}}));
  CHECK(run_with({{"marker-fold-change", "scanpy"}}));
  CHECK(run_with({{"marker-compat", "scanpy"}, {"markers", "none"}}));
  CHECK(!run_with({{"marker-order", "numpy"}}));                                                      // needs one of scanpy's tests
  CHECK(!run_with({{"markers", "t-test"}, {"marker-continuity", "yes"}}));
  CHECK(!run_with({{"markers", "t-test"}, {"marker-min-pct", "0.1"}}));                               // row rules of the Wilcoxon tables
  CHECK(!run_with({{"marker-tie-correct", "no"}, {"marker-ties", "below-largest"}}));
  CHECK(!run_with({{"marker-fold-change", "scanpy"}, {"marker-logfc-threshold", "0.1"}}));
  CHECK(!run_with({{"marker-compat", "seurat5"}, {"markers", "t-test"}}));
  CHECK(!run_with({{"markers", "welch"}}));
  CHECK(!run_with({{"marker-order", "score"}}));
  CHECK(!run_with({{"marker-compat", "rank_genes_groups"}}));
  // The SnapATAC2 values and the single options behind them.
  CHECK(run_with({{"qc-compat", "snapatac2"}, {"atac-compat", "snapatac2"}, {"peak-compat", "snapatac2"},
                  {"joint-compat", "snapatac2"}, {"seed", "3"}}));
  // The whole Python path: scanpy's values for RNA beside SnapATAC2's for ATAC, peaks and the joint step.
  CHECK(run_with({{"qc-compat", "snapatac2"}, {"rna-compat", "scanpy"}, {"cluster-compat", "scanpy"}, {"marker-compat", "scanpy"},
                  {"atac-compat", "snapatac2"}, {"peak-compat", "snapatac2"}, {"joint-compat", "snapatac2"}, {"seed", "1"}}));
  CHECK(run_with({{"qc-compat", "snapatac2"}}));                                                      // each value alone
  CHECK(run_with({{"atac-compat", "snapatac2"}}));
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"peak-compat", "snapatac2"}}));
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"joint-compat", "snapatac2"}}));
  CHECK(!run_with({{"peak-compat", "snapatac2"}}));                                                   // its groups are the ATAC clusters of the tile reduction
  CHECK(run_with({{"peak-compat", "snapatac2"}, {"peak-groups", "rna-leiden"}}));
  CHECK(!run_with({{"joint-compat", "snapatac2"}}));                                                  // multi_spectral reads the tiles of the reduction
  CHECK(!run_with({{"qc-compat", "snapatac"}}));
  CHECK(!run_with({{"atac-compat", "snapatac"}}));
  CHECK(!run_with({{"peak-compat", "macs3"}}));
  CHECK(!run_with({{"joint-compat", "multi_spectral"}}));
  // Sequences, import minimum and the nucleosome criterion.
  CHECK(run_with({{"atac-sequences", "primary"}, {"atac-sequence-order", "bytes"}, {"atac-import-min-fragments", "200"},
                  {"qc-tsse", "snapatac2"}, {"max-nucleosome-signal", "none"}}));
  CHECK(run_with({{"max-nucleosome-signal", "4"}}));
  CHECK(run_with({{"qc-compat", "snapatac2"}, {"max-nucleosome-signal", "2"}, {"atac-import-min-fragments", "0"}}));
  CHECK(!run_with({{"qc-tsse", "snapatac2"}}));                                                       // needs the byte order
  CHECK(!run_with({{"qc-compat", "snapatac2"}, {"atac-sequence-order", "table"}}));
  CHECK(!run_with({{"atac-sequences", "main"}}));
  CHECK(!run_with({{"atac-sequence-order", "natural"}}));
  CHECK(!run_with({{"atac-import-min-fragments", "-1"}}));
  // The reduction on tiles.
  CHECK(run_with({{"atac-reduction-input", "tiles"}, {"atac-reduction", "spectral"}, {"atac-features", "top-n"},
                  {"atac-feature-value", "500000"}}));
  CHECK(run_with({{"atac-reduction-input", "tiles"}, {"atac-reduction", "spectral-arpack"}, {"atac-features", "snapatac2"},
                  {"atac-feature-value", "100000"}, {"atac-n-comps", "20"}}));
  CHECK(run_with({{"atac-reduction", "spectral-arpack"}, {"atac-n-comps", "30"}}));                   // the decomposition on the selected peaks
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"atac-reduction", "spectral"}, {"atac-features", "top-n"}}));
  CHECK(!run_with({{"atac-reduction-input", "tiles"}}));                                              // the default reduction is the LSI of peaks
  CHECK(!run_with({{"atac-reduction-input", "tiles"}, {"atac-reduction", "spectral"}, {"tile-matrix", "no"}}));
  CHECK(!run_with({{"atac-features", "snapatac2"}}));                                                 // select_features is on tiles
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"atac-feature-value", "0.05"}}));                   // a number of features
  CHECK(!run_with({{"atac-reduction-input", "bins"}}));
  CHECK(!run_with({{"atac-reduction", "arpack"}}));
  // The ATAC modality's own neighbours and Leiden call.
  CHECK(run_with({{"atac-knn-k", "50"}, {"atac-knn-method", "snapatac2"}}));
  CHECK(run_with({{"atac-knn-k", "30"}, {"atac-knn-method", "exact"}, {"atac-graph", "snn"}}));
  CHECK(run_with({{"atac-knn-method", "snapatac2"}, {"atac-graph", "distances"}, {"atac-leiden-engine", "igraph"},
                  {"atac-cluster-weights", "unit"}, {"atac-leiden-generator", "python"}, {"atac-leiden-numbering", "size"},
                  {"atac-leiden-min-cluster-size", "5"}, {"atac-leiden-iterations", "until-stable"}, {"seed", "4294967296"}}));
  CHECK(run_with({{"cluster-compat", "scanpy"}, {"atac-leiden-engine", "igraph"}, {"atac-leiden-iterations", "2"}}));
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"atac-knn-k", "15"}, {"atac-leiden-min-cluster-size", "0"}}));
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"cluster", "none"}, {"peak-groups", "auto"}}));
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"cluster", "kmeans"}}));
  CHECK(!run_with({{"atac-graph", "distances"}}));                                                    // the matrix is not symmetric: igraph, unit weights
  CHECK(!run_with({{"atac-graph", "distances"}, {"atac-leiden-engine", "igraph"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"atac-leiden-engine", "leidenalg"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"atac-cluster-weights", "graph"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"cluster", "louvain"}}));
  CHECK(!run_with({{"graph", "distances"}}));                                                         // the modality's option only
  CHECK(!run_with({{"knn-method", "snapatac2"}}));
  CHECK(!run_with({{"atac-knn-method", "kdtree"}}));
  CHECK(!run_with({{"atac-knn-k", "0"}}));
  CHECK(!run_with({{"atac-leiden-engine", "gve"}, {"atac-leiden-iterations", "2"}}));                 // read by the two engines only
  CHECK(!run_with({{"atac-leiden-engine", "leidenalg"}, {"atac-leiden-generator", "python"}}));
  CHECK(!run_with({{"atac-leiden-engine", "igraph"}, {"atac-leiden-min-cluster-size", "5"}}));        // needs the numbering by size
  CHECK(!run_with({{"atac-leiden-engine", "igraph"}, {"atac-leiden-generator", "numpy"}, {"seed", "4294967296"}}));
  CHECK(!run_with({{"atac-leiden-engine", "igraph"}, {"cluster-self-loops", "yes"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"cluster-singletons", "merge"}}));                  // cells without a label
  CHECK(!run_with({{"atac-leiden-engine", "igraph"}, {"cluster-parallel", "yes"}}));
  // Peaks, the peak matrix and the gene matrix.
  CHECK(run_with({{"peak-pileup", "shifted-tag"}, {"peak-tag-ends", "both"}, {"peak-keep-dup", "all"}, {"peak-call-summits", "yes"},
                  {"peak-min-fold", "1"}, {"peak-gsize", "table"}, {"peak-qvalue", "0.05"}}));
  CHECK(run_with({{"atac-sequence-order", "bytes"}, {"peak-merge", "snapatac2"}, {"peak-matrix-order", "merge"}}));
  CHECK(run_with({{"atac-sequence-order", "bytes"}, {"peak-merge", "snapatac2"}}));                   // columns by position
  CHECK(run_with({{"gene-activity", "snapatac2"}, {"gene-activity-upstream", "5000"}}));
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"peak-compat", "snapatac2"}, {"peak-pvalue", "1e-5"}, {"peak-min-fold", "0"}}));
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"peak-compat", "snapatac2"}, {"peak-pileup", "fragment"}}));  // the tag rules do not apply
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"peak-compat", "snapatac2"}, {"gene-activity", "gene-body-promoter"},
                  {"gene-types", "protein_coding"}}));
  CHECK(!run_with({{"peak-tag-ends", "both"}}));                                                      // tags need the shifted-tag pile-up
  CHECK(!run_with({{"peak-call-summits", "yes"}}));
  CHECK(!run_with({{"peak-pileup", "shifted-tag"}, {"peak-tag-ends", "ends"}}));
  CHECK(!run_with({{"peak-pileup", "shifted-tag"}, {"peak-keep-dup", "2"}}));
  CHECK(!run_with({{"peak-pileup", "shifted-tag"}, {"peak-min-fold", "-1"}}));
  CHECK(!run_with({{"peak-compat", "signac"}, {"peak-tag-ends", "both"}}));                           // one call on the whole fragment input
  CHECK(!run_with({{"peak-merge", "snapatac2"}}));                                                    // needs the byte order
  CHECK(!run_with({{"peak-matrix-order", "merge"}}));
  CHECK(!run_with({{"peak-matrix-order", "rows"}}));
  CHECK(!run_with({{"peak-groups", "atac-leiden"}}));                                                 // the ATAC clusters come after the peaks
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"peak-compat", "snapatac2"}, {"cluster", "none"}}));
  CHECK(!run_with({{"gene-activity", "snapatac2"}, {"gene-activity-counting", "fragment"}}));
  CHECK(!run_with({{"gene-activity", "snapatac2"}, {"gene-activity-max-width", "500000"}}));
  CHECK(!run_with({{"gene-activity", "snapatac2"}, {"gene-types", "protein_coding"}}));
  // The joint step.
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"joint", "multi-spectral"}, {"joint-n-comps", "20"}, {"joint-rna-n-hvg", "2000"},
                  {"joint-rna-target-sum", "median"}}) == false);                                     // a number is required
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"joint", "multi-spectral"}, {"joint-n-comps", "20"}, {"joint-rna-n-hvg", "2000"},
                  {"joint-rna-target-sum", "1e4"}, {"joint-knn-k", "30"}, {"joint-knn-method", "exact"}, {"joint-graph", "snn"}}));
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"joint-compat", "snapatac2"}, {"joint-leiden-numbering", "library"},
                  {"joint-leiden-min-cluster-size", "0"}}));
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"joint-compat", "snapatac2"}, {"joint", "wnn"}}));   // the value's call is not read
  CHECK(!run_with({{"joint", "multi-spectral"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"atac-reduction", "none"}, {"joint", "multi-spectral"}}));
  CHECK(!run_with({{"joint-knn-k", "50"}}));                                                          // read by the multi-spectral step
  CHECK(!run_with({{"joint-n-comps", "30"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"joint-compat", "snapatac2"}, {"joint", "wnn"}, {"joint-leiden-engine", "igraph"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"joint-compat", "snapatac2"}, {"joint-n-comps", "0"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"joint-compat", "snapatac2"}, {"joint-rna-n-hvg", "0"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"joint-compat", "snapatac2"}, {"joint-graph", "fuzzy"}, {"joint-leiden-engine", "igraph"},
                   {"joint-leiden-generator", "numpy"}, {"seed", "4294967296"}}));
  CHECK(!run_with({{"joint", "spectral"}}));
  // SnapATAC2's doublet step: the value, the caller and its single options.
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"seed", "3"}}));
  // The whole Python path from the input cells: scanpy's values for RNA, SnapATAC2's for the rest.
  CHECK(run_with({{"qc-compat", "snapatac2"}, {"rna-compat", "scanpy"}, {"cluster-compat", "scanpy"}, {"marker-compat", "scanpy"},
                  {"atac-compat", "snapatac2"}, {"peak-compat", "snapatac2"}, {"joint-compat", "snapatac2"},
                  {"doublet-compat", "snapatac2"}, {"atac-marker-compat", "snapatac2"}, {"seed", "1"}}));
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"doublets", "snapatac2"}}));                         // the caller at the functions' defaults
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"doublets", "snapatac2"}, {"doublet-modality", "atac"}, {"doublet-stage", "post-qc"},
                  {"doublet-sim-ratio", "2"}, {"doublet-n-comps", "15"}, {"doublet-neighbors", "auto"}, {"doublet-rate", "0.1"},
                  {"doublet-threshold", "bayesian-mixture"}, {"doublet-probability", "0.5"}, {"doublet-cell-order", "input"},
                  {"doublet-batch-mode", "pooled"}, {"doublet-action", "remove"}, {"doublet-neighbor-rounding", "half-even"},
                  {"doublet-simulation-rounding", "floor"}}));
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-n-comps", "20"}, {"doublet-neighbors", "30"},
                  {"doublet-rate", "0.06"}, {"doublet-sim-ratio", "3"}, {"doublet-probability", "0.9"}, {"doublet-action", "flag"},
                  {"doublet-cell-order", "barcodes"}}));
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-threshold", "0.25"}}));  // filter_doublets' score_threshold
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublets", "none"}}));
  CHECK(run_with({{"atac-reduction-input", "tiles"}, {"atac-reduction", "spectral"}, {"atac-features", "snapatac2"},
                  {"atac-feature-value", "500000"}, {"doublets", "snapatac2"}}));                     // the tiles of select_features suffice
  CHECK(run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"seed", "4294967295"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"seed", "4294967296"}}));  // numpy's seeds end at 2^32 - 1
  CHECK(!run_with({{"doublet-compat", "snapatac2"}}));                                                // reads the tiles select_features chose
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"atac-features", "top-n"}, {"doublet-compat", "snapatac2"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-stage", "pre-qc"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-modality", "rna"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-batch-mode", "separate"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublets", "snapatac2"}, {"doublet-rate", "auto"}}));  // the loading rule of the other callers
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-neighbors", "0"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-n-comps", "0"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-probability", "1.5"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-threshold", "minimum"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-threshold", "0.3"}, {"doublet-probability", "0.5"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-cell-order", "file"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-neighbor-rounding", "half-away"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-simulation-rounding", "nearest"}}));
  CHECK(!run_with({{"atac-compat", "snapatac2"}, {"doublet-compat", "snapatac2"}, {"doublet-gene-selection", "vscore"}}));  // an RNA option
  CHECK(!run_with({{"doublet-probability", "0.5"}}));                                                 // read by the SnapATAC2 caller
  CHECK(!run_with({{"doublet-cell-order", "input"}}));
  CHECK(!run_with({{"doublets", "scrublet"}, {"doublet-threshold", "bayesian-mixture"}}));
  CHECK(!run_with({{"doublet-compat", "scrublet"}, {"doublet-probability", "0.5"}}));
  CHECK(!run_with({{"doublet-compat", "snapatac"}}));
  CHECK(!run_with({{"doublets", "snapatac"}}));
  // Marker regions: the peak-marker step and its own value.
  CHECK(run_with({{"atac-markers", "rpkm-zscore"}}));
  CHECK(run_with({{"atac-markers", "rpkm-zscore"}, {"atac-marker-pvalue", "0.05"}, {"atac-marker-groups", "rna"}}));
  CHECK(run_with({{"atac-markers", "rpkm-zscore"}, {"atac-marker-groups", "joint,atac,obs:cell_type"}}));
  CHECK(run_with({{"atac-marker-compat", "snapatac2"}}));
  CHECK(run_with({{"marker-compat", "scanpy"}, {"atac-marker-compat", "snapatac2"}}));                // scanpy's tables and SnapATAC2's regions
  CHECK(run_with({{"marker-compat", "seurat5"}, {"atac-marker-compat", "snapatac2"}}));               // the peak value is applied last
  CHECK(run_with({{"atac-marker-compat", "snapatac2"}, {"atac-markers", "lr"}}));                     // an option beside the value
  CHECK(run_with({{"atac-marker-compat", "snapatac2"}, {"atac-marker-groups", "joint"}, {"atac-marker-pvalue", "1"}}));
  CHECK(!run_with({{"atac-marker-pvalue", "0.01"}}));                                                 // read by rpkm-zscore
  CHECK(!run_with({{"atac-marker-groups", "joint"}}));
  CHECK(!run_with({{"atac-marker-compat", "snapatac2"}, {"atac-markers", "lr"}, {"atac-marker-pvalue", "0.01"}}));
  CHECK(!run_with({{"atac-marker-compat", "snapatac2"}, {"atac-marker-pvalue", "0"}}));
  CHECK(!run_with({{"atac-marker-compat", "snapatac2"}, {"atac-marker-groups", "tiles"}}));
  CHECK(!run_with({{"atac-marker-compat", "snapatac2"}, {"atac-marker-groups", "obs:"}}));
  CHECK(!run_with({{"atac-marker-compat", "snapatac2"}, {"atac-marker-min-pct", "0.05"}}));           // a rule of the tests of cells
  CHECK(!run_with({{"atac-marker-compat", "marker_regions"}}));
  CHECK(!run_with({{"atac-markers", "zscore"}}));
}

#include "msa/regulatory.hpp"

TEST(snapatac2_enrichment_options_pass_the_regulatory_validation) {
  // The regulatory command's validation entry point, without inputs: the path of SnapATAC2's group enrichment.
  auto regulatory_with = [&](std::map<std::string, std::string> options) {
    options.insert({{"out-dir", "unused"}, {"fasta", "unused.fa"}});
    try {
      validate_regulatory_options(Args(options));
      return true;
    } catch (const Error&) {
      return false;
    }
  };
  CHECK(regulatory_with({{"enrichment-compat", "snapatac2"}, {"enrichment-regions", "regions.tsv"}}));
  CHECK(regulatory_with({{"enrichment-compat", "snapatac2"}, {"input", "run/analysis.h5mu"}}));        // the run's marker regions
  CHECK(regulatory_with({{"enrichment", "snapatac2"}, {"enrichment-regions", "regions.tsv"}, {"motif-pvalue", "0.00001"},
                         {"enrichment-probabilities", "six-decimals"}, {"motif-collection", "jaspar2026"}, {"threads", "4"}}));
  CHECK(regulatory_with({{"enrichment-compat", "snapatac2"}, {"enrichment-regions", "regions.tsv"}, {"motifs", "motifs.meme"}}));
  CHECK(regulatory_with({{"enrichment-compat", "snapatac2"}, {"enrichment-regions", "regions.tsv"}, {"motifs", "counts.jaspar"},
                         {"enrichment-probabilities", "exact"}, {"motif-pvalue", "0.0001"}}));
  CHECK(regulatory_with({{"enrichment-compat", "none"}, {"input", "analysis.h5mu"}}));                 // the command's own stage
  CHECK(!regulatory_with({{"enrichment-compat", "snapatac2"}}));                                      // no regions and no run
  CHECK(!regulatory_with({{"enrichment-compat", "snapatac2"}, {"enrichment", "suite"}, {"input", "analysis.h5mu"}}));
  CHECK(!regulatory_with({{"enrichment-regions", "regions.tsv"}, {"input", "analysis.h5mu"}}));        // read by the SnapATAC2 path
  CHECK(!regulatory_with({{"enrichment-probabilities", "exact"}, {"input", "analysis.h5mu"}}));
  CHECK(!regulatory_with({{"enrichment-compat", "snapatac2"}, {"enrichment-regions", "regions.tsv"}, {"motifs", "motifs.meme"},
                          {"enrichment-probabilities", "exact"}}));                                   // a MEME file holds probabilities
  CHECK(!regulatory_with({{"enrichment-compat", "snapatac2"}, {"enrichment-regions", "regions.tsv"}, {"enrichment-probabilities", "five"}}));
  CHECK(!regulatory_with({{"enrichment-compat", "snapatac2"}, {"enrichment-regions", "regions.tsv"}, {"motif-pvalue", "0"}}));
  CHECK(!regulatory_with({{"enrichment-compat", "snapatac2"}, {"enrichment-regions", "regions.tsv"}, {"motif-collection", "jaspar2024"}}));
  CHECK(!regulatory_with({{"enrichment-compat", "snapatac2"}, {"enrichment-regions", "regions.tsv"}, {"group-column", "wnn_leiden"}}));
  CHECK(!regulatory_with({{"enrichment-compat", "snapatac2"}, {"enrichment-regions", "regions.tsv"}, {"links", "yes"}}));
  CHECK(!regulatory_with({{"enrichment-compat", "homer"}, {"input", "analysis.h5mu"}}));
  CHECK(!regulatory_with({{"enrichment", "hypergeometric"}, {"input", "analysis.h5mu"}}));
}

#include "msa/reduce.hpp"

TEST(double_precision_values_for_the_decomposition_and_the_tests) {
  // 60 cells x 12 genes of counts with unequal totals.
  std::vector<Triplet> t;
  uint64_t state = 7;
  auto next = [&]() {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state >> 11) / 9007199254740992.0;
  };
  for (int i = 0; i < 60; ++i)
    for (int j = 0; j < 12; ++j) {
      const double rate = (j < 4 && i < 30) || (j >= 8 && i >= 30) ? 6.0 : 1.5;
      // the last gene: counts in six cells, one of them large, so that its z-score is above the clip
      const int count = j == 11 ? (i == 3 ? 400 : (i % 12 == 0 ? 1 : 0)) : static_cast<int>(rate * next() * 2.0);
      if (count > 0) t.push_back({i, j, static_cast<float>(count)});
    }
  const CsrMatrix counts = csr_from_triplets(60, 12, t);
  // shifted_log_values: the stored values before the rounding, for a subset of the columns in the order of select_cols.
  const CsrMatrix x = shifted_log(counts, 1e4);
  const std::vector<int64_t> genes = {0, 2, 3, 5, 8, 9, 10, 11};
  const CsrMatrix xs = select_cols(x, genes);
  const std::vector<double> values = shifted_log_values(counts, 1e4, genes);
  CHECK_EQ(static_cast<int64_t>(values.size()), xs.nnz());
  const auto totals = row_sums(counts);
  double worst = 0;
  bool beyond_single = false;
  for (int64_t r = 0, k = 0; r < xs.n_rows; ++r)
    for (int64_t q = xs.indptr[r]; q < xs.indptr[r + 1]; ++q, ++k) {
      CHECK(static_cast<float>(values[k]) == xs.data[k]);
      worst = std::max(worst, std::fabs(values[k] - xs.data[k]));
      beyond_single |= values[k] != static_cast<double>(xs.data[k]);
    }
  CHECK(beyond_single && worst < 1e-6);
  CHECK(throws([&] { shifted_log_values(counts, 1e4, {3, 2}); }));
  (void)totals;
  // The decomposition from the double values: z-scores with the standard deviation over every cell (n - 1), values
  // above the clip set to it, no centring again; the same from a dense matrix built here.
  PcaOptions opt;
  opt.n_comps = 3;
  opt.clip = 3;
  opt.clip_recenter = false;
  opt.values = &values;
  const Embedding e = pca(xs, opt);
  CHECK(e.record.find("values_precision") != nullptr);
  DenseMatrix z(60, static_cast<int64_t>(genes.size()), 0.0);
  for (int64_t r = 0, k = 0; r < xs.n_rows; ++r)
    for (int64_t q = xs.indptr[r]; q < xs.indptr[r + 1]; ++q, ++k) z.at(r, xs.indices[q]) = values[k];
  int clipped = 0;
  for (int64_t j = 0; j < z.cols; ++j) {
    double mean = 0, ss = 0;
    for (int64_t i = 0; i < 60; ++i) mean += z.at(i, j) / 60;
    for (int64_t i = 0; i < 60; ++i) ss += (z.at(i, j) - mean) * (z.at(i, j) - mean);
    const double sd = std::sqrt(ss / 59);
    for (int64_t i = 0; i < 60; ++i) {
      z.at(i, j) = (z.at(i, j) - mean) / sd;
      if (z.at(i, j) > 3) {
        z.at(i, j) = 3;
        ++clipped;
      }
    }
  }
  CHECK(clipped >= 1);
  PcaOptions dense;
  dense.n_comps = 3;
  dense.center = false;
  dense.scale = false;
  const Embedding d = pca_dense(z, dense);
  for (int c = 0; c < 3; ++c) CHECK(std::fabs(e.singular_values[c] - d.singular_values[c]) < 1e-9 * d.singular_values[0]);
  PcaOptions single = opt;
  single.values = nullptr;
  const Embedding s = pca(xs, single);                               // the single-precision path is another matrix
  CHECK(std::fabs(s.singular_values[0] - e.singular_values[0]) > 0);
  CHECK(std::fabs(s.singular_values[0] - e.singular_values[0]) < 1e-5 * e.singular_values[0]);
  CHECK(s.record.find("values_precision") == nullptr);
  std::vector<double> short_values(values.begin(), values.end() - 1);
  opt.values = &short_values;
  CHECK(throws([&] { pca(xs, opt); }));
  // The Wilcoxon test on double values: values that differ only beyond single precision are tied in the matrix and
  // not in the doubles; Signac's fold change of a peak assay.
  std::vector<Triplet> mt;
  std::vector<double> mv;
  std::vector<int32_t> groups(20);
  for (int i = 0; i < 20; ++i) {
    groups[i] = i < 8 ? 0 : 1;
    const double value = 1.0 + (i % 5) * 0.25 + i * 1e-12;          // five single-precision values, twenty doubles
    mt.push_back({i, 0, static_cast<float>(value)});
    mv.push_back(value);
  }
  const CsrMatrix mx = csr_from_triplets(20, 1, mt);
  MarkerOptions mo;
  mo.top = 0;
  mo.fold_change = FoldChange::PeakMean;
  const MarkerResult tied = wilcoxon_markers(mx, groups, 2, mo);
  mo.values = &mv;
  const MarkerResult untied = wilcoxon_markers(mx, groups, 2, mo);
  CHECK(tied.rows.size() == 2 && untied.rows.size() == 2);
  CHECK(tied.rows[0].pval != untied.rows[0].pval);
  CHECK(untied.record.find("values_precision") != nullptr && tied.record.find("values_precision") == nullptr);
  double in = 0, out = 0;
  for (int i = 0; i < 20; ++i) (groups[i] == 0 ? in : out) += mv[i];
  const double expected = std::log2(in / 8 + 1e-4) - std::log2(out / 12 + 1e-4);
  for (const auto& r : untied.rows)
    if (r.group == 0) CHECK(std::fabs(r.logfc - expected) < 1e-12);
  // The rank sum of the doubles by hand: every value distinct, so the ranks are 1..20 in the order of the values.
  std::vector<int> order(20);
  for (int i = 0; i < 20; ++i) order[i] = i;
  std::sort(order.begin(), order.end(), [&](int a, int b) { return mv[a] < mv[b]; });
  double rank_sum = 0;
  for (int r = 0; r < 20; ++r)
    if (groups[order[r]] == 0) rank_sum += r + 1;
  const double u = rank_sum - 8 * 9 / 2.0, zscore = (u - 48) / std::sqrt(8.0 * 12 * 21 / 12);
  for (const auto& r : untied.rows)
    if (r.group == 0) CHECK(std::fabs(r.z - zscore) < 1e-12);
  // ties_below_largest: the variance without the term of the cells that share the largest value. Twelve cells, the
  // first five in the group: values 1 1 2 3 5 | 2 3 4 5 5 0 0 (two zeros, pairs at 1, 2 and 3, three cells at 5).
  {
    const double v[12] = {1, 1, 2, 3, 5, 2, 3, 4, 5, 5, 0, 0};
    std::vector<Triplet> tt;
    std::vector<int32_t> gg(12);
    for (int i = 0; i < 12; ++i) {
      gg[i] = i < 5 ? 0 : 1;
      if (v[i] != 0) tt.push_back({i, 0, static_cast<float>(v[i])});
    }
    const CsrMatrix tx = csr_from_triplets(12, 1, tt);
    MarkerOptions to;
    to.top = 0;
    to.continuity_correct = true;
    const MarkerResult every = wilcoxon_markers(tx, gg, 2, to);
    to.ties_below_largest = true;
    const MarkerResult below = wilcoxon_markers(tx, gg, 2, to);
    // ranks: zeros 1.5, the ones 3.5, the twos 5.5, the threes 7.5, the four 9, the fives 11
    const double rank_sum = 3.5 + 3.5 + 5.5 + 7.5 + 11, u = rank_sum - 15, delta = u - 17.5 + 0.5;
    const double all_terms = 4 * 6.0 + 24, without_top = 4 * 6.0;      // four pairs (zeros included), one triple
    auto pvalue = [&](double ties) { return std::erfc(std::fabs(delta / std::sqrt(35.0 / 12 * (13 - ties / 132))) / std::sqrt(2.0)); };
    for (const auto& r : every.rows)
      if (r.group == 0) CHECK(std::fabs(r.pval - pvalue(all_terms)) < 1e-14);
    for (const auto& r : below.rows)
      if (r.group == 0) CHECK(std::fabs(r.pval - pvalue(without_top)) < 1e-14 && r.pval != pvalue(all_terms));
    CHECK(below.record.find("tie_term") != nullptr && every.record.find("tie_term") == nullptr);
    // No value above zero: the largest value is the zeros' and every term stays.
    std::vector<Triplet> nt;
    for (int i = 0; i < 12; ++i)
      if (v[i] != 0) nt.push_back({i, 0, static_cast<float>(-v[i])});
    const CsrMatrix nx = csr_from_triplets(12, 1, nt);
    const MarkerResult negative_below = wilcoxon_markers(nx, gg, 2, to);
    to.ties_below_largest = false;
    const MarkerResult negative_every = wilcoxon_markers(nx, gg, 2, to);
    for (size_t i = 0; i < negative_below.rows.size(); ++i) CHECK(negative_below.rows[i].pval == negative_every.rows[i].pval);
  }
  // sum_other_groups: one cell of the group with a value of 70 (expm1 2.5e30) beside values near 1 outside it. The
  // total less the group's sum has lost the other cells; the sums added up give the fold change of the definition.
  {
    std::vector<Triplet> ht;
    std::vector<int32_t> hg(30);
    double in_sum = 0, out_sum = 0;
    for (int i = 0; i < 30; ++i) {
      hg[i] = i < 6 ? 0 : 1;
      const float value = i == 2 ? 70.0f : 0.5f + 0.03f * i;
      ht.push_back({i, 0, value});
      (hg[i] == 0 ? in_sum : out_sum) += std::expm1(static_cast<double>(value));
    }
    const CsrMatrix hx = csr_from_triplets(30, 1, ht);
    MarkerOptions ho;
    ho.top = 0;
    ho.fold_change = FoldChange::Log1pSum;
    const MarkerResult total_less = wilcoxon_markers(hx, hg, 2, ho);
    ho.sum_other_groups = true;
    const MarkerResult added = wilcoxon_markers(hx, hg, 2, ho);
    const double expected_fc = std::log2((in_sum + 1) / 6) - std::log2((out_sum + 1) / 24);
    for (const auto& r : added.rows)
      if (r.group == 0) CHECK(std::fabs(r.logfc - expected_fc) < 1e-12 * std::fabs(expected_fc));
    for (const auto& r : total_less.rows)
      if (r.group == 0) CHECK(std::fabs(r.logfc - expected_fc) > 1.0);
    CHECK(added.record.find("fold_change_sums") != nullptr && total_less.record.find("fold_change_sums") == nullptr);
  }
  // rank_single: the ranks of the doubles rounded to single precision (the ties of the matrix), the fold change of
  // the doubles.
  mo.rank_single = true;
  const MarkerResult rounded = wilcoxon_markers(mx, groups, 2, mo);
  CHECK(rounded.record.find("ranks") != nullptr && untied.record.find("ranks") == nullptr);
  CHECK(rounded.rows.size() == tied.rows.size());
  for (size_t i = 0; i < rounded.rows.size() && i < tied.rows.size(); ++i) {
    CHECK(rounded.rows[i].group == tied.rows[i].group);
    CHECK(rounded.rows[i].pval == tied.rows[i].pval && rounded.rows[i].z == tied.rows[i].z);
    if (rounded.rows[i].group == 0) CHECK(std::fabs(rounded.rows[i].logfc - expected) < 1e-12);
  }
}
