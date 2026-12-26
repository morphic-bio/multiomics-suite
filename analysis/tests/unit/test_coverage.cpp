#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>

#include "msa/bigwig.hpp"
#include "msa/coverage.hpp"
#include "test.hpp"

using namespace msa;

namespace {

std::string scratch(const std::string& name) {
  const auto dir = std::filesystem::temp_directory_path() / "msa_coverage_tests";
  std::filesystem::create_directories(dir);
  return (dir / name).string();
}

std::string bytes(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
}

// Three cells on two chromosomes and the mitochondrial one. Cell 0 and 1 are group 0, cell 2 is in no group.
FragmentStore store() {
  FragmentStore s;
  s.chroms.add("chr2", 1000);
  s.chroms.add("chr1", 505);
  s.chroms.add("chrM", 200);
  s.by_chrom.resize(3);
  const auto add = [&](int chrom, int32_t start, uint16_t length, uint32_t cell, uint16_t count) {
    StoredFragment f;
    f.start = start;
    f.cell = cell;
    f.length = length;
    f.count = count;
    s.by_chrom[static_cast<size_t>(chrom)].push_back(f);
  };
  add(0, 5, 20, 0, 1);     // chr2: insertions at 5 and 24 -> bins 0 and 2
  add(0, 8, 30, 1, 7);     // insertions at 8 and 37 -> bins 0 and 3; seven duplicates count once
  add(0, 100, 15, 2, 1);   // the cell without a group: bins 10 and 11
  add(1, 496, 9, 0, 1);    // chr1: insertions at 496 and 504 -> bins 49 and 50 (the last bin is 5 bases)
  add(2, 50, 10, 1, 1);    // mitochondrial: in the track, outside the scale
  s.n_cells = 3;
  return s;
}

double at(const BigWigReader& r, const std::string& chrom, uint32_t base) {
  for (const auto& it : r.query(chrom, base, base + 1)) return it.value;
  return 0.0;
}

}  // namespace

TEST(coverage_tracks_counts_groups_and_scale) {
  const FragmentStore s = store();
  const std::vector<int32_t> group = {0, 0, -1};
  for (const std::string normalize : {"none", "cpm"}) {
    std::vector<CoverageTrack> tracks(2);
    tracks[0].name = "group_0";
    tracks[0].path = scratch("group_0." + normalize + ".bw");
    tracks[0].group = 0;
    tracks[1].name = "all_cells";
    tracks[1].path = scratch("all." + normalize + ".bw");
    tracks[1].group = -1;
    CoverageOptions o;
    o.normalize = normalize;
    write_coverage_tracks(s, group, &tracks, o);
    CHECK_EQ(tracks[0].cells, static_cast<int64_t>(2));
    CHECK_EQ(tracks[0].fragments, static_cast<uint64_t>(4));
    CHECK_EQ(tracks[0].insertions, static_cast<uint64_t>(6));   // the mitochondrial fragment is not in the scale
    CHECK_EQ(tracks[1].cells, static_cast<int64_t>(3));
    CHECK_EQ(tracks[1].fragments, static_cast<uint64_t>(5));
    CHECK_EQ(tracks[1].insertions, static_cast<uint64_t>(8));
    const double k0 = normalize == "cpm" ? 1e6 / 6 : 1, k1 = normalize == "cpm" ? 1e6 / 8 : 1;
    CHECK_NEAR(tracks[0].scale, k0, 1e-9 * k0);
    const BigWigReader g(tracks[0].path), a(tracks[1].path);
    CHECK_NEAR(at(g, "chr2", 0), 2 * k0, 1e-5 * k0);    // bin 0: one insertion of each cell
    CHECK_NEAR(at(g, "chr2", 9), 2 * k0, 1e-5 * k0);
    CHECK_NEAR(at(g, "chr2", 10), 0, 0);                // bin 1: nothing
    CHECK_NEAR(at(g, "chr2", 24), k0, 1e-5 * k0);
    CHECK_NEAR(at(g, "chr2", 37), k0, 1e-5 * k0);
    CHECK_NEAR(at(g, "chr2", 100), 0, 0);               // the ungrouped cell is not in the group's track
    CHECK_NEAR(at(a, "chr2", 100), k1, 1e-5 * k1);      // and is in the all-cells track
    CHECK_NEAR(at(a, "chr2", 114), k1, 1e-5 * k1);
    CHECK_NEAR(at(g, "chr1", 496), k0, 1e-5 * k0);
    CHECK_NEAR(at(g, "chr1", 504), k0, 1e-5 * k0);      // the short last bin of the chromosome
    const auto last = g.query("chr1", 500, 505);
    CHECK(last.size() == 1 && last[0].start == 490 && last[0].end == 505);   // bins 49 and 50 hold the same count: one interval
    CHECK_NEAR(at(g, "chrM", 50), 2 * k0, 1e-5 * k0);   // both ends of the fragment fall in one bin
    CHECK_EQ(tracks[0].intervals, static_cast<uint64_t>(4));   // chr2: bin 0, bins 2-3 (equal counts, one interval); chr1: one; chrM: one
  }
}

TEST(coverage_tracks_do_not_depend_on_threads) {
  const FragmentStore s = store();
  const std::vector<int32_t> group = {0, 1, 1};
  std::string first[3];
  for (int threads : {1, 4}) {
    std::vector<CoverageTrack> tracks(3);
    for (int k = 0; k < 3; ++k) {
      tracks[static_cast<size_t>(k)].name = "t" + std::to_string(k);
      tracks[static_cast<size_t>(k)].path = scratch("threads" + std::to_string(threads) + "_" + std::to_string(k) + ".bw");
      tracks[static_cast<size_t>(k)].group = k - 1;
    }
    CoverageOptions o;
    o.threads = threads;
    write_coverage_tracks(s, group, &tracks, o);
    for (int k = 0; k < 3; ++k) {
      const std::string b = bytes(tracks[static_cast<size_t>(k)].path);
      CHECK(!b.empty());
      if (threads == 1) first[k] = b;
      else CHECK(b == first[k]);
    }
  }
}

TEST(coverage_groups_under_the_smallest_size_get_no_track) {
  // Group 0: three cells; 1: one; 2: two; 3: none; 4: one. One cell has no group.
  const std::vector<int32_t> group = {0, 0, 0, 1, 2, 2, -1, 4};
  const CoverageGroups two = coverage_groups(group, 2);
  CHECK(two.cells == (std::vector<int64_t>{3, 1, 2, 0, 1}));
  CHECK(two.with_track == (std::vector<int32_t>{0, 2}));
  CHECK(two.without_track == (std::vector<int32_t>{1, 3, 4}));
  const CoverageGroups one = coverage_groups(group, 1);
  CHECK(one.with_track == (std::vector<int32_t>{0, 1, 2, 4}));
  CHECK(one.without_track == (std::vector<int32_t>{3}));
  const CoverageGroups all = coverage_groups(group, 0);   // every label up to the largest, also one without cells
  CHECK(all.with_track == (std::vector<int32_t>{0, 1, 2, 3, 4}));
  CHECK(all.without_track.empty());
  const CoverageGroups none = coverage_groups({-1, -1}, 20);
  CHECK(none.cells.empty() && none.with_track.empty() && none.without_track.empty());
  // At the size itself a group keeps its track.
  CHECK(coverage_groups(group, 3).with_track == (std::vector<int32_t>{0}));
}
