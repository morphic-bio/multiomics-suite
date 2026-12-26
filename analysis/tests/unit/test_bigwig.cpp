#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>

#include "msa/bigwig.hpp"
#include "msa/common.hpp"
#include "test.hpp"

using namespace msa;

namespace {

using Chroms = std::vector<std::pair<std::string, uint32_t>>;
using Signal = std::map<std::string, std::vector<BigWigInterval>>;  // in the byte order of the names

std::string scratch(const std::string& name) {
  const auto dir = std::filesystem::temp_directory_path() / "msa_bigwig_tests";
  std::filesystem::create_directories(dir);
  return (dir / name).string();
}

std::string bytes(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
}

// Runs of signal with gaps: lengths 1..span, values on a small grid, about one base in five skipped.
std::vector<BigWigInterval> runs(Rng& rng, uint32_t length, size_t n, uint32_t span) {
  std::vector<BigWigInterval> out;
  uint32_t at = static_cast<uint32_t>(rng.below(50));
  while (out.size() < n) {
    const uint32_t len = 1 + static_cast<uint32_t>(rng.below(span));
    if (at + len > length) break;
    out.push_back({at, at + len, 0.25f * static_cast<float>(1 + rng.below(400))});
    at += len + (rng.below(5) == 0 ? static_cast<uint32_t>(rng.below(3 * span)) : 0);
  }
  return out;
}

void write(const std::string& path, const Chroms& chroms, const Signal& signal, uint32_t resolution = 10) {
  BigWigWriter w(path, chroms, resolution);
  for (const auto& kv : signal) w.add_chromosome(kv.first, kv.second);
  w.close();
}

bool same(const std::vector<BigWigInterval>& a, const std::vector<BigWigInterval>& b) {
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); ++i)
    if (a[i].start != b[i].start || a[i].end != b[i].end || a[i].value != b[i].value) return false;
  return true;
}

template <typename F>
bool throws(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return true;
  }
  return false;
}

}  // namespace

// The assembly is given in its own order; ids follow the names. One chromosome has no signal.
TEST(bigwig_round_trip_ids_in_name_order) {
  const Chroms chroms = {{"chr1", 5000}, {"chr2", 4000}, {"chr10", 3000}, {"chrX", 2500}, {"chrM", 166}, {"GL000219.1", 900}};
  Signal signal;
  signal["chr1"] = {{0, 10, 1.5f}, {10, 20, 3.0f}, {40, 45, 0.5f}, {4990, 5000, 2.0f}};
  signal["chr10"] = {{100, 300, 7.25f}};
  signal["chrM"] = {{0, 166, 1.0f}};
  signal["GL000219.1"] = {{5, 6, 9.0f}, {899, 900, 4.0f}};
  const std::string path = scratch("small.bw");
  write(path, chroms, signal);
  const BigWigReader r(path);
  const Chroms by_name = {{"GL000219.1", 900}, {"chr1", 5000}, {"chr10", 3000}, {"chr2", 4000}, {"chrM", 166}, {"chrX", 2500}};
  CHECK(r.chroms() == by_name);
  for (const auto& c : chroms) {
    const auto got = r.query(c.first, 0, c.second);
    CHECK(same(got, signal.count(c.first) ? signal[c.first] : std::vector<BigWigInterval>{}));
  }
  CHECK(same(r.query("chr1", 15, 41), {{10, 20, 3.0f}, {40, 45, 0.5f}}));
  CHECK(r.query("chr1", 20, 40).empty());
  CHECK(r.query("chr2", 0, 4000).empty());
  CHECK(throws([&] { r.query("chr3", 0, 10); }));
  const auto means = r.binned_mean("chr1", 0, 40, 4);  // 10-base windows: 1.5, 3, nothing, nothing
  CHECK_NEAR(means[0], 1.5, 1e-12);
  CHECK_NEAR(means[1], 3.0, 1e-12);
  CHECK_NEAR(means[2], 0.0, 1e-12);
  CHECK_NEAR(r.binned_mean("chr1", 35, 45, 1)[0], 0.25, 1e-12);  // 5 of 10 bases at 0.5
  const BigWigSummary& s = r.summary();
  CHECK_EQ(s.bases_covered, static_cast<uint64_t>(10 + 10 + 5 + 10 + 200 + 166 + 1 + 1));
  CHECK_NEAR(s.min, 0.5, 0);
  CHECK_NEAR(s.max, 9.0, 0);
  CHECK_NEAR(s.sum, 15 + 30 + 2.5 + 20 + 1450 + 166 + 9 + 4, 1e-9);
}

// More than 1,024 items per chromosome, more than 256 sections, and windows checked against the input.
TEST(bigwig_many_sections_and_windows) {
  const Chroms chroms = {{"b", 40000000}, {"a", 30000000}, {"c", 1000}, {"d", 20000000}};
  Rng rng(7);
  Signal signal;
  signal["b"] = runs(rng, chroms[0].second, 200000, 40);
  signal["a"] = runs(rng, chroms[1].second, 150000, 40);
  signal["d"] = runs(rng, chroms[3].second, 1500, 40);
  const std::string path = scratch("sections.bw");
  write(path, chroms, signal);
  const BigWigReader r(path);
  CHECK_EQ(r.sections(), static_cast<uint64_t>((200000 + 1023) / 1024 + (150000 + 1023) / 1024 + (1500 + 1023) / 1024));
  CHECK(r.sections() > 256);
  CHECK(r.uncompress_buffer_size() >= 24 + 1024 * 12);
  for (uint32_t id : {0u, 1u, 3u}) CHECK(same(r.query(chroms[id].first, 0, chroms[id].second), signal[chroms[id].first]));
  uint64_t bases = 0;
  double sum = 0;
  for (const auto& kv : signal)
    for (const auto& it : kv.second) {
      bases += it.end - it.start;
      sum += static_cast<double>(it.end - it.start) * it.value;
    }
  CHECK_EQ(r.summary().bases_covered, bases);
  CHECK_NEAR(r.summary().sum, sum, 1e-6 * sum);
  for (int trial = 0; trial < 300; ++trial) {
    const uint32_t id = trial % 2;
    const uint32_t start = static_cast<uint32_t>(rng.below(chroms[id].second - 1));
    const uint32_t end = std::min<uint32_t>(chroms[id].second, start + 1 + static_cast<uint32_t>(rng.below(50000)));
    std::vector<BigWigInterval> expect;
    for (const auto& it : signal[chroms[id].first])
      if (it.start < end && it.end > start) expect.push_back(it);
    CHECK(same(r.query(chroms[id].first, start, end), expect));
  }
  // every zoom level accounts for every base and for the whole signal
  const auto reductions = r.zoom_reductions();
  CHECK(!reductions.empty());
  CHECK(reductions[0] >= 640u && reductions[0] % 640u == 0);   // windows of 64 bins or coarser
  for (size_t level = 0; level < reductions.size(); ++level) {
    if (level) CHECK_EQ(reductions[level], reductions[level - 1] * 4);
    uint64_t valid = 0;
    double total = 0;
    for (uint32_t id : {0u, 1u, 3u})
      for (const auto& z : r.zoom_records(level, chroms[id].first, 0, chroms[id].second)) {
        CHECK(z.end > z.start && z.end - z.start <= reductions[level] && z.valid_count <= z.end - z.start);
        CHECK(z.start / reductions[level] == (z.end - 1) / reductions[level]);
        CHECK(z.min <= z.max);
        valid += z.valid_count;
        total += z.sum;
      }
    CHECK_EQ(valid, bases);
    CHECK_NEAR(total, sum, 1e-5 * sum);
  }
}

// Several thousand chromosomes: the name tree has more than one level.
TEST(bigwig_many_chromosomes) {
  Chroms chroms;
  Signal signal;
  for (uint32_t i = 0; i < 3000; ++i) {
    chroms.push_back({"contig_" + std::to_string((i * 7919u) % 3000u), 1000 + i});
    if (i % 3 == 0) signal[chroms.back().first] = {{i % 50, i % 50 + 20, static_cast<float>(i)}};
  }
  const std::string path = scratch("contigs.bw");
  write(path, chroms, signal);
  const BigWigReader r(path);
  Chroms by_name = chroms;
  std::sort(by_name.begin(), by_name.end());
  CHECK(r.chroms() == by_name);
  for (const auto& c : chroms)
    CHECK(same(r.query(c.first, 0, c.second), signal.count(c.first) ? signal[c.first] : std::vector<BigWigInterval>{}));
}

TEST(bigwig_same_input_same_bytes_and_no_signal) {
  const Chroms chroms = {{"chr2", 100000}, {"chr1", 200000}};
  Rng rng(11);
  Signal signal;
  signal["chr2"] = runs(rng, chroms[0].second, 3000, 12);
  signal["chr1"] = runs(rng, chroms[1].second, 5000, 12);
  write(scratch("one.bw"), chroms, signal);
  write(scratch("two.bw"), chroms, signal);
  CHECK(bytes(scratch("one.bw")) == bytes(scratch("two.bw")));
  write(scratch("empty.bw"), chroms, {});
  const BigWigReader r(scratch("empty.bw"));
  CHECK(r.query("chr1", 0, 200000).empty());
  CHECK_EQ(r.summary().bases_covered, static_cast<uint64_t>(0));
}

TEST(bigwig_refuses_bad_input) {
  const Chroms chroms = {{"chr1", 1000}, {"chr2", 1000}};
  const auto attempt = [&](const std::string& chrom, std::vector<BigWigInterval> v) {
    return throws([&] {
      BigWigWriter w(scratch("bad.bw"), chroms);
      w.add_chromosome(chrom, v);
    });
  };
  CHECK(attempt("chr1", {{10, 20, 1}, {15, 30, 1}}));   // overlap
  CHECK(attempt("chr1", {{30, 40, 1}, {10, 20, 1}}));   // not sorted
  CHECK(attempt("chr1", {{10, 10, 1}}));                // empty
  CHECK(attempt("chr1", {{990, 1001, 1}}));             // past the end
  CHECK(attempt("chr3", {{0, 1, 1}}));                  // no such chromosome
  CHECK(throws([&] {
    BigWigWriter w(scratch("bad.bw"), chroms);
    w.add_chromosome("chr2", {{0, 1, 1}});
    w.add_chromosome("chr1", {{0, 1, 1}});  // not in the order of the names
  }));
  CHECK(throws([&] { BigWigWriter w(scratch("bad.bw"), {{"chr1", 10}, {"chr1", 20}}); }));
  CHECK(throws([&] { BigWigReader r(scratch("missing.bw")); }));
}
