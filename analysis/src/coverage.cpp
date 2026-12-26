#include "msa/coverage.hpp"

#include <algorithm>
#include <cmath>

#include "msa/bigwig.hpp"
#include "msa/common.hpp"
#include "msa/genome.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace msa {

namespace {

bool member(const CoverageTrack& t, const std::vector<int32_t>& group_of_cell, uint32_t cell) {
  return t.group < 0 || group_of_cell[cell] == t.group;
}

// The bins of one chromosome that hold insertions of the track, as intervals of equal value.
std::vector<BigWigInterval> chromosome_signal(const std::vector<StoredFragment>& fragments, const CoverageTrack& t,
                                              const std::vector<int32_t>& group_of_cell, uint32_t length, uint32_t bin,
                                              std::vector<uint32_t>* bins) {
  bins->clear();
  for (const auto& f : fragments) {
    if (!member(t, group_of_cell, f.cell)) continue;
    bins->push_back(static_cast<uint32_t>(f.start) / bin);
    bins->push_back(static_cast<uint32_t>(f.end() - 1) / bin);
  }
  std::sort(bins->begin(), bins->end());
  std::vector<BigWigInterval> out;
  for (size_t i = 0; i < bins->size();) {
    size_t j = i;
    while (j < bins->size() && (*bins)[j] == (*bins)[i]) ++j;
    const uint32_t b = (*bins)[i];
    const float value = static_cast<float>(static_cast<double>(j - i) * t.scale);
    const uint64_t start = static_cast<uint64_t>(b) * bin, end = std::min<uint64_t>(start + bin, length);
    if (start < length) {
      if (!out.empty() && out.back().end == start && out.back().value == value)
        out.back().end = static_cast<uint32_t>(end);
      else
        out.push_back({static_cast<uint32_t>(start), static_cast<uint32_t>(end), value});
    }
    i = j;
  }
  return out;
}

}  // namespace

void write_coverage_tracks(const FragmentStore& store, const std::vector<int32_t>& group_of_cell,
                           std::vector<CoverageTrack>* tracks, const CoverageOptions& opt) {
  if (opt.bin < 1) fail("coverage tracks: the bin must be at least one base");
  if (opt.normalize != "cpm" && opt.normalize != "none") fail("coverage tracks: normalization is cpm or none");
  if (static_cast<int64_t>(group_of_cell.size()) != store.n_cells) fail("coverage tracks: one group entry per cell is needed");
  std::vector<std::pair<std::string, uint32_t>> chroms;
  for (size_t c = 0; c < store.chroms.size(); ++c) {
    if (store.chroms.lengths[c] <= 0 || store.chroms.lengths[c] > 0xffffffffll)
      fail("coverage tracks: chromosome length out of range: " + store.chroms.names[c]);
    chroms.push_back({store.chroms.names[c], static_cast<uint32_t>(store.chroms.lengths[c])});
  }
  // Cells, fragments and the insertions that set the scale, per track.
  for (auto& t : *tracks) {
    t.cells = 0;
    for (int32_t g : group_of_cell) t.cells += t.group < 0 || g == t.group;
    t.fragments = t.insertions = t.intervals = 0;
  }
  const int n_tracks = static_cast<int>(tracks->size());
  const int threads = std::max(1, opt.threads);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
  for (int k = 0; k < n_tracks; ++k) {
    CoverageTrack& t = (*tracks)[k];
    for (size_t c = 0; c < store.by_chrom.size(); ++c) {
      uint64_t n = 0;
      for (const auto& f : store.by_chrom[c]) n += member(t, group_of_cell, f.cell);
      t.fragments += n;
      if (!is_mito_chrom(store.chroms.names[c])) t.insertions += 2 * n;
    }
    t.scale = opt.normalize == "cpm" && t.insertions ? 1e6 / static_cast<double>(t.insertions) : 1.0;
  }
  std::vector<std::string> errors(tracks->size());
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
  for (int k = 0; k < n_tracks; ++k) {
    CoverageTrack& t = (*tracks)[k];
    try {
      BigWigWriter w(t.path, chroms, static_cast<uint32_t>(opt.bin));
      std::vector<uint32_t> bins;
      for (const auto& c : w.chroms()) {  // in the order the file needs
        const int id = store.chroms.find(c.first);
        if (id < 0 || store.by_chrom[static_cast<size_t>(id)].empty()) continue;
        const auto signal = chromosome_signal(store.by_chrom[static_cast<size_t>(id)], t, group_of_cell, c.second,
                                              static_cast<uint32_t>(opt.bin), &bins);
        t.intervals += signal.size();
        w.add_chromosome(c.first, signal);
      }
      w.close();
    } catch (const std::exception& e) {
      errors[static_cast<size_t>(k)] = e.what();
    }
  }
  for (size_t k = 0; k < errors.size(); ++k)
    if (!errors[k].empty()) fail("coverage track " + (*tracks)[k].name + ": " + errors[k]);
}

CoverageGroups coverage_groups(const std::vector<int32_t>& group_of_cell, int64_t min_cells) {
  if (min_cells < 0) fail("coverage tracks: the smallest number of cells of a group cannot be negative");
  CoverageGroups out;
  for (int32_t g : group_of_cell) {
    if (g < 0) continue;
    if (static_cast<size_t>(g) >= out.cells.size()) out.cells.resize(static_cast<size_t>(g) + 1, 0);
    ++out.cells[static_cast<size_t>(g)];
  }
  for (size_t g = 0; g < out.cells.size(); ++g)
    (out.cells[g] >= min_cells ? out.with_track : out.without_track).push_back(static_cast<int32_t>(g));
  return out;
}

Value coverage_record(const std::vector<CoverageTrack>& tracks, const CoverageOptions& opt) {
  Value v = Value::dict();
  v["definition"] =
      "Tn5 insertions (the start and the last base of every fragment, each fragment once) counted in bins; neighbouring "
      "bins with the same count form one interval and bins without insertions are not stored";
  v["bin"] = static_cast<int64_t>(opt.bin);
  v["normalization"] = opt.normalize == "cpm"
                           ? "count per million insertions of the track outside the mitochondrial chromosome"
                           : "none: the count";
  v["format"] = "bigWig";
  std::vector<std::string> names, files;
  std::vector<int64_t> cells, fragments, insertions, intervals;
  std::vector<double> scales;
  for (const auto& t : tracks) {
    names.push_back(t.name);
    const size_t slash = t.path.find_last_of('/');
    files.push_back(slash == std::string::npos ? t.path : t.path.substr(slash + 1));
    cells.push_back(t.cells);
    fragments.push_back(static_cast<int64_t>(t.fragments));
    insertions.push_back(static_cast<int64_t>(t.insertions));
    intervals.push_back(static_cast<int64_t>(t.intervals));
    scales.push_back(t.scale);
  }
  v["tracks"] = names;
  v["files"] = files;
  v["cells"] = cells;
  v["fragments"] = fragments;
  v["insertions_in_scale"] = insertions;
  v["intervals"] = intervals;
  v["scale"] = scales;
  return v;
}

}  // namespace msa
