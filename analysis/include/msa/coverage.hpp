// Coverage tracks: the Tn5 insertions of groups of cells as bigWig files, for genome browsers,
// deposits and the track panels of the report.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "msa/fragments.hpp"
#include "msa/value.hpp"

namespace msa {

struct CoverageOptions {
  int bin = 10;                   // bases per bin
  std::string normalize = "cpm";  // cpm | none
  int threads = 1;
};

// One track: the cells of one group (`group` >= 0), or every cell (`group` < 0).
struct CoverageTrack {
  std::string name;
  std::string path;
  int32_t group = -1;
  // Filled by write_coverage_tracks.
  int64_t cells = 0;
  uint64_t fragments = 0;
  uint64_t insertions = 0;       // on the chromosomes that enter the scale (not mitochondrial)
  double scale = 1.0;            // what a bin's count is multiplied by
  uint64_t intervals = 0;
};

// Writes each track. A fragment gives two insertions, at its start and at its last base (as the
// fragment file states them), and counts once whatever its duplicate count. Insertions are counted
// in bins of `bin` bases; neighbouring bins with the same count are stored as one interval and
// bins without insertions are not stored. With `cpm` a bin's value is its count per million
// insertions of the track outside the mitochondrial chromosome; with `none` it is the count.
// A cell with a negative entry in `group_of_cell` is in no group. The result does not depend on
// the number of threads.
void write_coverage_tracks(const FragmentStore& store, const std::vector<int32_t>& group_of_cell,
                           std::vector<CoverageTrack>* tracks, const CoverageOptions& opt);

// Which groups get a track. `cells[g]` is the number of cells of group g, for every g up to the
// largest label. A group with fewer than `min_cells` cells is in `without_track`, the others are in
// `with_track`, both in increasing order. With `min_cells` 0 every group gets a track.
struct CoverageGroups {
  std::vector<int64_t> cells;
  std::vector<int32_t> with_track, without_track;
};
CoverageGroups coverage_groups(const std::vector<int32_t>& group_of_cell, int64_t min_cells);

// The record of the written tracks: definition, bin, normalization and one entry per track.
Value coverage_record(const std::vector<CoverageTrack>& tracks, const CoverageOptions& opt);

}  // namespace msa
