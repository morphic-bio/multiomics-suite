// Narrow MACS peaks through RapidMACS: called per cell group (cluster-aware) or on all cells,
// then merged to fixed-width peaks around summits with iterative overlap removal (default), or
// combined as the union of the called intervals.
#pragma once

#include <string>
#include <vector>

#include "msa/fragments.hpp"
#include "msa/genome.hpp"
#include "msa/value.hpp"

namespace msa {

// What a fragment adds to the pile-up of the peak caller.
//   Once:           1, whatever its duplicate count: the caller is handed every fragment with a
//                   count of 1, which is what `macs3 callpeak -f FRAG --max-count 1` does [default];
//   DuplicateCount: its duplicate count (column 5 of a fragment file), as `macs3 callpeak -f FRAG`
//                   does without `--max-count`.
enum class PeakFragmentWeight { Once, DuplicateCount };
PeakFragmentWeight parse_peak_fragment_weight(const std::string& s);
std::string peak_fragment_weight_name(PeakFragmentWeight w);

// What the caller piles up for a group.
//   Fragment:   whole fragments, MACS3 `callpeak -f FRAG` [default];
//   ShiftedTag: one tag per fragment, as MACS3 does when it reads the group's fragments as a BED
//               file with `-f BED --nomodel --shift -100 --extsize 200` (the command of Signac's
//               CallPeaks). The tag is the fragment's start coordinate; it is shifted 100 bp
//               upstream and extended to 200 bp, so it covers start-100 to start+100. The
//               fragment's end coordinate and its duplicate count are not used. MACS's default
//               duplicate rule (`--keep-dup 1`) then keeps one tag per position, whether the tags
//               come from one cell or from several.
enum class PeakPileup { Fragment, ShiftedTag };
PeakPileup parse_peak_pileup(const std::string& s);
std::string peak_pileup_name(PeakPileup p);

// ShiftedTag only: which ends of a fragment are tags.
//   Start: one tag per fragment at its start coordinate, on the forward strand [default; the
//          reading of a fragment file as BED rows described above];
//   Both:  two tags per fragment, as SnapATAC2's tl.macs3 hands them to MACS3: the start
//          coordinate on the forward strand and the last base (end - 1) on the reverse strand.
//          With a shift of -100 and an extension of 200 each covers 100 bp either side of its
//          position.
enum class PeakTagEnds { Start, Both };
PeakTagEnds parse_peak_tag_ends(const std::string& s);
std::string peak_tag_ends_name(PeakTagEnds e);

struct PeakCallOptions {
  // RapidMACS FRAG pipeline (MACS3 `callpeak -f FRAG` semantics), suite defaults.
  PeakPileup pileup = PeakPileup::Fragment;
  PeakFragmentWeight fragment_weight = PeakFragmentWeight::Once;  // Fragment pile-up only
  double pvalue = 1e-5;      // used unless qvalue > 0
  double qvalue = 0.0;
  // ShiftedTag only: 0 selects MACS's own default, which is the extension size for the minimum
  // length and, for the maximum gap, the tag size MACS detects (the mean length of the first ten
  // rows of the file, here the group's first ten fragments in the order of the store).
  int32_t min_length = 200;
  int32_t max_gap = 30;
  int64_t genome_size = 2913022398LL;  // MACS3 "hs"
  int32_t tag_shift = -100;   // ShiftedTag: MACS3 --shift
  int32_t tag_extsize = 200;  // ShiftedTag: MACS3 --extsize
  // ShiftedTag only; the defaults are the call described at PeakPileup::ShiftedTag.
  PeakTagEnds tag_ends = PeakTagEnds::Start;
  bool tag_keep_duplicates = false;  // false: MACS's `--keep-dup 1`; true: `--keep-dup all`
  bool call_summits = false;         // MACS3 `--call-summits`: one row per sub-peak summit of a region
  // Calls with a fold enrichment below this are left out after the call (MACS3's
  // PeakIO.filter_fc, which SnapATAC2 applies with 1.0); 0 keeps every call.
  double min_fold = 0.0;
  bool exclude_mito = true;
  int64_t min_cells_per_group = 0;
  int threads = 1;            // groups run concurrently on this many threads
  int threads_per_group = 0;  // 0: proportional to each group's share of fragments; >0: fixed
  std::string out_dir;       // per-group narrowPeak and summits are written here
  std::string temp_dir;      // RapidMACS intermediate bedGraphs (deleted after each group)
};

struct NarrowPeak {
  int chrom = -1;
  int64_t start = 0, end = 0;
  int64_t summit = 0;  // absolute 0-based summit position
  double fold = 0, neglog10p = 0, neglog10q = 0;
  int32_t score = 0;   // the fifth column of the peak file
};

struct GroupPeaks {
  std::string group;
  int64_t n_cells = 0;
  uint64_t n_fragments = 0;          // fragments handed to the caller
  uint64_t pileup_count_sum = 0;     // sum of the counts handed with them (= n_fragments under Once)
  uint64_t duplicate_count_sum = 0;  // sum of their duplicate counts in the store
  // ShiftedTag only (zero otherwise).
  uint64_t n_tags = 0;                  // tags read by the caller: one per fragment (two with PeakTagEnds::Both)
  uint64_t n_tags_after_duplicates = 0; // tags left by the duplicate rule (one per position, or all); under one
                                        // per position, without the tag of a chromosome strand that holds one tag:
                                        // MACS3's "tags after filtering"
  uint64_t n_calls_below_min_fold = 0;  // calls left out by PeakCallOptions::min_fold
  int32_t tag_size = 0;                 // tag size detected from the first ten rows
  int32_t resolved_min_length = 0, resolved_max_gap = 0;
  std::vector<NarrowPeak> peaks;
  std::string narrowpeak_path;
  double seconds = 0.0;
  int threads = 0;
  bool skipped = false;
  std::string skip_reason;
};

// group_of_cell[i] in [0, group_names.size()) or -1 (cell excluded).
std::vector<GroupPeaks> call_peaks_by_group(const FragmentStore& store, const std::vector<int32_t>& group_of_cell,
                                            const std::vector<std::string>& group_names, const PeakCallOptions& opt);

// One call on every record of a fragment input, whatever its barcode, also the barcodes that are
// not cells of the run: the input is read as MACS reads a BED file (PeakPileup::ShiftedTag only),
// which is the call Signac's CallPeaks makes without groups (`macs3 callpeak -t <fragment file>
// -f BED --nomodel --extsize 200 --shift -100`). A fragments TSV(.gz) is handed to the caller as it
// is (the caller reads the first three columns of every data line); a sidecar is first written as
// BED rows in the order of its records. Mitochondrial fragments cannot be left out. The result is
// one group named "all_fragments"; peaks on a sequence that `chroms` does not hold are left out
// and counted in *calls_on_unknown_sequences.
GroupPeaks call_peaks_all_fragments(const std::string& fragments, const ChromSizes& chroms, const PeakCallOptions& opt,
                                    int64_t* calls_on_unknown_sequences = nullptr);

// Position of each sequence among the rows of one peak file, in the order of the file (first
// appearance): the order of the rows of the peak set that Signac's CallPeaks returns without
// groups, which is MACS's own (sequence names in byte order). -1 for a sequence without a call.
std::vector<int32_t> sequence_positions_in_file_order(const GroupPeaks& group, const ChromSizes& chroms);

enum class PeakRank { GroupNormalized, PValue };
PeakRank parse_peak_rank(const std::string& s);

struct MergeOptions {
  int64_t half_width = 250;  // 2 * 250 + 1 = 501 bp
  PeakRank rank = PeakRank::GroupNormalized;
};

struct MergedPeaks {
  std::vector<Interval> peaks;          // sorted by position; score = ranking score
  std::vector<std::string> source_group;
  std::vector<double> neglog10p;
  size_t n_candidates = 0;
};

// Summit +/- half_width, clipped to the chromosome; candidates ranked (per-group normalized
// significance by default: -log10 p divided by the group's sum, times 1e6, as in ArchR),
// kept greedily unless they overlap an already kept peak.
MergedPeaks merge_fixed_width(const std::vector<GroupPeaks>& groups, const ChromSizes& chroms, const MergeOptions& opt);

// How the groups' peaks become one peak set.
//   FixedWidth: merge_fixed_width [default];
//   Union:      the union of the called intervals, as Signac's CallPeaks combines groups
//               (GenomicRanges `reduce`): intervals of any groups that overlap or touch become one
//               interval from the smallest start to the largest end. Widths are whatever results.
enum class PeakMerge { FixedWidth, Union };
PeakMerge parse_peak_merge(const std::string& s);
std::string peak_merge_name(PeakMerge m);

// Union of the groups' called intervals, sorted by position and clipped to the chromosome.
// score and neglog10p: the largest -log10 p of the merged calls; source_group: the groups with a
// call in the interval, in group order, joined by commas; n_candidates: the calls before merging.
MergedPeaks merge_union(const std::vector<GroupPeaks>& groups, const ChromSizes& chroms);

std::vector<NarrowPeak> read_narrowpeak(const std::string& path, const ChromSizes& chroms);

// The order in which R's GenomeInfoDb ranks sequence names (rankSeqlevels, which
// makeGRangesFromDataFrame applies to the sequences of a peak file), as observed for names of
// these forms: chr1, chr2, ... by number, chrX, chrY, chrM, chrMT; then chr<number>_<suffix>,
// chrX... and chrY..., chrUn..., chrM..., other chr names; then names that start with W, Z, X,
// Y or M; then every other name; within each of these classes in byte order. Names without the
// prefix that are a number, X, Y, M or MT rank as the chromosomes do. Other forms (Roman
// numerals, a number followed by letters) are not covered and fall in the last classes.
bool sequence_name_before(const std::string& a, const std::string& b);

// Position of each sequence among the rows of the peak set that Signac's CallPeaks returns when
// it combines groups: the groups in the order in which they first appear among the cells, the
// sequences with a call in a group in the order of sequence_name_before, each sequence at its
// first appearance. One value per sequence of `chroms`; -1 for a sequence without a call.
std::vector<int32_t> signac_sequence_positions(const std::vector<GroupPeaks>& groups,
                                               const std::vector<int32_t>& group_of_cell, const ChromSizes& chroms);

}  // namespace msa
