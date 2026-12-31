// ATAC fragments: reading 10x-style fragment files or the suite's binary sidecar, keeping
// only fragments of known cells, into a compact per-chromosome store sorted by start.
//
// Coordinates follow the BED convention of fragment files: [start, end), 0-based. The two
// Tn5 insertion sites of a fragment are `start` and `end - 1` (as in SnapATAC2).
#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "msa/genome.hpp"
#include "msa/value.hpp"

namespace msa {

struct StoredFragment {
  int32_t start;
  uint32_t cell;
  uint16_t length;  // end - start (fragments longer than 65535 bp are dropped)
  uint16_t count;   // duplicate count from the input (saturating)
  int32_t end() const { return start + length; }
};
static_assert(sizeof(StoredFragment) == 12, "StoredFragment must be 12 bytes");

// Maps barcode strings to cell indices with open addressing (lookups are the hot path of
// fragment parsing).
class BarcodeIndex {
 public:
  explicit BarcodeIndex(const std::vector<std::string>& barcodes);
  int32_t find(const char* s, size_t n) const;
  int32_t find(const std::string& s) const { return find(s.data(), s.size()); }
  // The same barcode with or without a "-1" suffix: an equal name first, then the other form. The
  // suite writes text fragments with the suffix and names the cells of its objects without it.
  int32_t find_either(const char* s, size_t n) const;
  size_t size() const { return names_.size(); }

 private:
  static uint64_t hash(const char* s, size_t n);
  std::vector<std::string> names_;
  std::vector<int32_t> slots_;
  uint64_t mask_ = 0;
  bool any_with_suffix_ = false, any_without_suffix_ = false;  // names that end in "-1", or do not
};

// Fragment barcodes, table entries and cell names are compared by BarcodeIndex::find_either, in every
// input format.
struct FragmentInputOptions {
  std::string path;                 // fragments TSV(.gz) or sidecar .bin
  std::string translate;            // optional two-column table: fragment barcode -> cell barcode
  bool translate_from_first = true;  // column 1 is the fragment-side barcode
  int threads = 1;
};

struct FragmentStore {
  ChromSizes chroms;                                  // chromosome table (from --chrom-sizes)
  std::vector<std::vector<StoredFragment>> by_chrom;  // sorted by start within each chromosome
  int64_t n_cells = 0;

  // Input accounting.
  uint64_t records_total = 0;      // records read
  uint64_t records_in_cells = 0;   // records kept
  uint64_t records_unknown_chrom = 0;
  uint64_t records_too_long = 0;
  std::vector<std::string> unknown_chroms;
  std::string input_format;        // "tsv-tabix", "tsv-stream", "sidecar"
  double seconds = 0.0;

  uint64_t size() const;
  double memory_mib() const;
  Value summary() const;
};

// Reads all fragments of `cells` from the input. The chromosome table fixes chromosome ids;
// fragments on chromosomes absent from it are counted and dropped.
FragmentStore load_fragments(const FragmentInputOptions& opt, const std::vector<std::string>& cells,
                             const ChromSizes& chroms);

// Fragment lengths per cell over the leading records of a fragment input, in the order of the file.
// A record is a data line of a fragments TSV (comment lines are not counted) or a record of the
// sidecar, whatever its barcode and chromosome and however long it is. This is what Signac's
// reader counts when it is given a number of lines (NucleosomeSignal(n = ...)).
struct FragmentLengthCounts {
  std::vector<int64_t> nucleosome_free;  // per cell: records with end - start < 147
  std::vector<int64_t> mononucleosomal;  // per cell: records with 147 < end - start < 294
  std::vector<int64_t> records;          // per cell: its records among those read
  uint64_t records_read = 0;             // records read: the limit, or the whole input when it is shorter
  uint64_t records_in_cells = 0;
  bool input_ended = false;              // the input held no more than the limit
  std::string input_format;              // "tsv-stream" or "sidecar"
};
// max_records = 0 reads the whole input. One thread; the input is read from its start.
FragmentLengthCounts count_fragment_lengths(const FragmentInputOptions& opt, const std::vector<std::string>& cells,
                                            uint64_t max_records);

// True when `path` is the suite's binary sidecar (magic "AEV1"), false for a fragments TSV(.gz).
bool is_fragment_sidecar(const std::string& path);
// Every record of a sidecar as BED rows (chromosome, start, end) in the order of the file, for a
// reader that takes a text file. Returns the number of rows.
uint64_t sidecar_to_bed(const std::string& sidecar, const std::string& bed);

// Multi-sample input: append `src` (same chromosome table) to `dst`, shifting its cell indices by
// `cell_offset`; `src` is emptied. Call finalize_merged_store once after the last append.
void append_fragment_store(FragmentStore& dst, FragmentStore& src, uint32_t cell_offset);
void finalize_merged_store(FragmentStore& store, int threads);

}  // namespace msa
