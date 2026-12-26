// bigWig signal tracks: a writer for coverage output and a reader for the report and the tests.
//
// The file layout follows the published description of the format (Kent et al., Bioinformatics
// 26:2204, 2010, and its supplement): a header, the chromosome B+ tree, zlib-compressed sections
// of bedGraph items, an R-tree index over the sections, and zoom levels that summarize the signal
// at coarser resolutions, each with its own index. Written from that description; no code of
// another implementation is included. Little-endian hosts only.
#pragma once

#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

namespace msa {

// One run of equal signal: [start, end), 0-based.
struct BigWigInterval {
  uint32_t start;
  uint32_t end;
  float value;
};

// Signal over all bases that carry a value.
struct BigWigSummary {
  uint64_t bases_covered = 0;
  double min = 0, max = 0, sum = 0, sum_squares = 0;
};

// One record of a zoom level: the signal of [start, end) on one chromosome.
struct BigWigZoomRecord {
  uint32_t chrom_id, start, end, valid_count;
  float min, max, sum, sum_squares;
};

class BigWigWriter {
 public:
  // `chroms`: every chromosome of the assembly, name and length, in any order. Chromosome ids
  // are given in the byte order of the names, as the common tools write them. `resolution` is
  // the typical length of an interval (the bin size of a binned track). Zoom levels summarize
  // windows of 64 times that and then 4 times more per level; the finest ones are left out
  // until a level takes at most half the space of the data. The same input always gives the
  // same bytes.
  BigWigWriter(const std::string& path, const std::vector<std::pair<std::string, uint32_t>>& chroms,
               uint32_t resolution = 10);
  ~BigWigWriter();
  BigWigWriter(const BigWigWriter&) = delete;
  BigWigWriter& operator=(const BigWigWriter&) = delete;

  // The chromosomes in id order, which is the order they are added in.
  const std::vector<std::pair<std::string, uint32_t>>& chroms() const { return chroms_; }
  // The intervals of one chromosome: sorted by start, not overlapping, not empty, inside the
  // chromosome. Chromosomes are added in the order of chroms(), each at most once; one without
  // signal is not added.
  void add_chromosome(const std::string& chrom, const std::vector<BigWigInterval>& intervals);
  // Writes the index, the zoom levels, the summary and the final magic number.
  void close();

 private:
  struct Leaf {  // one compressed block and what it covers
    uint32_t chrom_id, start, end;
    uint64_t offset, size;
  };
  struct Zoom {
    uint32_t reduction = 0;
    std::vector<BigWigZoomRecord> pending;  // records of the block being filled
    std::string blocks;                     // finished blocks, compressed
    std::vector<Leaf> leaves;               // offsets within `blocks`
    uint64_t records = 0;
    bool open = false;
    BigWigZoomRecord current{};  // the record being filled
    double sum = 0, sum_squares = 0;  // its sums, kept in double until it is stored
  };
  void write_section(uint32_t chrom_id, const BigWigInterval* items, size_t n);
  void zoom_add(Zoom& z, uint32_t chrom_id, const BigWigInterval& it);
  void zoom_flush_record(Zoom& z);
  void zoom_flush_block(Zoom& z);
  uint64_t write_rtree(const std::vector<Leaf>& leaves, uint64_t end_of_data, uint64_t items, uint32_t items_per_block);

  std::string path_;
  std::FILE* f_ = nullptr;
  std::vector<std::pair<std::string, uint32_t>> chroms_;
  std::vector<Leaf> leaves_;
  std::vector<Zoom> zooms_;
  BigWigSummary summary_;
  bool any_ = false;
  int64_t last_chrom_ = -1;
  uint64_t chrom_tree_offset_ = 0, data_offset_ = 0, summary_offset_ = 0;
  uint32_t max_uncompressed_ = 0;
  bool closed_ = false;
};

class BigWigReader {
 public:
  explicit BigWigReader(const std::string& path);
  ~BigWigReader();
  BigWigReader(const BigWigReader&) = delete;
  BigWigReader& operator=(const BigWigReader&) = delete;

  // Chromosomes in id order: name and length.
  const std::vector<std::pair<std::string, uint32_t>>& chroms() const { return chroms_; }
  const BigWigSummary& summary() const { return summary_; }
  // The base-resolution intervals overlapping [start, end) of a chromosome, as stored (not
  // clipped to the window). Empty for a chromosome without signal; an unknown name is an error.
  std::vector<BigWigInterval> query(const std::string& chrom, uint32_t start, uint32_t end) const;
  // Mean signal in `bins` equal windows of [start, end); bases without signal count as 0.
  std::vector<double> binned_mean(const std::string& chrom, uint32_t start, uint32_t end, int bins) const;

  // Zoom levels, for checks: their reductions, and the records of one level overlapping a window.
  std::vector<uint32_t> zoom_reductions() const;
  std::vector<BigWigZoomRecord> zoom_records(size_t level, const std::string& chrom, uint32_t start,
                                             uint32_t end) const;
  // Number of data sections, and the largest section after decompression against the header's bound.
  uint64_t sections() const { return sections_; }
  uint32_t uncompress_buffer_size() const { return uncompress_buf_; }

 private:
  struct Block {
    uint64_t offset, size;
  };
  int chrom_id(const std::string& chrom) const;
  void read_chrom_node(uint64_t offset, uint32_t key_size, uint32_t val_size);
  void search(uint64_t node_offset, uint32_t chrom, uint32_t start, uint32_t end, std::vector<Block>* out) const;
  std::string block(const Block& b) const;

  std::string path_;
  std::FILE* f_ = nullptr;
  std::vector<std::pair<std::string, uint32_t>> chroms_;
  BigWigSummary summary_;
  uint64_t data_offset_ = 0, index_offset_ = 0, sections_ = 0;
  uint32_t uncompress_buf_ = 0;
  struct ZoomHeader {
    uint32_t reduction;
    uint64_t data_offset, index_offset;
  };
  std::vector<ZoomHeader> zooms_;
};

}  // namespace msa
