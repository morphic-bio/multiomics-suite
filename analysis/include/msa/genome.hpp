// Chromosome sizes, gene annotation (GTF) and BED intervals.
#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace msa {

struct ChromSizes {
  std::vector<std::string> names;
  std::vector<int64_t> lengths;
  std::unordered_map<std::string, int> index;

  int find(const std::string& name) const {
    auto it = index.find(name);
    return it == index.end() ? -1 : it->second;
  }
  int add(const std::string& name, int64_t length);
  size_t size() const { return names.size(); }
};

// A samtools .fai or a two-column chrom.sizes file.
ChromSizes read_chrom_sizes(const std::string& path);

bool is_mito_chrom(const std::string& name);

struct Gene {
  std::string id;
  std::string name;
  std::string type;
  int chrom = -1;
  int64_t start = 0;  // 0-based, half-open
  int64_t end = 0;
  char strand = '+';
};

struct Tss {
  int chrom;
  int64_t pos;  // 0-based
  bool forward;
};

struct Annotation {
  std::vector<Gene> genes;  // sorted by (chrom, start)
  std::vector<Tss> tss;     // unique (chrom, pos, strand) from transcript records, sorted
  std::string source;
};

// Reads gene and transcript records of a GTF (plain or gzipped). Genes on chromosomes absent
// from `chroms` are dropped. `gene_types` (e.g. {"protein_coding"}) filters genes; empty keeps
// all. TSS positions follow the transcript: start-1 on +, end-1 on - (0-based).
Annotation read_gtf(const std::string& path, const ChromSizes& chroms, const std::vector<std::string>& gene_types);

struct Interval {
  int chrom;
  int64_t start;  // 0-based half-open
  int64_t end;
  std::string name;
  double score = 0.0;
};

// BED3+ reader; intervals on unknown chromosomes are dropped (and counted in *dropped).
std::vector<Interval> read_bed(const std::string& path, const ChromSizes& chroms, size_t* dropped = nullptr, bool preserve_order = false);
void write_bed(const std::string& path, const std::vector<Interval>& iv, const ChromSizes& chroms);
std::string interval_name(const Interval& iv, const ChromSizes& chroms);  // chr:start-end

// Sorted, per-chromosome interval index answering "which intervals contain position p".
class IntervalIndex {
 public:
  IntervalIndex() = default;
  // Intervals must refer to chromosomes < n_chroms; ids are positions in `iv`.
  IntervalIndex(const std::vector<Interval>& iv, size_t n_chroms, int64_t bin_bits = 14);
  // Calls fn(id) for each interval containing position `pos` on `chrom`.
  template <typename F>
  void query(int chrom, int64_t pos, F&& fn) const {
    if (chrom < 0 || static_cast<size_t>(chrom) >= bins_.size()) return;
    const auto& b = bins_[chrom];
    const int64_t bin = pos >> bin_bits_;
    if (bin < 0 || bin + 1 >= static_cast<int64_t>(b.offsets.size())) return;
    for (uint32_t k = b.offsets[bin]; k < b.offsets[bin + 1]; ++k) {
      const uint32_t id = b.ids[k];
      if (starts_[id] <= pos && pos < ends_[id]) fn(id);
    }
  }

 private:
  struct Bins {
    std::vector<uint32_t> offsets;
    std::vector<uint32_t> ids;
  };
  int64_t bin_bits_ = 14;
  std::vector<Bins> bins_;
  std::vector<int64_t> starts_, ends_;
};

}  // namespace msa
