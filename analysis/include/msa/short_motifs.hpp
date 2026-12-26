#pragma once
#include <cstdint>
#include <string>
#include <vector>
#include "msa/regulatory.hpp"

namespace msa {
// Packed A/C/G/T words; unknown bases are tracked separately, never encoded as A.
struct PackedDna {
  std::vector<uint64_t> words;
  std::vector<int64_t> invalid_prefix;
  explicit PackedDna(const std::string& sequence);
};
struct AnchorCounts {
  int64_t count = 0, central = 0, valid = 0, central_valid = 0;
};
struct ShortNull {
  double q = 0, lambda = 0, summit = 0, cluster = 0, combined = 0;
  int64_t threshold = 0;
};
struct ShortPeak {
  AnchorCounts anchors;
  ShortNull null;
  int rule = 0;  // 4 summit, 8 cluster, 12 both (independent of chosen policy).
};
std::string motif_consensus(const Motif& motif);
std::string reverse_complement(const std::string& word);
AnchorCounts count_anchors(const PackedDna& sequence, const std::string& consensus,
                          int mismatches, int64_t summit, int window);
double anchor_probability(const std::string& consensus, int mismatches, double gc);
ShortNull short_null(double q, int64_t valid, int64_t central_valid);
std::vector<ShortPeak> scan_short_motif(const std::vector<PackedDna>& sequences,
                                      const std::vector<double>& gc, const Motif& motif,
                                      const MotifScanOptions& options);
}
