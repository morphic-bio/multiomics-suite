// Common utilities for the Multiomics Suite analysis layer (libmsanalysis).
#pragma once

#include <chrono>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

namespace msa {

using index_t = int64_t;  // row/column offsets (indptr)

class Error : public std::runtime_error {
 public:
  explicit Error(const std::string& what) : std::runtime_error(what) {}
};

[[noreturn]] void fail(const std::string& message);

// Logging to stderr with a wall-clock prefix. Level 0 = quiet.
void set_log_level(int level);
int log_level();
void log_info(const std::string& message);
void log_warn(const std::string& message);

// Wall-clock timer.
class Timer {
 public:
  Timer() : start_(std::chrono::steady_clock::now()) {}
  double seconds() const {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
  }
  void reset() { start_ = std::chrono::steady_clock::now(); }

 private:
  std::chrono::steady_clock::time_point start_;
};

// Process CPU time (user+system) in seconds.
double process_cpu_seconds();
// Peak resident set size of this process in MiB.
double peak_rss_mib();

// Number of threads for OpenMP regions; set once by the CLI from --threads.
void set_num_threads(int n);
int num_threads();

// String helpers.
std::vector<std::string> split(const std::string& s, char delim);
bool ends_with(const std::string& s, const std::string& suffix);
bool starts_with(const std::string& s, const std::string& prefix);
std::string trim(const std::string& s);
// The entry of `barcode` in a map keyed by barcodes, which may carry a "-1" suffix on one side only: an
// equal key first, then the other form. Files of one capture differ in this (the suite writes text
// fragments and the feature matrix with the suffix, and cell lists and objects without it), so every
// step that joins two files by barcode uses this rule; BarcodeIndex::find_either is the same for fragments.
template <class Map>
typename Map::const_iterator find_barcode(const Map& map, const std::string& barcode) {
  auto it = map.find(barcode);
  if (it != map.end()) return it;
  if (ends_with(barcode, "-1")) return map.find(barcode.substr(0, barcode.size() - 2));
  return map.find(barcode + "-1");
}
std::string to_lower(std::string s);
std::string format_double(double v, int precision = 6);

// File helpers.
bool file_exists(const std::string& path);
void make_dirs(const std::string& path);
std::string join_path(const std::string& a, const std::string& b);
uint64_t file_size(const std::string& path);
// Hex MD5 of a file (used for input provenance in the run record).
std::string md5_file(const std::string& path);
// Hex SHA-256 of a file or byte string (pinned reference assets are identified by SHA-256).
std::string sha256_file(const std::string& path);
std::string sha256_bytes(const std::string& bytes);

// A seeded 64-bit generator (splitmix64 for seeding, xoshiro256** for draws).
class Rng {
 public:
  explicit Rng(uint64_t seed);
  uint64_t next();
  double uniform();                 // [0, 1)
  uint64_t below(uint64_t bound);   // [0, bound)
  double normal();

 private:
  uint64_t s_[4];
  bool has_spare_ = false;
  double spare_ = 0.0;
};

// Derive a per-step seed from the global seed and a step name, so that adding a step does
// not shift the seeds of the others.
uint64_t derive_seed(uint64_t global_seed, const std::string& step);

}  // namespace msa
