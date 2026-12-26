// R serialization reader: the object in an .rds file (saveRDS) as a tree of plain values.
// Provenance, scope and limits: src/rds.PROVENANCE.md.
#pragma once

#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace msa {

constexpr int32_t kRNaInt = std::numeric_limits<int32_t>::min();  // NA in logical and integer vectors
// NA in a double vector: the NaN whose low 32 bits hold 1954. Every other NaN is R's NaN.
bool r_is_na(double v);

// One R value. Data is kept: vectors, lists, and attributes (S4 slots are attributes). Code, environments and
// other non-data objects are read past and kept as placeholders of type Other.
struct RValue {
  enum class Type { Null, Logical, Integer, Real, String, List, S4, Symbol, Other };
  Type type = Type::Null;
  std::string other;                 // Other: "environment", "closure", "language", "builtin", "bytecode", ...
  std::vector<int32_t> ints;         // Logical, Integer
  std::vector<double> reals;         // Real (NA is a NaN; r_is_na tells it from NaN)
  std::vector<std::string> strings;  // String, as UTF-8 where R marked the encoding; the name of a Symbol in strings[0]
  std::vector<uint8_t> string_na;    // String: 1 where the element is NA
  std::vector<std::shared_ptr<RValue>> items;  // List: a generic vector or a pairlist
  std::vector<std::string> tags;     // pairlist: one tag per item ("" for none); empty for a generic vector
  std::vector<std::pair<std::string, std::shared_ptr<RValue>>> attributes;  // in file order
  int64_t length = 0;                // number of elements, also when the payload was not kept
  // The payload is not held: the caller asked to skip it (RdsOptions::skip_attribute), or it is text that R had
  // not yet made from numbers other than whole ones (see rds.PROVENANCE.md).
  bool skipped = false;

  const RValue* attr(const std::string& name) const;  // nullptr if absent
  RValue* attr(const std::string& name);
  bool inherits(const std::string& klass) const;      // the class attribute contains klass
  std::vector<std::string> names() const;             // names attribute, or the tags of a pairlist
  const RValue* get(const std::string& name) const;   // element of a named list or pairlist; nullptr if absent
  std::vector<std::string> class_names() const;
};
using RPtr = std::shared_ptr<RValue>;

struct RdsInfo {
  int format_version = 0;    // 2 or 3
  int writer_version = 0;    // R version that wrote the file, as R packs it: major*65536 + minor*256 + patch
  int min_reader_version = 0;
  std::string encoding;      // native encoding at the time of writing (format 3)
  std::string compression;   // "gzip", "bzip2", "xz" or "none"
};
std::string r_version_text(int packed);

struct RdsOptions {
  // Called with the name of an attribute (S4 slots are attributes) before its value is read. True: the value is
  // read past and its payload is not kept; lengths and structure remain. Elements of a named list cannot be
  // chosen this way, because a list's names follow its elements in the file.
  std::function<bool(const std::string& name)> skip_attribute;
};

// Reads the single object of an .rds file: XDR format, serialization versions 2 and 3, written uncompressed or with
// gzip, bzip2 or xz. Throws on anything else, naming what was found, and when bytes remain after the object.
RPtr read_rds(const std::string& path, const RdsOptions& options = {}, RdsInfo* info = nullptr);
// Whether this build reads files of the given compression ("gzip", "none", "bzip2", "xz"): the last two depend on
// the libraries the build found.
bool rds_reads(const std::string& compression);
// The compressions this build reads, with the versions of the libraries behind them, for the build record:
// "gzip and uncompressed (zlib); bzip2 1.0.8; xz 5.2.5".
std::string rds_compression_support();


// The tree as text, one line per value: path, type, length, SHA-256 of the content, and the first `show` values.
// Paths: "/i" is element i (from 1) of a list, "@name" an attribute; attributes are listed in name order.
// Content hashed: logical and integer vectors as little-endian 32-bit integers, double vectors as little-endian
// doubles, character vectors as their strings joined by a line feed with "\x01NA\x01" for NA.
// validation/seurat_rds/dump_object.R writes the same text from R, so the two can be compared line by line.
std::string rds_dump(const RValue& root, int show = 8);

}  // namespace msa
