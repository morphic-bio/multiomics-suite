// The reference manifest (reference.json, schema multiomics-reference/1): every
// reference file a run needs, with sizes, modification times and SHA-256s.
#pragma once

#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace mrun {

struct ReferenceEntry {
  std::string name;  // file name inside a directory entry
  uint64_t bytes = 0;
  int64_t mtime_ns = 0;
  std::string sha256;
};

struct ReferenceFile {
  std::string key;
  std::string written_path;  // as in the manifest
  std::string path;          // resolved against the manifest's directory
  bool directory = false;    // star_genome_dir: the top-level files are fingerprinted
  uint64_t bytes = 0;
  int64_t mtime_ns = 0;
  std::string sha256;
  std::vector<ReferenceEntry> entries;
};

struct Reference {
  std::string manifest_path;
  std::string directory;
  std::string text;
  std::string sha256;  // of the manifest bytes
  std::string name;
  std::string macs_gsize;
  std::map<std::string, ReferenceFile> files;
  const ReferenceFile* find(const std::string& key) const;
  std::string path(const std::string& key) const;  // "" when absent
};

// Keys a manifest may name; the directory key is star_genome_dir.
const std::vector<std::string>& reference_keys();
// Keys every count run needs.
const std::vector<std::string>& required_reference_keys();

Reference load_reference(const std::string& path);

// True if a STAR index lists the splice junctions of its annotation but holds none, as in
// indexes that STAR Suite 1.14.2 and earlier built from a release name or URLs.
bool star_index_lacks_junctions(const std::string& directory);

struct ReferenceCheck {
  std::string mode;                 // "quick" or "full"
  bool ok = true;
  std::vector<std::string> problems;
  std::vector<std::string> notes;   // e.g. a modification time changed but the content did not
  uint64_t bytes_hashed = 0;
};

// quick: sizes and modification times of every file, and SHA-256s of files up to
// kQuickHashBytes (and of any file whose modification time changed); full: every SHA-256.
extern const uint64_t kQuickHashBytes;
ReferenceCheck check_reference(const Reference& reference, bool full);

// `multiomics reference init|check ...`
int reference_main(int argc, char** argv);

}  // namespace mrun
