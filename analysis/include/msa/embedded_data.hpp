// Reference data compiled into the executable.
//
// Builds configured with MSA_EMBED_DATA (the composed `multiomics` executable) compile every file
// under analysis/data into the binary and set MSA_DATA_DIR to "embedded:analysis/data". Paths with
// that prefix are then served from memory by the file helpers (file_exists, file_size, md5_file,
// sha256_file, LineReader, open_text_input), so the executable needs no data directory. Other
// builds embed nothing and read MSA_DATA_DIR from disk, as before.
#pragma once

#include <cstddef>
#include <istream>
#include <memory>
#include <string>
#include <vector>

namespace msa {

struct EmbeddedFile {
  const char* path;    // "embedded:analysis/data/<relative path>"
  const char* data;
  size_t size;
  const char* sha256;  // recorded at build time; checked on first use
};

extern const char* const kEmbeddedPrefix;  // "embedded:"

// The compiled-in file at `path`, or nullptr (no embedded data, or not an embedded path). The first
// lookup checks every compiled-in file against its recorded SHA-256 and fails on a mismatch.
const EmbeddedFile* embedded_file(const std::string& path);

// All compiled-in files, sorted by path (empty when nothing is embedded).
std::vector<const EmbeddedFile*> embedded_files();

// SHA-256 over the sorted "<path> <sha256>\n" lines of all compiled-in files ("" when none).
std::string embedded_data_digest();

// A text stream over an embedded file or a file on disk; nullptr if it cannot be opened.
std::unique_ptr<std::istream> open_text_input(const std::string& path);

}  // namespace msa
