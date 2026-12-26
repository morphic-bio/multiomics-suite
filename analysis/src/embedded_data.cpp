#include "msa/embedded_data.hpp"

#include <fstream>
#include <mutex>
#include <sstream>

#include "msa/common.hpp"

#ifdef MSA_EMBEDDED_DATA
// Generated at configure time from analysis/data (see MSA_EMBED_DATA in CMakeLists.txt): defines
// kEmbedded[] and kEmbeddedCount.
#include "msa_embedded_data.inc"
#else
namespace {
const msa::EmbeddedFile* const kEmbedded = nullptr;
const size_t kEmbeddedCount = 0;
}  // namespace
#endif

namespace msa {

const char* const kEmbeddedPrefix = "embedded:";

namespace {
void verify_embedded_once() {
  static std::once_flag once;
  std::call_once(once, [] {
    for (size_t i = 0; i < kEmbeddedCount; ++i) {
      const EmbeddedFile& f = kEmbedded[i];
      if (sha256_bytes(std::string(f.data, f.size)) != f.sha256)
        fail(std::string("compiled-in data file differs from its build-time SHA-256: ") + f.path);
    }
  });
}
}  // namespace

const EmbeddedFile* embedded_file(const std::string& path) {
  if (kEmbeddedCount == 0 || !starts_with(path, kEmbeddedPrefix)) return nullptr;
  verify_embedded_once();
  for (size_t i = 0; i < kEmbeddedCount; ++i)
    if (path == kEmbedded[i].path) return &kEmbedded[i];
  return nullptr;
}

std::vector<const EmbeddedFile*> embedded_files() {
  std::vector<const EmbeddedFile*> out;
  for (size_t i = 0; i < kEmbeddedCount; ++i) out.push_back(&kEmbedded[i]);
  return out;
}

std::string embedded_data_digest() {
  if (kEmbeddedCount == 0) return "";
  std::string lines;
  for (size_t i = 0; i < kEmbeddedCount; ++i)
    lines += std::string(kEmbedded[i].path) + " " + kEmbedded[i].sha256 + "\n";
  return sha256_bytes(lines);
}

std::unique_ptr<std::istream> open_text_input(const std::string& path) {
  if (const EmbeddedFile* f = embedded_file(path))
    return std::unique_ptr<std::istream>(new std::istringstream(std::string(f->data, f->size)));
  std::unique_ptr<std::istream> in(new std::ifstream(path));
  if (!*in) return nullptr;
  return in;
}

}  // namespace msa
