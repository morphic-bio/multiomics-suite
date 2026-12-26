// Small utilities for the single-run command (`multiomics count`) and its stages.
#pragma once

#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace mrun {

// A user-facing error: printed as "ERROR: <what>" and the command exits 2.
class UsageError : public std::runtime_error {
 public:
  explicit UsageError(const std::string& what) : std::runtime_error(what) {}
};

[[noreturn]] void usage_error(const std::string& message);

std::string trim(const std::string& s);
std::string lower(std::string s);
std::vector<std::string> split(const std::string& s, char delimiter);
std::string join(const std::vector<std::string>& parts, const std::string& separator);
bool starts_with(const std::string& s, const std::string& prefix);
bool ends_with(const std::string& s, const std::string& suffix);

// STAR Suite's directory name for a feature type or library ID (PfMultiProcess sanitizeDirName).
std::string star_dir_name(std::string name);

// Reads a whole file; throws UsageError when it cannot.
std::string read_file(const std::string& path);
// Writes a file atomically (temporary file in the same directory, fsync, rename).
void write_file_atomic(const std::string& path, const std::string& content);
void make_dirs(const std::string& path);

bool path_exists(const std::string& path);
bool is_directory(const std::string& path);
bool is_regular_file(const std::string& path);  // follows symbolic links
uint64_t file_bytes(const std::string& path);
int64_t file_mtime_ns(const std::string& path);
std::string absolute_path(const std::string& path);             // lexical, no symlink resolution
std::string canonical_path(const std::string& path);            // symbolic links resolved
std::string resolve_against(const std::string& base_dir, const std::string& path);
std::string parent_dir(const std::string& path);
std::string base_name(const std::string& path);

std::string sha256_file(const std::string& path);
std::string sha256_bytes(const std::string& bytes);

// Shell quoting for rendered .sh files (single quotes where needed).
std::string shell_quote(const std::string& token);
std::string shell_join(const std::vector<std::string>& argv);
// JSON string escaping and a JSON array of strings.
std::string json_string(const std::string& s);
std::string json_string_array(const std::vector<std::string>& values);

// Current UTC time as ISO 8601 with seconds, and a compact stamp for directory names.
std::string utc_now_iso();
std::string utc_now_compact();

// CPUs available to this process (sched_getaffinity).
int available_cpus();

// The running executable (/proc/self/exe), resolved.
std::string self_executable();

}  // namespace mrun
