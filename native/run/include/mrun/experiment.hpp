// The experiment file of `multiomics count`: a sectioned CSV whose [libraries]
// section is STAR Suite's --pfMultiConfig library table plus the ATAC rows.
#pragma once

#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace mrun {

// One CSV line: RFC 4180 fields on a single line (quoted fields may hold
// commas and doubled quotes; a line break inside quotes is rejected).
std::vector<std::string> parse_csv_line(const std::string& line, const std::string& where);
std::string format_csv_line(const std::vector<std::string>& fields);

struct Library {
  std::vector<std::string> fields;  // as given (not padded)
  std::string raw;                  // the line as written in the file
  int line = 0;
  std::string get(const std::vector<std::string>& header, const std::string& column) const;
};

// One capture of a screen file: its identifier and its own values of [design] keys
// (the [captures] table), which replace the shared [design] values for that capture.
struct Capture {
  std::string id;
  std::vector<std::pair<std::string, std::string>> design;  // non-empty cells only
  int line = 0;                                             // of its [captures] row, or its first library row
};

struct Experiment {
  std::string path;       // absolute path of the file
  std::string directory;  // relative paths in the file resolve against this
  std::string text;       // the bytes as read
  std::string sha256;
  // A screen file ([libraries] has a capture column): its captures in order. Empty for a
  // single-capture file, which is planned and run exactly as before captures existed.
  std::vector<Capture> captures;
  // Set on the single-capture experiment derived from a screen file (derive_capture).
  std::string capture_id, screen_id, source_sha256;
  bool is_screen() const { return !captures.empty(); }
  const Capture* find_capture(const std::string& id) const;
  std::vector<std::pair<std::string, std::string>> run, design, analysis;
  std::vector<std::string> library_header;
  std::string library_header_raw;
  std::vector<Library> libraries;
  // [processing-options]: each line is an option and its values; "!--name" removes.
  std::vector<std::vector<std::string>> processing_options;

  const std::string* find_run(const std::string& key) const;
  std::string run_value(const std::string& key, const std::string& fallback) const;
  const std::string* find_design(const std::string& key) const;
  const std::string* find_analysis(const std::string& key) const;
  int column(const std::string& name) const;  // -1 when absent
  bool has_library(const std::string& library_type) const;
};

Experiment parse_experiment(const std::string& path);
// Parses experiment text; `path` labels messages and `directory` resolves relative paths.
Experiment parse_experiment_text(const std::string& text, const std::string& path, const std::string& directory);

// [libraries] columns and [design] keys whose values are paths (relative ones resolve against
// the experiment file's directory).
const std::set<std::string>& library_path_columns();
const std::set<std::string>& design_file_keys();

// The name of the [libraries] column that assigns a row to a capture.
extern const char* const kCaptureColumn;
// A capture identifier: [A-Za-z0-9][A-Za-z0-9._-]*, at most 64 characters.
bool valid_capture_id(const std::string& id);

// The single-capture experiment file of one capture of a screen file: the shared [run],
// [design], [analysis] and [processing-options], that capture's library rows without the
// capture column, and its own [design] values; paths are made absolute so the text stands
// alone. [analysis] is "run,no" unless the screen file sets per_capture,yes.
std::string capture_experiment_text(const Experiment& screen, const std::string& capture_id);
// The same, parsed (library line numbers are those of the screen file).
Experiment derive_capture(const Experiment& screen, const std::string& capture_id);

// The canonical description of a single-capture experiment that the pooled command compares
// when it adopts a capture run: identifier, profile, the [run] keys other than threads,
// chromap_threads, reference and profile, the library rows, [design] and
// [processing-options], with paths made absolute. [analysis] is not part of it.
std::string capture_fingerprint_text(const Experiment& single, const std::string& profile);
std::string capture_fingerprint(const Experiment& single, const std::string& profile);

// Library types, as written in the library_type column.
extern const char* const kGeneExpression;
extern const char* const kChromatinAccessibility;
extern const char* const kAntibodyCapture;
extern const char* const kMultiplexingCapture;
extern const char* const kCrisprGuideCapture;
extern const char* const kCustom;

}  // namespace mrun
