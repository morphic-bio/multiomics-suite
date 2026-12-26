#include "mrun/experiment.hpp"

#include <algorithm>
#include <cctype>
#include <set>

#include "mrun/util.hpp"

namespace mrun {

const char* const kGeneExpression = "Gene Expression";
const char* const kChromatinAccessibility = "Chromatin Accessibility";
const char* const kAntibodyCapture = "Antibody Capture";
const char* const kMultiplexingCapture = "Multiplexing Capture";
const char* const kCrisprGuideCapture = "CRISPR Guide Capture";
const char* const kCustom = "Custom";
const char* const kCaptureColumn = "capture";

const std::set<std::string>& library_path_columns() {
  static const std::set<std::string> columns = {"fastqs", "star_feature_ref", "star_whitelist", "star_hash_sample_table",
                                                "star_barcode_output_map"};
  return columns;
}

const std::set<std::string>& design_file_keys() {
  static const std::set<std::string> keys = {"hash_sample_attributes", "feature_call_conditions", "guide_to_target", "guide_sites"};
  return keys;
}

bool valid_capture_id(const std::string& id) {
  if (id.empty() || id.size() > 64 || !std::isalnum(static_cast<unsigned char>(id[0]))) return false;
  for (char c : id)
    if (!std::isalnum(static_cast<unsigned char>(c)) && c != '.' && c != '_' && c != '-') return false;
  return true;
}

std::vector<std::string> parse_csv_line(const std::string& line, const std::string& where) {
  std::vector<std::string> fields;
  std::string field;
  bool quoted = false, was_quoted = false;
  for (size_t i = 0; i < line.size(); ++i) {
    const char c = line[i];
    if (quoted) {
      if (c == '"') {
        if (i + 1 < line.size() && line[i + 1] == '"') {
          field.push_back('"');
          ++i;
        } else {
          quoted = false;
        }
      } else {
        field.push_back(c);
      }
    } else if (c == '"') {
      if (!field.empty() || was_quoted) usage_error(where + ": a quote may only open a field");
      quoted = was_quoted = true;
    } else if (c == ',') {
      fields.push_back(was_quoted ? field : trim(field));
      field.clear();
      was_quoted = false;
    } else {
      if (was_quoted && c != ' ' && c != '\t') usage_error(where + ": text after a closing quote");
      field.push_back(c);
    }
  }
  if (quoted) usage_error(where + ": unterminated quoted field");
  fields.push_back(was_quoted ? field : trim(field));
  return fields;
}

std::string format_csv_line(const std::vector<std::string>& fields) {
  std::string out;
  for (size_t i = 0; i < fields.size(); ++i) {
    if (i) out.push_back(',');
    const std::string& f = fields[i];
    if (f.find_first_of(",\"") != std::string::npos || (!f.empty() && (f.front() == ' ' || f.back() == ' '))) {
      out.push_back('"');
      for (char c : f) {
        if (c == '"') out.push_back('"');
        out.push_back(c);
      }
      out.push_back('"');
    } else {
      out += f;
    }
  }
  return out;
}

std::string Library::get(const std::vector<std::string>& header, const std::string& column) const {
  for (size_t i = 0; i < header.size(); ++i)
    if (header[i] == column) return i < fields.size() ? fields[i] : std::string();
  return "";
}

namespace {

const std::set<std::string> kRunKeys = {
    "id", "reference", "threads", "profile", "atac_output", "fragments", "gex_bam", "solo_features",
    "atac_barcode_sample_limit", "cells", "atac_summary", "max_reads", "chromap_threads", "macs3_qvalue",
    "atac_read_format"};
const std::set<std::string> kDesignKeys = {"hash_sample_attributes", "feature_call_conditions", "condition_library",
                                           "lane", "guide_sites", "guide_to_target", "moi", "guide_caller", "guide_min_umi"};
const std::set<std::string> kAnalysisKeys = {"run",           "spec",    "regulatory", "perturbation",
                                             "target_column", "control", "unlabelled_cells", "atac_markers", "perturbation_type",
                                             "perturbation_neighbors", "signature_split", "effect_compat", "per_capture",
                                             "association", "association_tests", "association_modalities", "association_pairs",
                                             "regulatory_links", "regulatory_marker_missing", "regulatory_marker_min_cells", "report"};
// [design] keys a capture may set for itself in the [captures] table. guide_to_target stays
// shared: the pooled perturbation stage needs one control label.
const std::set<std::string> kCaptureDesignKeys = {"lane", "condition_library", "hash_sample_attributes",
                                                  "feature_call_conditions"};

const std::string* find_in(const std::vector<std::pair<std::string, std::string>>& items, const std::string& key) {
  for (const auto& kv : items)
    if (kv.first == key) return &kv.second;
  return nullptr;
}

bool all_empty(const std::vector<std::string>& fields) {
  for (const auto& f : fields)
    if (!f.empty()) return false;
  return true;
}

}  // namespace

const Capture* Experiment::find_capture(const std::string& id) const {
  for (const auto& capture : captures)
    if (capture.id == id) return &capture;
  return nullptr;
}

const std::string* Experiment::find_run(const std::string& key) const { return find_in(run, key); }
const std::string* Experiment::find_design(const std::string& key) const { return find_in(design, key); }
const std::string* Experiment::find_analysis(const std::string& key) const { return find_in(analysis, key); }

std::string Experiment::run_value(const std::string& key, const std::string& fallback) const {
  const std::string* value = find_run(key);
  return value && !value->empty() ? *value : fallback;
}

int Experiment::column(const std::string& name) const {
  for (size_t i = 0; i < library_header.size(); ++i)
    if (library_header[i] == name) return static_cast<int>(i);
  return -1;
}

bool Experiment::has_library(const std::string& library_type) const {
  for (const auto& lib : libraries)
    if (lib.get(library_header, "library_type") == library_type) return true;
  return false;
}

Experiment parse_experiment(const std::string& path) {
  if (!is_regular_file(path)) usage_error("experiment file not found: " + path);
  const std::string absolute = absolute_path(path);
  return parse_experiment_text(read_file(absolute), absolute, parent_dir(absolute));
}

Experiment parse_experiment_text(const std::string& text, const std::string& path, const std::string& directory) {
  Experiment e;
  e.path = path;
  e.directory = directory;
  e.text = text;
  e.sha256 = sha256_bytes(e.text);

  std::string section;
  std::vector<std::string> captures_header;  // the [captures] table's header, once read
  std::vector<Capture> captures_table;
  std::set<std::string> seen_sections;
  std::vector<std::string> lines = split(e.text, '\n');
  for (size_t n = 0; n < lines.size(); ++n) {
    std::string line = lines[n];
    if (!line.empty() && line.back() == '\r') line.pop_back();
    const std::string where = e.path + ":" + std::to_string(n + 1);
    if (trim(line).empty()) continue;
    std::vector<std::string> fields = parse_csv_line(line, where);
    if (all_empty(fields) || starts_with(fields[0], "#")) continue;
    // A section header may carry empty trailing fields (spreadsheet export).
    if (fields[0].size() > 2 && fields[0].front() == '[' && fields[0].back() == ']') {
      for (size_t i = 1; i < fields.size(); ++i)
        if (!fields[i].empty()) usage_error(where + ": text after the section header");
      section = fields[0].substr(1, fields[0].size() - 2);
      static const std::set<std::string> known = {"run",      "libraries",          "captures", "design",
                                                  "analysis", "processing-options"};
      if (!known.count(section)) usage_error(where + ": unknown section [" + section + "]");
      if (!seen_sections.insert(section).second) usage_error(where + ": section [" + section + "] repeated");
      continue;
    }
    if (section.empty()) usage_error(where + ": text before the first section");
    if (section == "libraries") {
      if (e.library_header.empty()) {
        e.library_header = fields;
        e.library_header_raw = line;
        std::set<std::string> names;
        for (const auto& name : fields) {
          if (name.empty()) usage_error(where + ": empty column name in the [libraries] header");
          if (!names.insert(name).second) usage_error(where + ": column " + name + " repeated");
        }
        for (const char* required : {"fastqs", "sample", "library_type"})
          if (!names.count(required)) usage_error(where + ": [libraries] needs a " + required + " column");
        continue;
      }
      if (fields.size() > e.library_header.size()) usage_error(where + ": more fields than the header");
      e.libraries.push_back(Library{fields, line, static_cast<int>(n + 1)});
      continue;
    }
    if (section == "captures") {
      while (!fields.empty() && fields.back().empty()) fields.pop_back();
      if (captures_header.empty()) {
        if (fields[0] != kCaptureColumn) usage_error(where + ": the [captures] header starts with capture");
        std::set<std::string> names;
        for (size_t i = 0; i < fields.size(); ++i) {
          if (i > 0 && !kCaptureDesignKeys.count(fields[i]))
            usage_error(where + ": unknown [captures] column " + fields[i] +
                        " (lane, condition_library, hash_sample_attributes, feature_call_conditions)");
          if (!names.insert(fields[i]).second) usage_error(where + ": [captures] column " + fields[i] + " repeated");
        }
        captures_header = fields;
        continue;
      }
      if (fields.size() > captures_header.size()) usage_error(where + ": more fields than the [captures] header");
      Capture capture;
      capture.id = fields[0];
      capture.line = static_cast<int>(n + 1);
      if (!valid_capture_id(capture.id))
        usage_error(where + ": capture identifier '" + capture.id +
                    "' must match [A-Za-z0-9][A-Za-z0-9._-]* and have at most 64 characters");
      for (const auto& other : captures_table)
        if (other.id == capture.id) usage_error(where + ": capture " + capture.id + " repeated in [captures]");
      for (size_t i = 1; i < fields.size(); ++i)
        if (!fields[i].empty()) capture.design.emplace_back(captures_header[i], fields[i]);
      captures_table.push_back(capture);
      continue;
    }
    if (section == "processing-options") {
      while (!fields.empty() && fields.back().empty()) fields.pop_back();
      const std::string& option = fields[0];
      if (!(starts_with(option, "--") || starts_with(option, "!--")) || option.size() < 3)
        usage_error(where + ": a processing option starts with -- (or !-- to remove one)");
      if (starts_with(option, "!") && fields.size() != 1)
        usage_error(where + ": a removal (!--name) takes no values");
      e.processing_options.push_back(fields);
      continue;
    }
    // Key-value sections.
    size_t last = fields.size();
    while (last > 2 && fields[last - 1].empty()) --last;
    if (last > 2) usage_error(where + ": a " + section + " line is key,value");
    const std::string key = fields[0];
    const std::string value = fields.size() > 1 ? fields[1] : "";
    auto& items = section == "run" ? e.run : section == "design" ? e.design : e.analysis;
    const auto& known = section == "run" ? kRunKeys : section == "design" ? kDesignKeys : kAnalysisKeys;
    const auto dot = key.find('.');
    const bool stage_option = section == "analysis" && dot != std::string::npos &&
        std::set<std::string>{"run", "regulatory", "perturbation", "association", "association_rna", "association_sites", "association_peaks"}.count(key.substr(0, dot)) &&
        dot + 1 < key.size();
    if (!known.count(key) && !stage_option) usage_error(where + ": unknown [" + section + "] key " + key);
    if (stage_option && value.empty()) usage_error(where + ": [analysis] " + key + " needs a value");
    if (find_in(items, key)) usage_error(where + ": [" + section + "] key " + key + " repeated");
    items.emplace_back(key, value);
  }
  if (e.run_value("id", "").empty()) usage_error(e.path + ": [run] id is required");
  if (e.libraries.empty()) usage_error(e.path + ": [libraries] has no rows");

  // A capture column makes the file a screen file; without it nothing below applies and the
  // file is the single-capture file it always was.
  const int capture_column = e.column(kCaptureColumn);
  if (capture_column < 0) {
    if (seen_sections.count("captures"))
      usage_error(e.path + ": [captures] needs a " + std::string(kCaptureColumn) + " column in [libraries]");
    if (e.find_analysis("per_capture"))
      usage_error(e.path + ": [analysis] per_capture is only for a file whose [libraries] has a capture column");
    return e;
  }
  std::vector<Capture> from_rows;
  for (const auto& lib : e.libraries) {
    const std::string id = lib.get(e.library_header, kCaptureColumn);
    const std::string where = e.path + ":" + std::to_string(lib.line);
    if (id.empty()) usage_error(where + ": capture is empty");
    if (!valid_capture_id(id))
      usage_error(where + ": capture identifier '" + id +
                  "' must match [A-Za-z0-9][A-Za-z0-9._-]* and have at most 64 characters");
    bool known = false;
    for (const auto& capture : from_rows) known = known || capture.id == id;
    if (!known) {
      Capture capture;
      capture.id = id;
      capture.line = lib.line;
      from_rows.push_back(capture);
    }
  }
  if (seen_sections.count("captures")) {
    if (captures_table.empty()) usage_error(e.path + ": [captures] has no rows");
    for (const auto& capture : captures_table) {
      bool used = false;
      for (const auto& row : from_rows) used = used || row.id == capture.id;
      if (!used)
        usage_error(e.path + ":" + std::to_string(capture.line) + ": capture " + capture.id +
                    " has no rows in [libraries]");
    }
    for (const auto& row : from_rows) {
      bool listed = false;
      for (const auto& capture : captures_table) listed = listed || capture.id == row.id;
      if (!listed)
        usage_error(e.path + ":" + std::to_string(row.line) + ": capture " + row.id + " is not listed in [captures]");
    }
    e.captures = captures_table;
  } else {
    e.captures = from_rows;
  }
  if (const std::string* per_capture = e.find_analysis("per_capture"))
    if (!per_capture->empty() && *per_capture != "yes" && *per_capture != "no")
      usage_error(e.path + ": [analysis] per_capture must be yes or no (got " + *per_capture + ")");
  return e;
}

// ---------------------------------------------------------------- captures of a screen file

std::string capture_experiment_text(const Experiment& screen, const std::string& capture_id) {
  const Capture* capture = screen.find_capture(capture_id);
  if (!capture) usage_error(screen.path + ": no capture " + capture_id);
  const int capture_column = screen.column(kCaptureColumn);
  auto line = [](const std::string& key, const std::string& value) { return format_csv_line({key, value}) + "\n"; };
  auto absolute = [&screen](const std::string& value) {
    return value.empty() ? value : resolve_against(screen.directory, value);
  };
  std::string out = "# Capture " + capture_id + ": the single-capture experiment multiomics count derives from a screen file.\n[run]\n";
  for (const auto& kv : screen.run) {
    if (kv.first == "id") out += line("id", capture_id);
    else if (kv.first == "reference") out += line(kv.first, absolute(kv.second));
    else out += line(kv.first, kv.second);
  }
  out += "\n[libraries]\n";
  auto without_capture = [capture_column](std::vector<std::string> fields) {
    if (static_cast<size_t>(capture_column) < fields.size())
      fields.erase(fields.begin() + capture_column);
    return fields;
  };
  out += format_csv_line(without_capture(screen.library_header)) + "\n";
  for (const auto& lib : screen.libraries) {
    if (lib.get(screen.library_header, kCaptureColumn) != capture_id) continue;
    std::vector<std::string> fields = lib.fields;
    for (size_t i = 0; i < fields.size(); ++i)
      if (library_path_columns().count(screen.library_header[i])) fields[i] = absolute(fields[i]);
    out += format_csv_line(without_capture(fields)) + "\n";
  }
  // [design]: the shared keys, each replaced by the capture's own value when it has one, then
  // the capture's keys the shared section does not name.
  std::string design;
  auto design_value = [&](const std::string& key, const std::string& value) {
    return design_file_keys().count(key) ? absolute(value) : value;
  };
  for (const auto& kv : screen.design) {
    if (kv.first == "guide_sites" && (!screen.find_analysis("per_capture") || *screen.find_analysis("per_capture") != "yes")) continue;
    const std::string* own = find_in(capture->design, kv.first);
    design += line(kv.first, design_value(kv.first, own ? *own : kv.second));
  }
  for (const auto& kv : capture->design)
    if (!find_in(screen.design, kv.first)) design += line(kv.first, design_value(kv.first, kv.second));
  if (!design.empty()) out += "\n[design]\n" + design;
  out += "\n[analysis]\n";
  const std::string* per_capture = screen.find_analysis("per_capture");
  if (per_capture && *per_capture == "yes") {
    for (const auto& kv : screen.analysis) {
      if (kv.first == "per_capture") continue;
      const bool path = (kv.first == "spec" || kv.first == "association_pairs" || kv.first == "association_rna.pairs") && !kv.second.empty();
      out += line(kv.first, path ? absolute(kv.second) : kv.second);
    }
  } else {
    out += line("run", "no");
  }
  if (!screen.processing_options.empty()) {
    out += "\n[processing-options]\n";
    for (const auto& option : screen.processing_options) out += format_csv_line(option) + "\n";
  }
  return out;
}

Experiment derive_capture(const Experiment& screen, const std::string& capture_id) {
  Experiment e = parse_experiment_text(capture_experiment_text(screen, capture_id), screen.path, screen.directory);
  // Messages about a library row name its line in the screen file.
  size_t next = 0;
  for (const auto& lib : screen.libraries) {
    if (lib.get(screen.library_header, kCaptureColumn) != capture_id) continue;
    if (next < e.libraries.size()) e.libraries[next++].line = lib.line;
  }
  e.capture_id = capture_id;
  e.screen_id = screen.run_value("id", "");
  e.source_sha256 = screen.sha256;
  return e;
}

std::string capture_fingerprint_text(const Experiment& single, const std::string& profile) {
  static const std::set<std::string> not_compared = {"id", "threads", "chromap_threads", "reference", "profile"};
  auto absolute = [&single](const std::string& value) { return resolve_against(single.directory, value); };
  std::string out = "multiomics-capture-fingerprint/1\nid\t" + single.run_value("id", "") + "\nprofile\t" + profile + "\n";
  std::vector<std::pair<std::string, std::string>> run = single.run, design = single.design;
  std::sort(run.begin(), run.end());
  std::sort(design.begin(), design.end());
  for (const auto& kv : run)
    if (!not_compared.count(kv.first) && !kv.second.empty()) out += "run\t" + kv.first + "\t" + kv.second + "\n";
  size_t row = 0;
  for (const auto& lib : single.libraries) {
    for (size_t i = 0; i < lib.fields.size() && i < single.library_header.size(); ++i) {
      const std::string& column = single.library_header[i];
      if (lib.fields[i].empty() || column == kCaptureColumn) continue;
      out += "library\t" + std::to_string(row) + "\t" + column + "\t" +
             (library_path_columns().count(column) ? absolute(lib.fields[i]) : lib.fields[i]) + "\n";
    }
    ++row;
  }
  for (const auto& kv : design)
    if (!kv.second.empty())
      out += "design\t" + kv.first + "\t" + (design_file_keys().count(kv.first) ? absolute(kv.second) : kv.second) + "\n";
  size_t option = 0;
  for (const auto& fields : single.processing_options) out += "option\t" + std::to_string(option++) + "\t" + join(fields, "\t") + "\n";
  return out;
}

std::string capture_fingerprint(const Experiment& single, const std::string& profile) {
  return sha256_bytes(capture_fingerprint_text(single, profile));
}

}  // namespace mrun
