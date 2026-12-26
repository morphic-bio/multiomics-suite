#include "mrun/guide_design.hpp"
#include "mrun/experiment.hpp"
#include "mrun/pkg_io.hpp"
#include "mrun/util.hpp"
#include <dirent.h>
#include <cmath>
#include <sstream>
#include <algorithm>
#include <map>
#include <set>

namespace mrun {
namespace {
using Row = std::map<std::string, std::string>;
std::vector<Row> rows(const std::string& path, char separator,
                      const std::vector<std::string>& required) {
  pkg::TextReader reader(path);
  std::string line;
  std::vector<std::string> header;
  std::vector<Row> result;
  while (reader.next(line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    auto fields = separator == ',' ? parse_csv_line(line, path) : split(line, separator);
    if (header.empty()) {
      header = fields;
      std::set<std::string> names(header.begin(), header.end());
      if (names.size() != header.size()) usage_error("duplicate column in " + path);
      for (const auto& key : required)
        if (!names.count(key)) usage_error(path + " requires column " + key);
      continue;
    }
    if (fields.size() != header.size()) usage_error("wrong field count in " + path);
    Row row;
    for (size_t i = 0; i < header.size(); ++i) row[header[i]] = fields[i];
    result.push_back(std::move(row));
  }
  if (header.empty() || result.empty()) usage_error("empty table " + path);
  return result;
}
void safe(const std::string& value, const std::string& field) {
  if (value.empty() || value.find_first_of("\t\r\n|\"") != std::string::npos)
    usage_error("empty or invalid guide design " + field);
}
std::string barcode(std::string value) {
  if (ends_with(value, "-1")) value.resize(value.size() - 2);
  safe(value, "barcode");
  return value;
}
// One design row, in file order: `group` is the row's label for the association test (the
// target of a targeting guide; a non-targeting guide's own target entry, or else its ID).
struct DesignGuide { std::string id, group; bool non_targeting, eligible; };
struct Design { std::map<std::string, std::string> labels; std::string control; std::vector<DesignGuide> guides; };
Design read_design(const std::string& table, const std::string& reference) {
  std::map<std::string, std::string> sequences;
  for (const auto& row : rows(reference, ',', {"sequence"})) {
    // Native feature counting accepts both the 10x id header and the CAT-ATAC
    // name header. The published CAT reference repeats identical HIC2 rows;
    // packaging already collapses these by identifier. Never accept a repeat
    // with a different sequence when validating the experimental design.
    const auto key = row.count("id") ? "id" : "name";
    if (!row.count(key)) usage_error(reference + " requires column id or name");
    const auto& id = row.at(key); safe(id, "guide ID");
    const auto inserted = sequences.emplace(id, row.at("sequence"));
    if (!inserted.second && inserted.first->second != row.at("sequence"))
      usage_error("conflicting sequences for reference guide " + id);
  }
  Design d;
  std::set<std::string> targets;
  for (const auto& row : rows(table, '\t', {"guide_id", "sequence", "target", "non_targeting", "analysis_control_label"})) {
    const auto& id = row.at("guide_id");
    const auto ref = sequences.find(id);
    if (ref == sequences.end() || ref->second != row.at("sequence"))
      usage_error("guide design ID/sequence differs from counting reference: " + id);
    const auto& nt = row.at("non_targeting");
    if (nt != "true" && nt != "false") usage_error("non_targeting must be true or false: " + id);
    const auto eligible = row.count("eligible_for_tests") ? row.at("eligible_for_tests") : "true";
    if (eligible != "true" && eligible != "false") usage_error("eligible_for_tests must be true or false: " + id);
    std::string label;
    if (eligible == "false") {
      if (nt != "false" || !row.at("target").empty() || !row.at("analysis_control_label").empty())
        usage_error("ineligible guide must have no target or control designation: " + id);
    } else if (nt == "true") {
      label = row.at("analysis_control_label"); safe(label, "control label");
      if (!d.control.empty() && d.control != label) usage_error("inconsistent guide control labels");
      d.control = label;
    } else {
      label = row.at("target"); safe(label, "target");
      if (!row.at("analysis_control_label").empty()) usage_error("targeting guide has a control label: " + id);
      targets.insert(label);
    }
    if (!d.labels.emplace(id, label).second) usage_error("duplicate design guide " + id);
    DesignGuide guide{id, label, nt == "true", eligible == "true"};
    if (guide.non_targeting && guide.eligible) {
      guide.group = row.at("target").empty() ? id : row.at("target");
      safe(guide.group, "non-targeting target");
    }
    d.guides.push_back(guide);
  }
  for (const auto& guide : d.guides)
    if (guide.non_targeting && targets.count(guide.group))
      usage_error("non-targeting guide " + guide.id + " shares the target label " + guide.group + " with targeting guides");
  if (d.labels.size() != sequences.size()) usage_error("guide design must cover every counting reference guide");
  if (d.control.empty() || targets.empty() || targets.count(d.control))
    usage_error("guide design needs distinct targeting and non-targeting control labels");
  return d;
}
}
std::string validate_guide_design(const std::string& table, const std::string& reference) {
  return read_design(table, reference).control;
}
GuideTestTables guide_test_tables(const std::string& table, const std::string& reference) {
  const auto design = read_design(table, reference);
  GuideTestTables t;
  t.control = design.control;
  t.guides_text = "id\ttarget\tnon_targeting\n";
  t.targets_text = "target\tkind\n";
  std::set<std::string> labels;
  for (const auto& guide : design.guides)
    if (guide.eligible) labels.insert(guide.group);
  std::set<std::string> listed;
  std::string negative;
  for (const auto& guide : design.guides) {
    ++t.guides;
    // An ineligible guide keeps its place in every cell's guide set under a label that no
    // pair may name: it is in neither family of the targets table.
    const std::string label = guide.eligible ? guide.group : "ineligible:" + guide.id;
    if (!guide.eligible) {
      ++t.ineligible_guides;
      if (labels.count(label)) usage_error("a guide design target is named like an ineligible guide's label: " + label);
    }
    t.guides_text += guide.id + "\t" + label + "\t" + (guide.non_targeting ? "1" : "0") + "\n";
    if (!guide.eligible || !listed.insert(label).second) continue;
    if (guide.non_targeting) {
      ++t.negative_groups;
      negative += label + "\tnegative\n";
    } else {
      ++t.targets;
      t.targets_text += label + "\tdiscovery\n";
    }
  }
  t.targets_text += negative;
  return t;
}
namespace {
struct Call { std::string guides, label, status; size_t n, targeting; };

Call classify(const Design& design, const std::vector<std::string>& guides) {
    const size_t n = guides.size();
    size_t targeting = 0;
    std::set<std::string> seen, labels;
    for (const auto& guide : guides) {
      const auto it = design.labels.find(guide);
      if (it == design.labels.end()) usage_error("called guide absent from design: " + guide);
      if (!seen.insert(guide).second) usage_error("duplicate called guide " + guide);
      labels.insert(it->second);
      targeting += !it->second.empty() && it->second != design.control;
    }
    // A co-called unresolved guide cannot be discarded to turn a mixed cell
    // into a known single-target or control cell. Counts/calls remain intact.
    const bool unresolved = labels.count("");
    const std::string label = !unresolved && labels.size() == 1 ? *labels.begin() : "";
    const std::string status = n == 0 ? "no_call" : unresolved ? "unresolved_guide" : labels.size() > 1 ? "mixed_target" :
                                label == design.control ? "non_targeting" : "single_target";
    return {join(guides, "|"), label, status, n, targeting};
}
}

Json decode_guide_design(const std::string& table, const std::string& reference,
                         const std::string& calls, const std::vector<std::string>& cells,
                         const std::string& output) {
  const auto design = read_design(table, reference);
  std::map<std::string, Call> decoded;
  double threshold = -1;
  for (const auto& row : rows(calls, ',', {"cell_barcode", "num_features", "feature_call", "caller", "default_fdr"})) {
    if (row.at("caller") != "ambient-fdr") usage_error("guide design requires this run's ambient-fdr calls");
    const auto& count = row.at("num_features");
    if (count.empty() || count.find_first_not_of("0123456789") != std::string::npos)
      usage_error("invalid guide-call count");
    size_t n; double q;
    try { n = std::stoull(count); size_t end = 0; q = std::stod(row.at("default_fdr"), &end);
      if (end != row.at("default_fdr").size()) usage_error("invalid guide-call threshold");
    } catch (const std::invalid_argument&) { usage_error("invalid guide-call value"); }
      catch (const std::out_of_range&) { usage_error("out-of-range guide-call value"); }
    if (!std::isfinite(q) || q <= 0 || q >= 1 || (threshold >= 0 && threshold != q))
      usage_error("invalid or inconsistent guide-call threshold");
    threshold = q;
    const auto& text = row.at("feature_call");
    const bool empty = text.empty() || text == "None" || text == "NA";
    const auto guides = empty ? std::vector<std::string>{} : split(text, '|');
    if (guides.size() != n) usage_error("guide-call count differs from guide list");
    const auto call = classify(design, guides);
    if (!decoded.emplace(barcode(row.at("cell_barcode")), call).second)
      usage_error("duplicate guide-call barcode");
  }
  std::string text = "barcode\tguide_call\tguide_count\tguide_target\tguide_assignment_status\n";
  std::set<std::string> seen;
  std::map<std::string, int64_t> counts;
  for (const auto& cell : cells) {
    const auto bc = barcode(cell);
    if (!seen.insert(bc).second) usage_error("duplicate final cell barcode");
    const auto it = decoded.find(bc);
    if (it == decoded.end()) usage_error("missing own guide-call row for final cell " + bc);
    const auto& call = it->second;
    text += bc + "\t" + call.guides + "\t" + std::to_string(call.n) + "\t" + call.label + "\t" + call.status + "\n";
    ++counts[call.status];
  }
  write_file_atomic(output, text);
  Json record = Json::object(), by_status = Json::object();
  for (const auto& kv : counts) by_status.set(kv.first, kv.second);
  record.set("schema", "multiomics-guide-design/1");
  record.set("cells", static_cast<uint64_t>(cells.size()));
  record.set("control", design.control);
  record.set("target_column", "guide_target");
  record.set("caller", "ambient-fdr");
  record.set("default_fdr", threshold);
  record.set("assignment_counts", by_status);
  int64_t ineligible = 0;
  for (const auto& guide : design.labels) ineligible += guide.second.empty();
  if (ineligible) {
    record.set("ineligible_guides", ineligible);
    record.set("ineligible_guide_policy", "Retain counts and calls; any cell with an ineligible guide is unlabelled, including co-calls with verified guides");
  }
  record.set("no_call_and_mixed_target", "Unlabelled; retained in the object, excluded from perturbation analysis with unlabelled_cells=drop");
  record.set("guide_to_target", table);
  record.set("guide_to_target_sha256", sha256_file(table));
  record.set("feature_reference", reference);
  record.set("feature_reference_sha256", sha256_file(reference));
  record.set("own_calls", calls);
  record.set("own_calls_sha256", sha256_file(calls));
  record.set("observation_table", output);
  return record;
}

std::string guide_matrix_directory(const std::string& processing, const std::string& feature_type,
                                   const std::string& library_id) {
  const std::string base = processing + "/cr_assign/" + star_dir_name(feature_type) + "/" + star_dir_name(library_id);
  auto holds_matrix = [](const std::string& directory) {
    return is_regular_file(directory + "/matrix.mtx") || is_regular_file(directory + "/matrix.mtx.gz");
  };
  if (holds_matrix(base)) return base;
  std::vector<std::string> found;
  if (DIR* dir = opendir(base.c_str())) {
    while (dirent* entry = readdir(dir)) {
      const std::string name = entry->d_name;
      if (name[0] != '.' && holds_matrix(base + "/" + name)) found.push_back(base + "/" + name);
    }
    closedir(dir);
  }
  std::sort(found.begin(), found.end());
  if (found.empty())
    usage_error("no raw guide matrix (matrix.mtx or matrix.mtx.gz) in " + base + " or its subdirectories");
  if (found.size() > 1) usage_error("more than one raw guide matrix under " + base + ": " + join(found, ", "));
  return found.front();
}

Json decode_guide_counts(const std::string& table, const std::string& reference,
                         const std::string& directory, const std::vector<std::string>& cells,
                         const std::string& output, int64_t min_umi) {
  if (min_umi < 1) usage_error("guide_min_umi must be positive");
  const Design design = read_design(table, reference);
  const auto features = pkg::resolve_required(directory, "features.tsv");
  const auto barcodes = pkg::resolve_required(directory, "barcodes.tsv");
  const auto matrix = pkg::resolve_required(directory, "matrix.mtx");
  const auto names = pkg::read_barcodes(barcodes, true);
  std::vector<std::string> ids;
  std::set<std::string> unique;
  pkg::TextReader f(features);
  std::string line;
  while (f.next(line)) {
    const auto id = line.substr(0, line.find_first_of("\t\r"));
    if (!design.labels.count(id) || !unique.insert(id).second)
      usage_error("unknown or repeated guide in raw matrix: " + id);
    ids.push_back(id);
  }
  if (ids.size() != design.labels.size()) usage_error("raw guide matrix does not cover the design");
  std::map<std::string, size_t> index;
  for (size_t i = 0; i < names.size(); ++i)
    if (!index.emplace(names[i], i).second) usage_error("duplicate raw guide barcode");
  // The counter writes a real Matrix Market header even for integer counts.
  pkg::TextReader input(matrix);
  if (!input.next(line) || (lower(trim(line)) != "%%matrixmarket matrix coordinate real general" &&
                            lower(trim(line)) != "%%matrixmarket matrix coordinate integer general"))
    usage_error("expected a coordinate guide matrix");
  std::vector<std::vector<size_t>> hits(names.size());
  int64_t expected = -1, entries = 0;
  while (input.next(line)) {
    if (line.empty() || line.front() == '%') continue;
    std::istringstream row(line);
    int64_t i, j;
    double value;
    std::string extra;
    if (expected == -1) {
      if (!(row >> i >> j >> expected) || (row >> extra) || expected < 0 ||
          i != static_cast<int64_t>(ids.size()) || j != static_cast<int64_t>(names.size()))
        usage_error("guide matrix dimensions differ from features or barcodes");
      continue;
    }
    if (!(row >> i >> j >> value) || (row >> extra) || i < 1 || j < 1 ||
        i > static_cast<int64_t>(ids.size()) || j > static_cast<int64_t>(names.size()) ||
        !std::isfinite(value) || value < 0 || value != std::floor(value))
      usage_error("invalid coordinate or non-integer raw guide count in " + matrix);
    if (value >= min_umi) hits[j - 1].push_back(i - 1);
    ++entries;
  }
  if (entries != expected) usage_error("raw guide matrix entry count mismatch");
  std::string text = "barcode\tguide_call\tguide_count\tguide_target\tguide_assignment_status\tguide_count_targeting\n";
  std::set<std::string> seen;
  std::map<std::string, int64_t> by_status;
  int64_t absent = 0;
  for (const auto& cell : cells) {
    const auto bc = barcode(cell);
    if (!seen.insert(bc).second) usage_error("duplicate final cell barcode");
    const auto pos = index.find(bc);
    std::vector<std::string> guides;
    if (pos == index.end()) ++absent;
    else {
      auto& indices = hits[pos->second];
      std::sort(indices.begin(), indices.end());
      for (auto i : indices) guides.push_back(ids[i]);
    }
    const auto call = classify(design, guides);
    text += bc + "\t" + call.guides + "\t" + std::to_string(call.n) + "\t" + call.label + "\t" +
            call.status + "\t" + std::to_string(call.targeting) + "\n";
    ++by_status[call.status];
  }
  if (!cells.empty() && static_cast<size_t>(absent) == cells.size())
    usage_error("no final cell barcodes match the raw guide matrix");
  write_file_atomic(output, text);
  Json record = Json::object(), counts = Json::object();
  for (const auto& kv : by_status) counts.set(kv.first, kv.second);
  record.set("schema", "multiomics-guide-design/1"); record.set("cells", cells.size());
  record.set("control", design.control); record.set("target_column", "guide_target");
  record.set("caller", "min-umi"); record.set("minimum_umi", min_umi); record.set("cells_without_matrix_row", absent);
  record.set("assignment_counts", counts); record.set("guide_to_target", table); record.set("guide_to_target_sha256", sha256_file(table));
  record.set("feature_reference", reference); record.set("feature_reference_sha256", sha256_file(reference));
  record.set("raw_matrix", matrix); record.set("raw_matrix_sha256", sha256_file(matrix));
  record.set("features_sha256", sha256_file(features)); record.set("barcodes_sha256", sha256_file(barcodes));
  record.set("observation_table", output);
  return record;
}
}
