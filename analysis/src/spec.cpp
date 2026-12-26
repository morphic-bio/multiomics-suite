#include "msa/spec.hpp"

#define BOOST_BIND_GLOBAL_PLACEHOLDERS
#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>

#include "msa/common.hpp"
#include "msa/embedded_data.hpp"
#include "msa/pipeline.hpp"

namespace msa {
namespace {
using Tree = boost::property_tree::ptree;
std::string read_small(const std::string& path) {
  if (const EmbeddedFile* e = embedded_file(path)) {
    if (e->size > 1024 * 1024) fail("spec exceeds 1 MiB: " + path);
    return std::string(e->data, e->size);
  }
  std::ifstream in(path);
  if (!in) fail("cannot read spec: " + path);
  std::string text;
  char buffer[4096];
  while (in.read(buffer, sizeof(buffer)) || in.gcount()) {
    text.append(buffer, static_cast<size_t>(in.gcount()));
    if (text.size() > 1024 * 1024) fail("spec exceeds 1 MiB: " + path);
  }
  return text;
}
Tree parse(const std::string& text) {
  Tree out;
  std::istringstream input(text);
  boost::property_tree::read_json(input, out);
  return out;
}
const Tree* child(const Tree& tree, const std::string& name) {
  const Tree* found = nullptr;
  for (const auto& entry : tree) {
    if (entry.first != name) continue;
    if (found) fail("duplicate JSON key: " + name);
    found = &entry.second;
  }
  return found;
}
void object(const Tree& tree, const std::string& where) {
  if (!tree.data().empty()) fail(where + " must be a JSON object");
  std::set<std::string> keys;
  for (const auto& kv : tree)
    if (kv.first.empty() || !keys.insert(kv.first).second)
      fail(where + " has an empty or duplicate key: " + kv.first);
}
std::string scalar(const Tree& tree) {
  if (!tree.empty() || tree.data().empty() || tree.data() == "null") fail("expected a nonempty scalar value");
  return tree.data();
}
std::string at(const Tree& tree, const std::string& name, const std::string& fallback = "") {
  const auto* value = child(tree, name);
  return value ? scalar(*value) : fallback;
}
std::string native_value(const Tree& tree) {
  if (tree.empty()) return scalar(tree);
  std::string out;
  for (const auto& kv : tree) {
    if (!kv.first.empty()) fail("native options accept scalars or arrays of scalars");
    const auto v = scalar(kv.second);
    if (v.find(',') != std::string::npos) fail("commas are ambiguous inside a native option array");
    if (!out.empty()) out += ',';
    out += v;
  }
  return out;
}
std::string validate_scalar(const Tree& tree, const std::string& type) {
  const std::string value = scalar(tree);
  if (type == "string") return value;
  if (type == "boolean") {
    if (value == "true" || value == "false") return value;
    fail("expected true or false");
  }
  size_t end = 0;
  if (type == "positive_integer" || type == "nonnegative_integer") {
    auto n = std::stoll(value, &end);
    if (end != value.size() || n < (type == "positive_integer" ? 1 : 0)) fail("expected " + type);
  } else if (type == "positive_number" || type == "nonnegative_number" || type == "percentage") {
    auto n = std::stod(value, &end);
    if (end != value.size() || !std::isfinite(n) || n < 0 || (type == "positive_number" && n == 0) ||
        (type == "percentage" && n > 100))
      fail("expected " + type);
  } else {
    fail("unknown mapping type: " + type);
  }
  return value;
}
Value flags_value(const std::map<std::string, std::string>& options) {
  Value out = Value::dict();
  for (const auto& kv : options) out[kv.first] = kv.second;
  return out;
}
}  // namespace

SpecResolution resolve_spec(const std::string& path, const Args* overrides) {
  SpecResolution result;
  const auto text = read_small(path);
  const auto root = parse(text);
  object(root, "spec");
  auto& record = result.record;
  record["path"] = std::filesystem::absolute(path).string();
  record["as_given_json"] = text;
  record["mapping_version"] = 1;
  record["unmapped"] = Value::dict();
  record["mapped"] = Value::dict();
  record["cli_overrides"] = Value::dict();
  std::vector<std::string> errors, notes;
  const std::set<std::string> root_keys = {"schema_version", "command", "dialect", "parameters", "native"};
  for (const auto& kv : root)
    if (!root_keys.count(kv.first)) record["unmapped"][kv.first] = "unknown top-level field";
  if (at(root, "schema_version") != "1") fail("spec schema_version must be 1");
  if (at(root, "command", "run") != "run") fail("spec v1 supports command run only");
  const auto dialect = at(root, "dialect", "native");
  if (dialect != "native" && dialect != "seurat" && dialect != "snapatac2")
    fail("spec dialect must be native, seurat or snapatac2");
  record["dialect"] = dialect;
  result.options["dialect"] = dialect;
  std::map<std::string, std::string> owners;
  auto put = [&](const std::string& flag, const std::string& value, const std::string& source) {
    if (flag == "spec" || (flag == "dialect" && value != dialect))
      fail("recursive spec or conflicting dialect");
    const auto it = result.options.find(flag);
    if (it != result.options.end() && it->second != value)
      fail("conflicting --" + flag + " from " + owners[flag] + " and " + source);
    result.options[flag] = value;
    owners[flag] = source;
  };
  const auto catalog_path = std::string(MSA_DATA_DIR) + "/dialects/mappings-v1.json";
  record["mapping_catalog"] = catalog_path;
  const auto catalog = parse(read_small(catalog_path));
  const auto* mappings = child(catalog, dialect);
  if (!mappings) fail("dialect absent from mapping catalog");
  if (const auto* params = child(root, "parameters")) {
    object(*params, "parameters");
    for (const auto& param : *params) {
      try {
        if (dialect == "native") {
          put(param.first, native_value(param.second), "parameters." + param.first);
          record["mapped"][param.first] = param.first;
          continue;
        }
        const auto* rule = child(*mappings, param.first);
        if (!rule) {
          record["unmapped"][param.first] = "no supported native mapping; no value was silently discarded";
          continue;
        }
        if (const auto* reason = child(*rule, "unsupported")) {
          record["unmapped"][param.first] = scalar(*reason);
          continue;
        }
        auto value = validate_scalar(param.second, at(*rule, "type", "string"));
        if (const auto* choices = child(*rule, "values")) {
          const auto* converted = child(*choices, value);
          if (!converted) fail("unsupported value '" + value + "'");
          value = scalar(*converted);
        }
        const auto flag = at(*rule, "target");
        put(flag, value, param.first);
        if (const auto* fixed = child(*rule, "set"))
          for (const auto& kv : *fixed) put(kv.first, scalar(kv.second), param.first);
        record["mapped"][param.first] = flag;
        const auto note = at(*rule, "note");
        if (!note.empty()) notes.push_back(param.first + ": " + note);
      } catch (const std::exception& e) {
        record["unmapped"][param.first] = e.what();
      }
    }
  }
  if (const auto* native = child(root, "native")) {
    object(*native, "native");
    for (const auto& kv : *native) {
      try {
        put(kv.first, native_value(kv.second), "native." + kv.first);
      } catch (const std::exception& e) {
        record["unmapped"]["native." + kv.first] = e.what();
      }
    }
  }
  if (overrides) {
    const auto supplied = overrides->as_value();
    record["command_line_as_given"] = supplied;
    for (const auto& kv : supplied.items()) {
      if (kv.first == "spec") continue;
      if (kv.first == "dialect" && kv.second.as_string() != dialect)
        fail("command-line dialect conflicts with spec dialect");
      record["cli_overrides"][kv.first]["value"] = kv.second;
      if (result.options.count(kv.first))
        record["cli_overrides"][kv.first]["previous"] = result.options.at(kv.first);
      result.options[kv.first] = kv.second.as_string();
    }
  }
  // Check native flags and option combinations without opening any biological input.
  auto checking = result.options;
  if (!checking.count("out-dir")) checking["out-dir"] = "__spec_validation_only__";
  try {
    validate_pipeline_options(Args(checking));
  } catch (const std::exception& e) {
    errors.push_back(e.what());
  }
  record["resolved_options"] = flags_value(result.options);
  record["errors"] = errors;
  record["notes"] = notes;
  record["qc_convention"] = result.options.count("max-rna-pct-mito")
                               ? "explicit fixed RNA mitochondrial percentage cutoff"
                               : "native per-sample median + 3 scaled MAD; dialect alone does not change QC";
  if (result.options.count("cell-filter") && result.options.at("cell-filter") == "none")
    record["qc_convention"] = "QC filtering disabled explicitly by cell-filter=none";
  record["scope"] =
      "parameter translation into the native engine; upstream algorithm/default parity is not implied";
  result.executable = errors.empty() && record["unmapped"].items().empty();
  record["translation_complete"] = result.executable;
  record["input_validation"] = "not performed; resolution does not open biological inputs";
  return result;
}

std::string spec_usage() {
  return "multiomics-analyze resolve-spec --spec FILE.json [--out REPORT.json]\n"
         "multiomics-analyze run --spec FILE.json [native CLI overrides]\n"
         "Schema v1: schema_version=1, command=run, dialect=native|seurat|snapatac2,\n"
         "parameters={dialect names: values}, native={native flags: values}.\n"
         "Resolution is read-only except for an explicitly requested fresh report file.\n"
         "Unmapped parameters, unsupported values and conflicts block execution.\n"
         "CLI overrides are explicit and recorded. A dialect does not import all upstream defaults.\n";
}
int inspect_spec(const Args& args) {
  const auto path = args.require("spec"), out = args.get("out", "");
  if (!args.unused().empty()) fail("unknown resolve-spec option: " + args.unused().front());
  const auto result = resolve_spec(path);
  const auto json = result.record.to_json(2) + "\n";
  if (!out.empty()) {
    if (std::filesystem::exists(out)) fail("spec report already exists: " + out);
    std::ofstream file(out);
    if (!file) fail("cannot write spec report: " + out);
    file << json;
  }
  std::cout << json;
  return result.executable ? 0 : 2;
}
int run_spec(const Args& args) {
  const auto resolved = resolve_spec(args.require("spec"), &args);
  if (!resolved.executable) {
    std::cerr << resolved.record.to_json(2) << '\n';
    fail("spec contains unsupported or conflicting settings; inspect with resolve-spec");
  }
  return run_pipeline(Args(resolved.options), resolved.record);
}
}  // namespace msa
