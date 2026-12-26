// `multiomics package`: final cells, the DOGMA-plex condition decode and the MuData build, per
// profile, as scripts/build_dogmaplex_lane_mudata.py arranges them for DOGMA-plex and the same
// arrangement (recorded final cell universe, zero-filled ATAC rows) for the other profiles.
#include <dirent.h>

#include <algorithm>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

#include "build_identity.h"
#include "mrun/json.hpp"
#include "mrun/guide_design.hpp"
#include "mrun/package.hpp"
#include "mrun/pkg_io.hpp"
#include "mrun/util.hpp"

namespace mrun {

using namespace pkg;

namespace {

std::string usage() {
  return "usage: multiomics package --profile multiome|protein|catatac|multifeature|dogmaplex --processing DIR --out-dir DIR\n"
         "                          --id NAME --atac-peak-mex DIR --atac-metrics FILE\n"
         "                          [--library MODALITY=FEATURE_TYPE=FEATURE_REF ...]\n"
         "                          [--guide-to-target FILE]   (catatac and multifeature, ambient-FDR by default)\n"
         "                          [--guide-caller min-umi --guide-min-umi N --guide-library ID\n"
         "                           [--guide-feature-type TYPE]]\n"
         "                          [--hash-library ID --condition-library ID --hash-sample-attributes FILE\n"
         "                           --feature-call-conditions FILE --lane N]   (dogmaplex)\n"
         "Writes DIR/<NAME>.h5mu, the final cells and (dogmaplex) conditions.tsv, and packaging_record.json.\n";
}

void find_files(const std::string& dir, const std::string& prefix, std::vector<std::string>* out) {
  DIR* d = opendir(dir.c_str());
  if (d == nullptr) return;
  while (dirent* e = readdir(d)) {
    const std::string name = e->d_name;
    if (name == "." || name == "..") continue;
    const std::string full = dir + "/" + name;
    if (is_directory(full)) find_files(full, prefix, out);
    else if (starts_with(name, prefix)) out->push_back(full);
  }
  closedir(d);
  std::sort(out->begin(), out->end());
}

std::string unique_match(const std::vector<std::string>& paths, const std::string& label) {
  if (paths.size() != 1)
    usage_error("Expected exactly one " + label + "; found [" + join(paths, ", ") + "]");
  return paths[0];
}

// Python str() of a table value, then lower(): pandas astype(str).str.lower().
std::string lowered_text(const Col& c, size_t r) {
  switch (c.kind) {
    case Col::Kind::String: return c.na[r] ? "nan" : lower(c.s[r]);
    case Col::Kind::Int64: return std::to_string(c.i[r]);
    case Col::Kind::Bool: return c.b[r] ? "true" : "false";
    case Col::Kind::Float64: {
      std::ostringstream out;
      out << c.f[r];
      return lower(out.str());
    }
    default: return "";
  }
}

// build_dogmaplex_lane_mudata.py: EmptyDrops is_simple_cell barcodes, in table order.
std::vector<std::string> simple_cells(const std::string& processing) {
  std::vector<std::string> found;
  find_files(processing + "/Solo.out/GeneFull/filtered", "emptydrops_results.tsv", &found);
  const std::string table_path = unique_match(found, "EmptyDrops simple-cell table");
  const Table table = read_table(table_path, '\t');
  const Col* barcode = table.find("barcode");
  const Col* simple = table.find("is_simple_cell");
  if (!barcode || !simple) usage_error("EmptyDrops table lacks barcode/is_simple_cell");
  std::vector<std::string> cells;
  std::set<std::string> seen;
  bool unique = true;
  for (size_t r = 0; r < table.rows; ++r) {
    const std::string v = lowered_text(*simple, r);
    if (v != "1" && v != "true" && v != "yes") continue;
    if (barcode->kind != Col::Kind::String || barcode->na[r]) usage_error("EmptyDrops barcode column must be text");
    cells.push_back(barcode->s[r]);
    unique = unique && seen.insert(barcode->s[r]).second;
  }
  if (cells.empty() || !unique) usage_error("Invalid final cell set");
  return cells;
}

// csv.DictReader rows (all text).
std::vector<std::map<std::string, std::string>> dict_rows(const std::string& path, char separator) {
  std::vector<std::map<std::string, std::string>> rows;
  TextReader reader(path);
  std::string line;
  std::vector<std::string> header;
  while (reader.next(line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    std::vector<std::string> fields = split(line, separator);
    if (header.empty()) {
      header = fields;
      continue;
    }
    std::map<std::string, std::string> row;
    for (size_t k = 0; k < header.size(); ++k) row[header[k]] = k < fields.size() ? fields[k] : "";
    rows.push_back(row);
  }
  return rows;
}

std::string get(const std::map<std::string, std::string>& row, const std::string& key, const std::string& fallback = "") {
  const auto it = row.find(key);
  return it == row.end() ? fallback : it->second;
}

std::string barcode_key(const std::string& v) { return ends_with(v, "-1") ? v.substr(0, v.size() - 2) : v; }

// decode_dogmaplex_conditions.py decode(), writing the TSV and its summary JSON.
void decode_conditions(const std::string& hash_path, const std::string& calls_path, const std::string& plate_path,
                       const std::string& compound_path, const std::string& reference_path, int lane,
                       const std::vector<std::string>& barcodes, const std::string& output) {
  if (lane < 1 || lane > 28) usage_error("Lane must be 1..28");
  const auto hash_rows = dict_rows(hash_path, '\t');
  const auto ct_rows = dict_rows(calls_path, ',');
  const auto plate_rows = dict_rows(plate_path, '\t');
  const auto compound_rows = dict_rows(compound_path, '\t');
  std::set<std::string> reference_ids;
  for (const auto& r : dict_rows(reference_path, ',')) reference_ids.insert(get(r, "id"));
  auto unique_index = [](const std::vector<std::map<std::string, std::string>>& rows, auto key, const std::string& label) {
    std::map<std::string, size_t> out;
    for (size_t k = 0; k < rows.size(); ++k) {
      const std::string v = key(rows[k]);
      if (v.empty() || out.count(v)) usage_error("Empty/duplicate " + label + ": " + v);
      out[v] = k;
    }
    return out;
  };
  const auto hashes = unique_index(hash_rows, [](const auto& r) { return barcode_key(get(r, "barcode")); }, "hash barcode");
  const auto calls = unique_index(
      ct_rows, [](const auto& r) { return barcode_key(r.count("barcode") ? get(r, "barcode") : get(r, "cell_barcode")); },
      "CellTag barcode");
  const auto plates = unique_index(plate_rows, [](const auto& r) {
    char name[32];
    std::snprintf(name, sizeof(name), "plate%02d", std::stoi(get(r, "plate")));
    return std::string(name);
  }, "plate");
  const auto pairs = unique_index(plate_rows, [](const auto& r) {
    std::vector<std::string> v = {get(r, "hto_a"), get(r, "hto_b")};
    std::sort(v.begin(), v.end());
    return v[0] + "|" + v[1];
  }, "plate pair");
  const auto compounds = unique_index(compound_rows, [](const auto& r) {
    return get(r, "plate_set") + std::string(1, '\0') + get(r, "celltag");
  }, "plate-set CellTag");
  std::set<std::string> used;
  for (const auto& r : compound_rows) used.insert(get(r, "celltag"));
  for (const auto& u : used)
    if (!reference_ids.count(u)) usage_error("Condition map contains CellTags absent from the reference");
  std::set<std::string> universe;
  for (const auto& b : barcodes) universe.insert(barcode_key(b));
  static const std::vector<std::string> fields = {
      "barcode", "lane",   "hash_classification", "plate",     "plate_set",       "dose",
      "donor",   "celltag", "celltag_status",     "compound",  "target",          "condition_class",
      "condition_status", "hash_pair", "hash_sample", "hash_second_count", "hash_third_count", "hash_pair_ratio"};
  std::string text = join(fields, "\t") + "\n";
  std::vector<std::pair<std::string, int64_t>> status_counts, plate_counts;
  auto bump = [](std::vector<std::pair<std::string, int64_t>>& counter, const std::string& key) {
    for (auto& kv : counter)
      if (kv.first == key) {
        ++kv.second;
        return;
      }
    counter.emplace_back(key, 1);
  };
  const std::map<std::string, std::string> empty;
  for (const auto& bc : universe) {
    const auto h_it = hashes.find(bc);
    const auto c_it = calls.find(bc);
    const auto& h = h_it == hashes.end() ? empty : hash_rows[h_it->second];
    const auto& ct = c_it == calls.end() ? empty : ct_rows[c_it->second];
    std::map<std::string, std::string> row;
    for (const auto& f : fields) row[f] = "";
    row["barcode"] = bc;
    row["lane"] = std::to_string(lane);
    row["hash_classification"] = h_it == hashes.end() ? "missing" : get(h, "hash_classification", "missing");
    const int n = ct.empty() ? 0 : std::stoi(get(ct, "num_features", "0"));
    const std::string tag = get(ct, "feature_call");
    std::string ct_status = ct.empty() ? "missing" : (n == 0 ? "no_celltag" : (n == 1 ? "singlet" : "multiplet"));
    if (n < 0 || (n == 1 && !reference_ids.count(tag))) usage_error("Invalid CellTag call for " + bc);
    if (n == 1 && !used.count(tag)) ct_status = "unused_celltag";
    row["celltag"] = n ? tag : "";
    row["celltag_status"] = ct_status;
    const std::map<std::string, std::string>* plate = nullptr;
    if (row["hash_classification"] == "singlet") {
      const auto p = plates.find(get(h, "hash_sample"));
      std::vector<std::string> parts = split(get(h, "hash_pair"), '|');
      std::sort(parts.begin(), parts.end());
      const auto q = pairs.find(join(parts, "|"));
      if (p == plates.end() || q == pairs.end() || q->second != p->second)
        usage_error("Inconsistent pair/sample singlet for " + bc);
      plate = &plate_rows[p->second];
    }
    std::string status;
    if (plate == nullptr) {
      status = "no_plate";
    } else {
      for (const char* k : {"plate", "plate_set", "dose", "donor"}) row[k] = get(*plate, k);
      if (n == 0) status = "no_celltag";
      else if (n > 1) status = "celltag_multiplet";
      else if (!used.count(tag)) status = "unused_celltag";
      else {
        const auto c = compounds.find(row["plate_set"] + std::string(1, '\0') + tag);
        if (c == compounds.end()) {
          status = "celltag_not_in_plate_set";
        } else {
          const auto& condition = compound_rows[c->second];
          if (get(condition, "donor") != row["donor"]) usage_error("Inconsistent donor in condition maps");
          for (const char* k : {"compound", "target", "condition_class"}) row[k] = get(condition, k);
          status = "assigned";
        }
      }
    }
    row["condition_status"] = status;
    for (const char* k : {"hash_pair", "hash_sample", "hash_second_count", "hash_third_count", "hash_pair_ratio"})
      row[k] = get(h, k);
    std::vector<std::string> values;
    for (const auto& f : fields) {
      if (row[f].find_first_of("\t\"\n\r") != std::string::npos) usage_error("condition field needs quoting: " + row[f]);
      values.push_back(row[f]);
    }
    text += join(values, "\t") + "\n";
    bump(status_counts, status);
    if (status == "assigned") bump(plate_counts, row["plate"]);
  }
  make_dirs(parent_dir(output));
  write_file_atomic(output, text);
  // The summary json.dumps(indent=2) writes beside it.
  std::ostringstream s;
  s << "{\n  \"lane\": " << lane << ",\n  \"cells\": " << universe.size() << ",\n  \"condition_status\": {";
  for (size_t k = 0; k < status_counts.size(); ++k)
    s << (k ? ",\n" : "\n") << "    " << json_string(status_counts[k].first) << ": " << status_counts[k].second;
  s << (status_counts.empty() ? "}" : "\n  }") << ",\n  \"cells_per_plate\": {";
  for (size_t k = 0; k < plate_counts.size(); ++k)
    s << (k ? ",\n" : "\n") << "    " << json_string(plate_counts[k].first) << ": " << plate_counts[k].second;
  s << (plate_counts.empty() ? "}" : "\n  }") << "\n}\n";
  write_file_atomic(output.substr(0, output.size() - 4) + ".summary.json", s.str());
}

struct LibArg {
  std::string modality, feature_type, feature_ref;
};

// True when the combined MEX holds feature rows of this type (third column of features.tsv).
bool combined_has_feature_type(const std::string& combined_dir, const std::string& feature_type) {
  std::string path = combined_dir + "/features.tsv";
  if (!is_regular_file(path)) path += ".gz";
  if (!is_regular_file(path)) return false;  // the selection of the other modalities reports a missing file
  TextReader reader(path);
  std::string line;
  while (reader.next(line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    const auto fields = split(line, '\t');
    if (fields.size() >= 3 && fields[2] == feature_type) return true;
  }
  return false;
}

}  // namespace

int package_main(int argc, char** argv) {
  try {
    std::string profile, processing, out, id, peak_mex, metrics, hash_library, condition_library, plate_map,
        condition_map, guide_to_target, guide_caller = "ambient-fdr", guide_library, guide_min,
        guide_feature_type = "CRISPR Guide Capture";
    int lane = 0;
    std::vector<LibArg> libraries;
    for (int i = 1; i < argc; ++i) {
      const std::string arg = argv[i];
      auto value = [&]() -> std::string {
        if (i + 1 >= argc) usage_error(arg + " needs a value\n" + usage());
        return argv[++i];
      };
      if (arg == "--profile") profile = value();
      else if (arg == "--processing") processing = value();
      else if (arg == "--out-dir") out = value();
      else if (arg == "--id") id = value();
      else if (arg == "--atac-peak-mex") peak_mex = value();
      else if (arg == "--atac-metrics") metrics = value();
      else if (arg == "--guide-to-target") guide_to_target = value();
      else if (arg == "--guide-caller") guide_caller = value();
      else if (arg == "--guide-library") guide_library = value();
      else if (arg == "--guide-min-umi") guide_min = value();
      else if (arg == "--guide-feature-type") guide_feature_type = value();
      else if (arg == "--library") {
        const auto parts = split(value(), '=');
        if (parts.size() != 3) usage_error("--library is MODALITY=FEATURE_TYPE=FEATURE_REF");
        libraries.push_back({parts[0], parts[1], parts[2]});
      } else if (arg == "--hash-library") hash_library = value();
      else if (arg == "--condition-library") condition_library = value();
      else if (arg == "--hash-sample-attributes") plate_map = value();
      else if (arg == "--feature-call-conditions") condition_map = value();
      else if (arg == "--lane") lane = std::stoi(value());
      else if (arg == "--help" || arg == "-h") {
        std::cout << usage();
        return 0;
      } else usage_error("unknown argument " + arg + "\n" + usage());
    }
    if (profile.empty() || processing.empty() || out.empty() || id.empty() || peak_mex.empty() || metrics.empty())
      usage_error(usage());
    if (!guide_to_target.empty() && profile != "catatac" && profile != "multifeature")
      usage_error("--guide-to-target requires catatac or multifeature");
    int64_t min_umi = 0;
    if (guide_caller == "min-umi") {
      if (guide_to_target.empty() || guide_library.empty() || guide_library == "." || guide_library == ".." ||
          guide_library.find('/') != std::string::npos)
        usage_error("min-umi requires --guide-to-target and a --guide-library ID");
      if (!guide_min.empty() && guide_min.find_first_not_of("0123456789") == std::string::npos) {
        try { min_umi = std::stoll(guide_min); } catch (const std::out_of_range&) { min_umi = 0; }
      }
      if (min_umi < 1) usage_error("--guide-min-umi must be a positive integer");
    } else if (guide_caller != "ambient-fdr" || !guide_min.empty() || !guide_library.empty()) {
      usage_error("choose ambient-fdr or min-umi with a minimum count and library");
    }
    out = absolute_path(out);
    processing = absolute_path(processing);
    if (path_exists(out)) usage_error(out + " exists; the packager writes a new directory");
    make_dirs(out);

    BuildArgs b;
    b.version = MULTIOMICS_VERSION;
    b.atac_mex_dir = peak_mex;
    b.per_barcode_metrics = metrics;
    b.strip_suffix = true;
    b.cell_join_filtered = true;
    b.subset_to_filtered = true;
    b.output_h5mu = out + "/" + id + ".h5mu";
    b.combined_mex_dir = processing + "/outs/raw_feature_bc_matrix";
    // Hashtag rows the count output holds without a library row (a capture with sample hashtags and no
    // Multiplexing Capture row, as the HIV DOGMA capture): kept as their own "hash" modality, with no
    // feature reference. The protein modality is unchanged. Captures without such rows are not affected.
    if ((profile == "protein" || profile == "multifeature") &&
        std::none_of(libraries.begin(), libraries.end(), [](const LibArg& l) { return l.modality == "hash"; }) &&
        combined_has_feature_type(b.combined_mex_dir, "Multiplexing Capture"))
      libraries.push_back({"hash", "Multiplexing Capture", ""});
    for (const auto& lib : libraries)
      b.libraries.push_back({lib.modality, lib.feature_type, out + "/" + lib.modality + "_mex", lib.feature_ref,
                             "star_suite_process_features"});
    Json record = Json::object();
    record.set("schema", "multiomics-package/1");
    record.set("profile", profile);
    record.set("processing", processing);
    record.set("status", "running");
    if (profile == "multiome") {
      b.rna_mex_dir = processing + "/Solo.out/GeneFull/raw";
      b.filtered_barcodes = processing + "/Solo.out/GeneFull/filtered/barcodes.tsv";
      b.cell_call_source = "STAR EmptyDrops (Solo GeneFull filtered)";
    } else {
      b.rna_feature_type = "Gene Expression";
      b.rna_recorded_dir = out + "/rna_mex";
      if (profile == "dogmaplex") {
        const auto cells = simple_cells(processing);
        write_file_atomic(out + "/simple_cells.tsv", join(cells, "\n") + "\n");
        b.filtered_barcodes = out + "/simple_cells.tsv";
        b.cell_call_source = "STAR EmptyDrops is_simple_cell";
        b.protein_clr = true;
        if (hash_library.empty() || condition_library.empty() || plate_map.empty() || condition_map.empty() || !lane)
          usage_error("dogmaplex packaging needs --hash-library, --condition-library, --hash-sample-attributes, "
                      "--feature-call-conditions and --lane");
        std::vector<std::string> found, matches;
        find_files(processing + "/cr_assign", "hash_demux_assignments.tsv", &found);
        for (const auto& f : found)
          if (f.find("/" + hash_library + "/") != std::string::npos) matches.push_back(f);
        const std::string hash_path = unique_match(matches, "native HTO pair assignments");
        const std::string call_root = processing + "/outs/feature_analysis/" + condition_library;
        const std::string calls = call_root + "/ambient_fdr/feature_fdr_calls_per_cell.csv";
        // D14: no CellTag calls (for example no ambient pool in a shallow run) fails packaging.
        if (!is_regular_file(calls))
          usage_error("CellTag caller produced no calls: " + calls +
                      ". Check its summary (a shallow smoke may have no ambient pool).");
        std::string celltag_ref;
        for (const auto& lib : libraries)
          if (lib.modality == "celltag") celltag_ref = lib.feature_ref;
        decode_conditions(hash_path, calls, plate_map, condition_map, celltag_ref, lane, cells, out + "/conditions.tsv");
        b.obs_tables.push_back(out + "/conditions.tsv");
        b.celltag_ambient_fdr_dir = call_root + "/ambient_fdr";
      } else if (profile == "protein" || profile == "catatac" || profile == "multifeature") {
        const auto cells = simple_cells(processing);
        write_file_atomic(out + "/simple_cells.tsv", join(cells, "\n") + "\n");
        b.filtered_barcodes = out + "/simple_cells.tsv";
        b.cell_call_source = "STAR EmptyDrops is_simple_cell";
        b.protein_clr = std::any_of(libraries.begin(), libraries.end(), [](const LibArg& l) { return l.modality == "protein"; });
      } else {
        usage_error("unknown profile " + profile);
      }
    }
    const auto cells = read_barcodes(b.filtered_barcodes, true);
    Json cell_policy = Json::object();
    cell_policy.set("selection", profile == "multiome" ? "filtered" : "is_simple_cell");
    cell_policy.set("source", b.cell_call_source);
    cell_policy.set("barcodes", b.filtered_barcodes);
    cell_policy.set("barcodes_sha256", sha256_file(b.filtered_barcodes));
    cell_policy.set("cells", static_cast<uint64_t>(cells.size()));
    cell_policy.set("policy", "M0-20261006-final-cells");
    record.set("final_cell_policy", cell_policy);
    if (!guide_to_target.empty()) {
      std::string guide_ref;
      for (const auto& lib : libraries)
        if (lib.modality == "guide") guide_ref = lib.feature_ref;
      if (guide_ref.empty()) usage_error("guide design requires the counting feature reference");
      const std::string calls = processing + "/outs/crispr_analysis/ambient_fdr/guide_fdr_calls_per_cell.csv";
      const std::string obs = out + "/guide_targets.tsv";
      const auto design = min_umi
          ? decode_guide_counts(guide_to_target, guide_ref,
                                guide_matrix_directory(processing, guide_feature_type, guide_library),
                                cells, obs, min_umi)
          : decode_guide_design(guide_to_target, guide_ref, calls, cells, obs);
      write_file_atomic(out + "/guide_design.json", design.dump());
      record.set("guide_design", design);
      b.obs_tables.push_back(obs);
    }
    const auto summary = build_mudata(b);
    write_file_atomic(out + "/cells.tsv", join(cells, "\n") + "\n");
    record.set("status", "complete");
    record.set("h5mu", b.output_h5mu);
    record.set("h5mu_sha256", sha256_file(b.output_h5mu));
    record.set("cell_call_source", b.cell_call_source);
    record.set("summary", Json(summary));
    write_file_atomic(out + "/packaging_record.json", record.dump());
    std::cout << "Wrote " << b.output_h5mu << "\n" << join(summary, "\n") << "\n";
    return 0;
  } catch (const UsageError& error) {
    std::cerr << "ERROR: " << error.what() << "\n";
    return 2;
  }
}

}  // namespace mrun
