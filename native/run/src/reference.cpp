#include "mrun/reference.hpp"

#define BOOST_BIND_GLOBAL_PLACEHOLDERS
#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include <algorithm>
#include <dirent.h>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>

#include "mrun/util.hpp"

namespace mrun {

const uint64_t kQuickHashBytes = 64ull << 20;

namespace {
using Tree = boost::property_tree::ptree;

const char* const kSchema = "multiomics-reference/1";

Tree parse_json(const std::string& text, const std::string& where) {
  Tree tree;
  try {
    std::istringstream in(text);
    boost::property_tree::read_json(in, tree);
  } catch (const std::exception& error) {
    usage_error(where + ": not valid JSON (" + error.what() + ")");
  }
  return tree;
}

std::string text_of(const Tree& tree, const std::string& key, const std::string& where) {
  const auto child = tree.get_child_optional(key);
  if (!child || !child->empty()) usage_error(where + ": " + key + " must be a string");
  return child->data();
}

uint64_t unsigned_of(const std::string& value, const std::string& where) {
  size_t end = 0;
  uint64_t n = 0;
  try {
    n = std::stoull(value, &end);
  } catch (...) {
    end = std::string::npos;
  }
  if (value.empty() || end != value.size()) usage_error(where + ": expected an integer, got " + value);
  return n;
}

std::vector<std::string> directory_files(const std::string& dir) {
  std::vector<std::string> names;
  DIR* handle = opendir(dir.c_str());
  if (handle == nullptr) usage_error("cannot list " + dir);
  while (dirent* entry = readdir(handle)) {
    const std::string name = entry->d_name;
    if (name.empty() || name[0] == '.') continue;
    if (is_regular_file(dir + "/" + name)) names.push_back(name);
  }
  closedir(handle);
  std::sort(names.begin(), names.end());
  return names;
}

}  // namespace

const std::vector<std::string>& reference_keys() {
  static const std::vector<std::string> keys = {"star_genome_dir", "chromap_fasta", "chromap_index", "chrom_sizes",
                                                "gtf",             "gex_whitelist", "atac_whitelist", "atac_to_gex"};
  return keys;
}

const std::vector<std::string>& required_reference_keys() {
  static const std::vector<std::string> keys = {"star_genome_dir", "chromap_fasta",  "chromap_index",
                                                "gex_whitelist",   "atac_whitelist", "atac_to_gex"};
  return keys;
}

const ReferenceFile* Reference::find(const std::string& key) const {
  const auto it = files.find(key);
  return it == files.end() ? nullptr : &it->second;
}

std::string Reference::path(const std::string& key) const {
  const ReferenceFile* file = find(key);
  return file ? file->path : std::string();
}

Reference load_reference(const std::string& path) {
  Reference r;
  if (!is_regular_file(path)) usage_error("reference manifest not found: " + path);
  r.manifest_path = absolute_path(path);
  r.directory = parent_dir(r.manifest_path);
  r.text = read_file(r.manifest_path);
  r.sha256 = sha256_bytes(r.text);
  const Tree root = parse_json(r.text, r.manifest_path);
  if (text_of(root, "schema", r.manifest_path) != kSchema)
    usage_error(r.manifest_path + ": schema must be " + std::string(kSchema));
  r.name = root.get<std::string>("name", "");
  r.macs_gsize = root.get<std::string>("macs_gsize", "");
  const auto files = root.get_child_optional("files");
  if (!files) usage_error(r.manifest_path + ": files is required");
  const std::set<std::string> known(reference_keys().begin(), reference_keys().end());
  for (const auto& kv : *files) {
    const std::string where = r.manifest_path + ": files." + kv.first;
    if (!known.count(kv.first)) usage_error(where + ": unknown reference key");
    if (r.files.count(kv.first)) usage_error(where + ": repeated");
    ReferenceFile f;
    f.key = kv.first;
    f.written_path = text_of(kv.second, "path", where);
    f.path = resolve_against(r.directory, f.written_path);
    f.directory = kv.first == "star_genome_dir";
    if (f.directory) {
      const auto fingerprint = kv.second.get_child_optional("fingerprint.files");
      if (!fingerprint) usage_error(where + ": fingerprint.files is required");
      for (const auto& item : *fingerprint) {
        std::vector<std::string> row;
        for (const auto& cell : item.second) row.push_back(cell.second.data());
        if (row.size() != 4) usage_error(where + ": fingerprint rows are [name, bytes, mtime_ns, sha256]");
        f.entries.push_back(ReferenceEntry{row[0], unsigned_of(row[1], where),
                                           static_cast<int64_t>(unsigned_of(row[2], where)), row[3]});
      }
      if (f.entries.empty()) usage_error(where + ": empty fingerprint");
    } else {
      f.bytes = unsigned_of(text_of(kv.second, "bytes", where), where);
      f.mtime_ns = static_cast<int64_t>(unsigned_of(text_of(kv.second, "mtime_ns", where), where));
      f.sha256 = text_of(kv.second, "sha256", where);
    }
    r.files.emplace(f.key, f);
  }
  return r;
}

bool star_index_lacks_junctions(const std::string& directory) {
  // STAR writes sjdbInfo.txt (number of junctions, overhang) when it inserts junctions.
  uint64_t inserted = 0;
  std::ifstream info(directory + "/sjdbInfo.txt");
  if (info >> inserted && inserted > 0) return false;
  std::ifstream listed(directory + "/sjdbList.fromGTF.out.tab");
  std::string line;
  return std::getline(listed, line) && !line.empty();
}

namespace {

std::string junction_problem(const std::string& directory) {
  return directory + " lists the splice junctions of its annotation but does not contain them, which changes gene "
         "counts. Build the index again with STAR Suite 1.15.0 or later (--forceIndex Yes), and make a new reference "
         "manifest";
}

void check_one(const std::string& label, const std::string& path, uint64_t bytes, int64_t mtime_ns,
               const std::string& sha256, bool full, ReferenceCheck* check) {
  if (!is_regular_file(path)) {
    check->problems.push_back(label + ": missing " + path);
    return;
  }
  const uint64_t actual_bytes = file_bytes(path);
  if (actual_bytes != bytes) {
    check->problems.push_back(label + ": " + path + " has " + std::to_string(actual_bytes) + " bytes, the manifest " +
                              std::to_string(bytes));
    return;
  }
  const bool mtime_changed = file_mtime_ns(path) != mtime_ns;
  if (full || bytes <= kQuickHashBytes || mtime_changed) {
    const std::string actual = sha256_file(path);
    check->bytes_hashed += bytes;
    if (actual != sha256) {
      check->problems.push_back(label + ": " + path + " SHA-256 " + actual + " differs from the manifest " + sha256);
    } else if (mtime_changed) {
      check->notes.push_back(label + ": " + path + " modification time changed; content equal");
    }
  }
}

}  // namespace

ReferenceCheck check_reference(const Reference& reference, bool full) {
  ReferenceCheck check;
  check.mode = full ? "full" : "quick";
  for (const auto& kv : reference.files) {
    const ReferenceFile& f = kv.second;
    if (f.directory) {
      if (!is_directory(f.path)) {
        check.problems.push_back(f.key + ": missing directory " + f.path);
        continue;
      }
      if (star_index_lacks_junctions(f.path)) check.problems.push_back(f.key + ": " + junction_problem(f.path));
      std::set<std::string> listed;
      for (const auto& entry : f.entries) {
        listed.insert(entry.name);
        check_one(f.key + "/" + entry.name, f.path + "/" + entry.name, entry.bytes, entry.mtime_ns, entry.sha256, full,
                  &check);
      }
      for (const auto& name : directory_files(f.path))
        if (!listed.count(name)) check.problems.push_back(f.key + ": " + name + " is not in the fingerprint");
    } else {
      check_one(f.key, f.path, f.bytes, f.mtime_ns, f.sha256, full, &check);
    }
  }
  check.ok = check.problems.empty();
  return check;
}

namespace {

std::string reference_usage() {
  return "usage: multiomics reference init --out REFERENCE.json --star-genome DIR --fasta FASTA\n"
         "                                 --chromap-index INDEX --gex-whitelist FILE --atac-whitelist FILE\n"
         "                                 --atac-to-gex FILE [--gtf GTF] [--chrom-sizes FILE]\n"
         "                                 [--name NAME] [--macs-gsize hs|mm|N] [--relative]\n"
         "       multiomics reference check REFERENCE.json [--full]\n"
         "init hashes every file once (a human STAR genome takes minutes). Paths are written as given,\n"
         "or relative to the manifest's directory with --relative. check compares sizes and modification\n"
         "times and re-hashes files up to 64 MiB (all files with --full).\n";
}

std::string entry_json(uint64_t bytes, int64_t mtime_ns, const std::string& sha256) {
  return "\"bytes\": " + std::to_string(bytes) + ", \"mtime_ns\": " + std::to_string(mtime_ns) +
         ", \"sha256\": " + json_string(sha256);
}

std::string relative_to(const std::string& base, const std::string& path) {
  const std::string absolute = absolute_path(path);
  std::string prefix = base;
  if (!ends_with(prefix, "/")) prefix += "/";
  return starts_with(absolute, prefix) ? absolute.substr(prefix.size()) : absolute;
}

int reference_init(int argc, char** argv) {
  std::map<std::string, std::string> options;
  bool relative = false;
  static const std::map<std::string, std::string> flag_keys = {
      {"--star-genome", "star_genome_dir"}, {"--fasta", "chromap_fasta"},        {"--chromap-index", "chromap_index"},
      {"--chrom-sizes", "chrom_sizes"},     {"--gtf", "gtf"},                    {"--gex-whitelist", "gex_whitelist"},
      {"--atac-whitelist", "atac_whitelist"}, {"--atac-to-gex", "atac_to_gex"}};
  std::string out, name, gsize = "hs";
  for (int i = 2; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--relative") {
      relative = true;
      continue;
    }
    if (i + 1 >= argc) usage_error(arg + " needs a value\n" + reference_usage());
    const std::string value = argv[++i];
    if (arg == "--out") out = value;
    else if (arg == "--name") name = value;
    else if (arg == "--macs-gsize") gsize = value;
    else if (flag_keys.count(arg)) options[flag_keys.at(arg)] = value;
    else usage_error("unknown option " + arg + "\n" + reference_usage());
  }
  if (out.empty()) usage_error("--out is required\n" + reference_usage());
  for (const auto& key : required_reference_keys())
    if (!options.count(key)) usage_error("the reference needs " + key + "\n" + reference_usage());
  if (path_exists(out)) usage_error(out + " exists; choose a new path");
  const std::string base = parent_dir(absolute_path(out));
  std::ostringstream json;
  json << "{\n  \"schema\": " << json_string(kSchema) << ",\n  \"name\": " << json_string(name)
       << ",\n  \"macs_gsize\": " << json_string(gsize) << ",\n  \"files\": {";
  bool first = true;
  for (const auto& key : reference_keys()) {
    if (!options.count(key)) continue;
    const std::string path = options[key];
    const std::string written = relative ? relative_to(base, path) : absolute_path(path);
    json << (first ? "\n" : ",\n") << "    " << json_string(key) << ": {\"path\": " << json_string(written);
    first = false;
    if (key == "star_genome_dir") {
      if (!is_directory(path)) usage_error("not a directory: " + path);
      if (star_index_lacks_junctions(path)) usage_error(junction_problem(path));
      json << ", \"fingerprint\": {\"files\": [";
      bool first_file = true;
      for (const auto& file : directory_files(path)) {
        const std::string full = path + "/" + file;
        std::cerr << "hashing " << full << "\n";
        json << (first_file ? "\n" : ",\n") << "      [" << json_string(file) << ", " << file_bytes(full) << ", "
             << file_mtime_ns(full) << ", " << json_string(sha256_file(full)) << "]";
        first_file = false;
      }
      json << "\n    ]}}";
    } else {
      if (!is_regular_file(path)) usage_error("not a file: " + path);
      std::cerr << "hashing " << path << "\n";
      json << ", " << entry_json(file_bytes(path), file_mtime_ns(path), sha256_file(path)) << "}";
    }
  }
  json << "\n  }\n}\n";
  write_file_atomic(out, json.str());
  std::cout << "Wrote " << out << " sha256=" << sha256_bytes(json.str()) << "\n";
  return 0;
}

int reference_check(int argc, char** argv) {
  std::string path;
  bool full = false;
  for (int i = 2; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--full") full = true;
    else if (path.empty() && !starts_with(arg, "--")) path = arg;
    else usage_error("unknown argument " + arg + "\n" + reference_usage());
  }
  if (path.empty()) usage_error(reference_usage());
  const Reference reference = load_reference(path);
  const ReferenceCheck check = check_reference(reference, full);
  for (const auto& note : check.notes) std::cout << "note: " << note << "\n";
  for (const auto& problem : check.problems) std::cout << "problem: " << problem << "\n";
  std::cout << (check.ok ? "PASS" : "FAIL") << " (" << check.mode << ", " << reference.files.size()
            << " entries, manifest sha256 " << reference.sha256 << ")\n";
  return check.ok ? 0 : 1;
}

}  // namespace

int reference_main(int argc, char** argv) {
  // argv[0] = "reference", argv[1] = init|check
  if (argc < 2 || std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h") {
    std::cout << reference_usage();
    return argc < 2 ? 2 : 0;
  }
  const std::string command = argv[1];
  if (command == "init") return reference_init(argc, argv);
  if (command == "check") return reference_check(argc, argv);
  usage_error("unknown reference command " + command + "\n" + reference_usage());
}

}  // namespace mrun
