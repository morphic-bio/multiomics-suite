// Named association families. Reuse the single-modality request, QC, per-family
// adjustment and output writer. Only the pair construction and overrides differ.
// Included in association.cpp within namespace msa.
namespace {
using Options = std::map<std::string, std::string>;

int64_t coordinate(const std::string& text) {
  if (text.empty() || text.find_first_not_of("0123456789") != std::string::npos)
    fail("expected a nonnegative integer coordinate, got " + text);
  size_t pos = 0;
  const auto x = std::stoll(text, &pos);
  if (x > INT32_MAX) fail("coordinate too large: " + text);
  return x;
}

std::vector<GuideSite> read_sites(const std::string& path, const ChromSizes& sizes,
                                  std::set<std::string> expected) {
  std::vector<GuideSite> sites;
  for (const auto& row : read_table(path, "target\tchrom\tposition", "guide sites")) {
    const auto chr = sizes.find(row[1]);
    const auto pos = coordinate(row[2]);
    if (chr < 0 || !pos || pos > sizes.lengths[chr]) fail("unknown chromosome or invalid 1-based position for " + row[0]);
    if (!expected.erase(row[0])) fail("unknown or repeated discovery target in guide sites: " + row[0]);
    sites.push_back({row[0], chr, pos});
  }
  if (!expected.empty()) fail("target without a position: " + *expected.begin());
  return sites;
}

void write_site_input(const MuData& m, const ChromSizes& sizes, const std::vector<GuideSite>& sites,
                      const FragmentInputOptions& opt, int64_t width, const std::string& guide_mod,
                      const std::string& dest, PairWriter& pairs, Value& record) {
  const auto* g = find_named(m.mods, guide_mod);
  if (!g || g->obs.index != m.obs.index) fail("the guide modality and the object must name the same cells in order");
  MuData small;
  small.obs = m.obs;
  small.mods.emplace_back(guide_mod, *g);
  small.mods.emplace_back("atac", AnnData{});
  auto& a = small.mods.back().second;
  a.obs.index = m.obs.index;
  std::vector<std::string> chrom;
  std::vector<int64_t> positions;
  for (const auto& s : sites) {
    a.var.index.push_back("site_" + s.target);
    pairs.add(a.var.index.back(), s.target, "discovery");
    chrom.push_back(sizes.names[s.chrom]);
    positions.push_back(s.position);
  }
  a.var.add_str("chrom", chrom);
  a.var.add_i64("position_1based", positions);
  const auto fragments = load_fragments(opt, m.obs.index, sizes);
  if (!fragments.records_in_cells) fail("no fragment records match the supplied cells and chromosomes");
  record["fragments"] = fragments.summary();
  a.X = count_guide_sites(fragments, sites, width);
  a.has_x = true;
  a.layers.emplace_back("counts", a.X);
  write_h5mu(dest, small);
}

void peak_pairs(const MuData& m, const ChromSizes& sizes, const std::vector<GuideSite>& sites,
                int64_t window, PairWriter& pairs) {
  const auto* a = find_named(m.mods, "atac");
  if (!a) fail("peaks need an atac modality");
  const auto* chrom = a->var.find("chrom");
  const auto* starts = a->var.find("chromStart");
  const auto* ends = a->var.find("chromEnd");
  if (!chrom || !starts || !ends) fail("peaks need chrom, chromStart and chromEnd (0-based, half-open)");
  std::vector<std::vector<Interval>> peaks(sizes.names.size());
  for (size_t i = 0; i < a->var.rows(); ++i) {
    Interval p;
    p.chrom = sizes.find(chrom->text(i));
    p.start = coordinate(starts->text(i));
    p.end = coordinate(ends->text(i));
    p.name = a->var.index[i];
    if (p.chrom < 0 || p.end <= p.start || p.end > sizes.lengths[p.chrom]) fail("invalid peak interval " + p.name);
    peaks[p.chrom].push_back(p);
  }
  for (const auto& s : sites) {
    for (const auto& p : peaks[s.chrom]) {
      if (p.start < s.position + window && p.end > s.position - 1 - window)
        pairs.add(p.name, s.target, "discovery");
    }
  }
}

void check_cuda(const Args& args) {
  const auto device = args.get("device", "cpu");
  if (device == "cpu") return;
  if (device != "cuda") fail("association --device must be cpu or cuda");
#ifdef MSA_WITH_CUDA
  int n = 0;
  cudaDeviceProp prop{};
  if (cudaGetDeviceCount(&n) == cudaSuccess && n == 1 && cudaGetDeviceProperties(&prop, 0) == cudaSuccess &&
      cudaFree(nullptr) == cudaSuccess) return;
  fail("--device cuda requires one usable GPU. Select one with CUDA_VISIBLE_DEVICES");
#else
  fail("--device cuda requires a CUDA build and one usable GPU");
#endif
}

int run_families(const Args& args, bool validate, const std::string& target_text) {
  const auto names = args.get_list("tests");
  std::set<std::string> chosen;
  if (names.empty()) fail("empty --tests");
  for (const auto& n : names)
    if ((n != "rna" && n != "sites" && n != "peaks") || !chosen.insert(n).second)
      fail("--tests takes rna, sites and peaks, each at most once");
  const auto input = args.require("input"), out = args.require("out-dir");
  const auto targets = args.require("targets");
  const auto guide_mod = args.get("guide-mod", "guide");
  const auto conflicts = {"pairs", "modalities", "gtf", "atac-positive-controls", "feature-key"};
  for (const auto* key : conflicts) if (args.has(key)) fail("--tests conflicts with --" + std::string(key));
  std::set<std::string> eligible, discovery;
  auto add = [&](const std::vector<std::string>& row) {
    if (row.size() != 2 || !eligible.insert(row[0]).second) fail("malformed or duplicate target");
    if (row[1] == "discovery") discovery.insert(row[0]);
    else if (row[1] != "negative") fail("invalid target kind: " + row[1]);
  };
  if (target_text.empty()) {
    for (const auto& row : read_table(targets, "target\tkind", "targets")) add(row);
  } else {
    std::istringstream in(target_text);
    std::string line;
    std::getline(in, line);
    while (std::getline(in, line)) if (!line.empty()) add(split(line, '\t'));
  }
  std::set<std::string> owned{"tests"};
  bool mixed_rna = false;
  std::string rna_pairs;
  if (chosen.count("rna")) {
    owned.insert("rna-pairs");
    rna_pairs = args.require("rna-pairs");
    auto rows = read_table(rna_pairs, "feature\ttarget\tkind", "RNA pairs");
    if (rows.empty()) fail("empty RNA pair list");
    // Sort this validation copy only. Execution reads the original pair order.
    std::sort(rows.begin(), rows.end());
    if (std::adjacent_find(rows.begin(), rows.end()) != rows.end()) fail("duplicate requested RNA pair");
    for (const auto& row : rows) {
      mixed_rna |= row[2] != "discovery";
      if (!eligible.count(row[1])) fail("RNA pair names unknown or ineligible target: " + row[1]);
      if (row[0].empty() || (row[2] != "discovery" && row[2] != "negative" && row[2] != "positive"))
        fail("invalid RNA pair for " + row[1]);
    }
  }
  ChromSizes sizes;
  std::vector<GuideSite> sites;
  int64_t radius = 0, width = 0;
  FragmentInputOptions opt;
  if (chosen.count("sites") || chosen.count("peaks")) {
    owned.insert({"guide-sites", "chrom-sizes"});
    sizes = read_chrom_sizes(args.require("chrom-sizes"));
    sites = read_sites(args.require("guide-sites"), sizes, discovery);
  }
  if (chosen.count("sites")) {
    owned.insert({"fragments", "barcode-translate", "sites-width"});
    opt.path = args.require("fragments");
    opt.translate = args.get("barcode-translate", "");
    opt.barcodes_may_carry_suffix = true;
    opt.threads = args.get_int("threads", 8);
    width = args.get_int("sites-width", 4001);
    if (width < 1 || width > INT32_MAX || !(width % 2)) fail("--sites-width requires a positive odd width");
  }
  if (chosen.count("peaks")) {
    owned.insert("peaks-window");
    radius = args.get_int("peaks-window", 1000000);
    if (radius < 0 || radius > INT32_MAX) fail("--peaks-window requires a nonnegative radius");
  }
  const auto supplied = args.as_value();
  Options common;
  std::map<std::string, Options> family;
  for (const auto& kv : supplied.items()) {
    const auto& k = kv.first;
    if (owned.count(k)) continue;
    const auto pos = k.find('-');
    const auto prefix = k.substr(0, pos);
    if (pos != std::string::npos && chosen.count(prefix)) {
      const auto key = k.substr(pos + 1);
      if (!std::set<std::string>{"covariates", "factor-covariates", "tail-calibration", "calibration-folds",
           "log-depth", "budgets", "feature-key", "min-nonzero", "alpha",
           "adaptive-empirical", "prior-m", "prior-r", "confirmation-seed"}.count(key) ||
          (key == "feature-key" && prefix != "rna")) fail("unknown family option --" + k);
      family[prefix][key] = kv.second.as_string();
    } else common[k] = kv.second.as_string();
  }
  for (const auto& n : names) {
    auto& options = family[n];
    options.insert(common.begin(), common.end());
    options["out-dir"] = join_path(out, n);
    options["modalities"] = n == "rna" ? "rna" : "atac";
    options["pairs"] = n == "rna" ? rna_pairs : join_path(options["out-dir"], "requested.tsv");
    if (n == "rna") options.emplace("feature-key", "gene_ids");
    // This input contains only the tested windows, not all ATAC fragments.
    if (n == "sites") {
      options.emplace("log-depth", "no");
      // log_detected would count the tested windows themselves, so it is never used here.
      const auto compat = options.find("association-compat");
      if (options.count("log-detected") || (compat != options.end() && compat->second == "sceptre"))
        options["log-detected"] = "no";
    }
    const Args family_args(options);
    if (family_args.get_bool("adaptive-empirical", false)) {
      if (n == "rna" && mixed_rna) fail("adaptive empirical accepts discovery pairs only");
      const auto confirm = family_args.get_int("confirmation-seed", -1);
      const auto m = family_args.get_int("prior-m", 0);
      const auto r = family_args.get_int("prior-r", 0);
      if (family_args.get("device", "cpu") != "cuda" || family_args.require("moi") != "high" ||
          confirm < 0 || confirm == family_args.get_int("seed", 0) || r < 1 || r > m ||
          m > UINT32_MAX || family_args.get_double("alpha", .1) > .5)
        fail(n + " adaptive empirical requires high MOI, CUDA, an independent confirmation seed, "
                 "1 <= prior-r <= prior-m <= 4294967295 and alpha <= 0.5");
    }
    run_association_impl(Args(options), true);
  }
  check_cuda(args);
  if (validate) return 0;
  if (file_exists(join_path(out, "run_record.json"))) fail("association output already exists");
  RunRecord record;
  record.params()["command_line_options"] = supplied;
  auto& p = record.params()["resolved"];
  p["tests"] = names;
  p["moi"] = args.require("moi");
  p["alpha"] = args.get_double("alpha", 0.1);
  p["method"] = args.get("method", "sceptre");
  for (const auto* k : {"input", "fragments", "guides", "targets", "rna-pairs", "guide-sites", "chrom-sizes", "barcode-translate"})
    if (args.has(k)) p["sha256"][k] = sha256_file(args.require(k));
  if (chosen.count("sites")) {
    p["site_coordinates"] = "1-based centre, inclusive +/- floor(width/2), unique fragment records";
    p["site_width"] = width;
  }
  if (chosen.count("peaks")) p["peak_radius"] = radius;
  auto& summary = record.results();
  summary["moi"] = args.require("moi");
  summary["families"] = names;
  std::vector<std::string> skipped;
  auto untested = discovery;
  int64_t total = 0, held = 0, requested = 0;
  for (const auto& n : names) {
    auto& options = family[n];
    make_dirs(options.at("out-dir"));
    record.begin_stage(n);
    if (n != "rna") {
      PairWriter pairs(options.at("pairs"));
      const auto m = read_h5mu(input);
      if (n == "sites") {
        options["input"] = join_path(options.at("out-dir"), "sites.h5mu");
        write_site_input(m, sizes, sites, opt, width, guide_mod, options["input"], pairs, summary);
      } else peak_pairs(m, sizes, sites, radius, pairs);
      pairs.close();
    }
    Value part;
    run_association_impl(Args(options), false, &part);
    if (!part.find("evaluable")->as_bool()) skipped.push_back(n);
    total += part.find("pairs_tested")->as_int();
    requested += part.find("pairs_requested")->as_int();
    for (const auto& test : part.find("tests")->items())
      if (const auto* h = test.second.find("held_out_bh")) held += h->as_int();
    for (const auto* k : {"cells", "control_group", "control_definition", "cells_per_target", "target_guides"})
      if (const auto* v = part.find(k)) summary[k] = *v;
    const auto& missing = part.find("targets_without_a_tested_pair")->as_string_array();
    std::set<std::string> still_missing;
    for (const auto& target : missing)
      if (untested.count(target)) still_missing.insert(target);
    untested.swap(still_missing);
    summary["tests"][n] = part;
    record.end_stage();
  }
  summary["pairs_requested"] = requested;
  summary["targets_without_a_tested_pair"] = std::vector<std::string>(untested.begin(), untested.end());
  summary["targets_with_a_tested_pair"] = discovery.size() - untested.size();
  summary["pairs_tested"] = total;
  summary["pairs_failed"] = requested - total;
  summary["evaluable"] = total > 0;
  summary["status"] = total ? "evaluated" : "not_evaluable";
  summary["tests_not_evaluable"] = skipped;
  summary["held_out_bh"] = held;
  summarize_warnings(summary, held);
  std::ofstream stream(join_path(out, "association_summary.json"));
  stream << summary.to_json(2) << "\n";
  stream.close();
  if (!stream) fail("cannot write association summary");
  record.write_json(join_path(out, "run_record.json"));
  return 0;
}
}  // namespace
