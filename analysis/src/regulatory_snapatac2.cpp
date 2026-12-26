// The regulatory command's path for SnapATAC2 2.8.0's tl.motif_enrichment (--enrichment snapatac2;
// --enrichment-compat snapatac2):
//
//   motifs = snap.read_motifs(meme_file)
//   snap.tl.motif_enrichment(motifs, regions, genome_fasta, background=None, method=None)
//
// with regions = the groups of a table (the marker regions of the joint clusters, as the run stage
// writes them with --atac-markers rpkm-zscore). The scanner, the test and its tail rule are the
// routines of msa/snapatac2_motifs.hpp, written from the public source of SnapATAC2 2.8.0 (MIT); this
// file reads the inputs, calls them and writes the tables. Nothing here reads the analysis object.
#include "msa/regulatory_snapatac2.hpp"

#include <cmath>
#include <fstream>
#include <map>
#include <set>

#include "msa/analysis_stage.hpp"
#include "msa/common.hpp"
#include "msa/embedded_data.hpp"
#include "msa/genome.hpp"
#include "msa/record.hpp"
#include "msa/regulatory.hpp"
#include "msa/snapatac2_motifs.hpp"
#include "msa/textio.hpp"

namespace msa {

std::string regulatory_snapatac2_usage() {
  return R"(
Group enrichment as SnapATAC2 runs it (a path of its own; it reads no analysis object)
  --enrichment suite|snapatac2 [suite]
    suite: the enrichment of --foreground against --universe above, on the peaks of --input.
    snapatac2: SnapATAC2 2.8.0's tl.motif_enrichment(motifs, regions, genome_fasta, background =
      None): every group of --enrichment-regions against the distinct regions of all groups.
      A region holds a motif when a site on it or on its reverse complement scores at least
      the threshold of SnapATAC2's scanner: scores ln(probability / 0.25), a probability of 0
      taken as 0.0001, N scores 0, the threshold from the score distribution under equal base
      frequencies at --motif-pvalue (0.00001 on this path). Per motif and group: log2 fold
      change of the share of regions holding the motif; hypergeometric P, the probability of
      MORE than the observed count when the fold change is at least 0 and of at most the
      observed count otherwise; Benjamini-Hochberg over the motifs within a group.
      Needs --fasta and --out-dir, and --enrichment-regions or --input; reads --motifs or the
      bundled collection (--motif-collection, --motif-data-dir), --motif-pvalue and --threads.
  --enrichment-regions FILE [tables/marker_regions_by_joint.tsv beside --input]
    a table with the columns group and peak (or region; others are ignored), a region named
    chrom:start-end (0-based start, as a BED interval). Without it the marker regions of the
    joint clusters are read from the output of the run stage that wrote --input (a run with
    --atac-markers rpkm-zscore, which --atac-marker-compat snapatac2 sets): the regions the
    Python reference chain hands the function. --input is not opened.
    A valid header with no region rows completes with zero groups and no enrichment tables,
    as the function returns an empty dictionary for regions = {}.
  --enrichment-probabilities six-decimals|exact [six-decimals]
    how the count matrices of a JASPAR file (--motifs, or the bundled collection) become the
    letter probabilities SnapATAC2 reads from a MEME file. six-decimals: every row divided by
    its sum and rounded to six decimals, the conversion of the Python reference chain. exact:
    the quotients themselves. A file --motifs NAME.meme is read as snap.read_motifs reads it
    and needs neither.
  --enrichment-compat none|snapatac2 [none]
    snapatac2: the function at its defaults on what the Python reference chain hands it; sets
    --enrichment snapatac2 --motif-pvalue 0.00001 --enrichment-probabilities six-decimals.
    Each can be overridden.
  Outputs of this path: tables/motif_enrichment_GROUP.tsv per group (id, name, log2(fold
  change), p-value, adjusted p-value, and the four counts), tables/motif_thresholds.tsv,
  run_record.json.
)";
}

namespace {
struct Selection {
  std::string compat, method;
};
Selection selection(const Args& args) {
  Selection s;
  s.compat = args.get("enrichment-compat", "none");
  if (s.compat != "none" && s.compat != "snapatac2") fail("--enrichment-compat must be none or snapatac2");
  s.method = args.get("enrichment", s.compat == "snapatac2" ? "snapatac2" : "suite");
  if (s.method != "suite" && s.method != "snapatac2") fail("--enrichment must be suite or snapatac2");
  return s;
}

std::string g17(double v) {
  if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
  return format_double(v, 17);
}

std::string file_name_of(const std::string& group) {
  std::string s = group;
  for (char& c : s)
    if (!(std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-' || c == '.')) c = '_';
  return s;
}
}  // namespace

bool regulatory_snapatac2_selected(const Args& args) {
  const Selection s = selection(args);
  if (s.method == "snapatac2") return true;
  // The options of this path beside the command's own enrichment are refused, not ignored.
  for (const char* key : {"enrichment-regions", "enrichment-probabilities"})
    if (args.has(key)) fail(std::string("--") + key + " is read by --enrichment snapatac2");
  if (s.compat == "snapatac2")
    fail("--enrichment-compat snapatac2 beside --enrichment suite: the enrichment of groups of regions is SnapATAC2's "
         "function; the command's own enrichment (--foreground, --universe) takes no compatibility value");
  return false;
}

int run_regulatory_snapatac2(const Args& args, bool validate_only) {
  const Selection sel = selection(args);
  const std::string outdir = args.require("out-dir");
  // The groups of regions: a table given, or the marker regions of the joint clusters beside the analysis object
  // of the run stage (its tables/marker_regions_by_joint.tsv). The object itself is not opened.
  std::string regions_path = args.get("enrichment-regions", "");
  const bool regions_given = !regions_path.empty();
  const std::string input = args.get("input", "");
  if (!regions_given) {
    if (input.empty())
      fail("--enrichment snapatac2 needs --enrichment-regions (a table of group and peak), or --input: the analysis "
           "object of a run with --atac-markers rpkm-zscore, beside which tables/marker_regions_by_joint.tsv is read");
    const size_t slash = input.find_last_of('/');
    regions_path = (slash == std::string::npos ? std::string(".") : input.substr(0, slash)) + "/tables/marker_regions_by_joint.tsv";
  }
  const std::string fasta = args.require("fasta");
  std::string motifpath = args.get("motifs", "");
  const bool bundled = motifpath.empty();
  std::string collection = args.get("motif-collection", regulatory_default_motif_collection());
  const std::string motifdir = args.get("motif-data-dir", std::string(MSA_DATA_DIR) + "/motifs");
  std::string pinned_sha;
  if (bundled) motifpath = motifdir + "/" + regulatory_bundled_motif_file(collection, &pinned_sha);
  else if (args.has("motif-collection")) fail("motif-collection conflicts with explicit motifs/matches");
  else collection = "custom";
  const bool meme = !bundled && ends_with(motifpath, ".meme");
  const std::string probabilities = args.get("enrichment-probabilities", "six-decimals");
  if (probabilities != "six-decimals" && probabilities != "exact") fail("--enrichment-probabilities must be six-decimals or exact");
  if (meme && args.has("enrichment-probabilities"))
    fail("--enrichment-probabilities converts the count matrices of a JASPAR file; a MEME file holds probabilities");
  snapatac2::MotifEnrichmentOptions o;
  o.pvalue = args.get_double("motif-pvalue", 1e-5);
  if (!(o.pvalue > 0 && o.pvalue < 1)) fail("--motif-pvalue must be between 0 and 1");
  const int threads = static_cast<int>(args.get_int("threads", 8));
  if (threads < 1) fail("threads must be positive");
  o.threads = threads;
  const bool seed_given = args.has("seed"), input_given = !input.empty();
  (void)args.get("seed", "");
  if (!args.unused().empty())
    fail("unknown regulatory option: " + args.unused()[0] + " (--enrichment snapatac2 reads --enrichment-regions or --input, "
         "--fasta, --motifs or --motif-collection and --motif-data-dir, --motif-pvalue, --enrichment-probabilities, --threads "
         "and --out-dir; it writes tables and a record, no analysis object)");
  if (validate_only) return 0;

  set_num_threads(threads);
  stage_output(outdir);
  RunRecord rec;
  rec.params() = args.as_value();
  Value& rp = rec.params()["resolved"];
  rp["enrichment"] = sel.method;
  rp["enrichment_compat"] = sel.compat;
  rp["motif_pvalue"] = o.pvalue;
  rp["motif_collection"] = collection;
  rp["motif_probabilities"] = meme ? std::string("as the MEME file holds them") : probabilities;
  rp["threads"] = threads;
  rp["seed"] = seed_given ? "given; no step of this path reads a seed" : "none: no step of this path reads a seed";
  rp["enrichment_regions"] = regions_path;
  rp["enrichment_regions_from"] = regions_given ? "--enrichment-regions"
                                                : "the marker regions of the joint clusters beside --input (the run stage's "
                                                  "tables/marker_regions_by_joint.tsv)";
  if (input_given) rp["input"] = "not opened: this path reads the table of regions and the genome sequence";
  if (sel.compat == "snapatac2") {
    rp["enrichment_compat_reference"] =
        "SnapATAC2 2.8.0 at its defaults: tl.motif_enrichment(motifs = snap.read_motifs(MEME file), regions, genome_fasta, "
        "background = None, method = None), whose scanner is motif.with_nucl_prob(0.25, 0.25, 0.25, 0.25).exists(sequence, "
        "pvalue = 1e-5, rc = True)";
    std::vector<std::string> not_reproduced;
    if (o.pvalue != 1e-5)
      not_reproduced.push_back("given beside the value: --motif-pvalue " + format_double(o.pvalue, 8) + " (the scanner's pvalue = 1e-5)");
    if (!meme && probabilities != "six-decimals")
      not_reproduced.push_back("given beside the value: --enrichment-probabilities " + probabilities +
                               " (the reference chain's MEME file has six decimals)");
    for (const char* item : {
        "motifs: the function reads a MEME file; the Python reference chain writes one from the suite's JASPAR count matrices, every row divided by its sum and printed with six decimals (the chain's conversion, not SnapATAC2's). --enrichment-probabilities six-decimals makes the same numbers from the counts; a MEME file given as --motifs is read as snap.read_motifs reads it",
        "regions: the function requires them and has no default; the reference chain passes the marker regions of the joint clusters (tl.marker_regions), the groups without a region left out. Here they are the groups of --enrichment-regions",
        "sequences: read from the indexed FASTA as the file has them (lower case counts as upper case; a letter other than A, C, G, T and N is an error here and stops SnapATAC2)",
        "P values: scipy's hypergeom.cdf is replaced by this command's own sum of the hypergeometric probabilities; the two agree to about 2e-15 in absolute terms, which is the precision the package's formula leaves for an enriched motif (1 minus a distribution function near 1)",
        "the name and family columns of the function's tables are empty for a MEME file; the tables here have the identifier and the name of the JASPAR record in two columns (the chain's MEME identifier is the two joined by a space)",
        "not implemented: a separate background and method = \"binomial\""})
      not_reproduced.push_back(item);
    rp["enrichment_compat_not_reproduced"] = not_reproduced;
  }

  // ---- motifs --------------------------------------------------------------------------------------------------------
  rec.begin_stage("read_motifs");
  std::vector<snapatac2::DnaMotif> motifs;
  std::vector<std::string> motif_ids, motif_names;
  rec.add_input("motifs", motifpath, true);
  if (bundled) {
    const std::string sha = sha256_file(motifpath);
    if (sha != pinned_sha)
      fail("bundled motif collection " + collection + " differs from its pinned SHA-256 " + pinned_sha + ": " + motifpath);
    rec.results()["motif_collection"]["sha256"] = sha;
  }
  rec.results()["motif_collection"]["name"] = collection;
  rec.results()["motif_collection"]["file"] = motifpath;
  if (meme) {
    motifs = snapatac2::read_meme(motifpath);
    for (const snapatac2::DnaMotif& m : motifs) {
      // "MOTIF id name": the reader keeps the text after MOTIF as the identifier
      const size_t space = m.id.find(' ');
      motif_ids.push_back(m.id.substr(0, space));
      motif_names.push_back(space == std::string::npos ? std::string() : m.id.substr(space + 1));
    }
  } else {
    for (const Motif& m : read_jaspar(motifpath)) {
      // the identifier the reference chain writes after MOTIF: the JASPAR identifier and name
      const std::string id = m.id + " " + m.name;
      if (probabilities == "six-decimals") {
        motifs.push_back(snapatac2::motif_from_counts(id, m.counts));
      } else {
        snapatac2::DnaMotif d;
        d.id = id;
        for (const auto& row : m.counts) {
          const double s = ((row[0] + row[1]) + row[2]) + row[3];
          d.probability.push_back({row[0] / s, row[1] / s, row[2] / s, row[3] / s});
        }
        motifs.push_back(std::move(d));
      }
      motif_ids.push_back(m.id);
      motif_names.push_back(m.name);
    }
  }
  if (motifs.empty()) fail("no motif in " + motifpath);
  rec.results()["motifs"] = static_cast<int64_t>(motifs.size());
  rec.end_stage();

  // ---- the groups of regions -----------------------------------------------------------------------------------------
  rec.begin_stage("read_regions");
  if (!file_exists(regions_path))
    fail("no table of regions: " + regions_path + (regions_given ? std::string() : " (the run stage writes it with "
         "--atac-markers rpkm-zscore and the joint clusters among --atac-marker-groups; --atac-marker-compat snapatac2 sets both)"));
  rec.add_input("enrichment_regions", regions_path, true);
  rec.add_input("fasta", fasta, false);
  rec.add_input("fasta_index", fasta + ".fai", true);
  const ChromSizes chroms = read_chrom_sizes(fasta + ".fai");
  std::vector<Interval> regions;                       // the distinct regions of all groups, in the order of the table
  std::map<std::string, int64_t> region_at;
  std::vector<std::pair<std::string, std::vector<int64_t>>> groups;
  {
    std::map<std::string, size_t> group_at;
    std::vector<std::set<int64_t>> seen;
    LineReader reader(regions_path);
    std::string line;
    if (!reader.next(line)) fail("empty table of regions: " + regions_path);
    const std::vector<std::string> header = split(trim(line), '\t');
    int gc = -1, pc = -1;
    for (size_t j = 0; j < header.size(); ++j) {
      if (header[j] == "group") gc = static_cast<int>(j);
      if (header[j] == "peak" || header[j] == "region") pc = static_cast<int>(j);
    }
    if (gc < 0 || pc < 0) fail("the table of regions needs the columns group and peak (or region): " + regions_path);
    while (reader.next(line)) {
      if (trim(line).empty()) continue;
      const std::vector<std::string> fields = split(line, '\t');
      if (static_cast<int>(fields.size()) <= std::max(gc, pc)) fail("--enrichment-regions: a row has too few columns");
      const std::string group = trim(fields[static_cast<size_t>(gc)]), name = trim(fields[static_cast<size_t>(pc)]);
      if (group.empty() || name.empty()) fail("--enrichment-regions: empty group or peak");
      auto it = region_at.find(name);
      if (it == region_at.end()) {
        // chrom:start-end, as SnapATAC2 cuts the name: the text before the first colon, the two numbers after it
        const size_t colon = name.find(':');
        const size_t dash = colon == std::string::npos ? std::string::npos : name.find('-', colon + 1);
        if (colon == std::string::npos || dash == std::string::npos) fail("expected a region named chrom:start-end: " + name);
        Interval p;
        p.chrom = chroms.find(name.substr(0, colon));
        const std::string a = name.substr(colon + 1, dash - colon - 1), b = name.substr(dash + 1);
        if (a.empty() || b.empty() || a.find_first_not_of("0123456789") != std::string::npos ||
            b.find_first_not_of("0123456789") != std::string::npos)
          fail("invalid region coordinate: " + name);
        p.start = std::stoll(a);
        p.end = std::stoll(b);
        p.name = name;
        if (p.chrom < 0 || p.end <= p.start || p.end > chroms.lengths[static_cast<size_t>(p.chrom)])
          fail("region outside the sequences of the FASTA index: " + name);
        it = region_at.emplace(name, static_cast<int64_t>(regions.size())).first;
        regions.push_back(p);
      }
      auto g = group_at.find(group);
      if (g == group_at.end()) {
        g = group_at.emplace(group, groups.size()).first;
        groups.emplace_back(group, std::vector<int64_t>());
        seen.emplace_back();
      }
      // a region listed twice in a group counts once (the function holds a group's regions as a set of names)
      if (seen[g->second].insert(it->second).second) groups[g->second].second.push_back(it->second);
    }
  }
  if (groups.empty()) {
    // SnapATAC2 2.8.0 tl.motif_enrichment(regions = {}) returns an empty dict.
    // A run may have no marker regions at its unchanged threshold. This is a
    // valid empty result; malformed headers/rows and missing inputs still fail.
    rec.results()["enrichment_status"] = "no_regions";
    log_info("no marker regions: zero enrichment groups");
  }
  const std::vector<std::string> sequences = peak_sequences(fasta, regions, chroms);
  rec.results()["regions"] = static_cast<int64_t>(regions.size());
  rec.results()["groups"] = static_cast<int64_t>(groups.size());
  rec.end_stage();

  // ---- scan and test -------------------------------------------------------------------------------------------------
  rec.begin_stage("motif_enrichment");
  const snapatac2::MotifEnrichment e = snapatac2::motif_enrichment(motifs, sequences, groups, o);
  rec.end_stage();

  rec.begin_stage("write_outputs");
  Value per = Value::dict();
  std::vector<std::string> tables;
  {
    std::ofstream t(join_path(outdir, "tables/motif_thresholds.tsv"));
    t << "id\tname\twidth\tthreshold\tregions_with_a_site\n";
    for (size_t m = 0; m < motifs.size(); ++m)
      t << motif_ids[m] << '\t' << motif_names[m] << '\t' << motifs[m].probability.size() << '\t' << g17(e.threshold[m]) << '\t'
        << e.bound_background[m] << '\n';
  }
  int64_t sites = 0;
  for (int64_t b : e.bound_background) sites += b;
  for (const snapatac2::MotifEnrichmentGroup& g : e.groups) {
    const std::string table = "tables/motif_enrichment_" + file_name_of(g.group) + ".tsv";
    std::ofstream t(join_path(outdir, table));
    t << "id\tname\tlog2(fold change)\tp-value\tadjusted p-value\tn_fg\tN_fg\tn_bg\tN_bg\n";
    int64_t below = 0;
    for (size_t m = 0; m < motifs.size(); ++m) {
      t << motif_ids[m] << '\t' << motif_names[m] << '\t' << g17(g.log2_fold_change[m]) << '\t' << g17(g.p_value[m]) << '\t'
        << g17(g.adjusted_p_value[m]) << '\t' << g.bound[m] << '\t' << g.n_regions << '\t' << e.bound_background[m] << '\t'
        << e.n_background << '\n';
      below += g.adjusted_p_value[m] < 0.01;
    }
    Value v = Value::dict();
    v["regions"] = g.n_regions;
    v["motifs_with_adjusted_p_below_0.01"] = below;
    v["table"] = table;
    per[g.group] = v;
    tables.push_back(table);
  }
  Value& r = rec.results()["motif_enrichment"];
  r["call"] = "SnapATAC2 2.8.0 tl.motif_enrichment(motifs, regions, genome_fasta, background = None): each group against the "
              "distinct regions of all groups; log2 fold change of the share of regions with a site; hypergeometric P (more than "
              "the observed count when the fold change is at least 0, at most the observed count otherwise); Benjamini-Hochberg "
              "over the motifs within a group";
  r["scanner"] = "SnapATAC2's: scores ln(probability / 0.25), probabilities of 0 taken as 0.0001, both strands, the threshold "
                 "from the binned score distribution at motif_pvalue";
  r["background_regions"] = e.n_background;
  r["region_motif_pairs_with_a_site"] = sites;
  r["per_group"] = per;
  r["tables"] = tables;
  rec.end_stage();
  rec.write_json(join_path(outdir, "run_record.json"));
  return 0;
}

}  // namespace msa
