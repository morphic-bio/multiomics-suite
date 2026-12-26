#define BOOST_BIND_GLOBAL_PLACEHOLDERS
#include <boost/property_tree/json_parser.hpp>
#include <zlib.h>
#include <set>
#include <fstream>
#include <iomanip>
#include <map>
#include <numeric>
#include <sstream>

#include "msa/analysis_stage.hpp"
#include "msa/embedded_data.hpp"
#include "msa/markers.hpp"
#include "msa/normalize.hpp"
#include "msa/record.hpp"
#include "msa/regulatory.hpp"
#include "msa/regulatory_snapatac2.hpp"
#include "msa/short_motifs.hpp"
#include "msa/textio.hpp"
namespace msa {
std::string regulatory_usage() {
  return R"(multiomics-analyze regulatory --input F.h5mu --out-dir DIR --fasta genome.fa
  --motifs JASPAR.jaspar | --matches peak_motifs.h5ad
  --motif-collection jaspar2026-untrimmed|jaspar2026 [jaspar2026-untrimmed]
    jaspar2026-untrimmed (default): JASPAR 2026 CORE vertebrates non-redundant, 1,019
      profiles, of which 665 are replaced by their immediate predecessor holding the same
      core counts plus the flank columns later trimmed; 354 are unchanged. Pinned SHA-256
      cb31c69008215438ee3fe7cb0c784f310138c4671a25837a6a605fafe3507c27. Each substitution
      is marked in the motif feature metadata (jaspar_current_id, substituted_predecessor_id,
      flank_columns_added*) and in run_record.json with the collection name and SHA-256.
      Measured against jaspar2026 (registered study, 29 September 2026): a definite coverage
      gain (strictly unscorable profiles 222 -> 45 of 1,019 on T1); small or neutral
      specificity changes (7 of 9 TFs improved, median AUROC +0.008, below the registered
      +0.02; PAX5 decreased on colon); about 9% more scan time.
    jaspar2026: the unmodified release (SHA-256
      4005b5449ba07d9b58495f51143186e7e3959efd0ad670770fbddf57bf941e8f).
  --motif-data-dir DIR [bundled data/motifs] --motif-ids FILE [all]
  --scan-only yes|no [no]
  --layer counts|X [counts] --threads N [8] --seed N [0]
  --short-motif-policy strict|max-score|summit|cluster|summit-or-cluster [strict]
    strict is the default. A profile whose maximum score cannot reach --motif-pvalue is
    reported unscorable (scan_status unattainable_pvalue, scorable false, missing chromVAR
    scores, enrichment status unscorable, listed in run_record.json); never scored as zero.
    max-score (legacy, motifmatchr-like), summit, cluster and summit-or-cluster are
    experimental, not validated, and apply only to such profiles.
  --summit-window [50] --max-mismatches [0] --summits FILE.bed
    Non-501-bp peaks require summit BED: chrom, 0-based start, start+1, peak ID.
  --motif-pvalue [0.00005] --pwm-precision [1000] --pseudocount [0.8]
  --background-iterations [50] --background-bins [50] --background-width [0.1]
  --backgrounds TSV    optional headerless zero-based peaks x iterations matrix
  --motif-compat native|chromvar [native]
    chromvar: sequence base frequencies, GC over full sequence length, maximum-score
    short profiles, and chromVAR's background draw with the run's R-compatible seed.
    The full workflow removes zero-count peaks before scanning; scan-only keeps all peaks.
    Supplied matches cover the original peak order; backgrounds index retained peaks.
    It sets --motif-scoring moods.
  --motif-scoring native|moods [native; moods with --motif-compat chromvar]
    moods: the rules of MOODS 1.9.4.1, the scanner behind motifmatchr: log2 odds, its
    threshold at precision 2000, the forward threshold on both strands. It needs the
    max-score short-profile policy and does not take --pwm-precision.
  --motif-background gc-symmetric|sequence [gc-symmetric]
  --motif-gc-denominator acgt|all [acgt] --background-draw native|chromvar [native]
  --min-expected [1] --group-column COLUMN    optional motif Wilcoxon tests
  --marker-groups A,B   optional group subset; each group versus other included groups
  --marker-missing complete|finite [complete]   finite uses each motif's finite cells
  --marker-min-cells [3]  minimum per group/rest for finite-cell motif tests
  --foreground FILE   optional peak ID list for hypergeometric enrichment
  --universe FILE     optional explicit population (must include foreground)
  --enrichment-background-size [40000]  GC-matched controls added to foreground by default
  --links yes|no [no] --gtf FILE --gene-column COLUMN [var index]
  --link-distance [500000] --link-backgrounds [200] --link-min-cells [10]
  --link-min-correlation [0.05] --link-pvalue [0.05]
    Signac's default rule for returning a link. A pair gets a background and a z-score
    when |correlation| exceeds --link-min-correlation, and is returned when its one-sided
    normal P (half of the pval column, which is two-sided) is below --link-pvalue.
    --link-min-correlation 0 --link-pvalue 1 tests and returns every pair.
  --rna-layer counts|X [counts; normalized internally by log1p(count/total*10000)]
  --link-genes FILE   optional gene symbol list, retaining full RNA depth
  --link-compat native|signac [native]
    signac: package defaults; overlap window, strictly more than min-cells,
    two cis peaks, serial per-pair matched sampling with the run's R seed,
    one-sided unadjusted P, annotation order, and RNA X without normalization.
    Explicit single options override a compatibility value.
  --link-window midpoint|overlap [midpoint] --link-detection at-least|more [at-least]
  --link-sampler native|signac [native] --link-rng native|r [native]
  --link-p-column two-sided|one-sided [two-sided] --link-p-adjust bh|none [bh]
  --link-trans chromosome|prefix [chromosome] --link-min-peaks N [1]
  --link-rna-normalization log1p|none [log1p]
  --link-gene-order expression|annotation [expression]
  --link-gene-names annotation|input [annotation; input for ID-labelled reference genes]
  --link-gc-source motif|sequence [motif; signac selects sequence as RegionStats does]
  --write-analysis yes|no [yes]
Input peaks must have var['interval'] or chr:start-end IDs in the supplied genome.
A peak whose reference sequence holds no A, C, G or T (an assembly gap) is left out of the
motif analysis and the links and named in the record; --scan-only and --matches stop on one.
Precomputed matches are a peaks x motifs h5ad with binary X and obs['gc']; exact
peak order is required. FASTA is then needed only for links (chromosome lengths).
Outputs: motif_scores.h5ad (X=z; layers['deviations']), peak_motifs.h5ad,
backgrounds.tsv, tables, run_record.json, and updated analysis.h5mu by default.
Link tests use cis peak midpoints, gene TSS, trans-chromosomal Gaussian matched
GC/log accessibility/log length backgrounds. pval is two-sided. padj is BH over every
correlated pair, a pair below the correlation cutoff counting as P = 1; Signac applies
no correction. Links are candidates: the normal approximation is anti-conservative for
sparsely detected pairs.
)" + regulatory_snapatac2_usage();
}
namespace {
std::vector<Interval> intervals(const AnnData& a, const ChromSizes& chroms) {
  auto names = a.var.find("interval") ? a.var.find("interval")->labels() : a.var.index;
  std::vector<Interval> out;
  for (int j = 0; j < names.size(); ++j) {
    auto colon = names[j].rfind(':'), dash = names[j].rfind('-');
    if (colon == std::string::npos || dash == std::string::npos || dash <= colon)
      fail("expected chr:start-end peak interval: " + names[j]);
    Interval p;
    p.chrom = chroms.find(names[j].substr(0, colon));
    auto coordinate = [&](const std::string& token) {
      if (token.empty() || token.find_first_not_of("0123456789") != std::string::npos)
        fail("invalid peak interval coordinate: " + names[j]);
      return std::stoll(token);
    };
    p.start = coordinate(names[j].substr(colon + 1, dash - colon - 1));
    p.end = coordinate(names[j].substr(dash + 1));
    p.name = a.var.index[j];
    if (p.chrom < 0 || p.start < 0 || p.end <= p.start || p.end > chroms.lengths[p.chrom])
      fail("invalid peak interval: " + names[j]);
    out.push_back(p);
  }
  return out;
}
// Pinned bundled motif collections (analysis/data/motifs/README.md). The default is the
// same-core untrimmed variant: author decision of 29 September 2026 (runbook Step 5c).
struct BundledCollection {
  const char* name;
  const char* file;
  const char* sha256;
};
const BundledCollection kBundled[] = {
    {"jaspar2026-untrimmed", "JASPAR2026_CORE_vertebrates_untrimmed.jaspar",
     "cb31c69008215438ee3fe7cb0c784f310138c4671a25837a6a605fafe3507c27"},
    {"jaspar2026", "JASPAR2026_CORE_vertebrates_non-redundant.jaspar",
     "4005b5449ba07d9b58495f51143186e7e3959efd0ad670770fbddf57bf941e8f"}};
const char* const kDefaultCollection = "jaspar2026-untrimmed";
const BundledCollection* bundled_collection(const std::string& name) {
  for (const auto& c : kBundled)
    if (name == c.name) return &c;
  return nullptr;
}
// A scanned feature relative to the current JASPAR release. For a substituted profile the
// scanned matrix (and feature ID) is the predecessor; current_id is the JASPAR 2026 ID.
struct MotifReference {
  std::string current_id, predecessor_id;  // predecessor_id is empty unless substituted
  int64_t left = 0, right = 0, current_width = 0, scanned_width = 0;
  bool substituted = false;
  Value audit;
};
// Substitution and scorability columns carried from precomputed matches, when present.
const char* const kReferenceColumns[] = {"jaspar_current_id", "substituted", "substituted_predecessor_id",
                                         "flank_columns_added_left", "flank_columns_added_right",
                                         "flank_columns_added"};
std::vector<int64_t> list_indices(const std::string& path, const std::vector<std::string>& names) {
  std::map<std::string, int64_t> lookup;
  for (int i = 0; i < names.size(); ++i)
    if (!lookup.emplace(names[i], i).second) fail("ambiguous feature ID: " + names[i]);
  std::vector<int64_t> ids;
  for (auto& s : read_barcode_list(path)) {
    auto it = lookup.find(s);
    if (it == lookup.end()) fail("unknown feature in list: " + s);
    ids.push_back(it->second);
  }
  return ids;
}
// The general GTF reader sorts genes for interval queries. Serial LinkPeaks
// instead follows the annotation's input order, which controls its RNG stream.
std::map<std::string,size_t> annotation_order(const std::string& path) {
  std::map<std::string,size_t> rank;
  LineReader reader(path);
  std::string line;
  size_t row=0;
  while(reader.next(line)) {
    if(line.empty() || line[0]=='#') continue;
    std::istringstream in(line);
    std::string fields[9];
    bool complete=true;
    for(auto& field:fields) if(!std::getline(in,field,'\t')) {complete=false;break;}
    if(!complete || fields[2]!="gene") continue;
    std::istringstream attributes(fields[8]);
    std::string attribute;
    while(std::getline(attributes,attribute,';')) {
      std::istringstream value(attribute);
      std::string key,id;
      value>>key>>std::quoted(id);
      if((key=="gene_id" || key=="gene_name") && !id.empty()) rank.emplace(id,row);
    }
    ++row;
  }
  return rank;
}
}  // namespace
static int run_regulatory_impl(const Args& args, bool validate_only) {
  auto input = args.require("input"), outdir = args.require("out-dir"), fasta = args.get("fasta", ""),
       motifpath = args.get("motifs", ""), matchpath = args.get("matches", "");
  bool bundled=motifpath.empty() && matchpath.empty();
  auto collection=args.get("motif-collection",kDefaultCollection);
  auto motifdir=args.get("motif-data-dir",std::string(MSA_DATA_DIR)+"/motifs");
  auto idpath=args.get("motif-ids",""), summitpath=args.get("summits","");
  bool scan_only=args.get_bool("scan-only",false);
  const BundledCollection* pinned=bundled_collection(collection);
  if(!pinned) fail("unknown motif collection: "+collection);
  if(!bundled && args.has("motif-collection")) fail("motif-collection conflicts with explicit motifs/matches");
  if(bundled) motifpath=motifdir+"/"+pinned->file;
  else { collection=matchpath.empty() ? "custom" : "precomputed"; pinned=nullptr; }
  int64_t enrichment_size = args.get_int("enrichment-background-size", 40000);
  auto layer = args.get("layer", "counts"), bgpath = args.get("backgrounds", ""),
       group = args.get("group-column", ""), fgpath = args.get("foreground", ""),
       universepath = args.get("universe", "");
  auto marker_groups = args.get_list("marker-groups");
  auto marker_missing = args.get("marker-missing", "complete");
  int64_t marker_min_cells = args.get_int("marker-min-cells", 3);
  if ((marker_missing != "complete" && marker_missing != "finite") || marker_min_cells < 1)
    fail("invalid motif marker missingness policy/minimum cells");
  bool links = args.get_bool("links", false), write = args.get_bool("write-analysis", true);
  const auto link_compat=args.get("link-compat","native");
  if(link_compat!="native" && link_compat!="signac") fail("unknown link compatibility value");
  const bool signac_compat=link_compat=="signac";
  auto gtf = args.get("gtf", ""), gene_column = args.get("gene-column", ""),
       rna_layer = args.get("rna-layer", signac_compat ? "X" : "counts"), link_genes = args.get("link-genes", "");
  const auto link_normalization=args.get("link-rna-normalization",signac_compat ? "none" : "log1p");
  const auto link_gene_order=args.get("link-gene-order",signac_compat ? "annotation" : "expression");
  const auto link_gene_names=args.get("link-gene-names","annotation");
  const auto link_gc_source=args.get("link-gc-source",signac_compat ? "sequence" : "motif");
  if(link_normalization!="none" && link_normalization!="log1p") fail("invalid link RNA normalization");
  if(link_gene_order!="annotation" && link_gene_order!="expression") fail("invalid link gene order");
  if(link_gene_names!="annotation" && link_gene_names!="input") fail("invalid link gene names");
  if(link_gc_source!="motif" && link_gc_source!="sequence") fail("invalid link GC source");
  int threads = args.get_int("threads", 8);
  uint64_t seed = args.get_int("seed", 0);
  const auto motif_compat=args.get("motif-compat","native");
  if(motif_compat!="native" && motif_compat!="chromvar") fail("unknown motif compatibility value");
  const bool chromvar_compat=motif_compat=="chromvar";
  MotifScanOptions so;
  so.threads = threads;
  so.pvalue = args.get_double("motif-pvalue", 5e-5);
  so.precision = args.get_int("pwm-precision", 1000);
  so.pseudocount = args.get_double("pseudocount", 0.8);
  so.background=args.get("motif-background",chromvar_compat ? "sequence" : "gc-symmetric");
  so.gc_denominator=args.get("motif-gc-denominator",chromvar_compat ? "all" : "acgt");
  if((so.background!="sequence" && so.background!="gc-symmetric") ||
     (so.gc_denominator!="all" && so.gc_denominator!="acgt")) fail("invalid motif sequence background");
  so.scoring=args.get("motif-scoring",chromvar_compat ? "moods" : "native");
  if(so.scoring!="native" && so.scoring!="moods") fail("unknown motif scoring");
  const bool moods_scoring=so.scoring=="moods";
  if(moods_scoring && args.has("pwm-precision")) fail("--motif-scoring moods fixes its precision at 2000: omit --pwm-precision");
  if(!matchpath.empty() && args.has("motif-scoring")) fail("precomputed matches cannot be rescored with --motif-scoring");
  auto short_policy = args.get("short-motif-policy", (chromvar_compat || moods_scoring) ? "max-score" : "strict");
  if (short_policy!="strict" && short_policy!="max-score" && short_policy!="summit" && short_policy!="cluster" && short_policy!="summit-or-cluster")
    fail("unknown short-motif-policy");
  if(moods_scoring && matchpath.empty() && short_policy!="max-score")
    fail("--motif-scoring moods has its own rule for unattainable profiles: it needs --short-motif-policy max-score");
  so.short_policy=short_policy;
  so.summit_window=args.get_int("summit-window",50);
  so.max_mismatches=args.get_int("max-mismatches",0);
  bool short_mode=short_policy=="summit" || short_policy=="cluster" || short_policy=="summit-or-cluster";
  if(so.summit_window<0 || so.max_mismatches<0) fail("negative short motif parameter");
  if(!matchpath.empty() && (args.has("short-motif-policy") || !summitpath.empty() || !idpath.empty()))
    fail("precomputed matches cannot be rescanned or subset with motif options");
  BackgroundOptions bo;
  bo.iterations = args.get_int("background-iterations", 50);
  bo.bins = args.get_int("background-bins", 50);
  bo.width = args.get_double("background-width", 0.1);
  bo.draw=args.get("background-draw",chromvar_compat ? "chromvar" : "native");
  if(bo.draw!="native" && bo.draw!="chromvar") fail("unknown motif background draw");
  bo.seed = bo.draw=="chromvar" ? seed : derive_seed(seed, "chromvar_background");
  if(bo.draw=="chromvar" && seed>2147483647u) fail("R-compatible seed must be in [0, 2147483647]");
  LinkOptions lo;
  lo.threads = threads;
  lo.window=args.get("link-window",signac_compat ? "overlap" : "midpoint");
  lo.detection=args.get("link-detection",signac_compat ? "more" : "at-least");
  lo.sampler=args.get("link-sampler",signac_compat ? "signac" : "native");
  lo.rng=args.get("link-rng",signac_compat ? "r" : "native");
  lo.pcolumn=args.get("link-p-column",signac_compat ? "one-sided" : "two-sided");
  lo.adjustment=args.get("link-p-adjust",signac_compat ? "none" : "bh");
  lo.trans=args.get("link-trans",signac_compat ? "prefix" : "chromosome");
  lo.min_peaks=args.get_int("link-min-peaks",signac_compat ? 2 : 1);
  if((lo.window!="overlap" && lo.window!="midpoint") ||
     (lo.detection!="more" && lo.detection!="at-least") ||
     (lo.sampler!="signac" && lo.sampler!="native") || (lo.rng!="r" && lo.rng!="native") ||
     (lo.pcolumn!="one-sided" && lo.pcolumn!="two-sided") ||
     (lo.adjustment!="none" && lo.adjustment!="bh") ||
     (lo.trans!="prefix" && lo.trans!="chromosome") || lo.min_peaks<1) fail("invalid link compatibility option");
  for(const char* option:{"link-compat","link-window","link-detection","link-sampler","link-rng",
      "link-p-column","link-p-adjust","link-trans","link-min-peaks","link-rna-normalization",
      "link-gene-order","link-gene-names","link-gc-source"}) if(args.has(option)) lo.configured=true;
  lo.seed = lo.rng=="r" ? seed : derive_seed(seed, "peak_gene_links");
  if(lo.rng=="r" && seed>2147483647u) fail("R-compatible seed must be in [0, 2147483647]");
  lo.distance = args.get_int("link-distance", 500000);
  lo.backgrounds = args.get_int("link-backgrounds", 200);
  lo.min_cells = args.get_int("link-min-cells", 10);
  lo.min_correlation = args.get_double("link-min-correlation", 0.05);
  lo.pvalue = args.get_double("link-pvalue", 0.05);
  double minexp = args.get_double("min-expected", 1);
  if (args.get("link-method", "correlation") != "correlation") fail("--link-method must be correlation");
  if (!args.unused().empty()) fail("unknown regulatory option: " + args.unused()[0]);
  if (motifpath.empty() == matchpath.empty()) fail("provide exactly one of --motifs and --matches");
  if ((!motifpath.empty() || links) && fasta.empty()) fail("--fasta is required for scanning/links");
  if (links && gtf.empty()) fail("--gtf is required for links");
  if (!(lo.min_correlation >= 0 && lo.min_correlation < 1) || !(lo.pvalue > 0 && lo.pvalue <= 1))
    fail("--link-min-correlation must be in [0, 1) and --link-pvalue in (0, 1]");
  if (group.empty() && !marker_groups.empty()) fail("--marker-groups requires --group-column");
  if (threads < 1) fail("threads must be positive");
  if (validate_only) return 0;  // Same option checks; no input/output or thread changes.
  set_num_threads(threads);
  stage_output(outdir);
  RunRecord rec;
  rec.params() = args.as_value();
  rec.params()["motif_collection"]=collection;
  rec.params()["short_motif_policy"]=short_policy;
  rec.params()["seed"] = seed;
  rec.params()["threads"] = threads;
  rec.params()["chromvar_background_seed"] = bo.seed;
  rec.params()["link_seed"] = lo.seed;
  rec.params()["background_iterations"] = bo.iterations;
  rec.params()["background_bins"] = bo.bins;
  rec.params()["background_width"] = bo.width;
  if(args.has("motif-compat") || args.has("motif-background") ||
     args.has("motif-gc-denominator") || args.has("background-draw")) {
    auto& compat=rec.params()["motif_compatibility"];
    compat["requested"]=motif_compat;
    compat["background"]=so.background;
    compat["gc_denominator"]=so.gc_denominator;
    compat["short_motif_policy"]=short_policy;
    compat["pvalue"]=so.pvalue;compat["pseudocount"]=so.pseudocount;
    compat["iterations"]=bo.iterations;compat["bins"]=bo.bins;compat["width"]=bo.width;
    compat["min_expected"]=minexp;
    compat["precomputed_gc_precision"]=(chromvar_compat || bo.draw=="chromvar") ? "stored numeric values" : "native text conversion";
    compat["draw"]=bo.draw;compat["seed"]=bo.seed;
    compat["rng"]=bo.draw=="chromvar" ? "R Mersenne-Twister; one uniform per alias draw" : "native per-peak streams";
    compat["scoring"]=matchpath.empty() ? so.scoring : std::string("supplied matches");
    std::vector<std::string> limits;
    if(moods_scoring) {
      limits.push_back("MOODS scanning of an A/C/G/T run shorter than its 7-base window follows this scanner's boundary rule (scan record: acgt_runs_under_window)");
      limits.push_back("MOODS adds a site's scores in window-then-lookahead order; this scanner adds them by position");
    } else {
      limits.push_back("motifmatchr threshold arithmetic: scanning retains integer log-odds and its exact discrete tail");
      limits.push_back("motifmatchr scanning of sequences exactly as long as a short profile is not reproduced");
    }
    limits.push_back("Signac RunChromVAR zero-count peak removal is not performed; supply the matching positive-count subset");
    limits.push_back("exact nearest-grid ties use coordinate rounding, not nabor's tie order");
    limits.push_back("deviation arithmetic: double-precision accumulation order can differ from R");
    compat["not_reproduced"]=limits;
  }
  rec.params()["links"] = links;
  rec.params()["link_distance"] = lo.distance;
  rec.params()["link_backgrounds"] = lo.backgrounds;
  rec.params()["link_min_cells"] = lo.min_cells;
  rec.params()["link_min_correlation"] = lo.min_correlation;
  rec.params()["link_pvalue"] = lo.pvalue;
  if(lo.configured) {
    auto& compat=rec.params()["link_compatibility"];
    compat["requested"]=link_compat;compat["window"]=lo.window;compat["detection"]=lo.detection;
    compat["sampler"]=lo.sampler;compat["rng"]=lo.rng;compat["seed"]=lo.seed;
    compat["p_column"]=lo.pcolumn;compat["adjustment"]=lo.adjustment;compat["trans"]=lo.trans;
    compat["min_peaks"]=lo.min_peaks;compat["min_cells"]=lo.min_cells;compat["distance"]=lo.distance;
    compat["backgrounds"]=lo.backgrounds;compat["score_cutoff"]=lo.min_correlation;compat["pvalue_cutoff"]=lo.pvalue;
    compat["rna_layer"]=rna_layer;compat["rna_normalization"]=link_normalization;
    compat["gene_order"]=link_gene_order;compat["gene_names"]=link_gene_names;
    compat["gc_source"]=link_gc_source;
    if(lo.sampler=="signac") {
      compat["match_features"]=std::vector<std::string>{"GC.percent","count","sequence.length"};
      compat["density_bandwidth"]=1;compat["density_grid_size"]=512;
      compat["density_outside_weight"]=1e-4;
      compat["density_reference"]="R 4.5.0 public singleton density outputs";
      compat["sampling"]="weighted without replacement, freshly per tested pair";
    }
    compat["not_reproduced"]=std::vector<std::string>{
      "RNA values in the input sparse matrix are single precision; R stores double precision",
      "annotation must be the same: this stage reads the supplied GTF gene intervals",
      "output table schema and row order remain those of the regulatory stage",
      "duplicate gene symbols must already be made unique in the supplied annotation",
      "Signac density grids outside the observed R 4.5.0 states fail explicitly",
      "degenerate backgrounds retain the native missing-value/status representation"};
  }
  rec.params()["marker_missing"] = marker_missing;
  rec.params()["marker_min_cells"] = marker_min_cells;
  rec.add_input("mudata", input, false);
  rec.begin_stage("read_input");
  auto m = read_h5mu(input);
  auto* atac = find_named(m.mods, "atac");
  if (!atac) fail("ATAC modality missing");
  validate_cell_alignment(m, *atac);
  const auto* input_atac = atac;
  const auto& input_counts = stage_layer(*input_atac, layer);
  input_counts.validate("ATAC counts");
  for (float x : input_counts.data)
    if (!std::isfinite(x) || x < 0) fail("ATAC counts must be finite nonnegative");
  // The reference workflow removes unobserved peaks before scanning and drawing
  // chromVAR backgrounds. Keep the original assay for links and the output object.
  AnnData motif_atac;
  std::vector<int64_t> motif_peak_indices;
  if (chromvar_compat && !scan_only) {
    const auto totals = col_sums(input_counts);
    std::vector<std::string> excluded;
    for (int64_t i = 0; i < input_counts.n_cols; ++i) {
      if (totals[i] > 0) motif_peak_indices.push_back(i);
      else excluded.push_back(input_atac->var.index[i]);
    }
    auto& selection = rec.results()["motif_peak_selection"];
    selection["rule"] = "positive total count in the selected layer before motif scanning";
    selection["input_peaks"] = input_counts.n_cols;
    selection["retained_peaks"] = int64_t(motif_peak_indices.size());
    selection["excluded_zero_count_peaks"] = excluded;
    if (!excluded.empty()) {
      if (motif_peak_indices.size() < 3) fail("chromVAR requires at least three accessible peaks");
      motif_atac = subset_var(*input_atac, motif_peak_indices);
      atac = &motif_atac;
    }
  }
  // A peak whose reference sequence holds no A, C, G or T lies in an assembly gap: it has no GC
  // content and no motif site. A run that scans and analyses in one step leaves such peaks out of
  // motif scanning, backgrounds, deviations and peak-gene links, and names them in the record. The
  // input assay stays whole in the output object. --scan-only and --matches keep every peak, so
  // that the two steps agree on the peak order; they stop on such a peak, as before.
  ChromSizes chroms;
  if (!fasta.empty()) chroms = read_chrom_sizes(fasta + ".fai");
  std::vector<std::string> input_sequences;
  std::vector<bool> no_bases;
  std::vector<std::string> no_bases_ids;
  if (!motifpath.empty() && !scan_only) {
    input_sequences = peak_sequences(fasta, intervals(*input_atac, chroms), chroms);
    no_bases.assign(input_sequences.size(), false);
    for (size_t i = 0; i < input_sequences.size(); ++i)
      if (input_sequences[i].find_first_of("ACGTacgt") == std::string::npos) {
        no_bases[i] = true;
        no_bases_ids.push_back(input_atac->var.index[i]);
      }
  }
  if (!no_bases_ids.empty()) {
    std::vector<int64_t> kept;
    if (motif_peak_indices.empty()) {
      for (int64_t i = 0; i < input_counts.n_cols; ++i)
        if (!no_bases[i]) kept.push_back(i);
    } else {
      for (auto i : motif_peak_indices)
        if (!no_bases[i]) kept.push_back(i);
    }
    if (kept.size() < 3) fail("fewer than three peaks have reference bases");
    motif_peak_indices = std::move(kept);
    motif_atac = subset_var(*input_atac, motif_peak_indices);
    atac = &motif_atac;
    auto& selection = rec.results()["motif_peak_selection"];
    selection["input_peaks"] = input_counts.n_cols;
    selection["retained_peaks"] = int64_t(motif_peak_indices.size());
    selection["excluded_peaks_without_reference_bases"] = no_bases_ids;
    selection["reference_bases_rule"] =
        "a peak whose reference sequence holds no A, C, G or T is left out of motif scanning, "
        "backgrounds, deviations and peak-gene links";
    log_info(std::to_string(no_bases_ids.size()) + " peak(s) without reference bases left out of the motif "
             "analysis and the links: " + no_bases_ids.front() + (no_bases_ids.size() > 1 ? ", ..." : ""));
  }
  const bool subset_motif_peaks = atac != input_atac;
  const auto& counts = stage_layer(*atac, layer);
  rec.end_stage();
  std::vector<Interval> peaks;
  if (!fasta.empty()) {
    peaks = intervals(*atac, chroms);
    rec.add_input("fasta", fasta, false);
    rec.add_input("fasta_index", fasta + ".fai", true);
  }
  MotifMatches hits;
  std::vector<double> input_match_gc;
  std::vector<Motif> motifs;
  if(short_mode && !matchpath.empty()) fail("short policy requires sequence scan");
  if(short_mode) {
    if(summitpath.empty()) {
      for(const auto& p:peaks) {
        so.summits.push_back(p.end-p.start==501 ? 250 : -1);
      }
    } else {
      rec.add_input("summits",summitpath,true);
      std::map<std::string,size_t> lookup;
      for(size_t i=0;i<peaks.size();++i) if(!lookup.emplace(peaks[i].name,i).second) fail("duplicate peak ID");
      so.summits.assign(peaks.size(),-1);
      LineReader f(summitpath);std::string line;
      while(f.next(line)) {
        if(line.empty() || line[0]=='#') continue;
        std::istringstream in(line);std::string chrom,id,extra;int64_t start,end;
        if(!(in>>chrom>>start>>end>>id) || (in>>extra)) fail("summit BED requires four columns");
        auto it=lookup.find(id);if(it==lookup.end()) fail("unknown summit peak ID: "+id);
        size_t i=it->second;const auto& p=peaks[i];
        if(so.summits[i]>=0 || chrom!=chroms.names[p.chrom] || end!=start+1 || start<p.start || start>=p.end)
          fail("duplicate, misaligned or out-of-range summit: "+id);
        so.summits[i]=start-p.start;
      }
      for(auto x:so.summits) if(x<0) fail("missing summit for peak");
    }
  }
  // Scanned feature ID -> identity relative to the current JASPAR release (bundled collections).
  std::map<std::string,MotifReference> references;
  Value collection_record=Value::dict();
  collection_record["name"]=collection;
  if(bundled) {
    auto sha=sha256_file(motifpath);
    if(sha!=pinned->sha256)
      fail("bundled motif collection "+collection+" differs from its pinned SHA-256 "+pinned->sha256+": "+motifpath);
    collection_record["file"]=motifpath;
    collection_record["sha256"]=sha;
    collection_record["sha256_matches_pin"]=true;
    collection_record["default"]=collection==kDefaultCollection;
    collection_record["source"]="JASPAR 2026 CORE vertebrates non-redundant";
    collection_record["source_sha256"]=bundled_collection("jaspar2026")->sha256;
    collection_record["license"]="CC BY 4.0";
    collection_record["attribution"]="JASPAR consortium, https://jaspar.elixir.no/";
    auto swappath=motifdir+"/JASPAR2026_untrimmed_swaps.json";
    // The unmodified release works without the variant's audit; the default requires it.
    std::unique_ptr<std::istream> check=open_text_input(swappath);
    if(check) {
      rec.add_input("collection_swap_audit",swappath,true);
      collection_record["swap_audit"]["file"]=swappath;
      collection_record["swap_audit"]["sha256"]=sha256_file(swappath);
      boost::property_tree::ptree tree;
      boost::property_tree::read_json(*check,tree);
      if(tree.get<std::string>("sha256")!=bundled_collection("jaspar2026-untrimmed")->sha256 ||
         tree.get<std::string>("source_sha256")!=bundled_collection("jaspar2026")->sha256)
        fail("swap audit does not describe the pinned motif collections: "+swappath);
      collection_record["substitution_rule"]=tree.get<std::string>("method");
      for(const auto& entry:tree.get_child("profiles_by_original_id")) {
        const auto& r=entry.second;
        MotifReference ref;
        ref.current_id=r.get<std::string>("original_id");
        ref.current_width=r.get<int64_t>("original_width");
        ref.scanned_width=ref.current_width;
        const bool swapped=r.get<std::string>("status")=="swapped" && r.get<bool>("core_verified");
        if(collection=="jaspar2026-untrimmed" && swapped) {
          ref.substituted=true;
          ref.predecessor_id=r.get<std::string>("replacement_id");
          ref.left=r.get<int64_t>("left_flank");
          ref.right=r.get<int64_t>("right_flank");
          ref.scanned_width=r.get<int64_t>("replacement_width");
          if(ref.left<0 || ref.right<0 || ref.scanned_width-ref.current_width!=ref.left+ref.right)
            fail("inconsistent flank record in swap audit: "+ref.current_id);
        }
        Value& v=ref.audit;
        v["original_id"]=ref.current_id;
        v["replacement_id"]=r.get<std::string>("replacement_id");
        v["original_sha256"]=r.get<std::string>("original_sha256");
        v["replacement_sha256"]=r.get<std::string>("replacement_sha256");
        v["swap_status"]=r.get<std::string>("status");
        v["core_verified"]=r.get<bool>("core_verified");
        v["license"]="CC BY 4.0";v["attribution"]="JASPAR consortium, https://jaspar.elixir.no/";
        v["swapped"]=ref.substituted;
        v["jaspar_current_id"]=ref.current_id;
        v["substituted_predecessor_id"]=ref.predecessor_id;
        v["flank_columns_added_left"]=ref.left;
        v["flank_columns_added_right"]=ref.right;
        v["flank_columns_added"]=ref.left+ref.right;
        auto key=ref.substituted ? ref.predecessor_id : ref.current_id;
        if(!references.emplace(key,std::move(ref)).second) fail("duplicate motif ID in swap audit: "+key);
      }
    } else if(collection=="jaspar2026-untrimmed") fail("the default motif collection requires its swap audit: "+swappath);
  }
  rec.begin_stage("motif_matches");
  Frame match_var;  // precomputed matches: their feature metadata, carried forward
  if (!motifpath.empty()) {
    rec.add_input("jaspar", motifpath, true);
    motifs = read_jaspar(motifpath);
    if(bundled) {
      int64_t substitutions=0;
      for(const auto& m:motifs) {
        auto it=references.find(m.id);
        if(it==references.end()) {
          if(!references.empty()) fail("bundled motif absent from swap audit: "+m.id);
          continue;
        }
        if(int64_t(m.counts.size())!=it->second.scanned_width) fail("motif width differs from swap audit: "+m.id);
        substitutions+=it->second.substituted;
      }
      if(references.empty())  // unmodified release without the audit: nothing is substituted
        for(const auto& m:motifs) {
          MotifReference ref;ref.current_id=m.id;ref.current_width=ref.scanned_width=m.counts.size();
          references.emplace(m.id,std::move(ref));
        }
      collection_record["profiles_in_collection"]=int64_t(motifs.size());
      collection_record["substitutions_in_collection"]=substitutions;
    } else {
      collection_record["file"]=motifpath;
      collection_record["sha256"]=sha256_file(motifpath);
    }
    if(!idpath.empty()) {
      rec.add_input("motif_ids",idpath,true);
      auto requested=read_barcode_list(idpath);std::set<std::string> wanted(requested.begin(),requested.end()),found;
      std::vector<Motif> chosen;
      for(auto& m:motifs) {
        auto it=references.find(m.id);std::string current=m.id;
        if(it!=references.end()) current=it->second.current_id;
        if(wanted.count(m.id) || wanted.count(current)) {
          chosen.push_back(std::move(m));found.insert(chosen.back().id);found.insert(current);
        }
      }
      for(const auto& id:wanted) if(!found.count(id)) fail("unknown requested motif: "+id);
      if(chosen.empty()) fail("empty motif selection");
      motifs=std::move(chosen);
    }
    // The sequences read for the reference-base rule are the ones scanned.
    std::vector<std::string> seqs;
    if (input_sequences.empty()) seqs = peak_sequences(fasta, peaks, chroms);
    else if (!subset_motif_peaks) seqs = std::move(input_sequences);
    else
      for (auto i : motif_peak_indices) seqs.push_back(std::move(input_sequences[i]));
    input_sequences = {};
    hits = scan_motifs(seqs, motifs, so);
  } else {
    rec.add_input("matches", matchpath, true);
    collection_record["file"]=matchpath;
    collection_record["sha256"]=sha256_file(matchpath);
    auto a = read_h5ad(matchpath);
    if (a.obs.index != input_atac->var.index) fail("motif match peak order mismatch");
    if (!a.has_x) fail("motif matches need X");
    hits.matrix = std::move(a.X);
    const auto* c = a.obs.find("gc");
    if (!c) fail("precomputed matches require obs['gc']");
    for (int i = 0; i < a.n_obs(); ++i) {
      // Retain the old conversion without new settings. R-compatible draws
      // require the actual numeric bias, without TSV display rounding.
      if(chromvar_compat || bo.draw=="chromvar") {
        switch(c->type) {
          case Column::Type::Float64: hits.gc.push_back(c->f64[i]);continue;
          case Column::Type::Float32: hits.gc.push_back(c->f32[i]);continue;
          case Column::Type::Int64: hits.gc.push_back(c->i64[i]);continue;
          case Column::Type::Int32: hits.gc.push_back(c->i32[i]);continue;
          default: break;
        }
      }
      hits.gc.push_back(std::stod(c->text(i)));
    }
    auto names = a.var.find("motif_name") ? a.var.find("motif_name")->labels() : a.var.index;
    for (int j = 0; j < a.n_vars(); ++j) motifs.push_back({a.var.index[j], names[j], {}});
    hits.record["source"] = "supplied motif matches";
    if(auto* scan=a.uns.find("scan")) hits.record["original_scan"]=*scan;
    if(auto* prov=a.uns.find("provenance"))
      if(auto* res=prov->find("results"))
        if(auto* original=res->find("motif_collection")) collection_record["original_scan_collection"]=*original;
    if(auto* rule=find_named(a.layers,"annotation_rule")) hits.rules=*rule;
    match_var=std::move(a.var);
    if (subset_motif_peaks) {
      input_match_gc = hits.gc;
      hits.matrix = select_rows(hits.matrix, motif_peak_indices);
      if (hits.rules.n_rows) hits.rules = select_rows(hits.rules, motif_peak_indices);
      hits.gc.clear();
      for (auto i : motif_peak_indices) hits.gc.push_back(input_match_gc[i]);
    }
  }
  std::vector<std::string> current_ids, predecessor_ids, sub_names;
  std::vector<int64_t> sub_left, sub_right;
  for(const auto& m:motifs) {
    auto& v=hits.record["per_motif"][m.id];v["collection"]=collection;
    auto it=references.find(m.id);
    if(it==references.end()) continue;
    if(!it->second.audit.is_dict()) {  // unmodified release without the audit
      it->second.audit["jaspar_current_id"]=m.id;it->second.audit["swapped"]=false;
    }
    v["reference"]=it->second.audit;
    if(it->second.substituted) {
      current_ids.push_back(it->second.current_id);predecessor_ids.push_back(it->second.predecessor_id);
      sub_names.push_back(m.name);sub_left.push_back(it->second.left);sub_right.push_back(it->second.right);
    }
  }
  if(bundled) {
    collection_record["profiles_selected"]=int64_t(motifs.size());
    collection_record["substitutions_selected"]=int64_t(current_ids.size());
    auto& table=collection_record["substitutions"];
    table["columns"]="one entry per selected substituted profile; the scanned feature ID is the predecessor ID";
    table["jaspar_current_id"]=current_ids;
    table["substituted_predecessor_id"]=predecessor_ids;
    table["motif_name"]=sub_names;
    table["flank_columns_added_left"]=sub_left;
    table["flank_columns_added_right"]=sub_right;
    std::vector<int64_t> total(sub_left.size());
    for(size_t i=0;i<total.size();++i) total[i]=sub_left[i]+sub_right[i];
    table["flank_columns_added"]=total;
  }
  // Scorability: a strict profile whose maximum score cannot reach the tail has no score.
  std::vector<std::string> scan_status;
  if(auto* v=hits.record.find("motif_status")) scan_status=v->as_string_array();
  else if(const auto* c=match_var.find("scan_status")) scan_status=c->labels();
  std::vector<bool> scorable(motifs.size(),true);
  std::vector<std::string> unscorable_ids;
  for(size_t j=0;j<scan_status.size() && j<motifs.size();++j)
    if(scan_status[j]=="unattainable_pvalue") { scorable[j]=false; unscorable_ids.push_back(motifs[j].id); }
  {
    auto& u=rec.results()["unscorable_motifs"];
    u["count"]=int64_t(unscorable_ids.size());
    u["ids"]=unscorable_ids;
    u["short_motif_policy"]=short_policy;
    u["meaning"]="maximum PWM score cannot reach the per-site tail; no incidence, missing chromVAR scores, "
                 "enrichment status 'unscorable' outside the BH family, excluded from motif Wilcoxon tests; "
                 "never scored as zero";
  }
  rec.results()["motif_collection"]=collection_record;
  log_info("motif collection "+collection+": "+std::to_string(motifs.size())+" profiles, "+
           std::to_string(current_ids.size())+" substituted, "+std::to_string(unscorable_ids.size())+
           " unscorable under "+short_policy);
  rec.end_stage();
  rec.begin_stage("write_motif_matches");
  if(short_mode) {
    auto path=join_path(outdir,"short_motif_nulls.tsv.gz");
    gzFile f=gzopen(path.c_str(),"wb1");if(!f) fail("cannot write short motif nulls");
    auto put=[&](const std::string& line) {
      if(gzwrite(f,line.data(),line.size())!=int(line.size())) {gzclose(f);fail("failed writing short nulls");}
    };
    put("motif_id\tpeak_id\tq\tlambda\tcluster_threshold\texpected_summit\texpected_cluster\texpected_union\tanchors\tcentral_anchors\tvalid_windows\tcentral_valid_windows\tqualifying_rule\n");
    for(const auto& ptr:hits.short_details) if(ptr)
      for(size_t i=0;i<ptr->peaks.size();++i) {
        const auto& p=ptr->peaks[i];std::ostringstream line;line<<std::setprecision(17)
          <<motifs[ptr->motif].id<<'\t'<<atac->var.index[i]<<'\t'<<p.null.q<<'\t'<<p.null.lambda<<'\t'
          <<p.null.threshold<<'\t'<<p.null.summit<<'\t'<<p.null.cluster<<'\t'<<p.null.combined<<'\t'
          <<p.anchors.count<<'\t'<<p.anchors.central<<'\t'<<p.anchors.valid<<'\t'<<p.anchors.central_valid<<'\t'<<p.rule<<'\n';put(line.str());
      }
    if(gzclose(f)!=Z_OK) fail("failed closing short nulls");
    rec.add_input("short_motif_nulls_output",path,true);
    hits.short_details.clear();
  }
  AnnData ma;
  ma.obs.index = atac->var.index;
  ma.obs.add_f64("gc", hits.gc);
  std::vector<std::string> names;
  for (auto& motif : motifs) {
    ma.var.index.push_back(motif.id);
    names.push_back(motif.name);
  }
  ma.var.add_str("motif_name", names);
  if (auto* v = hits.record.find("motif_status")) ma.var.add_str("scan_status", v->as_string_array());
  if (auto* v = hits.record.find("actual_null_tail")) ma.var.add_f64("actual_null_tail", v->as_float_array());
  if (auto* v = hits.record.find("minimum_attainable_tail"))
    ma.var.add_f64("minimum_attainable_tail", v->as_float_array());
  if (!hits.record.find("motif_status"))  // precomputed matches: keep the original scan's metadata
    for (const char* name : {"scan_status", "actual_null_tail", "minimum_attainable_tail"})
      if (const auto* c = match_var.find(name)) ma.var.add(*c);
  if (!scan_status.empty()) ma.var.add_bool("scorable", scorable);
  if (bundled) {
    // Every substitution is marked on the feature itself (runbook Step 5c).
    std::vector<std::string> current, predecessor;
    std::vector<bool> substituted;
    std::vector<int64_t> left, right, total;
    for (const auto& motif : motifs) {
      const auto& ref = references.at(motif.id);
      current.push_back(ref.current_id);
      predecessor.push_back(ref.predecessor_id);
      substituted.push_back(ref.substituted);
      left.push_back(ref.left);
      right.push_back(ref.right);
      total.push_back(ref.left + ref.right);
    }
    ma.var.add_str("jaspar_current_id", current);
    ma.var.add_bool("substituted", substituted);
    ma.var.add_str("substituted_predecessor_id", predecessor);
    ma.var.add_i64("flank_columns_added_left", left);
    ma.var.add_i64("flank_columns_added_right", right);
    ma.var.add_i64("flank_columns_added", total);
  } else if (!matchpath.empty()) {
    for (const char* name : kReferenceColumns)
      if (const auto* c = match_var.find(name)) ma.var.add(*c);
  }
  ma.has_x = true;
  ma.X = hits.matrix;
  if(hits.rules.n_rows) ma.layers.emplace_back("annotation_rule",std::move(hits.rules));
  ma.uns["scan"] = hits.record;
  ma.uns["provenance"] = rec.to_value();
  write_h5ad(join_path(outdir, "peak_motifs.h5ad"), ma);
  ma.X = CsrMatrix{};
  ma.layers.clear();
  rec.results()["scan"] = hits.record;
  rec.end_stage();
  if(scan_only) {
    rec.write_json(join_path(outdir,"run_record.json"));
    return 0;
  }
  rec.begin_stage("background_peaks");
  DenseMatrix bg;
  if (bgpath.empty())
    bg = background_peaks(counts, hits.gc, bo);
  else {
    rec.add_input("backgrounds", bgpath, true);
    LineReader f(bgpath);
    std::string line;
    std::vector<std::vector<double>> rows;
    while (f.next(line)) {
      std::istringstream in(line);
      std::vector<double> row;
      double x;
      while (in >> x) row.push_back(x);
      if (row.empty() || (!rows.empty() && row.size() != rows[0].size())) fail("invalid background matrix");
      rows.push_back(row);
    }
    if (rows.empty()) fail("empty background matrix");
    bg = DenseMatrix(rows.size(), rows[0].size());
    for (int i = 0; i < bg.rows; ++i)
      for (int j = 0; j < bg.cols; ++j) bg.at(i, j) = rows[i][j];
  }
  {
    std::ofstream f(join_path(outdir, "backgrounds.tsv"));
    for (int i = 0; i < bg.rows; ++i) {
      for (int j = 0; j < bg.cols; ++j) f << (j ? "\t" : "") << std::setprecision(17) << bg.at(i, j);
      f << '\n';
    }
  }
  rec.end_stage();
  rec.begin_stage("chromvar");
  auto cv = chromvar(counts, hits.matrix, bg, threads, minexp);
  AnnData scores;
  scores.obs = atac->obs;
  scores.var = ma.var;
  scores.var.add_i64("valid_cells", cv.valid_cells);
  scores.has_x = true;
  scores.X = dense_csr(cv.z);
  scores.layers.emplace_back("deviations", dense_csr(cv.deviations));
  scores.uns["chromvar"] = cv.record;
  rec.results()["chromvar"] = cv.record;
  rec.end_stage();
  if (!group.empty()) {
    rec.begin_stage("motif_markers");
    auto labels = frame_labels(m.obs, group);
    std::map<std::string, int> map;
    std::set<std::string> allowed(marker_groups.begin(), marker_groups.end());
    for (auto& s : labels)
      if (allowed.empty() || allowed.count(s)) map.emplace(s, 0);
    if (map.size() < 2) fail("motif markers require at least two observed groups");
    for (const auto& s : allowed)
      if (!map.count(s)) fail("requested motif marker group is absent: " + s);
    std::vector<std::string> groups;
    for (auto& kv : map) {
      kv.second = groups.size();
      groups.push_back(kv.first);
    }
    std::vector<int32_t> codes;
    int64_t included = 0;
    for (auto& s : labels) {
      auto it = map.find(s);
      codes.push_back(it == map.end() ? -1 : it->second);
      if (it != map.end()) ++included;
    }
    rec.results()["marker_cells_included"] = included;
    rec.results()["marker_groups"] = groups;
    if (marker_missing == "finite") {
      auto result = finite_wilcoxon_markers(cv.z, codes, groups.size(), marker_min_cells, threads);
      write_finite_markers_tsv(join_path(outdir, "tables/motif_markers.tsv"), result, groups, scores.var.index);
      rec.results()["markers"] = result.record;
    } else {
    // Missing scores in included cells make a feature ineligible. Never turn NA into zero.
    std::vector<int64_t> finite;
    std::vector<std::string> ids, excluded;
    for (int j = 0; j < cv.z.cols; ++j) {
      bool all_finite = true;
      for (int i = 0; i < cv.z.rows; ++i)
        if (codes[i] >= 0 && !std::isfinite(cv.z.at(i, j))) {
          all_finite = false;
          break;
        }
      if (all_finite) {
        finite.push_back(j);
        ids.push_back(scores.var.index[j]);
      } else
        excluded.push_back(scores.var.index[j]);
    }
    MarkerOptions mo;
    mo.threads = threads;
    mo.fold_change = FoldChange::MeanDiff;
    mo.top = 0;
    auto result = wilcoxon_markers(select_cols(scores.X, finite), codes, groups.size(), mo);
    write_markers_tsv(join_path(outdir, "tables/motif_markers.tsv"), result, groups, ids);
    rec.results()["markers_excluded_nonfinite"] = excluded;
    rec.results()["markers"] = result.record;
    }
    rec.end_stage();
  }
  if (!fgpath.empty()) {
    auto fg = list_indices(fgpath, atac->var.index);
    std::vector<int64_t> population;
    if (universepath.empty()) {
      population =
          enrichment_universe(hits.gc, fg, enrichment_size, derive_seed(seed, "enrichment_background"));
    } else
      population = list_indices(universepath, atac->var.index);
    auto table = motif_enrichment(hits.matrix, motifs, fg, population, scorable);
    write_frame_tsv(table, "motif", join_path(outdir, "tables/motif_enrichment.tsv"));
    rec.results()["motif_enrichment"] = stage_table_value(table);
    rec.add_input("foreground", fgpath, true);
    if (!universepath.empty()) rec.add_input("enrichment_universe", universepath, true);
    rec.results()["enrichment_background_method"] =
        universepath.empty() ? "GC density-matched weighted sampling without replacement; 100 bins; Gaussian "
                               "bandwidth 0.025; foreground included in population"
                             : "explicit population";
    rec.results()["enrichment_background_seed"] = derive_seed(seed, "enrichment_background");
    std::vector<std::string> population_ids;
    for (auto i : population) population_ids.push_back(atac->var.index[i]);
    write_lines(join_path(outdir, "tables/enrichment_universe.txt"), population_ids);
    rec.results()["enrichment_foreground_size"] = int64_t(fg.size());
    rec.results()["enrichment_universe_size"] = int64_t(population.size());
  }
  if (links) {
    rec.begin_stage("peak_gene_links");
    auto* rna = find_named(m.mods, "rna");
    if (!rna) fail("RNA modality missing");
    validate_cell_alignment(m, *rna);
    auto symbols = feature_symbols(*rna, gene_column);
    auto annotation = read_gtf(gtf, chroms, {});
    rec.add_input("gtf", gtf, false);
    std::map<std::string, Gene> lookup;
    std::set<std::string> ambiguous;
    for (auto& g : annotation.genes) {
      if (!lookup.emplace(g.name, g).second) ambiguous.insert(g.name);
      lookup.emplace(g.id, g);
    }
    auto norm = link_normalization=="none" ? stage_layer(*rna,rna_layer) : shifted_log(stage_layer(*rna, rna_layer), 1e4);
    std::vector<int64_t> select;
    if (link_genes.empty()) {
      select.resize(rna->n_vars());
      std::iota(select.begin(), select.end(), 0);
    } else {
      select = list_indices(link_genes, symbols);
      rec.add_input("link_genes", link_genes, true);
    }
    if(link_gene_order=="annotation") {
      const auto rank=annotation_order(gtf);
      auto position=[&](int64_t j){auto it=rank.find(symbols[j]);return it==rank.end() ? annotation.genes.size() : it->second;};
      std::stable_sort(select.begin(),select.end(),[&](int64_t a,int64_t b){return position(a)<position(b);});
    }
    std::vector<Gene> genes;
    std::vector<std::string> missing;
    for (auto j : select) {
      auto it = lookup.find(symbols[j]);
      if (it == lookup.end() || ambiguous.count(symbols[j])) {
        Gene g;
        g.name = symbols[j];
        genes.push_back(g);
        missing.push_back(symbols[j]);
      } else {
        auto gene=it->second;
        if(link_gene_names=="input") gene.name=symbols[j];
        genes.push_back(std::move(gene));
      }
    }
    lo.chromosome_names=chroms.names;
    auto link_peaks = subset_motif_peaks ? intervals(*input_atac, chroms) : peaks;
    auto link_gc = subset_motif_peaks ? input_match_gc : hits.gc;
    // Peaks without reference bases have no GC content to match a background on: the links leave
    // them out too. Every other input peak stays, as before.
    CsrMatrix link_counts_without;
    const CsrMatrix* link_counts = &input_counts;
    if (!no_bases_ids.empty()) {
      std::vector<int64_t> keep;
      std::vector<Interval> kept_peaks;
      std::vector<double> kept_gc;
      for (int64_t i = 0; i < input_counts.n_cols; ++i) {
        if (no_bases[i]) continue;
        keep.push_back(i);
        kept_peaks.push_back(link_peaks[i]);
        if (!link_gc.empty()) kept_gc.push_back(link_gc[i]);
      }
      link_peaks = std::move(kept_peaks);
      link_gc = std::move(kept_gc);
      link_counts_without = select_cols(input_counts, keep);
      link_counts = &link_counts_without;
    }
    if(link_gc_source=="sequence" || (subset_motif_peaks && input_match_gc.empty())) {
      const auto sequences=peak_sequences(fasta,link_peaks,chroms);
      link_gc.resize(sequences.size());
      for(size_t i=0;i<sequences.size();++i) {
        int64_t count=0, acgt=0;
        for(char base:sequences[i]) {
          const bool gc = base=='C'||base=='c'||base=='G'||base=='g';
          count += gc;
          acgt += gc || base=='A'||base=='a'||base=='T'||base=='t';
        }
        const auto denominator = link_gc_source=="sequence" || so.gc_denominator=="all" ? sequences[i].size() : acgt;
        if (!denominator) fail("peak has no A/C/G/T bases");
        link_gc[i]=double(count)/denominator;
      }
    }
    auto result = peak_gene_links(*link_counts, select_cols(norm, select), link_peaks, genes, link_gc, lo);
    const auto& table = result.table;
    write_frame_tsv(table, "link", join_path(outdir, "tables/peak_gene_links.tsv"));
    rec.results()["peak_gene_links"] = stage_table_value(table);
    rec.results()["link_missing_or_ambiguous_annotation"] = missing;
    // Pairs given a background and a z-score: those passing the correlation screen.
    rec.results()["link_tested_pairs"] = result.record["pairs_passing_min_correlation"];
    for (const char* key : {"pairs_correlated", "pairs_passing_min_correlation", "pairs_returned",
                            "bh_family_size"})
      rec.results()[std::string("link_") + key] = result.record[key];
    rec.results()["link_rule"] =
        "returned when |correlation| > link_min_correlation and one-sided normal P (pval / 2) < "
        "link_pvalue; pval two-sided; padj BH over link_bh_family_size pairs, a pair without a "
        "z-score counting as P = 1";
    rec.results()["link_RNA_normalization"] = "log1p(count / full_assay_depth * 10000)";
    if(lo.configured) {
      rec.results()["link_rule"]="correlation screen before background draws; one-sided P cutoff; reported P and adjustment as resolved in link_compatibility";
      rec.results()["link_RNA_normalization"]=link_normalization=="none" ? "input values unchanged" : "log1p(count / full_assay_depth * 10000)";
    }
    rec.end_stage();
  }
  rec.begin_stage("write_motif_scores");
  scores.uns["analysis"] = rec.to_value();
  write_h5ad(join_path(outdir, "motif_scores.h5ad"), scores);
  rec.end_stage();
  if (write) {
    rec.begin_stage("write_analysis");
    set_named(m.mods, "motif", std::move(scores));
    m.uns["analysis"]["regulatory"] = rec.to_value();
    write_h5mu(join_path(outdir, "analysis.h5mu"), m);
    rec.end_stage();
  }
  rec.write_json(join_path(outdir, "run_record.json"));
  return 0;
}
// SnapATAC2's tl.motif_enrichment on groups of regions (--enrichment snapatac2) is a path of its own
// (regulatory_snapatac2.cpp): this is its one call site, and the two accessors below are what it reads here.
static int regulatory_dispatch(const Args& args, bool validate_only) {
  if (regulatory_snapatac2_selected(args)) return run_regulatory_snapatac2(args, validate_only);
  return run_regulatory_impl(args, validate_only);
}
std::string regulatory_bundled_motif_file(const std::string& collection, std::string* sha256) {
  const BundledCollection* pinned = bundled_collection(collection);
  if (!pinned) fail("unknown motif collection: " + collection);
  if (sha256) *sha256 = pinned->sha256;
  return pinned->file;
}
std::string regulatory_default_motif_collection() { return kDefaultCollection; }
int run_regulatory(const Args& args) { return regulatory_dispatch(args, false); }
void validate_regulatory_options(const Args& args) { (void)regulatory_dispatch(args, true); }
}  // namespace msa
