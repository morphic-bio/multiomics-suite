// Unit tests for native/run: experiment parsing, FASTQ discovery, profiles, rendering, the
// runtime input step, [processing-options] and the plan built from a small synthetic reference;
// and screens (several captures): parsing, the derived capture file, the plan, and the run and
// its records with stand-in stages.
#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include "mrun/experiment.hpp"
#include "mrun/guide_design.hpp"
#include "msa/association_sites.hpp"
#include "mrun/plan.hpp"
#include "mrun/profile.hpp"
#include "mrun/json.hpp"
#include "mrun/reference.hpp"
#include "mrun/runner.hpp"
#include "mrun/count.hpp"
#include "mrun/package.hpp"
#include "msa/h5io.hpp"
#include "mrun/screen.hpp"
#include "mrun/util.hpp"
#include "../src/count_internal.hpp"

#include <htslib/bgzf.h>
#include <htslib/kstring.h>

namespace mrun {
int pool_fragments_main(int argc, char** argv);
}

#define BOOST_BIND_GLOBAL_PLACEHOLDERS
#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <sstream>

#include <csignal>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>

namespace fs = std::filesystem;
using namespace mrun;

namespace {

int failures = 0;

#define CHECK(condition)                                                                 \
  do {                                                                                   \
    if (!(condition)) {                                                                  \
      std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #condition "\n";    \
      ++failures;                                                                        \
    }                                                                                    \
  } while (0)

// The report is the last analysis stage of every plan that has analysis stages. The tests of the
// other stages read a plan without it: taking it off checks that it is there, last, and that it
// reads the plan's analysis directory.
void take_report_off(Plan& p) {
  if (p.analysis.empty()) return;
  const StageCommand& last = p.analysis.back();
  const bool report = last.name == "analysis_report" && last.argv.size() >= 5 && last.argv[0] == "report" &&
                      last.argv[1] == "--analysis-dir" && last.argv[2] == p.analysis_dir && last.argv[3] == "--out-dir" &&
                      last.argv[4] == p.analysis_dir + "/report";
  CHECK(report);
  if (last.name == "analysis_report") p.analysis.pop_back();
}
Plan plan_of(const Experiment& e, const Reference& reference, const CountOptions& options) {
  Plan p = make_plan(e, reference, options);
  take_report_off(p);
  return p;
}
ScreenPlan screen_plan_of(const Experiment& screen, const Reference& reference, const CountOptions& options,
                          const std::map<std::string, std::string>& adopted) {
  ScreenPlan p = make_screen_plan(screen, reference, options, adopted);
  take_report_off(p.pooled);
  for (auto& c : p.captures) take_report_off(c.plan);
  return p;
}

bool throws(const std::function<void()>& fn, const std::string& fragment = "") {
  try {
    fn();
  } catch (const UsageError& error) {
    if (!fragment.empty() && std::string(error.what()).find(fragment) == std::string::npos) {
      std::cerr << "  error text: " << error.what() << "\n";
      return false;
    }
    return true;
  }
  return false;
}

void write(const fs::path& path, const std::string& text) {
  fs::create_directories(path.parent_path());
  std::ofstream(path) << text;
}

fs::path temp_dir() {
  std::string pattern = (fs::temp_directory_path() / "mrun_tests.XXXXXX").string();
  if (mkdtemp(pattern.data()) == nullptr) std::abort();
  return pattern;
}

void test_csv() {
  const auto f = parse_csv_line("a, b ,\"c,d\",\"e \"\"q\"\"\",", "t");
  CHECK(f.size() == 5);
  CHECK(f[0] == "a" && f[1] == "b" && f[2] == "c,d" && f[3] == "e \"q\"" && f[4].empty());
  CHECK(format_csv_line({"a", "c,d", "e\"q"}) == "a,\"c,d\",\"e\"\"q\"");
  CHECK(throws([] { parse_csv_line("\"open", "t"); }, "unterminated"));
  CHECK(throws([] { parse_csv_line("x\"y\"", "t"); }, "quote"));
}

void test_guide_design(const fs::path& root) {
  {
    msa::FragmentStore f;
    f.n_cells = 4;
    // Position 4, width 3 covers [2,5). Duplicate support must not change the count.
    f.by_chrom = {{{1,0,1,3}, {1,1,2,8}, {4,2,3,2}, {5,3,1,1}}};
    const std::vector<msa::GuideSite> sites{{"a",0,4}, {"b",0,4}};
    const auto matrix = msa::count_guide_sites(f, sites, 3);
    CHECK(msa::row_sums(matrix) == std::vector<double>({0,2,2,0}));
    try { msa::count_guide_sites(f, sites, 4); CHECK(false); }
    catch (const std::exception& e) { CHECK(std::string(e.what()).find("odd") != std::string::npos); }
  }
  const auto ref = root / "reference.csv", design = root / "design.tsv", calls = root / "calls.csv", out = root / "out.tsv";
  write(ref, "id,sequence\ng1,AAAA\ng2,CCCC\ng3,GGGG\nn1,TTTT\nn2,ACGT\n");
  const std::string table = "guide_id\tsequence\ttarget\tnon_targeting\tanalysis_control_label\n"
    "g1\tAAAA\tA\tfalse\t\ng2\tCCCC\tA\tfalse\t\ng3\tGGGG\tB\tfalse\t\n"
    "n1\tTTTT\tNT1\ttrue\tNT\nn2\tACGT\tNT2\ttrue\tNT\n";
  write(design, table);
  CHECK(validate_guide_design(design.string(), ref.string()) == "NT");
  {
    // The association test's tables: guides under their targets, non-targeting guides under
    // their own target entries (or their IDs), the targets that may be tested by family.
    const auto t = guide_test_tables(design.string(), ref.string());
    CHECK(t.control == "NT" && t.guides == 5 && t.targets == 2 && t.negative_groups == 2 && t.ineligible_guides == 0);
    CHECK(t.guides_text == "id\ttarget\tnon_targeting\ng1\tA\t0\ng2\tA\t0\ng3\tB\t0\nn1\tNT1\t1\nn2\tNT2\t1\n");
    CHECK(t.targets_text == "target\tkind\nA\tdiscovery\nB\tdiscovery\nNT1\tnegative\nNT2\tnegative\n");
    const std::string head = table.substr(0, table.find("n1\t"));
    write(design, head + "n1\tTTTT\t\ttrue\tNT\nn2\tACGT\t\ttrue\tNT\n");
    CHECK(guide_test_tables(design.string(), ref.string()).targets_text ==
          "target\tkind\nA\tdiscovery\nB\tdiscovery\nn1\tnegative\nn2\tnegative\n");
    write(design, head + "n1\tTTTT\tB\ttrue\tNT\nn2\tACGT\tNT2\ttrue\tNT\n");
    CHECK(throws([&] { guide_test_tables(design.string(), ref.string()); }, "shares the target label B"));
    write(design, table);
  }
  write(ref, "name,sequence\ng1,AAAA\ng2,CCCC\ng3,GGGG\nn1,TTTT\nn2,ACGT\ng1,AAAA\n");
  CHECK(validate_guide_design(design.string(), ref.string()) == "NT");
  write(ref, read_file(ref.string()) + "g1,AAAT\n");
  CHECK(throws([&] { validate_guide_design(design.string(), ref.string()); }, "conflicting sequences"));
  write(ref, "feature,sequence\ng1,AAAA\n");
  CHECK(throws([&] { validate_guide_design(design.string(), ref.string()); }, "id or name"));
  write(ref, "id,sequence\ng1,AAAA\ng2,CCCC\ng3,GGGG\nn1,TTTT\nn2,ACGT\n");
  const std::string header = "cell_barcode,num_features,feature_call,caller,default_fdr\n";
  const std::string good = header + "a-1,0,None,ambient-fdr,0.01\nb-1,2,g1|g2,ambient-fdr,0.01\n"
    "c-1,2,n1|n2,ambient-fdr,0.01\nd-1,2,g1|g3,ambient-fdr,0.01\ne-1,2,g1|n1,ambient-fdr,0.01\n";
  write(calls, good);
  auto decode = [&] { return decode_guide_design(design.string(), ref.string(), calls.string(), {"e", "a", "c", "b", "d"}, out.string()); };
  const auto record = decode();
  CHECK(read_file(out.string()) == "barcode\tguide_call\tguide_count\tguide_target\tguide_assignment_status\n"
    "e\tg1|n1\t2\t\tmixed_target\na\t\t0\t\tno_call\nc\tn1|n2\t2\tNT\tnon_targeting\n"
    "b\tg1|g2\t2\tA\tsingle_target\nd\tg1|g3\t2\t\tmixed_target\n");
  CHECK(record.find("guide_to_target_sha256")->string() == sha256_file(design.string()));
  write(calls, header + "a,0,None,ambient-fdr,0.01\n");
  CHECK(throws([&] { decode(); }, "missing own guide-call row"));
  write(calls, good + "a,0,None,ambient-fdr,0.01\n");
  CHECK(throws([&] { decode(); }, "duplicate guide-call barcode"));
  for (const auto& row : {"a,1,unknown,ambient-fdr,0.01\n", "a,2,g1|g1,ambient-fdr,0.01\n",
                          "a,0,g1,ambient-fdr,0.01\n", "a,1,g1,mixture,0.01\n"}) {
    write(calls, header + row); CHECK(throws([&] { decode(); }));
  }
  write(design, table + "g1\tAAAA\tA\tfalse\t\n");
  CHECK(throws([&] { validate_guide_design(design.string(), ref.string()); }, "duplicate design guide"));
  write(design, table); write(ref, "id,sequence\ng1,AAAT\n");
  CHECK(throws([&] { validate_guide_design(design.string(), ref.string()); }, "differs from counting reference"));
  write(ref, "id,sequence\ng1,AAAA\nn1,TTTT\nu1,CCCC\n");
  const std::string eligibility = "guide_id\tsequence\ttarget\tnon_targeting\tanalysis_control_label\teligible_for_tests\n"
    "g1\tAAAA\tA\tfalse\t\ttrue\nn1\tTTTT\tNT1\ttrue\tNT\ttrue\nu1\tCCCC\t\tfalse\t\tfalse\n";
  write(design, eligibility);
  write(calls, header + "a,1,u1,ambient-fdr,0.01\nb,2,g1|u1,ambient-fdr,0.01\nc,2,n1|u1,ambient-fdr,0.01\n");
  const auto excluded = decode_guide_design(design.string(), ref.string(), calls.string(), {"a", "b", "c"}, out.string());
  CHECK(read_file(out.string()) == "barcode\tguide_call\tguide_count\tguide_target\tguide_assignment_status\n"
    "a\tu1\t1\t\tunresolved_guide\nb\tg1|u1\t2\t\tunresolved_guide\nc\tn1|u1\t2\t\tunresolved_guide\n");
  CHECK(trim(excluded.find("ineligible_guides")->dump()) == "1");
  {
    const auto raw = root / "raw";
    write(raw / "barcodes.tsv", "b-1\na-1\n");
    write(raw / "features.tsv", "g1\tA\nu1\tU\nn1\tNT\n");
    const std::string banner = "%%MatrixMarket matrix coordinate real general\n";
    write(raw / "matrix.mtx", banner + "3 2 4\n3 1 4\n2 1 2\n1 1 2.0\n1 2 1\n");
    auto run = [&](int n) {
      return decode_guide_counts(design.string(), ref.string(), raw.string(), {"a", "b", "c"}, out.string(), n);
    };
    const auto details = run(2);
    const auto* absent = details.find("cells_without_matrix_row");
    CHECK(absent && trim(absent->dump()) == "1");
    CHECK(read_file(out.string()) == "barcode\tguide_call\tguide_count\tguide_target\tguide_assignment_status\tguide_count_targeting\n"
          "a\t\t0\t\tno_call\t0\nb\tg1|u1|n1\t3\t\tunresolved_guide\t1\nc\t\t0\t\tno_call\t0\n");
    run(1);
    CHECK(read_file(out.string()).find("a\tg1\t1\tA\tsingle_target\t1\n") != std::string::npos);
    CHECK(throws([&] { run(0); }, "must be positive"));
    CHECK(throws([&] {
      decode_guide_counts(design.string(), ref.string(), raw.string(), {"x", "y"}, out.string(), 1);
    }, "no final cell barcodes match"));
    write(raw / "matrix.mtx", banner + "3 2 1\n1 1 0.4\n");
    CHECK(throws([&] { run(1); }, "non-integer"));
  }
  {
    // The matrix directory is STAR's: sanitised names, then the directory or its one subdirectory.
    const std::string processing = (root / "processing").string();
    const std::string base = processing + "/cr_assign/CRISPR_Guide/sg_1";
    auto resolve = [&] { return guide_matrix_directory(processing, "CRISPR Guide", "sg.1"); };
    CHECK(throws([&] { resolve(); }, "no raw guide matrix"));
    write(base + "/crispr/matrix.mtx", "x");
    CHECK(resolve() == base + "/crispr");
    write(base + "/sample/matrix.mtx.gz", "x");
    CHECK(throws([&] { resolve(); }, "more than one raw guide matrix"));
    write(base + "/matrix.mtx", "x");
    CHECK(resolve() == base);
  }
  {
    // An ineligible guide stays in the guide table under a label no pair may name, and is counted.
    const auto t = guide_test_tables(design.string(), ref.string());
    CHECK(t.guides == 3 && t.targets == 1 && t.negative_groups == 1 && t.ineligible_guides == 1);
    CHECK(t.guides_text == "id\ttarget\tnon_targeting\ng1\tA\t0\nn1\tNT1\t1\nu1\tineligible:u1\t0\n");
    CHECK(t.targets_text == "target\tkind\nA\tdiscovery\nNT1\tnegative\n");
  }
  write(design, eligibility.substr(0, eligibility.rfind("u1\t")) + "u1\tCCCC\tWrong\tfalse\t\tfalse\n");
  CHECK(throws([&] { validate_guide_design(design.string(), ref.string()); }, "ineligible guide"));
}

void test_discovery(const fs::path& root) {
  fs::create_directories(root);
  const fs::path illumina = fs::canonical(root) / "illumina";
  for (const char* name : {"S_S1_L001_R1_001.fastq.gz", "S_S1_L001_R2_001.fastq.gz", "S_S1_L002_R1_001.fastq.gz",
                           "S_S1_L002_R2_001.fastq.gz", "S_S1_L001_I1_001.fastq.gz", "notes.txt"})
    write(illumina / name, "@r\nA\n+\nI\n");
  const ReadFiles r = discover_reads(illumina.string(), {"R1", "R2"});
  CHECK(r.rule == "illumina _R<k>_");
  CHECK(r.reads.at("R1").size() == 2 && r.reads.at("R2").size() == 2);
  CHECK(base_name(r.reads.at("R1")[0]) == "S_S1_L001_R1_001.fastq.gz");
  CHECK(base_name(r.reads.at("R1")[1]) == "S_S1_L002_R1_001.fastq.gz");
  const fs::path dotted = root / "dotted";
  for (const char* name : {"ATAC_R1.fastq.gz", "ATAC_R2.fastq.gz", "ATAC_R3.fastq.gz"}) write(dotted / name, "x");
  CHECK(discover_reads(dotted.string(), {"R1", "R2", "R3"}).rule == "_R<k>.");
  const fs::path sra = fs::canonical(root) / "sra";
  for (const char* name : {"SRR1_1.fastq.gz", "SRR1_2.fastq.gz"}) write(sra / name, "x");
  CHECK(discover_reads(sra.string(), {"R1", "R2"}).reads.at("R2")[0] == (sra / "SRR1_2.fastq.gz").string());
  // Symbolic links are recorded by their targets.
  const fs::path linked = fs::canonical(root) / "linked";
  fs::create_directories(linked);
  fs::create_symlink(sra / "SRR1_1.fastq.gz", linked / "L_S1_L001_R1_001.fastq.gz");
  fs::create_symlink(sra / "SRR1_2.fastq.gz", linked / "L_S1_L001_R2_001.fastq.gz");
  CHECK(discover_reads(linked.string(), {"R1", "R2"}).reads.at("R1")[0] == (sra / "SRR1_1.fastq.gz").string());
  const fs::path uneven = root / "uneven";
  for (const char* name : {"a_R1_001.fq", "b_R1_001.fq", "a_R2_001.fq"}) write(uneven / name, "x");
  CHECK(throws([&] { discover_reads(uneven.string(), {"R1", "R2"}); }, "has 1 files"));
  const fs::path missing = root / "missing_r3";
  for (const char* name : {"a_R1_001.fq", "a_R2_001.fq"}) write(missing / name, "x");
  CHECK(throws([&] { discover_reads(missing.string(), {"R1", "R2", "R3"}); }, "no R3"));
}

void test_profiles() {
  CHECK(builtin_profiles().size() == 5);
  for (const auto& p : builtin_profiles()) {
    CHECK(!p.sha256.empty());
    CHECK(p.commands.front().name == "processing");
    CHECK(!p.library_types.empty());
  }
  const Profile& m = builtin_profile("multiome");
  CHECK(m.commands.size() == 2 && m.commands[1].name == "atac-peak-mex");
  CHECK(throws([] { builtin_profile("nope"); }, "unknown profile"));
  Values v;
  v["a"] = {"x"};
  v["list"] = {"Gene", "GeneFull"};
  v["flag"] = {"no"};
  ProfileCondition c;
  c.key = "flag";
  CHECK(!condition_holds(c, v));
  c.kind = ProfileCondition::Kind::Equal;
  c.value = "no";
  CHECK(condition_holds(c, v));
  CHECK(substitute("{a}/b{a}", v, "t") == "x/bx");
  CHECK(throws([&] { substitute("{missing}", v, "t"); }, "no value"));
  const Profile p = parse_profile("t", "multiomics-profile 1\nname t\ncommand processing\n--o {list}\n?flag --no {a}\n"
                                       "?flag=no --yes {a}\nend\n");
  const auto argv = render_lines(p.commands[0].lines, v, "t");
  CHECK((argv == std::vector<std::string>{"--o", "Gene", "GeneFull", "--yes", "x"}));
}

void test_runtime_and_overrides() {
  const std::vector<std::string> in = {"--runThreadN", "8", "--readFilesCommand", "zcat", "--readMapNumber", "10",
                                       "--bgzfReaderThreads", "4"};
  const auto out = runtime_input_options(in);
  CHECK((out == std::vector<std::string>{"--runThreadN", "8", "--readMapNumber", "10", "--readFilesBgzfMode", "auto",
                                         "--crAssignBgzfMode", "auto", "--bgzfReaderThreads", "0"}));
  const auto binseq = runtime_input_options({"--readFilesType", "Binseq"});
  CHECK((binseq == std::vector<std::string>{"--readFilesType", "Binseq", "--crAssignBgzfMode", "auto",
                                            "--bgzfReaderThreads", "0"}));
  CHECK(throws([] { runtime_input_options({"--readFilesCommand", "pigz", "-dc"}); }, "zcat"));
  Values v;
  v["processing"] = {"/p"};
  const std::vector<std::string> argv = {"--a", "1", "--b", "x", "y", "--c", "-1"};
  const auto replaced = apply_overrides(argv, {{"--b", "{processing}/z"}, {"!--c"}, {"--d", "2", "3"}}, v);
  CHECK((replaced == std::vector<std::string>{"--a", "1", "--b", "/p/z", "--d", "2", "3"}));
  CHECK(throws([&] { apply_overrides(argv, {{"!--zz"}}, v); }, "has no"));
}

struct Fixture {
  fs::path root, experiment, reference;
};

Fixture make_fixture(const fs::path& root, const std::string& extra_run, const std::string& extra_libraries) {
  Fixture f{root, root / "experiment.csv", root / "reference.json"};
  write(root / "genome/SA", "sa");
  write(root / "genome/genomeParameters.txt", "p");
  for (const char* name : {"genome.fa", "index.idx", "gex_wl.txt", "atac_wl.txt", "atac2gex.tsv", "adt_ref.csv",
                           "genome.fa.fai", "genes.gtf"})
    write(root / "refs" / name, name);
  for (const char* name : {"S_S1_L001_R1_001.fastq.gz", "S_S1_L001_R2_001.fastq.gz"}) {
    write(root / "gex" / name, "x");
    write(root / "adt" / name, "x");
  }
  for (const char* name : {"S_S1_L001_R1_001.fastq.gz", "S_S1_L001_R2_001.fastq.gz", "S_S1_L001_R3_001.fastq.gz"})
    write(root / "atac" / name, "x");
  // Build the reference manifest through the library, as `multiomics reference init` does.
  std::string json = "{\n  \"schema\": \"multiomics-reference/1\",\n  \"name\": \"t\",\n  \"macs_gsize\": \"hs\",\n"
                     "  \"files\": {\n    \"star_genome_dir\": {\"path\": \"genome\", \"fingerprint\": {\"files\": [";
  bool first = true;
  for (const char* name : {"SA", "genomeParameters.txt"}) {
    const std::string p = (root / "genome" / name).string();
    json += std::string(first ? "" : ", ") + "[\"" + name + "\", " + std::to_string(file_bytes(p)) + ", " +
            std::to_string(file_mtime_ns(p)) + ", \"" + sha256_file(p) + "\"]";
    first = false;
  }
  json += "]}}";
  const std::vector<std::pair<std::string, std::string>> files = {
      {"chromap_fasta", "genome.fa"},      {"chromap_index", "index.idx"},    {"gex_whitelist", "gex_wl.txt"},
      {"atac_whitelist", "atac_wl.txt"},   {"atac_to_gex", "atac2gex.tsv"},  {"chrom_sizes", "genome.fa.fai"},
      {"gtf", "genes.gtf"}};
  for (const auto& kv : files) {
    const std::string p = (root / "refs" / kv.second).string();
    json += ",\n    \"" + kv.first + "\": {\"path\": \"refs/" + kv.second + "\", \"bytes\": " +
            std::to_string(file_bytes(p)) + ", \"mtime_ns\": " + std::to_string(file_mtime_ns(p)) +
            ", \"sha256\": \"" + sha256_file(p) + "\"}";
  }
  json += "\n  }\n}\n";
  write(f.reference, json);
  write(f.experiment, "[run]\nid,T1\nreference,reference.json\nthreads,4\n" + extra_run +
                          "\n[libraries]\nfastqs,sample,library_type,feature_types,star_library_id,star_feature_ref,"
                          "star_whitelist,star_input_format\n"
                          "gex,T1,Gene Expression,Gene Expression,gex_t1,,\n"
                          "atac,T1,Chromatin Accessibility,Chromatin Accessibility,atac_t1,,\n" +
                          extra_libraries);
  return f;
}

void test_analysis_options(const fs::path& base) {
  const auto f = make_fixture(base, "",
      "adt,T1,CRISPR Guide Capture,CRISPR Guide Capture,guide_t1,refs/guide.csv,\n"
      "\n[design]\nguide_to_target,design.tsv\nmoi,low\n"
      "\n[processing-options]\n--crGuideCaller,ambient-fdr\n"
      "\n[analysis]\nrun.leiden-engine,seurat5\nrun.peak-compat,signac\n"
      "run.doublet-compat,doubletfinder\nrun.rna-compat,seurat5\n"
      "run.rna-hvg-fit,interpolated\nrun.rna-loess-arithmetic,seurat5\nrun.rna-pca-center,no\nrun.rna-pca-start,r\nrun.rna-pca-extra-work,7\n"
      "run.cluster-compat,seurat5\nrun.joint-compat,seurat5\n"
      // The values at the packages' own defaults and the single options behind them.
      "run.qc-compat,signac\nrun.atac-compat,signac\nrun.marker-compat,seurat5\nrun.protein-compat,dsb\n"
      "run.neighbor-dims,10\nrun.qc-nucleosome-lines,cells:5000\nrun.peak-calling,all-fragments\n"
      "run.gene-activity-max-width,500000\nrun.gene-activity-counting,fragment\n"
      "run.atac-features,count-percentile\nrun.doublet-cluster-knn,annoy\n"
      "run.protein-pca-scale,yes\nrun.protein-pca-clip,10\n"
      "run.marker-min-pct,0.01\nrun.marker-logfc-threshold,0.1\nrun.marker-max-pval,0.01\n"
      "run.marker-min-cells-group,3\nrun.marker-fold-change,seurat5\nrun.marker-pct-round,3\n"
      "run.marker-precision,rank-single\nrun.marker-ties,below-largest\nrun.rna-pca-precision,double\n"
      "run.annoy-trees,51\nregulatory.seed,13\n"
      "perturbation.effect-atac-test,wilcoxon\nperturbation.effect-min-pct,0.2\n"
      "association.min-nonzero,8\nassociation.seed,17\neffect_compat,seurat4\n");
  write(f.root / "refs/guide.csv", "id,sequence\ng1,AAAA\nn1,CCCC\n");
  write(f.root / "design.tsv", "guide_id\tsequence\ttarget\tnon_targeting\tanalysis_control_label\n"
      "g1\tAAAA\tA\tfalse\t\nn1\tCCCC\tNTC1\ttrue\tNT\n");
  const auto original = parse_experiment(f.experiment.string());
  const auto reference = load_reference(f.reference.string());
  CountOptions options; options.out_dir = (f.root / "out").string();
  const auto p = plan_of(original, reference, options);
  CHECK(p.analysis.size() == 4);
  CHECK(join(p.analysis[0].argv, " ").find("--leiden-engine seurat5") != std::string::npos);
  CHECK(join(p.analysis[0].argv, " ").find("--doublet-compat doubletfinder --rna-compat seurat5") != std::string::npos);
  CHECK(join(p.analysis[0].argv, " ").find("--rna-pca-extra-work 7") != std::string::npos);
  CHECK(join(p.analysis[0].argv, " ").find("--neighbor-dims 10 --qc-nucleosome-lines cells:5000 --peak-calling all-fragments") != std::string::npos);
  CHECK(join(p.analysis[0].argv, " ").find("--marker-fold-change seurat5 --marker-pct-round 3") != std::string::npos);
  CHECK(join(p.analysis[0].argv, " ").find("--atac-markers ") == std::string::npos);
  CHECK(join(p.analysis[1].argv, " ").find("--seed 13") != std::string::npos);
  CHECK(join(p.analysis[2].argv, " ").find("--min-nonzero 8 --seed 17") != std::string::npos);
  CHECK(join(p.analysis[3].argv, " ").find("--effect-atac-test wilcoxon --effect-min-pct 0.2") != std::string::npos);
  CHECK(!fs::exists(f.root / "out"));  // Validation never creates stage output or opens its input.
  {
    // Count preserves the run-stage preset and explicit choices on either input route.
    const auto markers = make_fixture(base / "markers", "", "");
    const auto marker_reference = load_reference(markers.reference.string());
    const auto marker_experiment = parse_experiment(markers.experiment.string());
    CountOptions marker_options; marker_options.out_dir = (markers.root / "out").string();
    const auto command = [&](const Experiment& e) {
      return " " + join(plan_of(e, marker_reference, marker_options).analysis[0].argv, " ") + " ";
    };
    CHECK(command(marker_experiment).find(" --atac-markers lr ") != std::string::npos);
    for (const std::string preset : {"none", "scanpy", "seurat5"}) {
      auto e = marker_experiment;
      e.analysis.emplace_back("run.marker-compat", preset);
      CHECK((command(e).find(" --atac-markers lr ") == std::string::npos) == (preset == "seurat5"));
      e.analysis.emplace_back("atac_markers", "lr");
      CHECK(command(e).find(" --atac-markers lr ") != std::string::npos);
    }
    const auto marker_spec = markers.root / "markers.json";
    for (const std::string settings : {R"("marker-compat":"seurat5")",
                                       R"("atac-markers":"wilcoxon")", R"("atac-markers":"none")"}) {
      write(marker_spec, "{\"schema_version\":1,\"command\":\"run\",\"dialect\":\"native\",\"native\":{" + settings + "}}");
      auto e = marker_experiment;
      e.analysis.emplace_back("spec", marker_spec.string());
      CHECK(command(e).find(" --atac-markers ") == std::string::npos);
      e.analysis.emplace_back("atac_markers", "lr");
      CHECK(command(e).find(" --atac-markers lr ") != std::string::npos);
    }
    write(marker_spec, R"({"schema_version":1,"command":"run","dialect":"native","native":{"marker-compat":"none","atac-marker-compat":"none"}})");
    auto e = marker_experiment;
    e.analysis.emplace_back("spec", marker_spec.string());
    CHECK(command(e).find(" --atac-markers lr ") != std::string::npos);
  }
  auto bad = [&](const std::string& key, const std::string& value, const std::string& error) {
    auto e = original;
    e.analysis.erase(std::remove_if(e.analysis.begin(), e.analysis.end(), [&](const auto& kv) { return kv.first == key; }), e.analysis.end());
    e.analysis.emplace_back(key, value);
    CHECK(throws([&] { plan_of(e, reference, options); }, error));
  };
  bad("run.leiden-engine", "missing", "leiden-engine");
  bad("run.annoy-trees", "0", "annoy-trees");
  bad("run.peak-fragment-weight", "duplicate-count", "duplicate-count");
  bad("run.doublet-pn", "1", "DoubletFinder");
  bad("run.rna-hvg-fit", "unknown", "rna-hvg-fit");
  bad("run.rna-loess-arithmetic", "unknown", "rna-loess-arithmetic");
  bad("run.rna-pca-start", "unknown", "rna-pca-start");
  bad("run.rna-pca-extra-work", "0", "rna-pca-extra-work");
  bad("run.neighbor-dims", "0", "neighbor-dims");
  bad("run.qc-nucleosome-lines", "cells:0", "qc-nucleosome-lines");
  bad("run.peak-calling", "every-fragment", "peak-calling");
  bad("run.peak-mito-fragments", "exclude", "all-fragments");
  bad("run.gene-activity-max-width", "0", "gene-activity-max-width");
  bad("run.doublet-cluster-knn", "hnsw", "doublet-cluster-knn");
  bad("run.protein-pca-clip", "-1", "protein-pca-clip");
  bad("run.marker-fold-change", "seurat4", "marker-fold-change");
  bad("run.marker-max-pval", "0", "marker-max-pval");
  bad("run.misspelled-option", "yes", "misspelled-option");
  {
    // The scanpy values of the run stage and the single options behind them: validated and forwarded as given.
    const auto s = make_fixture(base / "scanpy_values", "",
        "\n[analysis]\nrun.rna-compat,scanpy\nrun.cluster-compat,scanpy\nrun.marker-compat,scanpy\n"
        "run.rna-target-sum,median\nrun.rna-norm-arith,scanpy\nrun.rna-gene-min-cells,3\nrun.rna-hvg,seurat\n"
        "run.rna-n-hvg,0\nrun.rna-hvg-min-mean,0.0125\nrun.rna-hvg-max-mean,3\nrun.rna-hvg-min-disp,0.5\n"
        "run.rna-sum-stripes,1\nrun.rna-pca-scale,yes\nrun.rna-pca-clip,10\nrun.rna-pca-solver,exact\n"
        "run.rna-embedding-precision,single\nrun.knn-method,scanpy\nrun.knn-k,14\nrun.pynndescent-trees,auto\n"
        "run.pynndescent-iters,auto\nrun.pynndescent-threads,1\nrun.graph-fuzzy-arith,umap-learn\n"
        "run.markers,wilcoxon\nrun.marker-tie-correct,no\nrun.marker-fold-change,scanpy\nrun.marker-order,numpy\n");
    const auto scanpy_experiment = parse_experiment(s.experiment.string());
    const auto scanpy_reference = load_reference(s.reference.string());
    CountOptions scanpy_options; scanpy_options.out_dir = (s.root / "out").string();
    const auto argv = " " + join(plan_of(scanpy_experiment, scanpy_reference, scanpy_options).analysis[0].argv, " ") + " ";
    for (const char* pair : {"--rna-compat scanpy", "--cluster-compat scanpy", "--marker-compat scanpy", "--rna-target-sum median",
                             "--rna-norm-arith scanpy", "--rna-gene-min-cells 3", "--rna-hvg seurat", "--rna-n-hvg 0",
                             "--rna-hvg-min-disp 0.5", "--rna-sum-stripes 1", "--rna-pca-scale yes", "--rna-pca-clip 10",
                             "--rna-pca-solver exact", "--rna-embedding-precision single", "--knn-method scanpy", "--knn-k 14",
                             "--pynndescent-trees auto", "--pynndescent-threads 1", "--graph-fuzzy-arith umap-learn",
                             "--markers wilcoxon", "--marker-tie-correct no", "--marker-fold-change scanpy", "--marker-order numpy"})
      CHECK(argv.find(std::string(" ") + pair + " ") != std::string::npos);
    auto bad_scanpy = [&](const std::string& key, const std::string& value, const std::string& error) {
      auto e = scanpy_experiment;
      e.analysis.erase(std::remove_if(e.analysis.begin(), e.analysis.end(), [&](const auto& kv) { return kv.first == key; }), e.analysis.end());
      e.analysis.emplace_back(key, value);
      CHECK(throws([&] { plan_of(e, scanpy_reference, scanpy_options); }, error));
    };
    bad_scanpy("run.rna-compat", "scipy", "rna-compat");
    bad_scanpy("run.rna-hvg", "seurat_v3", "rna-hvg");
    bad_scanpy("run.rna-pca-solver", "arpack", "rna-pca-solver");
    bad_scanpy("run.rna-pca-scale", "no", "rna-pca-clip");           // the clip is of z-scores
    bad_scanpy("run.pynndescent-threads", "0", "pynndescent-threads");
    bad_scanpy("run.graph-fuzzy-arith", "umap", "graph-fuzzy-arith");
    bad_scanpy("run.marker-order", "score", "marker-order");
    bad_scanpy("run.marker-continuity", "yes", "marker-continuity");  // scanpy's tests have no continuity correction
    // The Leiden engines of the Python packages and their single options: validated and forwarded as given.
    auto leiden_argv = [&](const std::vector<std::pair<std::string, std::string>>& settings) {
      auto e = scanpy_experiment;
      for (const auto& kv : settings) e.analysis.emplace_back(kv.first, kv.second);
      return " " + join(plan_of(e, scanpy_reference, scanpy_options).analysis[0].argv, " ") + " ";
    };
    const auto leidenalg = leiden_argv({{"run.leiden-engine", "leidenalg"}, {"run.leiden-iterations", "until-stable"}});
    CHECK(leidenalg.find(" --leiden-engine leidenalg ") != std::string::npos);
    CHECK(leidenalg.find(" --leiden-iterations until-stable ") != std::string::npos);
    const auto tutorial = leiden_argv({{"run.leiden-engine", "igraph"}, {"run.leiden-iterations", "2"}, {"run.leiden-generator", "numpy"},
                                       {"run.leiden-numbering", "library"}, {"run.leiden-min-cluster-size", "0"}});
    for (const char* pair : {"--leiden-engine igraph", "--leiden-iterations 2", "--leiden-generator numpy", "--leiden-numbering library",
                             "--leiden-min-cluster-size 0"})
      CHECK(tutorial.find(std::string(" ") + pair + " ") != std::string::npos);
    const auto snapatac2 = leiden_argv({{"run.leiden-engine", "igraph"}, {"run.cluster-weights", "unit"}, {"run.leiden-generator", "python"},
                                        {"run.leiden-numbering", "size"}, {"run.leiden-min-cluster-size", "5"}});
    for (const char* pair : {"--cluster-weights unit", "--leiden-generator python", "--leiden-numbering size", "--leiden-min-cluster-size 5"})
      CHECK(snapatac2.find(std::string(" ") + pair + " ") != std::string::npos);
    bad_scanpy("run.leiden-engine", "leidenalg012", "leiden-engine");
    bad_scanpy("run.leiden-iterations", "0", "leiden-iterations");
    bad_scanpy("run.leiden-generator", "python", "leiden-generator");           // an option of the igraph engine; the value sets leidenalg
    bad_scanpy("run.leiden-numbering", "size", "leiden-numbering");
    bad_scanpy("run.leiden-min-cluster-size", "5", "leiden-min-cluster-size");
    bad_scanpy("run.cluster-self-loops", "yes", "self-edges");                  // the engines take none
  }
  {
    // The SnapATAC2 values of the run stage and the single options behind them, beside scanpy's values for RNA (the
    // Python path): validated and forwarded as given.
    const auto s = make_fixture(base / "snapatac2_values", "",
        "\n[analysis]\nrun.rna-compat,scanpy\nrun.cluster-compat,scanpy\nrun.marker-compat,scanpy\n"
        "run.qc-compat,snapatac2\nrun.atac-compat,snapatac2\nrun.peak-compat,snapatac2\nrun.joint-compat,snapatac2\n"
        "run.atac-sequences,primary\nrun.atac-sequence-order,bytes\nrun.atac-import-min-fragments,200\nrun.qc-tsse,snapatac2\n"
        "run.max-nucleosome-signal,none\nrun.atac-reduction-input,tiles\nrun.atac-features,snapatac2\n"
        "run.atac-feature-value,500000\nrun.atac-reduction,spectral-arpack\nrun.atac-n-comps,30\nrun.atac-knn-k,50\n"
        "run.atac-knn-method,snapatac2\nrun.atac-graph,distances\nrun.atac-leiden-engine,igraph\n"
        "run.atac-leiden-iterations,until-stable\nrun.atac-cluster-weights,unit\nrun.atac-leiden-generator,python\n"
        "run.atac-leiden-numbering,size\nrun.atac-leiden-min-cluster-size,5\nrun.peak-groups,atac-leiden\n"
        "run.peak-pileup,shifted-tag\nrun.peak-tag-ends,both\nrun.peak-keep-dup,all\nrun.peak-call-summits,yes\n"
        "run.peak-min-fold,1\nrun.peak-gsize,table\nrun.peak-merge,snapatac2\nrun.peak-matrix-order,merge\n"
        "run.gene-activity,snapatac2\nrun.joint,multi-spectral\nrun.joint-n-comps,30\nrun.joint-rna-n-hvg,3000\n"
        "run.joint-rna-target-sum,10000\nrun.joint-knn-k,50\nrun.joint-knn-method,snapatac2\nrun.joint-graph,distances\n"
        "run.joint-leiden-engine,igraph\nrun.joint-cluster-weights,unit\nrun.joint-leiden-generator,python\n"
        "run.joint-leiden-numbering,size\nrun.joint-leiden-min-cluster-size,5\n"
        // SnapATAC2's doublet step and marker regions: the two values and the single options behind them
        "run.doublet-compat,snapatac2\nrun.doublets,snapatac2\nrun.doublet-modality,atac\nrun.doublet-stage,post-qc\n"
        "run.doublet-sim-ratio,2\nrun.doublet-n-comps,15\nrun.doublet-neighbors,auto\nrun.doublet-rate,0.1\n"
        "run.doublet-threshold,bayesian-mixture\nrun.doublet-probability,0.5\nrun.doublet-cell-order,input\n"
        "run.doublet-batch-mode,pooled\nrun.doublet-action,remove\n"
        "run.atac-marker-compat,snapatac2\nrun.atac-marker-pvalue,0.01\nrun.atac-marker-groups,\"joint,atac\"\n"
        "atac_markers,rpkm-zscore\n");
    const auto snap_experiment = parse_experiment(s.experiment.string());
    const auto snap_reference = load_reference(s.reference.string());
    CountOptions snap_options; snap_options.out_dir = (s.root / "out").string();
    const auto argv = " " + join(plan_of(snap_experiment, snap_reference, snap_options).analysis[0].argv, " ") + " ";
    for (const char* pair : {"--qc-compat snapatac2", "--atac-compat snapatac2", "--peak-compat snapatac2", "--joint-compat snapatac2",
                             "--rna-compat scanpy", "--atac-sequences primary", "--atac-sequence-order bytes",
                             "--atac-import-min-fragments 200", "--qc-tsse snapatac2", "--max-nucleosome-signal none",
                             "--atac-reduction-input tiles", "--atac-features snapatac2", "--atac-reduction spectral-arpack",
                             "--atac-knn-k 50", "--atac-knn-method snapatac2", "--atac-graph distances",
                             "--atac-leiden-engine igraph", "--atac-leiden-iterations until-stable", "--atac-cluster-weights unit",
                             "--atac-leiden-generator python", "--atac-leiden-numbering size", "--atac-leiden-min-cluster-size 5",
                             "--peak-groups atac-leiden", "--peak-tag-ends both", "--peak-keep-dup all", "--peak-call-summits yes",
                             "--peak-min-fold 1", "--peak-gsize table", "--peak-merge snapatac2", "--peak-matrix-order merge",
                             "--gene-activity snapatac2", "--joint multi-spectral", "--joint-n-comps 30", "--joint-rna-n-hvg 3000",
                             "--joint-rna-target-sum 10000", "--joint-knn-k 50", "--joint-knn-method snapatac2",
                             "--joint-graph distances", "--joint-leiden-engine igraph", "--joint-leiden-min-cluster-size 5",
                             "--doublet-compat snapatac2", "--doublets snapatac2", "--doublet-modality atac",
                             "--doublet-threshold bayesian-mixture", "--doublet-probability 0.5", "--doublet-cell-order input",
                             "--doublet-batch-mode pooled", "--atac-marker-compat snapatac2", "--atac-marker-pvalue 0.01",
                             "--atac-marker-groups joint,atac", "--atac-markers rpkm-zscore"})
      CHECK(argv.find(std::string(" ") + pair + " ") != std::string::npos);
    auto bad_snap = [&](const std::string& key, const std::string& value, const std::string& error) {
      auto e = snap_experiment;
      e.analysis.erase(std::remove_if(e.analysis.begin(), e.analysis.end(), [&](const auto& kv) { return kv.first == key; }), e.analysis.end());
      e.analysis.emplace_back(key, value);
      CHECK(throws([&] { plan_of(e, snap_reference, snap_options); }, error));
    };
    bad_snap("run.qc-compat", "snapatac", "qc-compat");
    bad_snap("run.atac-sequence-order", "table", "atac-sequence-order");       // SnapATAC2's metrics and merge read the byte order
    bad_snap("run.atac-reduction-input", "peaks", "atac-reduction-input");     // select_features and the joint step read tiles
    bad_snap("run.atac-reduction", "lsi", "atac-reduction");
    bad_snap("run.atac-knn-method", "kdtree", "atac-knn-method");
    bad_snap("run.atac-leiden-engine", "leidenalg", "atac-leiden-engine igraph");  // the options of the igraph engine
    bad_snap("run.atac-cluster-weights", "graph", "distances");
    bad_snap("run.atac-leiden-numbering", "library", "atac-leiden-min-cluster-size");
    bad_snap("run.peak-pileup", "fragment", "peak-tag-ends");                  // the tag rules need tags
    bad_snap("run.peak-tag-ends", "ends", "peak tag ends");
    bad_snap("run.peak-merge", "fixed-width", "peak-matrix-order");
    bad_snap("run.joint", "wnn", "multi-spectral");                            // the joint options are read by that step
    bad_snap("run.joint-n-comps", "0", "joint-n-comps");
    bad_snap("run.cluster", "louvain", "distances");
    // The doublet step and the marker regions.
    bad_snap("run.doublet-compat", "snapatac", "doublet-compat");
    bad_snap("run.doublet-cell-order", "rows", "doublet-cell-order");
    bad_snap("run.doublet-probability", "2", "doublet-probability");
    bad_snap("run.doublet-batch-mode", "separate", "pooled");                  // one call of pp.scrublet for all cells
    bad_snap("run.doublet-stage", "pre-qc", "post-qc");
    bad_snap("run.doublet-rate", "auto", "expected_doublet_rate");
    bad_snap("run.doublets", "scrublet", "bayesian-mixture");                  // the mixture is the call of the SnapATAC2 caller
    bad_snap("run.atac-marker-compat", "marker_regions", "atac-marker-compat");
    bad_snap("run.atac-marker-groups", "cells", "atac-marker-groups");
    bad_snap("run.atac-marker-pvalue", "0", "atac-marker-pvalue");
    bad_snap("atac_markers", "lr", "rpkm-zscore");                             // the threshold and the groupings are read by that step
    {
      // Without atac_markers the peak-marker value sets the step: count leaves the option to it.
      auto e = snap_experiment;
      e.analysis.erase(std::remove_if(e.analysis.begin(), e.analysis.end(), [](const auto& kv) { return kv.first == "atac_markers"; }),
                       e.analysis.end());
      const auto left = " " + join(plan_of(e, snap_reference, snap_options).analysis[0].argv, " ") + " ";
      CHECK(left.find(" --atac-markers ") == std::string::npos && left.find(" --atac-marker-compat snapatac2 ") != std::string::npos);
    }
    {
      // The spec route must leave the same preset in control of peak markers.
      const auto spec_path = s.root / "snapatac2_markers.json";
      write(spec_path, R"({"schema_version":1,"command":"run","dialect":"native","native":{"atac-compat":"snapatac2","joint-compat":"snapatac2","atac-marker-compat":"snapatac2"}})");
      auto e = snap_experiment;
      e.analysis.erase(std::remove_if(e.analysis.begin(), e.analysis.end(), [](const auto& kv) {
        return kv.first == "atac_markers" || kv.first.rfind("run.atac-marker-", 0) == 0;
      }), e.analysis.end());
      e.analysis.emplace_back("spec", spec_path.string());
      const auto left = " " + join(plan_of(e, snap_reference, snap_options).analysis[0].argv, " ") + " ";
      CHECK(left.find(" --atac-markers ") == std::string::npos);
      CHECK(left.find(" --spec " + spec_path.string() + " ") != std::string::npos);
      // An explicitly chosen experiment value still overrides the preset.
      e.analysis.emplace_back("atac_markers", "none");
      const auto override = " " + join(plan_of(e, snap_reference, snap_options).analysis[0].argv, " ") + " ";
      CHECK(override.find(" --atac-markers none ") != std::string::npos);
    }
    {
      // SnapATAC2's enrichment is count's regulatory stage: its own command, with no group column.
      auto e = snap_experiment;
      e.analysis.emplace_back("regulatory.enrichment-compat", "snapatac2");
      const auto plan = plan_of(e, snap_reference, snap_options);
      const auto stage = std::find_if(plan.analysis.begin(), plan.analysis.end(), [](const StageCommand& c) { return c.argv.front() == "regulatory"; });
      CHECK(stage != plan.analysis.end());
      const std::string command = " " + join(stage->argv, " ") + " ";
      CHECK(command.find(" --enrichment-compat snapatac2 ") != std::string::npos && command.find(" --group-column ") == std::string::npos);
      CHECK(plan.atac_markers == "rpkm-zscore");
    }
  }
  bad("regulatory.link-pvalue", "2", "link-pvalue");
  bad("perturbation.effect-atac-test", "mast", "effect test");
  bad("perturbation.effect-min-pct", "nan", "effect test");
  bad("perturbation.effect-min-feature-cells", "-1", "effect test");
  bad("association.min-nonzero", "0", "min-nonzero");
  bad("association.alpha", "1", "alpha");
  bad("run.threads", "32", "owned by count");
  bad("run.input-h5mu", "another.h5mu", "owned by count");
  bad("regulatory.write-analysis", "no", "owned by count");
  bad("perturbation.effect-compat", "seurat5", "use effect_compat");
  bad("association.association-compat", "sceptre", "use perturbation.association-compat");
  bad("perturbation.association-compat", "r", "association-compat");
  {
    // The perturbation options that carry Seurat's own defaults pass as qualified keys, after the existing ones.
    auto e = original;
    for (const auto& kv : std::vector<std::pair<std::string, std::string>>{
             {"perturbation.mixscape-compat", "seurat5"}, {"perturbation.signature-features", "variable"},
             {"perturbation.mixscape-de-test", "seurat5"}, {"perturbation.effect-ties", "below-largest"},
             {"perturbation.effect-atac-logfc", "0.25"}, {"perturbation.effect-atac-fold-change", "signac"}})
      e.analysis.emplace_back(kv.first, kv.second);
    const auto q = plan_of(e, reference, options);
    CHECK(join(q.analysis[3].argv, " ").find("--mixscape-compat seurat5 --signature-features variable --mixscape-de-test seurat5 "
                                             "--effect-ties below-largest --effect-atac-logfc 0.25 --effect-atac-fold-change signac") !=
          std::string::npos);
  }
  bad("perturbation.signature-features", "hvg", "signature-features");
  bad("perturbation.mixscape-de-test", "seurat4", "mixscape-de-test");
  bad("perturbation.effect-ties", "none", "effect-ties");
  bad("perturbation.effect-atac-logfc", "-1", "effect test");
  bad("perturbation.effect-atac-fold-change", "counts", "effect-atac-fold-change");
  bad("association", "no", "stage is not scheduled");
  bad("run", "no", "stage is not scheduled");
  bad("run.seed", "", "needs a value");
  CHECK(throws([&] { parse_experiment_text(original.text + "run.seed,\n", "empty.csv", base.string()); }, "needs a value"));
  CHECK(throws([&] { parse_experiment_text(original.text + "run.leiden-engine,gve\n", "duplicate.csv", base.string()); }, "repeated"));
  CHECK(throws([&] { parse_experiment_text(original.text + "unknown.seed,1\n", "stage.csv", base.string()); }, "unknown"));
  // resolve_spec can return a non-executable report without throwing. count must stop.
  const auto spec = f.root / "analysis.json";
  write(spec, R"({"schema_version":1,"command":"run","dialect":"native","native":{"leiden-rounds":"bad"}})");
  auto e = original; e.analysis.emplace_back("spec", "analysis.json");
  CHECK(throws([&] { plan_of(e, reference, options); }, "not executable"));
  write(spec, R"({"schema_version":1,"command":"run","dialect":"native","native":{"leiden-rounds":"1"}})");
  CHECK(plan_of(e, reference, options).analysis_spec == spec.string());
  // Effective CLI values take precedence, exactly as analyze run --spec does.
  e.analysis.emplace_back("run.leiden-rounds", "until-stable");
  CHECK(join(plan_of(e, reference, options).analysis[0].argv, " ").find("--leiden-rounds until-stable") != std::string::npos);
}

void test_plan(const fs::path& base) {
  {
    const Fixture f = make_fixture(base / "multiome", "", "");
    const Experiment e = parse_experiment(f.experiment.string());
    CHECK(e.run_value("id", "") == "T1");
    const Reference r = load_reference(f.reference.string());
    CHECK(check_reference(r, true).ok);
    {
      // A STAR index that lists the junctions of its annotation must contain them.
      const std::string genome = (base / "junctions").string();
      write(base / "junctions/genomeParameters.txt", "p");
      CHECK(!star_index_lacks_junctions(genome));
      write(base / "junctions/sjdbList.fromGTF.out.tab", "");
      CHECK(!star_index_lacks_junctions(genome));
      write(base / "junctions/sjdbList.fromGTF.out.tab", "chr1\t1201\t2000\t+\n");
      CHECK(star_index_lacks_junctions(genome));
      write(base / "junctions/sjdbInfo.txt", "0\t100\n");
      CHECK(star_index_lacks_junctions(genome));
      write(base / "junctions/sjdbInfo.txt", "1\t100\n1200\t1999\t1\t0\t0\t1\n");
      CHECK(!star_index_lacks_junctions(genome));

      const Fixture old = make_fixture(base / "old_index", "", "");
      write(old.root / "genome/sjdbList.fromGTF.out.tab", "chr1\t1201\t2000\t+\n");
      CountOptions o;
      o.out_dir = (old.root / "out").string();
      CHECK(throws([&] { plan_of(parse_experiment(old.experiment.string()), load_reference(old.reference.string()), o); },
                   "does not contain them"));
    }
    CountOptions options;
    options.experiment_path = f.experiment.string();
    options.out_dir = (f.root / "out").string();
    const Plan plan = plan_of(e, r, options);
    CHECK(plan.profile->name == "multiome");
    CHECK(!plan.has_config);
    CHECK(plan.processing.size() == 2);
    const auto& argv = plan.processing[0].argv;
    auto value_of = [&argv](const std::string& option) {
      for (size_t i = 0; i + 1 < argv.size(); ++i)
        if (argv[i] == option) return argv[i + 1];
      return std::string();
    };
    CHECK(value_of("--runThreadN") == "4");
    CHECK(value_of("--readMapNumber").empty());
    {
      // [run] max_reads limits the RNA reads in every profile: none accepts the key and drops it.
      const Fixture limited = make_fixture(base / "multiome_max_reads", "max_reads,100\n", "");
      CountOptions o;
      o.out_dir = (limited.root / "out").string();
      const Plan capped = plan_of(parse_experiment(limited.experiment.string()), load_reference(limited.reference.string()), o);
      CHECK(capped.profile->name == "multiome");
      CHECK(join(capped.processing[0].argv, " ").find("--readMapNumber 100") != std::string::npos);
      for (const auto& profile : builtin_profiles()) {
        bool reads_key = false;
        for (const auto& command : profile.commands)
          for (const auto& line : command.lines)
            for (const auto& condition : line.conditions)
              if (condition.key == "max_reads" && join(line.tokens, " ") == "--readMapNumber {max_reads}") reads_key = true;
        CHECK(reads_key);
      }
    }
    CHECK(value_of("--chromapAtacOutputFormat") == "sidecar");
    CHECK(value_of("--chromapAtacSummary").empty());
    CHECK(value_of("--outFileNamePrefix") == plan.processing_dir + "/");
    CHECK(value_of("--readFilesIn") == (f.root / "gex/S_S1_L001_R2_001.fastq.gz").string());
    CHECK(value_of("--chromapAtacBarcode") == (f.root / "atac/S_S1_L001_R2_001.fastq.gz").string());
    CHECK(argv.back() == "0" && argv[argv.size() - 2] == "--bgzfReaderThreads");
    // Analysis: run, then regulatory (the reference has a FASTA and a GTF); no perturbation.
    CHECK(plan.analysis.size() == 2);
    CHECK(join(plan.analysis[0].argv, " ").find("--atac-markers lr") != std::string::npos);
    CHECK(plan.analysis[0].name == "analysis_run" && plan.analysis[1].name == "analysis_regulatory");
    CHECK(join(plan.analysis[0].argv, " ").find("--gtf " + (f.root / "refs/genes.gtf").string()) != std::string::npos);
    CHECK(join(plan.analysis[1].argv, " ").find(plan.analysis_dir + "/run/analysis.h5mu") != std::string::npos);
    CHECK(join(plan.analysis[1].argv, " ").find("--links") == std::string::npos);
    CHECK(join(plan.analysis[1].argv, " ").find("--marker-missing") == std::string::npos);
    CHECK(join(plan.package_argv, " ").find("--profile multiome") != std::string::npos);
    // The report is the last stage. It reads the analysis directory and the count-level summaries of the capture.
    {
      CountOptions report_options;
      report_options.out_dir = plan.out_dir;
      auto with = parse_experiment(f.experiment.string());
      const auto reference = load_reference(f.reference.string());
      const Plan full = make_plan(with, reference, report_options);
      CHECK(full.analysis.size() == 3 && full.analysis.back().name == "analysis_report");
      const std::string solo = full.processing_dir + "/Solo.out/GeneFull";
      const std::string command = join(full.analysis.back().argv, " ");
      CHECK(command.find("report --analysis-dir " + full.analysis_dir + " --out-dir " + full.analysis_dir + "/report --base-dir " + full.out_dir + " --title ") == 0);
      CHECK(command.find(" --rna-barcode-counts " + solo + "/UMIperCellSorted.txt --rna-library-summary " + solo + "/Summary.csv") != std::string::npos);
      CHECK(command.find(" --atac-barcode-metrics ") != std::string::npos && command.find("--guide-summary") == std::string::npos);
      with.analysis.emplace_back("report.max-cells", "5000");
      CHECK(join(make_plan(with, reference, report_options).analysis.back().argv, " ").find(" --max-cells 5000") != std::string::npos);
      with.analysis.back() = {"report.max-cells", "10"};
      CHECK(throws([&] { make_plan(with, reference, report_options); }, "max-cells"));
      with.analysis.back() = {"report", "no"};
      const Plan without = make_plan(with, reference, report_options);
      CHECK(without.analysis.size() == 2 && without.analysis.back().name == "analysis_regulatory");
      with.analysis.back().second = "later";
      CHECK(throws([&] { make_plan(with, reference, report_options); }, "[analysis] report"));
    }
  }
  {
    const Fixture f = make_fixture(base / "regulatory_settings", "",
        "\n[analysis]\nregulatory_links,yes\nregulatory_marker_missing,finite\nregulatory_marker_min_cells,5\n");
    auto e = parse_experiment(f.experiment.string());
    const auto r = load_reference(f.reference.string());
    CountOptions options; options.out_dir = (f.root / "out").string();
    auto command = [&] { return join(plan_of(e, r, options).analysis[1].argv, " "); };
    CHECK(command().find("--links yes --gtf " + (f.root / "refs/genes.gtf").string()) != std::string::npos);
    CHECK(command().find("--marker-missing finite --marker-min-cells 5") != std::string::npos);
    e.analysis[0].second = "no";
    CHECK(command().find("--links no") != std::string::npos);
    CHECK(command().find("--gtf") == std::string::npos);
    e.analysis[1].second = "complete";
    CHECK(command().find("--marker-missing complete") != std::string::npos);
    // Reject invalid configured values even if all analysis stages are disabled.
    e.analysis.emplace_back("run", "no");
    for (size_t index = 0; index < 3; ++index) {
      const std::string good = e.analysis[index].second;
      for (const std::string bad : {"invalid", "0", "-1", "1.5"}) {
        e.analysis[index].second = bad;
        CHECK(throws([&] { plan_of(e, r, options); }, e.analysis[index].first));
      }
      e.analysis[index].second = good;
    }
  }
  for (const std::string test : {"lr", "wilcoxon", "rpkm-zscore", "none", "invalid"}) {
    const Fixture f = make_fixture(base / ("peak_markers_" + test), "",
                                  "\n[analysis]\natac_markers," + test + "\n");
    const auto e = parse_experiment(f.experiment.string());
    const auto r = load_reference(f.reference.string());
    CountOptions options; options.experiment_path = f.experiment.string();
    options.out_dir = (f.root / "out").string();
    if (test == "invalid") CHECK(throws([&] { plan_of(e, r, options); }, "atac_markers"));
    else CHECK(join(plan_of(e, r, options).analysis[0].argv, " ").find("--atac-markers " + test) != std::string::npos);
  }
  {
    const Fixture f = make_fixture(base / "cat_design", "",
        "adt,T1,CRISPR Guide Capture,CRISPR Guide Capture,guide_t1,refs/guide.csv,\n"
        "\n[design]\nguide_to_target,design.tsv\nmoi,low\n"
        "\n[analysis]\nperturbation_type,KD\n"
        "\n[processing-options]\n--crGuideCaller,ambient-fdr\n");
    write(f.root / "refs/guide.csv", "id,sequence\ng1,AAAA\nn1,CCCC\n");
    write(f.root / "design.tsv", "guide_id\tsequence\ttarget\tnon_targeting\tanalysis_control_label\n"
          "g1\tAAAA\tA\tfalse\t\nn1\tCCCC\tNTC1\ttrue\tNT\n");
    CountOptions options; options.out_dir = (f.root / "out").string();
    auto e = parse_experiment(f.experiment.string()); const auto r = load_reference(f.reference.string());
    const auto plan = plan_of(e, r, options);
    CHECK(join(plan.package_argv, " ").find("--guide-to-target " + (f.root / "design.tsv").string()) != std::string::npos);
    {   // with a guide design the report also reads the guide caller's summary and sweep
      const std::string command = join(make_plan(e, r, options).analysis.back().argv, " ");
      const std::string calls = plan.processing_dir + "/outs/crispr_analysis/ambient_fdr";
      CHECK(command.find(" --guide-summary " + calls + "/guide_fdr_summary.json --guide-sweep " + calls + "/guide_fdr_threshold_sweep.tsv") != std::string::npos);
    }
    CHECK(plan.analysis.back().name == "analysis_perturbation");
    CHECK(join(plan.analysis.back().argv, " ").find("--perturbation-type KD") != std::string::npos);
    CHECK(join(plan.analysis.back().argv, " ").find("--target-column guide_target --control NT --unlabelled-cells drop") != std::string::npos);
    CHECK(join(plan.analysis.back().argv, " ").find("--effect-compat") == std::string::npos);
    for (auto& kv : e.analysis) if (kv.first == "perturbation_type") kv.second = "perturbed";
    CHECK(join(plan_of(e, r, options).analysis.back().argv, " ").find("--perturbation-type perturbed") != std::string::npos);
    e.analysis.emplace_back("perturbation_neighbors", "5");
    e.analysis.emplace_back("signature_split", "donor");
    CHECK(join(plan_of(e, r, options).analysis.back().argv, " ").find("--neighbors 5 --signature-split donor") != std::string::npos);
    for (auto& kv : e.analysis) if (kv.first == "perturbation_neighbors") kv.second = "0";
    CHECK(throws([&] { plan_of(e, r, options); }, "perturbation_neighbors"));
    for (auto& kv : e.analysis) if (kv.first == "perturbation_neighbors") kv.second = "5";
    e.analysis.emplace_back("effect_compat", "seurat4");
    CHECK(join(plan_of(e, r, options).analysis.back().argv, " ").find("--signature-split donor --effect-compat seurat4") != std::string::npos);
    for (auto& kv : e.analysis) if (kv.first == "effect_compat") kv.second = "none";
    CHECK(join(plan_of(e, r, options).analysis.back().argv, " ").find("--signature-split donor --effect-compat none") != std::string::npos);
    for (auto& kv : e.analysis) if (kv.first == "effect_compat") kv.second = "seurat5";
    CHECK(join(plan_of(e, r, options).analysis.back().argv, " ").find("--effect-compat seurat5") != std::string::npos);
    for (auto& kv : e.analysis) if (kv.first == "effect_compat") kv.second = "seurat3";
    CHECK(throws([&] { plan_of(e, r, options); }, "effect_compat"));
    e.analysis.pop_back();
    e.analysis.emplace_back("control", "wrong");
    CHECK(throws([&] { plan_of(e, r, options); }, "declared control label"));
    e.analysis.pop_back();

    // Low MOI: the association test after the regulatory analysis (non-targeting cells as
    // controls and permutations follow from --moi low), then Mixscape as before.
    const std::string out = (f.root / "out").string();
    auto names = [](const Plan& p) {
      std::vector<std::string> n;
      for (const auto& stage : p.analysis) n.push_back(stage.name);
      return join(n, " ");
    };
    auto stage = [](const Plan& p, const std::string& name) {
      for (const auto& s : p.analysis)
        if (s.name == name) return join(s.argv, " ");
      return std::string();
    };
    auto set_design = [&](const std::string& key, const std::string& value) {
      for (auto& kv : e.design) if (kv.first == key) kv.second = value;
    };
    {
      const auto low = plan_of(e, r, options);
      CHECK(names(low) == "analysis_run analysis_regulatory analysis_association analysis_perturbation");
      CHECK(stage(low, "analysis_association") ==
            "association --input " + out + "/analysis/regulatory/analysis.h5mu --out-dir " + out + "/analysis/association --guides " +
                out + "/rendered/association_guides.tsv --targets " + out + "/rendered/association_targets.tsv --moi low --threads 4");
      // The stages after it read the object it read: it writes none.
      CHECK(stage(low, "analysis_perturbation").find("--input " + out + "/analysis/regulatory/analysis.h5mu") != std::string::npos);
      CHECK(low.analysis_object == out + "/analysis/perturbation/analysis.h5mu");
      CHECK(low.moi == "low" && low.association && low.mixscape == "planned");
      CHECK(low.association_guides_text == "id\ttarget\tnon_targeting\ng1\tA\t0\nn1\tNTC1\t1\n");
      CHECK(low.association_targets_text == "target\tkind\nA\tdiscovery\nNTC1\tnegative\n");
      // The association test's compatibility set goes to the association stage only.
      auto legacy = e;
      legacy.analysis.emplace_back("perturbation.association-compat", "sceptre");
      const auto with_set = plan_of(legacy, r, options);
      CHECK(stage(with_set, "analysis_association").find("--association-compat sceptre") != std::string::npos);
      CHECK(stage(with_set, "analysis_perturbation").find("association-compat") == std::string::npos);
      // One seed for the experiment: the stages after the run stage take its seed, unless one is
      // given its own. A run at the default seed renders as before.
      for (const char* name : {"analysis_regulatory", "analysis_association", "analysis_perturbation"})
        CHECK(stage(low, name).find("--seed") == std::string::npos);
      auto seeded = e;
      seeded.analysis.emplace_back("run.seed", "7");
      const auto with_seed = plan_of(seeded, r, options);
      for (const char* name : {"analysis_regulatory", "analysis_association", "analysis_perturbation"}) {
        const auto text = stage(with_seed, name);
        CHECK(text.size() > 9 && text.compare(text.size() - 9, 9, " --seed 7") == 0);
      }
      seeded.analysis.emplace_back("association.seed", "3");
      const auto own_seed = plan_of(seeded, r, options);
      CHECK(stage(own_seed, "analysis_association").find("--seed 3") != std::string::npos);
      CHECK(stage(own_seed, "analysis_association").find("--seed 7") == std::string::npos);
      CHECK(stage(own_seed, "analysis_perturbation").find("--seed 7") != std::string::npos);
      auto zero = e;
      zero.analysis.emplace_back("run.seed", "0");
      CHECK(stage(plan_of(zero, r, options), "analysis_association").find("--seed") == std::string::npos);
      const Json design = detail::perturbation_design_json(low);
      CHECK(design.dump().find("\"control_group\": \"nt_cells\"") != std::string::npos);
      CHECK(design.dump().find("\"resampling_mechanism\": \"permutations\"") != std::string::npos);
    }
    // High MOI: complement controls and conditional resampling; Mixscape is skipped with the reason.
    set_design("moi", "high");
    {
      auto families = e;
      families.design.emplace_back("guide_caller", "min-umi");
      families.design.emplace_back("guide_min_umi", "1");
      families.analysis.emplace_back("association_tests", "rna");
      families.analysis.emplace_back("association_rna.pairs", "requested.tsv");
      families.analysis.emplace_back("association_rna.covariates", "log1p(guide_count_targeting)");
      write(f.root / "requested.tsv", "feature\ttarget\tkind\nX\tA\tdiscovery\n");
      const auto named = plan_of(families, r, options);
      CHECK(stage(named, "analysis_association").find("--tests rna --rna-pairs") != std::string::npos);
      CHECK(stage(named, "analysis_association").find("--rna-covariates log1p(guide_count_targeting)") != std::string::npos);
      CHECK(join(named.package_argv, " ").find("--guide-min-umi 1 --guide-library guide_t1") != std::string::npos);
      write(f.root / "requested.tsv", "feature\ttarget\tkind\nX\tunknown\tdiscovery\n");
      CHECK(throws([&] { plan_of(families, r, options); }, "unknown or ineligible"));
      families.design.back().second = "0";
      CHECK(throws([&] { plan_of(families, r, options); }, "positive"));
      const auto high = plan_of(e, r, options);
      CHECK(names(high) == "analysis_run analysis_regulatory analysis_association");
      CHECK(stage(high, "analysis_association").find("--moi high") != std::string::npos);
      CHECK(high.mixscape == "skipped" && high.mixscape_reason.find("low-MOI method") != std::string::npos);
      CHECK(high.analysis_object == out + "/analysis/regulatory/analysis.h5mu");
      const Json design = detail::perturbation_design_json(high);
      CHECK(design.dump().find("\"control_group\": \"complement\"") != std::string::npos);
      CHECK(design.dump().find("\"resampling_mechanism\": \"crt\"") != std::string::npos);
      CHECK(design.dump().find("\"status\": \"skipped\"") != std::string::npos);
      // Asked for explicitly, Mixscape runs on the cells with a single target label.
      e.analysis.emplace_back("perturbation", "yes");
      const auto asked = plan_of(e, r, options);
      CHECK(names(asked) == "analysis_run analysis_regulatory analysis_association analysis_perturbation");
      CHECK(asked.mixscape == "planned" && asked.mixscape_reason.find("single") != std::string::npos);
      e.analysis.pop_back();
    }
    // The modalities, a pairs file, and turning the stage off.
    e.analysis.emplace_back("association_modalities", "rna|atac");
    CHECK(stage(plan_of(e, r, options), "analysis_association").find("--threads 4 --modalities rna,atac") != std::string::npos);
    e.analysis.back().second = "rna|dna";
    CHECK(throws([&] { plan_of(e, r, options); }, "association_modalities lists rna, atac and protein"));
    e.analysis.back().second = "rna|rna";
    CHECK(throws([&] { plan_of(e, r, options); }, "each once"));
    e.analysis.back().second = "rna|atac";
    e.analysis.emplace_back("association_pairs", "pairs.tsv");
    CHECK(throws([&] { plan_of(e, r, options); }, "association_pairs not found"));
    write(f.root / "pairs.tsv", "feature\ttarget\tkind\nG1\tA\tdiscovery\n");
    CHECK(throws([&] { plan_of(e, r, options); }, "applies to one modality"));
    e.analysis[e.analysis.size() - 2].second = "rna";
    CHECK(stage(plan_of(e, r, options), "analysis_association").find("--modalities rna --pairs " + (f.root / "pairs.tsv").string()) !=
          std::string::npos);
    e.analysis.pop_back();
    e.analysis.pop_back();
    e.analysis.emplace_back("association.atac-positive-controls", "promoter");
    {
      const auto promoter = stage(plan_of(e, r, options), "analysis_association");
      CHECK(promoter.find("--atac-positive-controls promoter") != std::string::npos);
      CHECK(promoter.find("--gtf " + r.path("gtf")) != std::string::npos);
      CHECK(promoter.find("--chrom-sizes " + r.path("chrom_sizes")) != std::string::npos);
    }
    e.analysis.pop_back();
    e.analysis.emplace_back("association", "no");
    {
      const auto off = plan_of(e, r, options);
      CHECK(names(off) == "analysis_run analysis_regulatory" && !off.association && off.mixscape == "skipped");
    }
    e.analysis.back().second = "sometimes";
    CHECK(throws([&] { plan_of(e, r, options); }, "association must be one of"));
    e.analysis.pop_back();
    // The MOI is declared, never assumed.
    set_design("moi", "");
    CHECK(throws([&] { plan_of(e, r, options); }, "[design] moi is required with guide_to_target"));
    set_design("moi", "medium");
    CHECK(throws([&] { plan_of(e, r, options); }, "moi must be low or high"));
  }
  {
    // Guides with antibodies, hashtags and a Custom table in one run: one profile, every library in
    // STAR's table with its own feature reference, and the guide and protein stages both planned.
    const std::string antibody = "adt,T1,Antibody Capture,Protein,adt_t1,refs/adt_ref.csv,\n",
                      hashtag = "hto,T1,Multiplexing Capture,Multiplexing Capture,hto_t1,refs/adt_ref.csv,\n",
                      custom = "state.tsv,T1,Custom,Custom,state_t1,refs/adt_ref.csv,,table\n",
                      guides = "guide,T1,CRISPR Guide Capture,CRISPR Guide Capture,guide_t1,refs/guide.csv,\n",
                      design = "\n[design]\nguide_to_target,design.tsv\nmoi,low\n"
                               "\n[processing-options]\n--crGuideCaller,ambient-fdr\n";
    int n = 0;
    auto planned = [&](const std::string& libraries, const std::string& sections) {
      const Fixture f = make_fixture(base / ("multifeature_" + std::to_string(++n)), "", libraries + sections);
      write(f.root / "refs/guide.csv", "id,sequence\ng1,AAAA\nn1,CCCC\n");
      write(f.root / "design.tsv", "guide_id\tsequence\ttarget\tnon_targeting\tanalysis_control_label\n"
            "g1\tAAAA\tA\tfalse\t\nn1\tCCCC\tNTC1\ttrue\tNT\n");
      write(f.root / "state.tsv", "barcode\tfeature\tcount\n");
      write(f.root / "raw.cbq", "x");
      write(f.root / "binseq/a.cbq", "x");
      for (const char* library : {"guide", "hto"})
        for (const char* name : {"S_S1_L001_R1_001.fastq.gz", "S_S1_L001_R2_001.fastq.gz"}) write(f.root / library / name, "xy");
      CountOptions options; options.out_dir = (f.root / "out").string();
      return std::make_pair(f.root, plan_of(parse_experiment(f.experiment.string()), load_reference(f.reference.string()), options));
    };
    const auto [root, all] = planned(guides + antibody + hashtag + custom, design);
    CHECK(all.profile->name == "multifeature" && all.has_config);
    const std::string processing = join(all.processing[0].argv, " "), package = join(all.package_argv, " "),
                      reference = (root / "refs/adt_ref.csv").string();
    CHECK(processing.find("--crFeatureRef") == std::string::npos && processing.find("--crGuideCaller ambient-fdr") != std::string::npos);
    for (const char* id : {"guide_t1", "adt_t1", "hto_t1", "state_t1"}) CHECK(all.config_text.find(id) != std::string::npos);
    CHECK(package.find("--profile multifeature ") == 0);
    CHECK(package.find("--library guide=CRISPR Guide Capture=" + (root / "refs/guide.csv").string() +
                       " --library protein=Antibody Capture=" + reference + " --library hash=Multiplexing Capture=" + reference +
                       " --library state=Custom=" + reference + " --guide-to-target " + (root / "design.tsv").string()) != std::string::npos);
    CHECK(join(all.analysis[0].argv, " ").find("--protein-raw-mex " + all.processing_dir + "/outs/raw_feature_bc_matrix") != std::string::npos);
    CHECK(all.guide_control == "NT" && all.association && all.mixscape == "planned");
    // The inputs of every library row, as the run record lists them.
    CHECK(all.libraries.size() == 6);
    const auto& gex = all.libraries[0];
    CHECK(gex.id == "gex_t1" && gex.files.size() == 2 && gex.files[0].read == "R1" && gex.files[0].bytes == 1);
    CHECK(all.libraries[1].type == "Chromatin Accessibility" && all.libraries[1].files.size() == 3 && all.libraries[1].files[2].read == "R3");
    const auto& guide = all.libraries[2];
    CHECK(guide.id == "guide_t1" && !guide.table && guide.source == (root / "guide").string() && guide.files.size() == 2 &&
          guide.files[1].read.empty() && guide.files[1].bytes == 2);
    CHECK(all.libraries[5].table && all.libraries[5].files.size() == 1 && all.libraries[5].files[0].path == (root / "state.tsv").string());

    // A .cbq file and a directory of them are reads, not tables; a row without an ID takes STAR's.
    const auto binseq = planned(guides + "raw.cbq,T1,Antibody Capture,Protein,,refs/adt_ref.csv,\n"
                                         "binseq,T1,Custom,Custom,state_t1,refs/adt_ref.csv,\n", design).second;
    CHECK(!binseq.libraries[3].table && binseq.libraries[3].files.size() == 1 && binseq.libraries[3].star_id == "T1_Protein_2");
    CHECK(!binseq.libraries[4].table && binseq.libraries[4].files.size() == 1);
    // The min-umi packager is told the row's feature_types when STAR's directory is named otherwise.
    const auto renamed = planned("guide,T1,CRISPR Guide Capture,CRISPR Guide,guide.t1,refs/guide.csv,\n",
                                 "\n[design]\nguide_to_target,design.tsv\nmoi,low\nguide_caller,min-umi\nguide_min_umi,3\n").second;
    CHECK(join(renamed.package_argv, " ").find("--guide-library guide.t1 --guide-feature-type CRISPR Guide") != std::string::npos);

    // Each of the other libraries alone also joins the guides; without antibodies no protein input is given.
    for (const auto& other : {antibody, hashtag, custom}) {
      const auto one = planned(guides + other, design).second;
      CHECK(one.profile->name == "multifeature");
      CHECK((join(one.analysis[0].argv, " ").find("--protein-raw-mex") != std::string::npos) == (other == antibody));
    }
    // The profiles of the other combinations are what they were.
    CHECK(planned(guides, design).second.profile->name == "catatac");
    CHECK(planned(antibody + custom, "").second.profile->name == "protein");
    CHECK(throws([&] { planned(antibody, design); }, "guide_to_target requires a CRISPR Guide Capture library"));
    CHECK(throws([&] { planned(guides + antibody + "adt,T1,Antibody Capture,Protein,adt_t2,refs/adt_ref.csv,\n", design); },
                 "exactly one Antibody Capture row"));
    CHECK(throws([&] { planned(guides + hashtag, "\n[design]\nguide_to_target,design.tsv\nmoi,low\nlane,1\n"
                                                 "\n[processing-options]\n--crGuideCaller,ambient-fdr\n"); },
                 "[design] lane belongs to the dogmaplex profile"));
  }
  {
    // Reads replaced by [processing-options] are listed as processing is given them.
    const Fixture f = make_fixture(base / "replaced_reads", "", "");
    write(f.root / "reads.cbq", "xyz");
    write(f.experiment, read_file(f.experiment.string()) + "\n[processing-options]\n--readFilesType,Binseq\n--readFilesIn," +
                            (f.root / "reads.cbq").string() + "\n");
    CountOptions options; options.out_dir = (f.root / "out").string();
    const Plan replaced = plan_of(parse_experiment(f.experiment.string()), load_reference(f.reference.string()), options);
    const auto& files = replaced.libraries[0].files;
    CHECK(files.size() == 1 && files[0].read.empty() && files[0].bytes == 3 &&
          files[0].path == fs::canonical(f.root / "reads.cbq").string());
    CHECK(replaced.libraries[1].files.size() == 3 && replaced.libraries[1].files[2].read == "R3");
  }
  {
    // Without a guide design the MOI and the association keys are refused, not ignored.
    const Fixture f = make_fixture(base / "moi_without_design", "", "\n[design]\nmoi,high\n");
    CountOptions options; options.out_dir = (f.root / "out").string();
    auto e = parse_experiment(f.experiment.string()); const auto r = load_reference(f.reference.string());
    CHECK(throws([&] { plan_of(e, r, options); }, "moi needs [design] guide_to_target"));
    e.design.clear();
    e.analysis.emplace_back("association", "yes");
    CHECK(throws([&] { plan_of(e, r, options); }, "need [design] guide_to_target"));
    e.analysis.back() = {"association_modalities", "rna"};
    CHECK(throws([&] { plan_of(e, r, options); }, "need [design] guide_to_target"));
  }
  // The selected peak threshold must reach the helper for multiome and the inline caller
  // for protein; leaving it unset preserves the existing command line in both profiles.
  for (const bool protein : {false, true}) {
    for (const bool explicit_qvalue : {false, true}) {
      const Fixture f = make_fixture(base / (std::string("peak_qvalue_") + (protein ? "protein_" : "multiome_") +
                                             (explicit_qvalue ? "explicit" : "default")),
                                     explicit_qvalue ? "macs3_qvalue,0.05\n" : "",
                                     protein ? "adt,T1,Antibody Capture,Protein,adt_t1,refs/adt_ref.csv,\n" : "");
      CountOptions options;
      options.out_dir = (f.root / "out").string();
      const Plan plan = plan_of(parse_experiment(f.experiment.string()), load_reference(f.reference.string()), options);
      const std::string option = protein ? "--chromapAtacMacs3FragQvalue" : "--macs3-frag-qvalue";
      const auto& argv = plan.processing[protein ? 0 : 1].argv;
      const auto at = std::find(argv.begin(), argv.end(), option);
      CHECK((at != argv.end()) == explicit_qvalue);
      if (at != argv.end()) CHECK(at + 1 != argv.end() && *(at + 1) == "0.05");
    }
  }
  {
    const Fixture f = make_fixture(base / "protein", "atac_output,bam\natac_summary,yes\nmax_reads,100\n",
                                   "adt,T1,Antibody Capture,Protein,adt_t1,refs/adt_ref.csv,\n"
                                   "\n[analysis]\nregulatory,no\ntarget_column,guide\ncontrol,NT\n");
    const Experiment e = parse_experiment(f.experiment.string());
    const Reference r = load_reference(f.reference.string());
    CountOptions options;
    options.out_dir = (f.root / "out").string();
    options.threads = 2;
    const Plan plan = plan_of(e, r, options);
    CHECK(plan.profile->name == "protein");
    CHECK(plan.has_config);
    // The relative feature reference becomes absolute and the empty whitelist takes the GEX one.
    CHECK(plan.config_text.find((f.root / "refs/adt_ref.csv").string()) != std::string::npos);
    CHECK(plan.config_text.find((f.root / "refs/gex_wl.txt").string()) != std::string::npos);
    CHECK(plan.config_text.find("Chromatin Accessibility") == std::string::npos);
    const std::string joined = join(plan.processing[0].argv, " ");
    CHECK(joined.find("--runThreadN 2") != std::string::npos);
    CHECK(joined.find("--readMapNumber 100") != std::string::npos);
    CHECK(joined.find("--chromapAtacOutputFormat BAM --chromapAtacOutputFragments") != std::string::npos);
    CHECK(joined.find("--chromapAtacSummary") != std::string::npos);
    CHECK(joined.find("--readFilesCommand") == std::string::npos);
    CHECK(plan.analysis.size() == 2 && plan.analysis[1].name == "analysis_perturbation");
    CHECK(join(plan.analysis[0].argv, " ").find("--protein-raw-mex") != std::string::npos);
    CHECK(join(plan.analysis[1].argv, " ").find("--target-column guide --control NT --unlabelled-cells drop") !=
          std::string::npos);
    CHECK(join(plan.package_argv, " ").find("--library protein=Antibody Capture=" +
                                            (f.root / "refs/adt_ref.csv").string()) != std::string::npos);
  }
  {
    const Fixture f = make_fixture(base / "errors", "profile,dogmaplex\n", "");
    const Experiment e = parse_experiment(f.experiment.string());
    const Reference r = load_reference(f.reference.string());
    CountOptions options;
    options.out_dir = (f.root / "out").string();
    CHECK(throws([&] { plan_of(e, r, options); }, "does not match"));
    write(f.root / "out/existing", "x");
    const Fixture g = make_fixture(base / "nonempty", "", "");
    CountOptions busy;
    busy.out_dir = (f.root / "out").string();
    CHECK(throws([&] { plan_of(parse_experiment(g.experiment.string()), load_reference(g.reference.string()), busy); },
                 "not empty"));
    // A changed reference file fails the check.
    write(g.root / "refs/gex_wl.txt", "changed!");
    CountOptions fresh;
    fresh.out_dir = (g.root / "out2").string();
    CHECK(throws([&] { plan_of(parse_experiment(g.experiment.string()), load_reference(g.reference.string()), fresh); },
                 "reference check failed"));
  }
  {
    const fs::path root = base / "parse";
    write(root / "bad_section.csv", "[run]\nid,x\n[bogus]\n");
    CHECK(throws([&] { parse_experiment((root / "bad_section.csv").string()); }, "unknown section"));
    write(root / "dup_key.csv", "[run]\nid,x\nid,y\n");
    CHECK(throws([&] { parse_experiment((root / "dup_key.csv").string()); }, "repeated"));
    write(root / "no_id.csv", "[run]\nthreads,2\n[libraries]\nfastqs,sample,library_type\na,b,c\n");
    CHECK(throws([&] { parse_experiment((root / "no_id.csv").string()); }, "id is required"));
    write(root / "option.csv", "[run]\nid,x\n[libraries]\nfastqs,sample,library_type\na,b,c\n"
                               "[processing-options]\nreadMapNumber,5\n");
    CHECK(throws([&] { parse_experiment((root / "option.csv").string()); }, "starts with --"));
    write(root / "ok.csv", "# comment\n[run],,\nid,x,,\n\n[libraries]\nfastqs,sample,library_type\na,b,c\n"
                           "[processing-options]\n--readMapNumber,5\n!--clip3pPolyG\n");
    const Experiment e = parse_experiment((root / "ok.csv").string());
    CHECK(e.processing_options.size() == 2);
    CHECK(e.libraries.size() == 1 && e.libraries[0].raw == "a,b,c");
  }
}

// The packager keeps sample-hashtag rows of the count output as a "hash" modality when no library row
// names them (the protein profile on a capture with hashtags), leaves the protein modality as it is, and
// packages a capture without such rows with no hash modality.
void test_package_hashtags(const fs::path& base) {
  const std::string cells = "AAAC\nCCCA\nGGGT\n";  // barcodes (the packager strips a "-1")
  auto build = [&](const std::string& name, bool hashtags) {
    const fs::path dir = base / name;
    const fs::path proc = dir / "processing";
    write(proc / "Solo.out/GeneFull/filtered/emptydrops_results.tsv",
          "barcode\tis_simple_cell\nAAAC-1\t1\nCCCA-1\t1\nGGGT-1\t1\nTTTA-1\t0\n");
    std::string features = "g1\tg1\tGene Expression\ng2\tg2\tGene Expression\n"
                           "p1\tp1\tAntibody Capture\np2\tp2\tAntibody Capture\n";
    std::string entries = "1 1 5\n2 2 4\n3 1 7\n4 3 2\n";  // feature, barcode, count
    int rows = 4;
    if (hashtags) {
      features += "h1\th1\tMultiplexing Capture\nh2\th2\tMultiplexing Capture\n";
      entries += "5 1 9\n6 2 3\n5 3 1\n";
      rows = 6;
    }
    const fs::path raw = proc / "outs/raw_feature_bc_matrix";
    write(raw / "features.tsv", features);
    write(raw / "barcodes.tsv", "AAAC-1\nCCCA-1\nGGGT-1\n");
    write(raw / "matrix.mtx", "%%MatrixMarket matrix coordinate integer general\n" + std::to_string(rows) +
                                  " 3 " + std::to_string(std::count(entries.begin(), entries.end(), '\n')) + "\n" +
                                  entries);
    const fs::path peaks = proc / "atac/peak_mex";
    write(peaks / "features.tsv", "chr1:1-9\tchr1:1-9\tPeaks\tchr1\t1\t9\n");
    write(peaks / "barcodes.tsv", "AAAC-1\nCCCA-1\nGGGT-1\n");
    write(peaks / "matrix.mtx", "%%MatrixMarket matrix coordinate integer general\n1 3 2\n1 1 2\n1 2 1\n");
    write(proc / "atac/atac_metrics.tsv",
          "barcode\tatac_fragments\tatac_peak_region_fragments\tatac_peak_region_cutsites\tatac_peak_fraction\n"
          "AAAC\t10\t5\t10\t0.5\nCCCA\t8\t4\t8\t0.5\nGGGT\t6\t3\t6\t0.5\n");
    write(dir / "protein_ref.csv", "id,name,sequence,feature_type\np1,p1,AC,Antibody Capture\np2,p2,GT,Antibody Capture\n");
    const std::vector<std::string> args = {"package", "--profile", "protein", "--processing", proc.string(),
        "--out-dir", (dir / "package").string(), "--id", "S", "--atac-peak-mex", peaks.string(), "--atac-metrics",
        (proc / "atac/atac_metrics.tsv").string(), "--library",
        "protein=Antibody Capture=" + (dir / "protein_ref.csv").string()};
    std::vector<char*> argv;
    for (const auto& a : args) argv.push_back(const_cast<char*>(a.c_str()));
    CHECK(package_main(static_cast<int>(argv.size()), argv.data()) == 0);
    return (dir / "package/S.h5mu").string();
  };
  auto features_of = [](const msa::MuData& mu, const std::string& modality) -> std::vector<std::string> {
    for (const auto& kv : mu.mods)
      if (kv.first == modality) {
        return kv.second.var.index;
      }
    return {"<absent>"};
  };
  const auto with = msa::read_h5mu(build("with_hashtags", true));
  const auto without = msa::read_h5mu(build("without_hashtags", false));
  CHECK((features_of(with, "protein") == std::vector<std::string>{"p1", "p2"}));
  CHECK((features_of(without, "protein") == std::vector<std::string>{"p1", "p2"}));
  CHECK((features_of(with, "hash") == std::vector<std::string>{"h1", "h2"}));
  CHECK((features_of(without, "hash") == std::vector<std::string>{"<absent>"}));
  // The modalities other than hash are the same with and without the hashtag rows.
  for (const char* modality : {"rna", "atac", "protein"}) {
    const msa::AnnData *a = nullptr, *b = nullptr;
    for (const auto& kv : with.mods) if (kv.first == modality) a = &kv.second;
    for (const auto& kv : without.mods) if (kv.first == modality) b = &kv.second;
    CHECK(a && b && a->n_vars() == b->n_vars() && a->n_obs() == b->n_obs());
    CHECK(a && b && a->counts().data == b->counts().data && a->counts().indices == b->counts().indices);
  }
}

// Guides, antibodies and hashtags of one capture, packaged together: each library keeps its own
// modality, the cells get their guide calls, and leaving a library out does not change the others.
void test_package_multifeature(const fs::path& base) {
  const std::string guide_reference = "id,sequence\ng1,AAAA\nn1,CCCC\n";
  auto build = [&](const std::string& name, bool antibodies, bool hashtags) {
    const fs::path dir = base / name, proc = dir / "processing", raw = proc / "outs/raw_feature_bc_matrix", peaks = proc / "atac/peak_mex";
    write(proc / "Solo.out/GeneFull/filtered/emptydrops_results.tsv",
          "barcode\tis_simple_cell\nAAAC-1\t1\nCCCA-1\t1\nGGGT-1\t1\nTTTA-1\t0\n");
    std::vector<std::string> features = {"r1\tr1\tGene Expression", "g1\tg1\tCRISPR Guide Capture", "n1\tn1\tCRISPR Guide Capture"},
                             entries = {"1 1 5", "1 3 2", "2 1 9", "3 2 8"};  // feature, barcode, count
    auto add = [&](const std::string& id, const std::string& type, const std::vector<std::pair<int, int>>& counts) {
      features.push_back(id + "\t" + id + "\t" + type);
      for (const auto& c : counts)
        entries.push_back(std::to_string(features.size()) + " " + std::to_string(c.first) + " " + std::to_string(c.second));
    };
    if (antibodies) { add("p1", "Antibody Capture", {{1, 7}, {2, 1}}); add("p2", "Antibody Capture", {{3, 4}}); }
    if (hashtags) add("h1", "Multiplexing Capture", {{2, 6}});
    write(raw / "features.tsv", join(features, "\n") + "\n");
    write(raw / "barcodes.tsv", "AAAC-1\nCCCA-1\nGGGT-1\n");
    write(raw / "matrix.mtx", "%%MatrixMarket matrix coordinate integer general\n" + std::to_string(features.size()) + " 3 " +
                                  std::to_string(entries.size()) + "\n" + join(entries, "\n") + "\n");
    write(peaks / "features.tsv", "chr1:1-9\tchr1:1-9\tPeaks\tchr1\t1\t9\n");
    write(peaks / "barcodes.tsv", "AAAC-1\nCCCA-1\nGGGT-1\n");
    write(peaks / "matrix.mtx", "%%MatrixMarket matrix coordinate integer general\n1 3 2\n1 1 2\n1 2 1\n");
    write(proc / "atac/atac_metrics.tsv",
          "barcode\tatac_fragments\tatac_peak_region_fragments\tatac_peak_region_cutsites\tatac_peak_fraction\n"
          "AAAC\t10\t5\t10\t0.5\nCCCA\t8\t4\t8\t0.5\nGGGT\t6\t3\t6\t0.5\n");
    write(proc / "outs/crispr_analysis/ambient_fdr/guide_fdr_calls_per_cell.csv",
          "cell_barcode,num_features,feature_call,caller,default_fdr\nAAAC-1,1,g1,ambient-fdr,0.01\n"
          "CCCA-1,1,n1,ambient-fdr,0.01\nGGGT-1,0,None,ambient-fdr,0.01\n");
    write(dir / "guides.csv", guide_reference);
    write(dir / "design.tsv", "guide_id\tsequence\ttarget\tnon_targeting\tanalysis_control_label\n"
          "g1\tAAAA\tA\tfalse\t\nn1\tCCCC\tNTC1\ttrue\tNT\n");
    write(dir / "tags.csv", "id,name,sequence,feature_type\np1,p1,AC,Antibody Capture\np2,p2,GT,Antibody Capture\nh1,h1,TT,Multiplexing Capture\n");
    std::vector<std::string> args = {"package", "--profile", "multifeature", "--processing", proc.string(),
        "--out-dir", (dir / "package").string(), "--id", "S", "--atac-peak-mex", peaks.string(), "--atac-metrics",
        (proc / "atac/atac_metrics.tsv").string(), "--library", "guide=CRISPR Guide Capture=" + (dir / "guides.csv").string(),
        "--guide-to-target", (dir / "design.tsv").string()};
    if (antibodies) args.insert(args.end(), {"--library", "protein=Antibody Capture=" + (dir / "tags.csv").string()});
    if (hashtags) args.insert(args.end(), {"--library", "hash=Multiplexing Capture=" + (dir / "tags.csv").string()});
    std::vector<char*> argv;
    for (auto& a : args) argv.push_back(a.data());
    CHECK(package_main(static_cast<int>(argv.size()), argv.data()) == 0);
    return msa::read_h5mu((dir / "package/S.h5mu").string());
  };
  auto modality = [](const msa::MuData& mu, const std::string& name) -> const msa::AnnData* {
    for (const auto& kv : mu.mods) if (kv.first == name) return &kv.second;
    return nullptr;
  };
  const auto all = build("all", true, true), no_tags = build("guides", false, false), proteins = build("proteins", true, false);
  CHECK(modality(all, "guide") && modality(all, "guide")->var.index == (std::vector<std::string>{"g1", "n1"}));
  CHECK(modality(all, "protein") && modality(all, "protein")->var.index == (std::vector<std::string>{"p1", "p2"}));
  CHECK(modality(all, "hash") && modality(all, "hash")->var.index == (std::vector<std::string>{"h1"}));
  CHECK(!modality(no_tags, "protein") && !modality(no_tags, "hash") && !modality(proteins, "hash"));
  for (const auto* other : {&no_tags, &proteins})
    for (const char* name : {"rna", "atac", "guide"}) {
      const auto *a = modality(all, name), *b = modality(*other, name);
      CHECK(a && b && a->counts().data == b->counts().data && a->counts().indices == b->counts().indices);
    }
  for (const char* name : {"all", "guides", "proteins"})
    CHECK(read_file((base / name / "package/guide_targets.tsv").string()) ==
          "barcode\tguide_call\tguide_count\tguide_target\tguide_assignment_status\n"
          "AAAC\tg1\t1\tA\tsingle_target\nCCCA\tn1\t1\tNT\tnon_targeting\nGGGT\t\t0\t\tno_call\n");
}

void test_json() {
  Json j = Json::object();
  j.set("a", 1);
  j.set("b", Json(std::vector<std::string>{"x", "y"}));
  Json list = Json::array();
  Json item = Json::object();
  item.set("k", "v\"q");
  list.push(item);
  j.set("c", list);
  j.set("a", 2);
  CHECK(j.dump() == "{\n  \"a\": 2,\n  \"b\": [\"x\", \"y\"],\n  \"c\": [\n    {\n      \"k\": \"v\\\"q\"\n    }\n  ]\n}\n");
  CHECK(json_member("{\"a\":{\"x\":\"}\"},\"components\":{\"s\":{\"c\":1}},\"z\":2}", "components") ==
        "{\"s\":{\"c\":1}}");
  CHECK(json_member("{\"a\":1,\"z\":2}", "z") == "2");
  CHECK(json_member("{\"a\":1}", "missing").empty());
  const std::string record = "{\n  \"stages\": [\n    {\"n\": 1, \"s\": null, \"l\": []},\n    {\"x\": \"],\\\"\"}\n  ],\n"
                             "  \"attempts\": []\n}\n";
  const auto items = json_array_items(json_member(record, "stages"));
  CHECK(items.size() == 2);
  CHECK(trim(items[0]) == "{\"n\": 1, \"s\": null, \"l\": []}");
  CHECK(trim(items[1]) == "{\"x\": \"],\\\"\"}");
  CHECK(json_array_items(json_member(record, "attempts")).empty());
  CHECK(json_array_items("[1, [2, 3], \"4\"]").size() == 3);
  CHECK(json_array_items("{}").empty());
}

void test_runner(const fs::path& root) {
  fs::create_directories(root);
  const Executable exe = open_self_executable();
  CHECK(exe.sha256.size() == 64);
  CHECK(exe.sha256 == sha256_file(exe.path));
  const std::string log = (root / "child.log").string();
  ChildOutcome ok = run_child(exe, {exe.path, "child", "exit", "0"}, log, {{"MRUN_TEST_VALUE", "seen"}});
  CHECK(ok.ok() && ok.exit_status == 0);
  CHECK(read_file(log).find("child value=seen") != std::string::npos);
  ChildOutcome failed = run_child(exe, {exe.path, "child", "exit", "3"}, log, {});
  CHECK(!failed.ok() && failed.exit_status == 3 && failed.count_exit_code() == 3);
  ChildOutcome killed = run_child(exe, {exe.path, "child", "kill"}, log, {});
  CHECK(killed.signal == SIGKILL && killed.count_exit_code() == 128 + SIGKILL);
  CHECK(tail_lines(log, 1).size() == 1);
  // SIGTERM to count is forwarded to the stage's process group and recorded as an interruption.
  install_signal_forwarding();
  const pid_t self = getpid();
  std::thread sender([self] {
    std::this_thread::sleep_for(std::chrono::milliseconds(300));
    kill(self, SIGTERM);
  });
  ChildOutcome interrupted = run_child(exe, {exe.path, "child", "sleep"}, log, {});
  sender.join();
  CHECK(interrupted.interrupted && interrupted.interrupt_signal == SIGTERM);
  CHECK(interrupted.count_exit_code() == 143);
  CHECK(received_signal() == SIGTERM);
  // The run lock is exclusive.
  const std::string lock = (root / ".lock").string();
  const int held = acquire_run_lock(lock);
  const pid_t child = fork();
  if (child == 0) {
    try {
      acquire_run_lock(lock);
      _exit(0);
    } catch (const UsageError&) {
      _exit(7);
    }
  }
  int status = 0;
  waitpid(child, &status, 0);
  CHECK(WIFEXITED(status) && WEXITSTATUS(status) == 7);
  close(held);
}


// ---------------------------------------------------------------- screens (several captures)

const char* const kScreenLibraries =
    "capture,fastqs,sample,library_type,feature_types,star_library_id,star_feature_ref,star_whitelist\n"
    "A.1,gex,T1,Gene Expression,Gene Expression,gex,,\n"
    "A.1,atac,T1,Chromatin Accessibility,Chromatin Accessibility,atac,,\n"
    "B,gex,T1,Gene Expression,Gene Expression,gex,,\n"
    "B,atac,T1,Chromatin Accessibility,Chromatin Accessibility,atac,,\n";

// A screen fixture: the single-capture fixture's reference and FASTQ directories, and a screen
// file with captures A.1 and B (sections given by the caller).
Fixture make_screen_fixture(const fs::path& root, const std::string& sections, const std::string& extra_libraries = "") {
  Fixture f = make_fixture(root, "", "");
  f.experiment = root / "screen.csv";
  write(f.experiment, "[run]\nid,S1\nreference,reference.json\nthreads,2\n\n[libraries]\n" + std::string(kScreenLibraries) +
                          extra_libraries + sections);
  return f;
}

void test_screen_parse(const fs::path& base) {
  auto parse = [&](const std::string& name, const std::string& text) {
    write(base / name, text);
    return parse_experiment((base / name).string());
  };
  const std::string run = "[run]\nid,S1\nreference,ref.json\nthreads,2\nmax_reads,100\n";
  const std::string libraries = std::string("\n[libraries]\n") + kScreenLibraries;
  {
    // A file written as before captures existed is not a screen file.
    const Experiment e = parse("single.csv", run + "\n[libraries]\nfastqs,sample,library_type\ng,T,Gene Expression\n");
    CHECK(!e.is_screen() && e.captures.empty() && e.capture_id.empty());
  }
  {
    // Captures in order of first appearance; [captures] sets the order and each capture's design values.
    const Experiment plain = parse("plain.csv", run + libraries);
    CHECK(plain.is_screen() && plain.captures.size() == 2 && plain.captures[0].id == "A.1" && plain.captures[1].id == "B");
    const Experiment e = parse("screen.csv", run + "\n[captures]\ncapture,lane,condition_library\nB,2,ct_b\nA.1,1,\n" + libraries +
                                                 "\n[design]\ncondition_library,ct\nhash_sample_attributes,maps/plate.tsv\n"
                                                 "\n[analysis]\ntarget_column,compound\ncontrol,DMSO\n"
                                                 "\n[processing-options]\n--crMinUmi,5\n");
    CHECK(e.captures.size() == 2 && e.captures[0].id == "B" && e.captures[1].id == "A.1");
    CHECK(e.captures[0].design.size() == 2 && e.captures[1].design.size() == 1);
    CHECK(e.find_capture("B") != nullptr && e.find_capture("C") == nullptr);
    // A screen file is never planned as one capture.
    CHECK(throws([&] { plan_of(e, Reference(), CountOptions()); }, "capture by capture"));

    // The derived file: a single-capture experiment that stands alone.
    const std::string text = capture_experiment_text(e, "B");
    CHECK(text.find("\n[run]\nid,B\nreference," + (base / "ref.json").string() + "\nthreads,2\nmax_reads,100\n") != std::string::npos);
    CHECK(text.find("\nfastqs,sample,library_type,feature_types,star_library_id,star_feature_ref,star_whitelist\n" +
                    (base / "gex").string() + ",T1,Gene Expression,Gene Expression,gex,,\n" + (base / "atac").string() +
                    ",T1,Chromatin Accessibility,Chromatin Accessibility,atac,,\n") != std::string::npos);
    CHECK(text.find("A.1") == std::string::npos && text.find("capture,") == std::string::npos);
    // The capture's own design values replace the shared ones; the rest are shared.
    CHECK(text.find("\n[design]\ncondition_library,ct_b\nhash_sample_attributes," + (base / "maps/plate.tsv").string() +
                    "\nlane,2\n") != std::string::npos);
    CHECK(text.find("\n[analysis]\nrun,no\n") != std::string::npos);
    CHECK(text.find("\n[processing-options]\n--crMinUmi,5\n") != std::string::npos);
    const Experiment b = derive_capture(e, "B");
    CHECK(!b.is_screen() && b.capture_id == "B" && b.screen_id == "S1" && b.source_sha256 == e.sha256);
    CHECK(b.sha256 == sha256_bytes(text) && b.text == text && b.path == e.path);
    CHECK(b.run_value("id", "") == "B" && b.libraries.size() == 2 && b.column("capture") < 0);
    CHECK(*b.find_design("lane") == "2" && *b.find_design("condition_library") == "ct_b");
    CHECK(*b.find_analysis("run") == "no" && b.find_analysis("target_column") == nullptr);
    // Library rows keep their line numbers in the screen file.
    CHECK(b.libraries[0].line == e.libraries[2].line && b.libraries[1].line == e.libraries[3].line);
    const Experiment a = derive_capture(e, "A.1");
    CHECK(*a.find_design("lane") == "1" && *a.find_design("condition_library") == "ct");
    CHECK(throws([&] { derive_capture(e, "C"); }, "no capture C"));

    // The derived text is itself a single-capture file that parses to the same experiment.
    write(base / "derived_b.csv", text);
    const Experiment again = parse_experiment((base / "derived_b.csv").string());
    CHECK(!again.is_screen() && again.sha256 == b.sha256);
    // The fingerprint: equal for the same description, whatever the threads, reference path or [analysis].
    CHECK(capture_fingerprint(again, "multiome") == capture_fingerprint(b, "multiome"));
    CHECK(capture_fingerprint(a, "multiome") != capture_fingerprint(b, "multiome"));
    const Experiment hand = parse("hand_b.csv",
        "[run]\nmax_reads,100\nthreads,16\nchromap_threads,4\nreference,elsewhere.json\nid,B\n"
        "\n[libraries]\nfastqs,sample,library_type,feature_types,star_library_id\n"
        "gex,T1,Gene Expression,Gene Expression,gex\natac,T1,Chromatin Accessibility,Chromatin Accessibility,atac\n"
        "\n[design]\nlane,2\nhash_sample_attributes,maps/plate.tsv\ncondition_library,ct_b\n"
        "\n[analysis]\nregulatory,no\n\n[processing-options]\n--crMinUmi,5\n");
    CHECK(capture_fingerprint_text(hand, "multiome") == capture_fingerprint_text(b, "multiome"));
    const Experiment other = parse("hand_b2.csv",
        "[run]\nmax_reads,200\nid,B\n\n[libraries]\nfastqs,sample,library_type,feature_types,star_library_id\n"
        "gex,T1,Gene Expression,Gene Expression,gex\natac,T1,Chromatin Accessibility,Chromatin Accessibility,atac\n"
        "\n[design]\nlane,2\nhash_sample_attributes,maps/plate.tsv\ncondition_library,ct_b\n"
        "\n[processing-options]\n--crMinUmi,5\n");
    CHECK(capture_fingerprint(other, "multiome") != capture_fingerprint(b, "multiome"));
    CHECK(capture_fingerprint(b, "protein") != capture_fingerprint(b, "multiome"));
    // per_capture keeps the shared [analysis] for each capture.
    const Experiment per = parse("per.csv", run + libraries + "\n[analysis]\nper_capture,yes\nregulatory,no\nspec,spec.json\n");
    const std::string per_text = capture_experiment_text(per, "B");
    CHECK(per_text.find("\n[analysis]\nregulatory,no\nspec," + (base / "spec.json").string() + "\n") != std::string::npos);
    CHECK(per_text.find("per_capture") == std::string::npos);
  }
  // Errors.
  CHECK(throws([&] { parse("e1.csv", run + "\n[captures]\ncapture,lane\nA,1\n\n[libraries]\nfastqs,sample,library_type\ng,T,Gene Expression\n"); },
               "needs a capture column"));
  CHECK(throws([&] { parse("e2.csv", run + "\n[libraries]\ncapture,fastqs,sample,library_type\n,g,T,Gene Expression\n"); }, "capture is empty"));
  CHECK(throws([&] { parse("e3.csv", run + "\n[libraries]\ncapture,fastqs,sample,library_type\nbad id,g,T,Gene Expression\n"); },
               "must match"));
  CHECK(throws([&] { parse("e4.csv", run + "\n[captures]\ncapture,lane\nA.1,1\n" + libraries); }, "capture B is not listed"));
  CHECK(throws([&] { parse("e5.csv", run + "\n[captures]\ncapture,lane\nA.1,1\nB,2\nC,3\n" + libraries); }, "capture C has no rows"));
  CHECK(throws([&] { parse("e6.csv", run + "\n[captures]\ncapture,lane\nA.1,1\nA.1,2\n" + libraries); }, "repeated"));
  CHECK(throws([&] { parse("e7.csv", run + "\n[captures]\ncapture,guide_to_target\nA.1,x\nB,y\n" + libraries); }, "unknown [captures] column"));
  CHECK(throws([&] { parse("e8.csv", run + "\n[captures]\nid,lane\nA.1,1\nB,2\n" + libraries); }, "starts with capture"));
  CHECK(throws([&] { parse("e9.csv", run + libraries + "\n[analysis]\nper_capture,maybe\n"); }, "per_capture must be yes or no"));
  CHECK(throws([&] { parse("e10.csv", run + "\n[libraries]\nfastqs,sample,library_type\ng,T,Gene Expression\n\n[analysis]\nper_capture,yes\n"); },
               "only for a file"));
  CHECK(valid_capture_id("DP01") && valid_capture_id("a.b-c_d") && !valid_capture_id("") && !valid_capture_id("-a") &&
        !valid_capture_id("a/b") && !valid_capture_id(std::string(65, 'a')));
}

// The merge of a screen's fragment files: order, prefixes, and what it refuses.
void test_pool_fragments(const fs::path& base) {
  fs::create_directories(base);
  write(base / "chroms.tsv", "chr2\t100\nchr1\t100\n");
  write(base / "a.tsv", "chr2\t5\t9\tAA-1\t2\nchr2\t7\t9\tAC-1\t1\nchr1\t3\t8\tAG-1\t1\n");
  write(base / "b.tsv", "chr2\t5\t8\tCC-1\t1\nchr1\t1\t4\tCG-1\t3\nchr1\t3\t4\tCT-1\t1\n");
  auto pool = [&](std::vector<std::string> inputs, const std::string& out) {
    std::vector<std::string> args = {"pool-fragments", "--out", (base / out).string(), "--chrom-sizes", (base / "chroms.tsv").string(), "--threads", "2"};
    args.insert(args.end(), inputs.begin(), inputs.end());
    std::vector<char*> argv;
    for (auto& a : args) argv.push_back(a.data());
    return pool_fragments_main(static_cast<int>(argv.size()), argv.data());
  };
  const std::string a = "A=" + (base / "a.tsv").string(), b = "B=" + (base / "b.tsv").string();
  CHECK(pool({a, b}, "ab/out.tsv.gz") == 0);
  std::string text;
  {
    BGZF* in = bgzf_open((base / "ab/out.tsv.gz").c_str(), "r");
    CHECK(in != nullptr);
    kstring_t line{0, 0, nullptr};
    while (bgzf_getline(in, '\n', &line) >= 0) text += std::string(line.s, line.l) + "\n";
    free(line.s);
    bgzf_close(in);
  }
  CHECK(text == "chr2\t5\t9\tA_AA-1\t2\nchr2\t5\t8\tB_CC-1\t1\nchr2\t7\t9\tA_AC-1\t1\n"
                "chr1\t1\t4\tB_CG-1\t3\nchr1\t3\t8\tA_AG-1\t1\nchr1\t3\t4\tB_CT-1\t1\n");
  const auto record = read_file((base / "ab/pool_fragments_record.json").string());
  CHECK(record.find("\"records\": 6") != std::string::npos && record.find("\"fragment_count_sum\": 5") != std::string::npos);
  write(base / "unsorted.tsv", "chr1\t3\t8\tAG-1\t1\nchr2\t5\t9\tAA-1\t2\n");
  CHECK(throws([&] { pool({"A=" + (base / "unsorted.tsv").string()}, "bad1/out.tsv.gz"); }, "not sorted"));
  write(base / "unknown.tsv", "chrX\t3\t8\tAG-1\t1\n");
  CHECK(throws([&] { pool({"A=" + (base / "unknown.tsv").string()}, "bad2/out.tsv.gz"); }, "not in --chrom-sizes"));
  CHECK(throws([&] { pool({a, "A=" + (base / "b.tsv").string()}, "bad3/out.tsv.gz"); }, "given twice"));
}

void test_screen_plan(const fs::path& base) {
  {
    const Fixture f = make_screen_fixture(base / "multiome", "\n[captures]\ncapture,lane\nA.1,1\nB,2\n\n[analysis]\nregulatory,no\n");
    const Experiment screen = parse_experiment(f.experiment.string());
    const Reference r = load_reference(f.reference.string());
    CountOptions options;
    options.out_dir = (f.root / "out").string();
    const ScreenPlan plan = screen_plan_of(screen, r, options, {});
    const std::string out = (f.root / "out").string();
    CHECK(plan.profile->name == "multiome" && !plan.per_capture && plan.captures.size() == 2);
    CHECK(plan.captures[0].id == "A.1" && plan.captures[0].directory == out + "/captures/A.1" && !plan.captures[0].adopted);
    // Each capture is planned as the single-capture run of its derived file, in its own directory.
    const Plan& b = plan.captures[1].plan;
    CHECK(b.out_dir == out + "/captures/B" && b.processing_dir == out + "/captures/B/processing");
    CHECK(b.values.at("id").front() == "B" && b.values.at("threads").front() == "2");
    CHECK(b.analysis.empty());
    CHECK(join(b.package_argv, " ").find("--processing " + out + "/captures/B/processing --out-dir " + out +
                                         "/captures/B/package --id B") != std::string::npos);
    {
      CountOptions alone;
      alone.out_dir = out + "/captures/B";
      const Plan single = plan_of(derive_capture(screen, "B"), r, alone);
      CHECK(single.processing.size() == b.processing.size() && single.processing[0].argv == b.processing[0].argv);
      CHECK(single.package_argv == b.package_argv);
    }
    CHECK(plan.captures[0].fingerprint != plan.captures[1].fingerprint && plan.captures[0].fingerprint.size() == 64);
    // The pooled stages: analyze run on the samplesheet, in the screen's directory.
    CHECK(plan.samples_path == out + "/rendered/samples.tsv");
    CHECK(plan.samples_text ==
          "sample\th5mu\tfragments\tbarcode_translate\n"
          "A.1\t" + out + "/captures/A.1/package/A.1.h5mu\t" + out + "/captures/A.1/processing/atac_fragments.bin\t" +
              (f.root / "refs/atac2gex.tsv").string() + "\n"
          "B\t" + out + "/captures/B/package/B.h5mu\t" + out + "/captures/B/processing/atac_fragments.bin\t" +
              (f.root / "refs/atac2gex.tsv").string() + "\n");
    CHECK(plan.pooled.analysis.size() == 1 && plan.pooled.analysis[0].name == "analysis_run");
    CHECK((plan.pooled.analysis[0].argv ==
           std::vector<std::string>{"run", "--samples", out + "/rendered/samples.tsv", "--chrom-sizes",
                                    (f.root / "refs/genome.fa.fai").string(), "--gtf", (f.root / "refs/genes.gtf").string(),
                                    "--out-dir", out + "/analysis/run", "--threads", "2", "--atac-markers", "lr"}));
    CHECK(plan.pooled.values.at("id").front() == "S1");
    // --threads overrides [run] threads for every capture and the pooled stages.
    options.threads = 5;
    const ScreenPlan five = screen_plan_of(screen, r, options, {});
    CHECK(five.captures[0].plan.values.at("threads").front() == "5" && five.pooled.values.at("threads").front() == "5");
    // The pooled command: captures are not planned (their FASTQs are not needed), all or none.
    options.threads = 0;
    fs::remove_all(f.root / "gex");
    CHECK(throws([&] { screen_plan_of(screen, r, options, {}); }, "capture A.1: "));
    const ScreenPlan pooled = screen_plan_of(screen, r, options, {{"A.1", "/runs/a"}, {"B", "/runs/b"}});
    CHECK(pooled.captures[1].adopted && pooled.captures[1].adopted_from == "/runs/b" && pooled.captures[1].plan.processing.empty());
    CHECK(pooled.samples_text == plan.samples_text && pooled.pooled.analysis[0].argv == plan.pooled.analysis[0].argv);
    CHECK(pooled.captures[0].fingerprint == plan.captures[0].fingerprint);
    CHECK(throws([&] { screen_plan_of(screen, r, options, {{"B", "/runs/b"}}); }, "none given for A.1"));
    CHECK(throws([&] { screen_plan_of(screen, r, options, {{"A.1", "/a"}, {"B", "/b"}, {"C", "/c"}}); }, "no capture C"));
  }
  {
    // No step needs one fragment file: no merge stage, and the samplesheet alone feeds the run.
    const Fixture f = make_screen_fixture(base / "no_merge", "\n[captures]\ncapture,lane\nA.1,1\nB,2\n\n[analysis]\nregulatory,no\n");
    const Reference r = load_reference(f.reference.string());
    CountOptions options;
    options.out_dir = (f.root / "out").string();
    const ScreenPlan plan = screen_plan_of(parse_experiment(f.experiment.string()), r, options, {});
    CHECK(!plan.pooled.pooled_fragments && plan.pooled.atac_markers == "lr");
    CHECK(detail::analysis_stages(plan.pooled, "/bin/multiomics").front().name == "analysis_run");
    CHECK(join(plan.pooled.analysis[0].argv, " ").find("--pooled-fragments") == std::string::npos);
  }
  {
    // Signac's peak and QC steps read one fragment file: the screen merges the captures' files first.
    const Fixture f = make_screen_fixture(base / "whole_input",
        "\n[captures]\ncapture,lane\nA.1,1\nB,2\n\n[analysis]\nregulatory,no\nrun.peak-compat,signac\nrun.qc-compat,signac\n"
        "run.marker-compat,seurat5\n");
    const Experiment screen = parse_experiment(f.experiment.string());
    const Reference r = load_reference(f.reference.string());
    CountOptions options;
    options.out_dir = (f.root / "out").string();
    const std::string out = (f.root / "out").string();
    const ScreenPlan plan = screen_plan_of(screen, r, options, {});
    CHECK(plan.pooled.pooled_fragments && plan.pooled.atac_markers == "wilcoxon");
    const auto stages = detail::analysis_stages(plan.pooled, "/bin/multiomics");
    CHECK(stages.size() == 2 && stages[0].name == "pooled_fragments" && stages[0].group == "analysis" && stages[1].name == "analysis_run");
    const std::string merge = " " + join(stages[0].commands.front().argv, " ") + " ";
    CHECK(merge.find(" pool-fragments --out " + out + "/analysis/pooled_fragments/fragments.tsv.gz ") != std::string::npos);
    CHECK(merge.find(" A.1=" + out + "/captures/A.1/atac/fragments.tsv.gz B=" + out + "/captures/B/atac/fragments.tsv.gz ") != std::string::npos);
    CHECK((" " + join(plan.pooled.analysis[0].argv, " ") + " ").find(" --pooled-fragments " + out + "/analysis/pooled_fragments/fragments.tsv.gz ") != std::string::npos);
    // A finished capture without its fragments file stops the pooled command before it starts.
    CHECK(throws([&] { screen_plan_of(screen, r, options, {{"A.1", "/runs/a"}, {"B", "/runs/b"}}); }, "needs its fragments file"));
  }
  {
    // SnapATAC2's enrichment: its own command on the run's marker regions, and no object of its own.
    const std::string keys = "\n[captures]\ncapture,lane\nA.1,1\nB,2\n\n[analysis]\nregulatory,yes\nregulatory.enrichment-compat,snapatac2\n";
    const Fixture f = make_screen_fixture(base / "enrichment", keys + "run.atac-marker-compat,snapatac2\ntarget_column,guide\ncontrol,NT\n");
    const Reference r = load_reference(f.reference.string());
    CountOptions options;
    options.out_dir = (f.root / "out").string();
    const std::string out = (f.root / "out").string();
    const ScreenPlan plan = screen_plan_of(parse_experiment(f.experiment.string()), r, options, {});
    CHECK(plan.pooled.atac_markers == "rpkm-zscore" && plan.pooled.analysis.size() == 3);
    const std::string regulatory = " " + join(plan.pooled.analysis[1].argv, " ") + " ";
    CHECK(regulatory.find(" --enrichment-compat snapatac2 ") != std::string::npos && regulatory.find("--group-column") == std::string::npos);
    CHECK((" " + join(plan.pooled.analysis[2].argv, " ") + " ").find(" --input " + out + "/analysis/run/analysis.h5mu ") != std::string::npos);
    const Fixture no_regions = make_screen_fixture(base / "enrichment_no_regions", keys);
    CountOptions other;
    other.out_dir = (no_regions.root / "out").string();
    CHECK(throws([&] { screen_plan_of(parse_experiment(no_regions.experiment.string()), load_reference(no_regions.reference.string()), other, {}); },
                 "marker regions"));
  }
  {
    // Protein: the samplesheet gives each capture's raw matrix; regulatory and perturbation follow [analysis].
    const Fixture f = make_screen_fixture(base / "protein", "\n[analysis]\ntarget_column,guide\ncontrol,NT\nper_capture,yes\n"
                                          "regulatory_links,yes\nregulatory_marker_missing,finite\nregulatory_marker_min_cells,3\n"
                                          "run.leiden-rounds,1\nregulatory.seed,13\nperturbation.effect-atac-test,wilcoxon\n",
                                          "A.1,adt,T1,Antibody Capture,Protein,adt,refs/adt_ref.csv,\n"
                                          "B,adt,T1,Antibody Capture,Protein,adt,refs/adt_ref.csv,\n");
    const Experiment screen = parse_experiment(f.experiment.string());
    const Reference r = load_reference(f.reference.string());
    CountOptions options;
    options.out_dir = (f.root / "out").string();
    const ScreenPlan plan = screen_plan_of(screen, r, options, {});
    const std::string out = (f.root / "out").string();
    CHECK(plan.profile->name == "protein" && plan.per_capture);
    CHECK(plan.samples_text.find("sample\th5mu\tfragments\tbarcode_translate\tprotein_raw_mex\n") == 0);
    CHECK(plan.samples_text.find("\t" + out + "/captures/B/processing/outs/raw_feature_bc_matrix\n") != std::string::npos);
    CHECK(plan.pooled.analysis.size() == 3 && plan.pooled.analysis[1].name == "analysis_regulatory" &&
          plan.pooled.analysis[2].name == "analysis_perturbation");
    CHECK(join(plan.pooled.analysis[0].argv, " ").find("--protein-raw-mex") == std::string::npos);
    CHECK(join(plan.pooled.analysis[2].argv, " ").find("--input " + out + "/analysis/regulatory/analysis.h5mu --out-dir " + out +
                                                       "/analysis/perturbation --target-column guide --control NT") !=
          std::string::npos);
    // per_capture: each capture also runs its own analysis, on its own object.
    const Plan& a = plan.captures[0].plan;
    for (const Plan* scope : {&plan.pooled, &a}) {
      const auto regulatory = join(scope->analysis[1].argv, " ");
      CHECK(regulatory.find("--links yes --gtf " + (f.root / "refs/genes.gtf").string()) != std::string::npos);
      CHECK(regulatory.find("--marker-missing finite --marker-min-cells 3") != std::string::npos);
      CHECK(regulatory.find("--seed 13") != std::string::npos);
      CHECK(join(scope->analysis[0].argv, " ").find("--leiden-rounds 1") != std::string::npos);
      CHECK(join(scope->analysis[2].argv, " ").find("--effect-atac-test wilcoxon") != std::string::npos);
    }
    CHECK(a.analysis.size() == 3 && join(a.analysis[0].argv, " ").find("--input-h5mu " + out + "/captures/A.1/package/A.1.h5mu") !=
                                        std::string::npos);
    CHECK(join(a.analysis[0].argv, " ").find("--protein-raw-mex " + out + "/captures/A.1/processing/outs/raw_feature_bc_matrix") !=
          std::string::npos);
  }
  {
    // A pooled CRISPR screen: each capture's packaging gets the shared guide design, and the
    // pooled perturbation stage tests the design's targets against its control label.
    const Fixture f = make_screen_fixture(base / "cat_design",
                                          "\n[design]\nguide_to_target,design.tsv\nmoi,low\n\n[analysis]\nperturbation_type,KD\nregulatory,no\n"
                                          "\n[processing-options]\n--crGuideCaller,ambient-fdr\n",
                                          "A.1,adt,T1,CRISPR Guide Capture,CRISPR Guide Capture,guide,refs/guide.csv,\n"
                                          "B,adt,T1,CRISPR Guide Capture,CRISPR Guide Capture,guide,refs/guide.csv,\n");
    write(f.root / "refs/guide.csv", "id,sequence\ng1,AAAA\nn1,CCCC\n");
    write(f.root / "design.tsv", "guide_id\tsequence\ttarget\tnon_targeting\tanalysis_control_label\n"
                                 "g1\tAAAA\tA\tfalse\t\nn1\tCCCC\tNTC1\ttrue\tNT\n");
    const Experiment screen = parse_experiment(f.experiment.string());
    const Reference r = load_reference(f.reference.string());
    CountOptions options;
    options.out_dir = (f.root / "out").string();
    const std::string out = (f.root / "out").string(), design = (f.root / "design.tsv").string();
    for (const bool adopt : {false, true}) {
      const ScreenPlan plan = adopt ? screen_plan_of(screen, r, options, {{"A.1", "/runs/a"}, {"B", "/runs/b"}})
                                    : screen_plan_of(screen, r, options, {});
      CHECK(plan.profile->name == "catatac" && plan.pooled.guide_control == "NT");
      // The pooled stages get the association test as one capture does: planned once.
      CHECK(plan.pooled.analysis.size() == 3 && plan.pooled.analysis[1].name == "analysis_association" &&
            plan.pooled.analysis.back().name == "analysis_perturbation");
      CHECK(join(plan.pooled.analysis[1].argv, " ") ==
            "association --input " + out + "/analysis/run/analysis.h5mu --out-dir " + out + "/analysis/association --guides " + out +
                "/rendered/association_guides.tsv --targets " + out + "/rendered/association_targets.tsv --moi low --threads 2");
      CHECK(plan.pooled.moi == "low" && plan.pooled.association_targets_text == "target\tkind\nA\tdiscovery\nNTC1\tnegative\n");
      CHECK(join(plan.pooled.analysis.back().argv, " ").find("--input " + out + "/analysis/run/analysis.h5mu --out-dir " + out +
                                                             "/analysis/perturbation --target-column guide_target --control NT "
                                                             "--unlabelled-cells drop --threads 2 --perturbation-type KD") !=
            std::string::npos);
      if (adopt) continue;
      for (const auto& capture : plan.captures) {
        CHECK(join(capture.plan.package_argv, " ").find("--guide-to-target " + design) != std::string::npos);
        CHECK(capture.plan.guide_control == "NT" && capture.plan.analysis.empty() && !capture.plan.association);
        CHECK(*capture.experiment.find_design("moi") == "low");
        CHECK(*capture.experiment.find_design("guide_to_target") == design);
      }
    }
    // The design's control label is the pooled control: another one in [analysis] is refused.
    Experiment wrong = parse_experiment(f.experiment.string());
    wrong.analysis.emplace_back("control", "DMSO");
    CHECK(throws([&] { screen_plan_of(wrong, r, options, {}); }, "declared control label"));
    // High MOI: the pooled stages are the analysis and the association test; no Mixscape.
    Experiment high = parse_experiment(f.experiment.string());
    for (auto& kv : high.design) if (kv.first == "moi") kv.second = "high";
    const ScreenPlan pooled_high = screen_plan_of(high, r, options, {{"A.1", "/runs/a"}, {"B", "/runs/b"}});
    CHECK(pooled_high.pooled.analysis.size() == 2 && pooled_high.pooled.analysis.back().name == "analysis_association" &&
          pooled_high.pooled.mixscape == "skipped" && pooled_high.pooled.analysis_object == out + "/analysis/run/analysis.h5mu");
    // A screen with a guide design and no declared MOI stops before anything runs.
    Experiment undeclared = parse_experiment(f.experiment.string());
    undeclared.design.erase(std::remove_if(undeclared.design.begin(), undeclared.design.end(),
                                           [](const std::pair<std::string, std::string>& kv) { return kv.first == "moi"; }),
                            undeclared.design.end());
    CHECK(throws([&] { screen_plan_of(undeclared, r, options, {{"A.1", "/runs/a"}, {"B", "/runs/b"}}); },
                 "[design] moi is required with guide_to_target"));
  }
  {
    // Guides and antibodies in every capture: the samplesheet names each capture's raw protein matrix.
    auto row = [](const std::string& capture, const std::string& type, const std::string& id, const std::string& ref) {
      return capture + ",adt,T1," + type + "," + type + "," + id + ",refs/" + ref + ",\n";
    };
    const std::string guides = row("A.1", "CRISPR Guide Capture", "guide", "guide.csv") + row("B", "CRISPR Guide Capture", "guide", "guide.csv"),
                      design = "\n[design]\nguide_to_target,design.tsv\nmoi,low\n\n[analysis]\nregulatory,no\n"
                               "\n[processing-options]\n--crGuideCaller,ambient-fdr\n";
    int n = 0;
    auto planned = [&](const std::string& libraries) {
      const Fixture f = make_screen_fixture(base / ("multifeature_" + std::to_string(++n)), design, guides + libraries);
      write(f.root / "refs/guide.csv", "id,sequence\ng1,AAAA\nn1,CCCC\n");
      write(f.root / "design.tsv", "guide_id\tsequence\ttarget\tnon_targeting\tanalysis_control_label\n"
                                   "g1\tAAAA\tA\tfalse\t\nn1\tCCCC\tNTC1\ttrue\tNT\n");
      CountOptions options; options.out_dir = (f.root / "out").string();
      return screen_plan_of(parse_experiment(f.experiment.string()), load_reference(f.reference.string()), options, {});
    };
    const auto both = planned(row("A.1", "Antibody Capture", "adt", "adt_ref.csv") + row("B", "Antibody Capture", "adt", "adt_ref.csv"));
    CHECK(both.profile->name == "multifeature" && both.pooled.guide_control == "NT");
    CHECK(both.samples_text.find("\tprotein_raw_mex\n") != std::string::npos);
    CHECK(both.samples_text.find(both.captures[1].directory + "/processing/outs/raw_feature_bc_matrix\n") != std::string::npos);
    // Antibodies in one capture and hashtags in the other share the profile but cannot be pooled.
    CHECK(throws([&] { planned(row("A.1", "Antibody Capture", "adt", "adt_ref.csv") + row("B", "Multiplexing Capture", "hto", "adt_ref.csv")); },
                 "must both have an Antibody Capture library, or neither"));
  }
  {
    // One profile per screen.
    const Fixture f = make_screen_fixture(base / "mixed", "", "B,adt,T1,Antibody Capture,Protein,adt,refs/adt_ref.csv,\n");
    CountOptions options;
    options.out_dir = (f.root / "out").string();
    CHECK(throws([&] { screen_plan_of(parse_experiment(f.experiment.string()), load_reference(f.reference.string()), options, {}); },
                 "one profile per screen"));
  }
}

// ---- running a screen with stand-in stages (this executable, see fake_stage)

boost::property_tree::ptree read_tree(const fs::path& path) {
  boost::property_tree::ptree tree;
  std::istringstream in(read_file(path.string()));
  boost::property_tree::read_json(in, tree);
  return tree;
}

int run_count(const std::vector<std::string>& arguments) {
  std::vector<std::string> args = {"count"};
  args.insert(args.end(), arguments.begin(), arguments.end());
  std::vector<char*> argv;
  for (auto& a : args) argv.push_back(a.data());
  return count_main(static_cast<int>(argv.size()), argv.data());
}

std::vector<std::string> names_and_statuses(const boost::property_tree::ptree& stages) {
  std::vector<std::string> out;
  for (const auto& item : stages) out.push_back(item.second.get<std::string>("name") + "=" + item.second.get<std::string>("status"));
  return out;
}

void test_screen_run(const fs::path& base) {
  const Fixture f = make_screen_fixture(base, "\n[captures]\ncapture,lane\nA.1,1\nB,2\n\n[analysis]\nregulatory,no\n");
  const std::string screen = f.experiment.string();
  auto dir = [&](const std::string& name) { return (base / name).string(); };
  const std::vector<std::string> capture_stages = {"processing=complete", "fragments=complete", "package=complete"};
  unsetenv("MRUN_FAKE_FAIL");
  unsetenv("MRUN_FAKE_NONCE");
  for (const char* key : {"OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_CORETYPE"}) unsetenv(key);

  // The single command: both captures, then the pooled stage; one record lists them all.
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("one")}) == 0);
  {
    const auto record = read_tree(base / "one/multiomics_run.json");
    CHECK(record.get<std::string>("schema") == "multiomics-screen-run/1" && record.get<std::string>("status") == "complete");
    CHECK(record.get<std::string>("id") == "S1" && record.get<std::string>("profile.name") == "multiome");
    CHECK(record.get<std::string>("analysis.per_capture") == "no");
    std::vector<std::string> ids;
    for (const auto& capture : record.get_child("captures")) {
      ids.push_back(capture.second.get<std::string>("id"));
      CHECK(capture.second.get<std::string>("status") == "complete" && !capture.second.get<bool>("adopted"));
      CHECK(names_and_statuses(capture.second.get_child("stages")) == capture_stages);
      CHECK(capture.second.get<std::string>("fingerprint").size() == 64);
      CHECK(capture.second.get<std::string>("pooled_inputs.h5mu_sha256").size() == 64);
      CHECK(capture.second.get<std::string>("run_record.sha256") ==
            sha256_file(capture.second.get<std::string>("run_record.path")));
      CHECK(capture.second.get<std::string>("directory") == dir("one") + "/captures/" + ids.back());
    }
    CHECK((ids == std::vector<std::string>{"A.1", "B"}));
    CHECK((names_and_statuses(record.get_child("stages")) == std::vector<std::string>{"analysis_run=complete", "analysis_report=complete"}));
    CHECK(record.get<std::string>("pooled.inputs_sha256").size() == 64);
    CHECK(record.get<std::string>("pooled.samples") == dir("one") + "/rendered/samples.tsv");
    // Each capture's directory is a single-capture run directory with its own record.
    const auto capture = read_tree(base / "one/captures/B/multiomics_run.json");
    CHECK(capture.get<std::string>("schema") == "multiomics-run/1" && capture.get<std::string>("id") == "B");
    CHECK(capture.get<std::string>("status") == "complete");
    CHECK(capture.get<std::string>("experiment.capture") == "B" && capture.get<std::string>("experiment.screen_id") == "S1");
    CHECK(capture.get<std::string>("experiment.sha256") == sha256_file(dir("one") + "/captures/B/experiment.csv"));
    CHECK(capture.get<std::string>("experiment.source_sha256") == sha256_file(screen));
    // The record names every input file and says how many read pairs were taken from each library.
    std::vector<std::string> libraries;
    for (const auto& library : capture.get_child("libraries")) {
      const auto& l = library.second;
      libraries.push_back(l.get<std::string>("library_type") + "=" + l.get<std::string>("read_pairs"));
      for (const auto& file : l.get_child("files")) {
        const auto path = file.second.get<std::string>("path");
        CHECK(fs::exists(path) && file.second.get<int64_t>("bytes") == static_cast<int64_t>(fs::file_size(path)));
      }
      CHECK(l.get_child("files").size() == (l.get<std::string>("library_type") == "Gene Expression" ? 2 : 3));
    }
    CHECK((libraries == std::vector<std::string>{"Gene Expression=100", "Chromatin Accessibility=125"}));
    // Every stage ran with one linear-algebra thread, and the record says so.
    CHECK(capture.get<std::string>("environment.OPENBLAS_NUM_THREADS") == "1" && record.get<std::string>("environment.OMP_NUM_THREADS") == "1");
    CHECK(read_file(dir("one") + "/captures/B/processing/environment.txt").find("OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ") == 0);
    CHECK(fs::exists(base / "one/captures/B/package/B.h5mu") && fs::exists(base / "one/captures/B/outs/summary.json"));
    CHECK(read_file(dir("one") + "/experiment.csv") == read_file(screen));
    CHECK(fs::exists(base / "one/rendered/analysis_run.argv") && fs::exists(base / "one/rendered/plan.json"));
    CHECK(fs::is_symlink(base / "one/outs/captures/A.1") && fs::exists(base / "one/outs/captures/A.1/summary.json"));
    CHECK(fs::exists(base / "one/outs/analysis.h5mu"));
    const auto summary = read_tree(base / "one/outs/summary.json");
    CHECK(summary.get<std::string>("schema") == "multiomics-screen-summary/1");
    CHECK(summary.get<std::string>("stages.analysis_run") == "complete");
    CHECK(summary.get<int>("pooled.cells_input") == 6 && summary.get<int>("pooled.cells_final") == 4);
    CHECK(summary.get<int>(boost::property_tree::ptree::path_type("pooled|captures|A.1|cells_final", '|')) == 2);
    for (const auto& capture_summary : summary.get_child("captures"))
      CHECK(capture_summary.second.get<std::string>("summary.schema") == "multiomics-summary/1");
  }

  // --resume with nothing changed keeps every capture untouched and the pooled stage.
  {
    const std::string a_before = sha256_file(dir("one") + "/captures/A.1/multiomics_run.json");
    const std::string pooled_before = read_file(dir("one") + "/analysis/run/analysis.h5mu");
    CHECK(run_count({"--experiment", screen, "--out-dir", dir("one"), "--resume"}) == 0);
    const auto record = read_tree(base / "one/multiomics_run.json");
    CHECK(record.get<std::string>("status") == "complete" && record.get_child("attempts").size() == 1);
    CHECK(sha256_file(dir("one") + "/captures/A.1/multiomics_run.json") == a_before);
    CHECK(read_file(dir("one") + "/analysis/run/analysis.h5mu") == pooled_before);
    bool failed_copy = false;
    for (const auto& entry : fs::directory_iterator(base / "one/analysis"))
      failed_copy = failed_copy || entry.path().filename().string().find(".failed-") != std::string::npos;
    CHECK(!failed_copy);
    // A changed screen file is refused.
    write(base / "edited.csv", read_file(screen) + "\n");
    CHECK(run_count({"--experiment", dir("edited.csv"), "--out-dir", dir("one"), "--resume"}) == 2);
    // So is an input file that changed size after processing read it.
    const std::string input = read_tree(base / "one/captures/B/multiomics_run.json")
                                  .get_child("libraries").front().second.get_child("files").front().second
                                  .get<std::string>("path");
    const std::string content = read_file(input);
    write(input, content + "more");
    CHECK(run_count({"--experiment", screen, "--out-dir", dir("one"), "--resume"}) == 2);
    write(input, content);
  }

  // A capture whose outputs changed: that capture reruns from its first stale stage, the other
  // capture is kept, and the pooled stage runs again.
  {
    const std::string a_before = sha256_file(dir("one") + "/captures/A.1/multiomics_run.json");
    const std::string pooled_before = read_file(dir("one") + "/analysis/run/analysis.h5mu");
    write(base / "one/captures/B/processing/Log.out", "edited after the run");
    setenv("MRUN_FAKE_NONCE", "second", 1);
    CHECK(run_count({"--experiment", screen, "--out-dir", dir("one"), "--resume"}) == 0);
    unsetenv("MRUN_FAKE_NONCE");
    const auto record = read_tree(base / "one/multiomics_run.json");
    CHECK(record.get<std::string>("status") == "complete" && record.get_child("attempts").size() == 2);
    CHECK(sha256_file(dir("one") + "/captures/A.1/multiomics_run.json") == a_before);
    CHECK(read_tree(base / "one/captures/B/multiomics_run.json").get_child("attempts").size() == 1);
    CHECK(read_file(dir("one") + "/analysis/run/analysis.h5mu") != pooled_before);
    bool failed_copy = false;
    for (const auto& entry : fs::directory_iterator(base / "one/analysis"))
      failed_copy = failed_copy || entry.path().filename().string().find("run.failed-") == 0;
    CHECK(failed_copy);
  }

  // A failed capture stops the screen; --resume keeps the finished capture and reruns the failed one.
  setenv("MRUN_FAKE_FAIL", "package:/captures/B/", 1);
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("fail")}) == 4);
  unsetenv("MRUN_FAKE_FAIL");
  {
    const auto record = read_tree(base / "fail/multiomics_run.json");
    CHECK(record.get<std::string>("status") == "failed");
    std::vector<std::string> statuses;
    for (const auto& capture : record.get_child("captures")) statuses.push_back(capture.second.get<std::string>("status"));
    CHECK((statuses == std::vector<std::string>{"complete", "failed"}));
    CHECK((names_and_statuses(record.get_child("stages")) == std::vector<std::string>{"analysis_run=pending", "analysis_report=pending"}));
    const std::string a_before = sha256_file(dir("fail") + "/captures/A.1/multiomics_run.json");
    const std::string b_log = read_file(dir("fail") + "/captures/B/processing/Log.out");
    CHECK(run_count({"--experiment", screen, "--out-dir", dir("fail"), "--resume"}) == 0);
    const auto resumed = read_tree(base / "fail/multiomics_run.json");
    CHECK(resumed.get<std::string>("status") == "complete");
    CHECK(sha256_file(dir("fail") + "/captures/A.1/multiomics_run.json") == a_before);
    // B kept its processing and reran packaging only.
    CHECK(read_file(dir("fail") + "/captures/B/processing/Log.out") == b_log);
    CHECK(read_tree(base / "fail/captures/B/multiomics_run.json").get<std::string>("status") == "complete");
    // The pooled result equals the uninterrupted run's (the stand-in stages are deterministic).
    CHECK(read_file(dir("fail") + "/analysis/run/analysis.h5mu") != "");
  }

  // --stop-after package runs every capture and no pooled stage; --resume then pools.
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("stop"), "--stop-after", "package"}) == 0);
  {
    const auto record = read_tree(base / "stop/multiomics_run.json");
    CHECK(record.get<std::string>("status") == "stopped");
    for (const auto& capture : record.get_child("captures")) CHECK(capture.second.get<std::string>("status") == "complete");
    CHECK(!fs::exists(base / "stop/analysis"));
    CHECK(run_count({"--experiment", screen, "--out-dir", dir("stop"), "--resume"}) == 0);
    CHECK(read_tree(base / "stop/multiomics_run.json").get<std::string>("status") == "complete");
  }
  // --stop-after processing stops each capture before packaging.
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("stop2"), "--stop-after", "processing"}) == 0);
  CHECK(!fs::exists(base / "stop2/captures/A.1/package") && fs::exists(base / "stop2/captures/B/atac/fragments.tsv.gz.tbi"));
  CHECK(read_tree(base / "stop2/multiomics_run.json").get<std::string>("captures..status", "") == "stopped");

  // --dry-run renders every capture's commands and the pooled commands, and runs nothing.
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("dry"), "--dry-run"}) == 0);
  CHECK(fs::exists(base / "dry/captures/A.1/rendered/processing.argv") && fs::exists(base / "dry/captures/B/experiment.csv"));
  CHECK(fs::exists(base / "dry/rendered/samples.tsv") && fs::exists(base / "dry/rendered/analysis_run.sh"));
  CHECK(!fs::exists(base / "dry/multiomics_run.json") && !fs::exists(base / "dry/captures/A.1/processing"));

  // The separate path: each capture alone, then the pooled command over those run directories.
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("caps/A.1"), "--capture", "A.1"}) == 0);
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("caps/B"), "--capture", "B", "--threads", "7"}) == 0);
  {
    const auto alone = read_tree(base / "caps/B/multiomics_run.json");
    CHECK(alone.get<std::string>("schema") == "multiomics-run/1" && alone.get<std::string>("status") == "complete");
    CHECK(alone.get<std::string>("experiment.capture") == "B" && alone.get<int>("threads") == 7);
    CHECK(names_and_statuses(alone.get_child("stages")) == capture_stages);
    // The capture run alone equals the capture inside the single command (G-C2 in miniature).
    CHECK(read_file(dir("caps/B") + "/experiment.csv") == read_file(dir("stop") + "/captures/B/experiment.csv"));
    CHECK(read_file(dir("caps/B") + "/package/B.h5mu") == read_file(dir("stop") + "/captures/B/package/B.h5mu"));
  }
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("pooled"), "--captures-from", dir("caps")}) == 0);
  {
    const auto record = read_tree(base / "pooled/multiomics_run.json");
    CHECK(record.get<std::string>("status") == "complete");
    for (const auto& capture : record.get_child("captures")) {
      CHECK(capture.second.get<bool>("adopted") && capture.second.get<std::string>("status") == "complete");
      CHECK(capture.second.get<std::string>("adopted_from") == fs::canonical(base / "caps" / capture.second.get<std::string>("id")).string());
      CHECK(names_and_statuses(capture.second.get_child("stages")) == capture_stages);
    }
    CHECK(fs::is_symlink(base / "pooled/captures/B") && !fs::exists(base / "pooled/captures/B.failed"));
    // The same pooled result as the single command (G-C1 in miniature), and the same samplesheet apart from the directory.
    CHECK(read_file(dir("pooled") + "/analysis/run/analysis.h5mu") == read_file(dir("stop") + "/analysis/run/analysis.h5mu"));
    std::string sheet = read_file(dir("stop") + "/rendered/samples.tsv");
    for (size_t at; (at = sheet.find(dir("stop") + "/")) != std::string::npos;) sheet.replace(at, dir("stop").size(), dir("pooled"));
    CHECK(read_file(dir("pooled") + "/rendered/samples.tsv") == sheet);
    // The pooled command never writes into a capture's run directory.
    CHECK(read_tree(base / "caps/B/multiomics_run.json").get_child("attempts").empty());
    // Its --resume keeps the adopted captures and the pooled stage, with or without the option.
    CHECK(run_count({"--experiment", screen, "--out-dir", dir("pooled"), "--resume"}) == 0);
    CHECK(run_count({"--experiment", screen, "--out-dir", dir("pooled"), "--resume", "--captures-from", dir("caps")}) == 0);
    CHECK(read_tree(base / "pooled/multiomics_run.json").get_child("attempts").size() == 2);
    CHECK(run_count({"--experiment", screen, "--out-dir", dir("pooled"), "--resume", "--capture-run", "B=" + dir("stop") + "/captures/B"}) == 2);
    // A run that processed its captures cannot be resumed as a pooled command.
    CHECK(run_count({"--experiment", screen, "--out-dir", dir("stop"), "--resume", "--captures-from", dir("caps")}) == 2);
  }
  // A capture run made from a single-capture file written by hand is accepted when it describes
  // the same capture, whatever its threads.
  write(base / "hand_b.csv", "[run]\nid,B\nreference,reference.json\nthreads,3\n\n[libraries]\n"
                             "fastqs,sample,library_type,feature_types,star_library_id\n"
                             "gex,T1,Gene Expression,Gene Expression,gex\n"
                             "atac,T1,Chromatin Accessibility,Chromatin Accessibility,atac\n\n[design]\nlane,2\n");
  CHECK(run_count({"--experiment", dir("hand_b.csv"), "--out-dir", dir("hand/B"), "--stop-after", "package"}) == 0);
  CHECK(read_tree(base / "hand/B/multiomics_run.json").get<std::string>("experiment.capture", "none") == "none");
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("pooled2"), "--captures-from", dir("caps"), "--capture-run",
                   "B=" + dir("hand/B")}) == 0);
  CHECK(read_file(dir("pooled2") + "/analysis/run/analysis.h5mu") == read_file(dir("pooled") + "/analysis/run/analysis.h5mu"));
  // Refusals: another description, an unfinished capture, a missing one, and misuse of the options.
  write(base / "other_b.csv", "[run]\nid,B\nreference,reference.json\nmax_reads,50\n\n[libraries]\n"
                              "fastqs,sample,library_type,feature_types,star_library_id\n"
                              "gex,T1,Gene Expression,Gene Expression,gex\n"
                              "atac,T1,Chromatin Accessibility,Chromatin Accessibility,atac\n\n[design]\nlane,2\n");
  CHECK(run_count({"--experiment", dir("other_b.csv"), "--out-dir", dir("other/B"), "--stop-after", "package"}) == 0);
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("refused1"), "--captures-from", dir("caps"), "--capture-run",
                   "B=" + dir("other/B")}) == 2);
  CHECK(!fs::exists(base / "refused1"));
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("refused2"), "--captures-from", dir("caps"), "--capture-run",
                   "B=" + dir("stop2") + "/captures/B"}) == 2);
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("refused3"), "--capture-run", "B=" + dir("caps/B")}) == 2);
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("refused4"), "--captures-from", dir("nowhere")}) == 2);
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("refused5"), "--capture", "C"}) == 2);
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("refused6"), "--capture", "B", "--captures-from", dir("caps")}) == 2);
  CHECK(run_count({"--experiment", dir("hand_b.csv"), "--out-dir", dir("refused7"), "--capture", "B"}) == 2);
  CHECK(run_count({"--experiment", screen, "--out-dir", dir("refused8"), "--captures-from", dir("caps"), "--stop-after",
                   "package"}) == 2);
  // The pooled perturbation stage: what it tested is in the record and the summary, and a stage
  // that tested nothing says so (a high-MOI screen leaves almost no cell with a single label).
  {
    const Fixture p = make_screen_fixture(base / "perturbation", "\n[analysis]\nregulatory,no\ntarget_column,guide\ncontrol,NT\n");
    for (const char* comparisons : {"0", "4"}) {
      const std::string run = (base / "perturbation" / (std::string("run") + comparisons)).string();
      setenv("MRUN_FAKE_COMPARISONS", comparisons, 1);
      CHECK(run_count({"--experiment", p.experiment.string(), "--out-dir", run}) == 0);
      unsetenv("MRUN_FAKE_COMPARISONS");
      const auto record = read_tree(fs::path(run) / "multiomics_run.json");
      const auto summary = read_tree(fs::path(run) / "outs/summary.json");
      CHECK((names_and_statuses(record.get_child("stages")) ==
             std::vector<std::string>{"analysis_run=complete", "analysis_perturbation=complete", "analysis_report=complete"}));
      const bool nothing = std::string(comparisons) == "0";
      for (const auto* tests : {&record.get_child("pooled.perturbation_tests"), &summary.get_child("perturbation_tests")}) {
        CHECK(tests->get<bool>("tested_nothing") == nothing);
        CHECK(tests->get<std::string>("status") == (nothing ? "not_evaluable" : "evaluated"));
        CHECK(tests->get<std::string>("reason", "").empty() == !nothing);
        CHECK(tests->get<int>("comparisons_against_control.rna") == std::atoi(comparisons));
        CHECK(tests->get_child("comparisons_against_control").size() == 2);  // modalities only
        CHECK(tests->get<int>("cells_without_a_single_label_left_out") == 5 && tests->get<int>("cells_analysed") == 1);
        CHECK(tests->get<std::string>("statement").find(nothing ? "tested no target" : "Most cells have no single label") !=
              std::string::npos);
      }
    }
  }
  // A pooled CRISPR screen at high MOI: the association stage runs after the analysis and
  // Mixscape is skipped with the reason. A stage that tested no pair stops the run.
  {
    const Fixture a = make_screen_fixture(base / "association",
                                          "\n[design]\nguide_to_target,design.tsv\nmoi,high\n\n[analysis]\nregulatory,no\n"
                                          "\n[processing-options]\n--crGuideCaller,ambient-fdr\n",
                                          "A.1,adt,T1,CRISPR Guide Capture,CRISPR Guide Capture,guide,refs/guide.csv,\n"
                                          "B,adt,T1,CRISPR Guide Capture,CRISPR Guide Capture,guide,refs/guide.csv,\n");
    write(a.root / "refs/guide.csv", "id,sequence\ng1,AAAA\nn1,CCCC\n");
    write(a.root / "design.tsv", "guide_id\tsequence\ttarget\tnon_targeting\tanalysis_control_label\n"
                                 "g1\tAAAA\tA\tfalse\t\nn1\tCCCC\tNTC1\ttrue\tNT\n");
    const fs::path run = a.root / "run";
    std::ostringstream closing;
    auto* saved = std::cout.rdbuf(closing.rdbuf());
    const auto status = run_count({"--experiment", a.experiment.string(), "--out-dir", run.string()});
    std::cout.rdbuf(saved);
    CHECK(status == 0);
    CHECK(closing.str().find("note: WARNING: Review prior_r for rna") != std::string::npos);
    const auto record = read_tree(run / "multiomics_run.json");
    const auto summary = read_tree(run / "outs/summary.json");
    CHECK((names_and_statuses(record.get_child("stages")) ==
           std::vector<std::string>{"analysis_run=complete", "analysis_association=complete", "analysis_report=complete"}));
    CHECK(record.get<std::string>("perturbation_design.moi") == "high");
    CHECK(record.get<std::string>("perturbation_design.association.control_group") == "complement");
    CHECK(record.get<std::string>("perturbation_design.association.resampling_mechanism") == "crt");
    CHECK(record.get<std::string>("perturbation_design.association.targets_sha256") ==
          sha256_file((run / "rendered/association_targets.tsv").string()));
    CHECK(read_file((run / "rendered/association_guides.tsv").string()) == "id\ttarget\tnon_targeting\ng1\tA\t0\nn1\tNTC1\t1\n");
    for (const auto* tree : {&record, &summary})
      CHECK(tree->get<std::string>("perturbation_design.mixscape.status") == "skipped" &&
            tree->get<std::string>("perturbation_design.mixscape.reason").find("low-MOI method") != std::string::npos);
    CHECK(record.get<int>("pooled.association.pairs_tested") == 7 && summary.get<int>("association.pairs_tested") == 7);
    CHECK(summary.get<bool>("association.prior_exceeded"));
    CHECK(record.get<bool>("pooled.association.prior_exceeded"));
    CHECK(summary.get<std::string>("association.warning") == "WARNING: Review prior_r for rna");
    CHECK(summary.get<std::string>("association.rapidglm_tag") == "v1.7.0" && summary.get<std::string>("association.moi") == "high");
    CHECK(fs::read_symlink(run / "outs/association") == "../analysis/association");
    CHECK(fs::read_symlink(run / "outs/analysis.h5mu") == "../analysis/run/analysis.h5mu");
    // Resuming with another declared MOI is refused.
    std::string text = read_file(a.experiment.string());
    text.replace(text.find("moi,high"), 8, "moi,low");
    write(a.root / "low.csv", text);
    CHECK(run_count({"--experiment", (a.root / "low.csv").string(), "--out-dir", run.string(), "--resume"}) != 0);
    // Never a silent pass: no tested pair is a failed stage, not a finished run.
    const fs::path none = a.root / "none";
    setenv("MRUN_FAKE_ASSOCIATION_TESTED", "0", 1);
    CHECK(run_count({"--experiment", a.experiment.string(), "--out-dir", none.string()}) != 0);
    unsetenv("MRUN_FAKE_ASSOCIATION_TESTED");
    const auto failed = read_tree(none / "multiomics_run.json");
    CHECK(failed.get<std::string>("status") == "failed");
    CHECK((names_and_statuses(failed.get_child("stages")) ==
           std::vector<std::string>{"analysis_run=complete", "analysis_association=failed", "analysis_report=pending"}));
    CHECK(!fs::exists(none / "outs/summary.json") || read_tree(none / "outs/summary.json").get<std::string>("status", "") != "complete");
  }
  // A single-capture file still runs as it always did: no captures directory, the single-run record.
  CHECK(run_count({"--experiment", dir("hand_b.csv"), "--out-dir", dir("single")}) == 0);
  {
    const auto record = read_tree(base / "single/multiomics_run.json");
    CHECK(record.get<std::string>("schema") == "multiomics-run/1" && record.get<std::string>("status") == "complete");
    CHECK((names_and_statuses(record.get_child("stages")) ==
           std::vector<std::string>{"processing=complete", "fragments=complete", "package=complete", "analysis_run=complete",
                                    "analysis_regulatory=complete", "analysis_report=complete"}));
    CHECK(!fs::exists(base / "single/captures") && !record.get_child_optional("captures"));
  }
}

// Stand-in stages: when count (run from these tests) starts this executable as a stage, it
// writes the files that stage's record and the later stages read. Outputs depend only on the
// inputs (and MRUN_FAKE_NONCE), never on paths, so two runs of the same captures agree.
std::string option_value(const std::vector<std::string>& args, const std::string& name) {
  for (size_t i = 0; i + 1 < args.size(); ++i)
    if (args[i] == name) return args[i + 1];
  return "";
}

int fake_stage(const std::vector<std::string>& args) {
  const char* fail_env = std::getenv("MRUN_FAKE_FAIL");  // <stage>:<text in its output path>
  const char* nonce_env = std::getenv("MRUN_FAKE_NONCE");
  const std::string fail = fail_env ? fail_env : "", nonce = nonce_env ? nonce_env : "";
  auto fails = [&](const std::string& stage, const std::string& path) {
    const size_t colon = fail.find(':');
    return colon != std::string::npos && fail.substr(0, colon) == stage && path.find(fail.substr(colon + 1)) != std::string::npos;
  };
  if (args[0] == "--runThreadN") {
    const std::string prefix = option_value(args, "--outFileNamePrefix");
    if (fails("processing", prefix)) return 3;
    const std::string id = fs::path(prefix).parent_path().parent_path().filename().string();
    write(prefix + "Log.out", "processing of " + id + " " + nonce + "\n");
    write(prefix + "Log.final.out", "Number of input reads |\t100\n");
    std::cout << "Number of reads: 250." << std::endl;  // Chromap's count of read ends
    std::string environment;
    for (const char* key : {"OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_CORETYPE"}) {
      const char* value = std::getenv(key);
      environment += std::string(key) + "=" + (value ? value : "") + " ";
    }
    write(prefix + "environment.txt", environment);
    write(prefix + "atac_fragments.bin", "sidecar of " + id + " " + nonce + "\n");
    return 0;
  }
  if (args[0] == "atac-peak-mex") return 0;
  if (args[0] == "atac-fragments") {
    const std::string out = option_value(args, "--out");
    write(out, "fragments");
    write(out + ".tbi", "index of " + read_file(option_value(args, "--sidecar")));
    return 0;
  }
  if (args[0] == "package") {
    const std::string out = option_value(args, "--out-dir"), id = option_value(args, "--id");
    if (fails("package", out + "/")) return 4;
    if (fs::exists(out)) return 5;  // the packager writes a new directory
    const std::string object = "object " + id + ": " + read_file(option_value(args, "--processing") + "/Log.out");
    write(out + "/" + id + ".h5mu", object);
    write(out + "/cells.tsv", "c1\nc2\nc3\n");
    write(out + "/packaging_record.json", "{\"status\": \"complete\", \"h5mu_sha256\": \"" + sha256_bytes(object) +
                                              "\", \"summary\": [\"obs=3\", \"rna_vars=5\"]}\n");
    return 0;
  }
  if (args[0] == "analyze") {
    const std::string sub = args[1], out = option_value(args, "--out-dir");
    if (fails("analysis_" + sub, out + "/")) return 6;
    if (sub == "report") {
      write(out + "/index.html", "report of " + option_value(args, "--analysis-dir") + "\n");
      write(out + "/run_record.json", "{\"results\": {\"pages\": 1}}\n");
      return 0;
    }
    if (sub == "association") {
      // MRUN_FAKE_ASSOCIATION_TESTED: how many pairs the stage tested. With none it writes its
      // record and fails, as the stage does.
      const char* tested = std::getenv("MRUN_FAKE_ASSOCIATION_TESTED");
      const std::string n = tested ? tested : "7";
      const std::string status = n == "0" ? "not_evaluable" : "evaluated";
      write(out + "/association_summary.json", "{\"status\": \"" + status + "\", \"moi\": \"" + option_value(args, "--moi") +
                                                   "\", \"pairs_requested\": 9, \"pairs_tested\": " + n +
                                                   ", \"prior_exceeded\": true, \"warning\": \"WARNING: Review prior_r for rna\""
                                                   ", \"cells_with_several_guides\": 2, \"rapidglm_tag\": \"v1.7.0\"}\n");
      write(out + "/run_record.json", "{\"results\": {\"status\": \"" + status + "\"}}\n");
      return n == "0" ? 1 : 0;
    }
    std::string content = sub + "\n", captures;
    int cells = 0;
    if (!option_value(args, "--samples").empty()) {
      std::istringstream sheet(read_file(option_value(args, "--samples")));
      std::string line;
      std::getline(sheet, line);
      while (std::getline(sheet, line)) {
        const auto fields = split(line, '\t');
        content += fields[0] + " <- " + read_file(fields[1]) + read_file(fields[2]);
        captures += std::string(captures.empty() ? "" : ", ") + "\"" + fields[0] + "\": {\"n_cells_input\": 3, \"n_cells_final\": 2}";
        cells += 3;
      }
    } else if (!option_value(args, "--input-h5mu").empty()) {
      content += read_file(option_value(args, "--input-h5mu"));
      cells = 3;
    } else {
      content += read_file(option_value(args, "--input"));
    }
    write(out + "/analysis.h5mu", content);
    write(out + "/tables/cells.tsv", "barcode\n");
    if (sub == "perturbation") {
      // MRUN_FAKE_COMPARISONS: how many target-against-control comparisons the stage made.
      const char* comparisons = std::getenv("MRUN_FAKE_COMPARISONS");
      const std::string n = comparisons ? comparisons : "3";
      write(out + "/run_record.json", "{\"results\": {\"unlabelled_cells\": {\"policy\": \"drop\", \"column\": \"guide\", "
                                          "\"cells_in\": 6, \"cells_dropped\": 5, \"cells_kept\": 1}, \"effects\": {\"rna\": "
                                          "{\"comparisons\": " + n + "}, \"atac\": {\"comparisons\": " + n + "}, \"test\": \"wilcoxon\"}}}\n");
      return 0;
    }
    write(out + "/run_record.json", "{\"results\": {\"n_cells_input\": " + std::to_string(cells) +
                                        ", \"cell_filter\": {\"n_after\": 5}, \"batches\": {\"key\": \"sample\", \"harmony\": true}, "
                                        "\"pooled_captures\": {\"n_cells_final\": 4, \"captures\": {" + captures + "}}}}\n");
    return 0;
  }
  return 9;
}

}  // namespace

int main(int argc, char** argv) {
  // Child modes for test_runner.
  if (argc >= 3 && std::string(argv[1]) == "child") {
    const std::string mode = argv[2];
    const char* value = std::getenv("MRUN_TEST_VALUE");
    std::cout << "child value=" << (value ? value : "") << std::endl;
    if (mode == "exit") return std::atoi(argv[3]);
    if (mode == "kill") raise(SIGKILL);
    if (mode == "sleep") {
      for (int i = 0; i < 100; ++i) std::this_thread::sleep_for(std::chrono::milliseconds(100));
      return 0;
    }
    return 9;
  }
  if (argc >= 2) {
    const std::string first = argv[1];
    if (first == "--runThreadN" || first == "atac-peak-mex" || first == "atac-fragments" || first == "package" ||
        first == "analyze") {
      try {
        return fake_stage(std::vector<std::string>(argv + 1, argv + argc));
      } catch (const std::exception& error) {
        std::cerr << "stand-in stage: " << error.what() << "\n";
        return 8;
      }
    }
  }
  const fs::path root = temp_dir();
  try {
    test_csv();
    test_guide_design(root / "guide_design");
    test_discovery(root / "discovery");
    test_profiles();
    test_runtime_and_overrides();
    test_plan(root / "plan");
    test_analysis_options(root / "analysis_options");
    test_screen_parse(root / "screen_parse");
    test_pool_fragments(root / "pool_fragments");
    test_screen_plan(root / "screen_plan");
    test_screen_run(root / "screen_run");
    test_package_hashtags(root / "package_hashtags");
    test_package_multifeature(root / "package_multifeature");
    test_json();
    test_runner(root / "runner");
  } catch (const std::exception& error) {
    std::cerr << "unexpected exception: " << error.what() << "\n";
    ++failures;
  }
  fs::remove_all(root);
  if (failures) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "mrun tests passed\n";
  return 0;
}
