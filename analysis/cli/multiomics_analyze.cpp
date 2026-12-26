// multiomics-analyze: command-line entry point of the Multiomics Suite analysis layer.
#include <cstring>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <map>
#include <iostream>

#include "msa/build_info.hpp"
#include "msa/cli_args.hpp"
#include "msa/common.hpp"
#include "msa/h5io.hpp"
#include "msa/normalize.hpp"
#include "msa/doublets_batch.hpp"
#include "msa/doublets_iterative.hpp"
#include "msa/association.hpp"
#include "msa/differential.hpp"
#include "msa/regulatory.hpp"
#include "msa/report.hpp"
#include "msa/perturbation.hpp"
#include "msa/textio.hpp"
#include "msa/reduce.hpp"
#include "msa/pipeline.hpp"
#include "msa/rds.hpp"
#include "msa/seurat_rds.hpp"
#include "msa/spec.hpp"

namespace {

void usage() {
  std::cerr << "multiomics-analyze " << msa::library_version() << "\n\n"
            << "Usage:\n"
            << "  multiomics-analyze run [options]      counts/fragments -> results (see --help-run)\n"
            << "  multiomics-analyze synth --out F.h5mu [--h5ad-dir DIR] [--cells N] [--seed S]\n"
            << "  multiomics-analyze inspect FILE.h5ad|FILE.h5mu   JSON summary of a file (read-back test)\n"
            << "  multiomics-analyze inspect FILE.rds [--assays A,B] [--tree [--show N]]\n"
            << "      JSON summary of a Seurat object saved with saveRDS(); --tree lists every value of any .rds file\n"
            << "  multiomics-analyze convert --input FILE.rds --out OUT.h5mu|OUT.h5ad [--assays A,B] [--modality-names A=m,B=n]\n"
            << "      [--modality M] [--counts-only]   a Seurat object as MuData, or one of its assays as AnnData\n"
            << "  multiomics-analyze normalize --input F.h5ad --layer counts --method M --out G.h5ad\n"
            << "      M = shifted-log | log-tfidf | tf-logidf | logtf-logidf | idf | clr   [--scale-factor 1e4]\n"
            << "  multiomics-analyze harmony --embedding E.tsv --batches B.tsv --out C.tsv [--seed S] [--threads N]\n"
            << "  multiomics-analyze op pearson --input counts.h5ad --genes G.txt --out R.h5ad [--theta 100]\n"
            << "  multiomics-analyze op spectral --input counts.h5ad --out E.tsv [--select top-n --value 500000] [--n-comps 30]\n"
            << "  multiomics-analyze op iterative-xgb --input counts.h5ad --out calls.tsv [--seed 0] [--doublet-runs 5] [--diagnostics-prefix PATH]\n"
            << "      single operations on identical inputs, for comparisons with reference tools\n"
            << "      E: cell<TAB>dim1..dimk (header line); B: cell<TAB>batch\n"
            << "  multiomics-analyze version\n";
  std::cerr << "  multiomics-analyze perturbation [options] (see --help-perturbation)\n";
  std::cerr << "  multiomics-analyze regulatory [options] (see --help-regulatory)\n";
  std::cerr << "  multiomics-analyze differential [options] (see --help-differential)\n";
  std::cerr << "  multiomics-analyze association [options] (see --help-association)\n";
  std::cerr << "  multiomics-analyze resolve-spec --spec FILE.json [--out REPORT.json]\n";
  std::cerr << "  multiomics-analyze report --analysis-dir DIR --out-dir DIR  (see --help-report)\n";
}

int cmd_synth(const msa::Args& args) {
  const std::string out = args.require("out");
  auto m = msa::make_synthetic_mudata(args.get_int("cells", 60), args.get_int("genes", 40),
                                      args.get_int("peaks", 30), static_cast<uint64_t>(args.get_int("seed", 0)));
  msa::write_h5mu(out, m);
  if (args.has("h5ad-dir")) {
    const std::string dir = args.get("h5ad-dir", "");
    msa::make_dirs(dir);
    for (const auto& kv : m.mods) msa::write_h5ad(msa::join_path(dir, kv.first + ".h5ad"), kv.second);
  }
  for (const auto& k : args.unused()) msa::log_warn("unused option --" + k);
  std::cout << out << "\n";
  return 0;
}

// Apply one normalization to a counts layer and write X (used for reference comparisons).
int cmd_normalize(const msa::Args& args) {
  msa::AnnData a = msa::read_h5ad(args.require("input"));
  const std::string layer = args.get("layer", "counts");
  const msa::CsrMatrix* c = msa::find_named(a.layers, layer);
  if (!c) {
    if (!a.has_x) msa::fail("no layer " + layer + " and no X");
    c = &a.X;
  }
  const msa::CsrMatrix counts = *c;
  const std::string m = args.require("method");
  const double sf = args.get_double("scale-factor", 1e4);
  msa::CsrMatrix x;
  if (m == "shifted-log") {
    x = msa::shifted_log(counts, sf);
  } else if (m == "clr") {
    x = msa::clr_per_cell(counts);
  } else {
    x = msa::tfidf(counts, msa::parse_tfidf(m), sf);
  }
  msa::AnnData out;
  out.obs.index = a.obs.index;
  out.var.index = a.var.index;
  out.has_x = true;
  out.X = std::move(x);
  out.uns["normalization"] = m;
  out.uns["scale_factor"] = sf;
  msa::write_h5ad(args.require("out"), out);
  return 0;
}

// Harmony on a supplied embedding (used for controlled batch-effect checks).
int cmd_harmony(const msa::Args& args) {
  msa::LineReader r(args.require("embedding"));
  std::string line;
  r.next(line);  // header
  std::vector<std::string> cells;
  std::vector<std::vector<double>> rows;
  while (r.next(line)) {
    auto f = msa::split(line, '\t');
    cells.push_back(f[0]);
    std::vector<double> v;
    for (size_t j = 1; j < f.size(); ++j) v.push_back(std::strtod(f[j].c_str(), nullptr));
    rows.push_back(std::move(v));
  }
  std::map<std::string, std::string> b;
  for (const auto& pr : msa::read_pairs(args.require("batches"))) b[pr.first] = pr.second;
  std::map<std::string, int32_t> ids;
  std::vector<int32_t> batch(cells.size());
  msa::DenseMatrix e(static_cast<int64_t>(cells.size()), static_cast<int64_t>(rows.at(0).size()));
  for (size_t i = 0; i < cells.size(); ++i) {
    auto it = b.find(cells[i]);
    if (it == b.end()) msa::fail("no batch for " + cells[i]);
    auto ins = ids.emplace(it->second, static_cast<int32_t>(ids.size()));
    batch[i] = ins.first->second;
    for (size_t j = 0; j < rows[i].size(); ++j) e.at(static_cast<int64_t>(i), static_cast<int64_t>(j)) = rows[i][j];
  }
  msa::set_num_threads(static_cast<int>(args.get_int("threads", 1)));
  msa::HarmonyOptions o;
  o.seed = static_cast<uint64_t>(args.get_int("seed", 0));
  o.threads = msa::num_threads();
  msa::Timer t;
  msa::HarmonyResult h = msa::harmony(e, batch, o);
  const double secs = t.seconds();
  std::ofstream out(args.require("out"));
  out << "cell";
  for (int64_t j = 0; j < e.cols; ++j) out << "\tH" << j + 1;
  out << "\n";
  for (size_t i = 0; i < cells.size(); ++i) {
    out << cells[i];
    for (int64_t j = 0; j < e.cols; ++j) out << '\t' << h.corrected.at(static_cast<int64_t>(i), j);
    out << "\n";
  }
  h.record["seconds"] = secs;
  std::cout << h.record.to_json(2) << "\n";
  return 0;
}

int cmd_op(int argc, char** argv) {
  if (argc < 3) msa::fail("op needs an operation");
  const std::string op = argv[2];
  msa::Args args(argc, argv, 3);
  msa::set_num_threads(static_cast<int>(args.get_int("threads", 8)));
  msa::AnnData a = msa::read_h5ad(args.require("input"));
  const msa::CsrMatrix& counts = a.counts();
  if (op == "iterative-xgb") {
    msa::IterativeDoubletOptions o;
    o.seed=static_cast<uint64_t>(args.get_int("seed",0));o.threads=msa::num_threads();
    o.n_features=args.get_int("n-features",1352);o.n_comps=args.get_int("n-comps",20);
    o.iterations=args.get_int("iterations",o.iterations);o.max_rounds=args.get_int("max-rounds",o.max_rounds);
    o.sim_ratio=args.get_double("sim-ratio",1);o.rate_uncertainty=args.get_double("rate-uncertainty",-1);
    o.expected_rate=args.get_double("doublet-rate",std::clamp(.008*counts.n_rows/1000.,.01,.3));
    o.fixed_threshold=args.get_double("threshold",-1);
    o.cross_fit_scores=args.get_bool("cross-fit-scores",true);
    o.bootstrap=args.get_bool("bootstrap",true);
    o.runs=static_cast<int>(args.get_int("doublet-runs",o.runs));
    const auto path=args.require("out"),prefix=args.get("diagnostics-prefix","");
    if (!args.unused().empty()) msa::fail("unused iterative-xgb option: --"+args.unused().front());
    // As in run: a cell with no counts is not scored (nan, False) and the others are scored without it.
    const auto rows=msa::iterative_doublet_rows(counts);
    const int64_t nscored=rows.size(),empty=counts.n_rows-nscored;
    if(empty&&nscored<100)msa::fail("iterative-xgb requires at least 100 cells with counts per capture");
    if(empty)msa::log_warn("doublets: "+std::to_string(empty)+" cell(s) with no RNA counts are not scored");
    msa::CsrMatrix with_counts;if(empty)with_counts=msa::select_rows(counts,rows);
    msa::Timer timer;auto r=msa::iterative_doublets(empty?with_counts:counts,o);r.record["seconds"]=timer.seconds();
    r.record["n_unscored_zero_count_cells"]=empty;
    std::ofstream out(path);if(!out)msa::fail("cannot write "+path);
    out<<"cell\tdoublet_score\tpredicted_doublet\n"<<std::setprecision(17);
    for(int64_t i=0,j=0;i<counts.n_rows;++i) {
      if(j<nscored&&rows[j]==i){out<<a.obs.index[i]<<'\t'<<r.score[j]<<'\t'<<(r.predicted[j]?"True":"False")<<'\n';++j;}
      else out<<a.obs.index[i]<<"\tnan\tFalse\n";
    }
    if(!prefix.empty()) {
      std::ofstream features(prefix+".features.tsv"),simulated(prefix+".simulated.tsv");
      if(!features||!simulated)msa::fail("cannot write doublet diagnostics");
      features<<"cell";for(const auto& name:r.predictor_names)features<<'\t'<<name;features<<'\n'<<std::setprecision(17);
      for(int64_t i=0;i<r.predictors.rows;++i){features<<(i<nscored?a.obs.index[rows[i]]:"artificial_"+std::to_string(i-nscored));
        for(int64_t j=0;j<r.predictors.cols;++j)features<<'\t'<<r.predictors.at(i,j);features<<'\n';}
      simulated<<"id\tparent_a\tparent_b\tpoisson_resampled\tscore\n"<<std::setprecision(17);
      for(size_t s=0;s<r.score_sim.size();++s)simulated<<s<<'\t'<<a.obs.index[rows[r.parent_a[s]]]<<'\t'<<a.obs.index[rows[r.parent_b[s]]]
        <<'\t'<<r.poisson_resampled[s]<<'\t'<<r.score_sim[s]<<'\n';
    }
    std::cout<<r.record.to_json(2)<<'\n';return 0;
  }
  if (op == "pearson") {
    std::map<std::string, int64_t> pos;
    for (size_t j = 0; j < a.var.index.size(); ++j) pos[a.var.index[j]] = static_cast<int64_t>(j);
    std::vector<int64_t> genes;
    for (const auto& g : msa::read_barcode_list(args.require("genes"))) {
      auto it = pos.find(g);
      if (it == pos.end()) msa::fail("gene not found: " + g);
      genes.push_back(it->second);
    }
    msa::DenseMatrix r = msa::pearson_residuals(counts, genes, args.get_double("theta", 100.0), -1.0);
    msa::AnnData out;
    out.obs.index = a.obs.index;
    for (auto j : genes) out.var.index.push_back(a.var.index[j]);
    out.obsm.emplace_back("X_pearson", r);
    msa::write_h5ad(args.require("out"), out);
    return 0;
  }
  if (op == "spectral") {
    auto feats = msa::select_atac_features(counts, msa::parse_atac_select(args.get("select", "top-n")),
                                           args.get_double("value", 500000));
    msa::SpectralOptions so;
    so.n_comps = static_cast<int>(args.get_int("n-comps", 30));
    so.seed = static_cast<uint64_t>(args.get_int("seed", 0));
    so.threads = msa::num_threads();
    msa::Timer t;
    msa::Embedding e = msa::spectral(msa::select_cols(counts, feats), so);
    std::ofstream out(args.require("out"));
    out << "cell";
    for (int64_t j = 0; j < e.cells.cols; ++j) out << "\tS" << j + 1;
    out << "\n";
    for (int64_t i = 0; i < e.cells.rows; ++i) {
      out << a.obs.index[i];
      for (int64_t j = 0; j < e.cells.cols; ++j) out << '\t' << e.cells.at(i, j);
      out << "\n";
    }
    std::cerr << "spectral: " << feats.size() << " features, " << t.seconds() << " s\n";
    std::cout << e.record.to_json(2) << "\n";
    return 0;
  }
  if (op == "scrublet") {
    // Scrublet on the given counts (rows = cells): --modality rna|atac, --embedding, --n-comps,
    // --threshold; ATAC features selected with --select/--value.
    msa::ScrubletOptions o;
    o.seed = static_cast<uint64_t>(args.get_int("seed", 0));
    o.threads = msa::num_threads();
    o.threshold = args.get("threshold", "auto");
    o.atac_embedding = args.get("embedding", "spectral");
    const bool atac_mod = args.get("modality", "atac") == "atac";
    o.n_comps = static_cast<int>(args.get_int("n-comps", atac_mod ? 15 : 30));
    {
      const std::string dr = args.get("doublet-rate", "auto");
      o.expected_doublet_rate = dr == "auto" ? std::min(0.3, std::max(0.01, 0.008 * counts.n_rows / 1000.0))
                                             : std::strtod(dr.c_str(), nullptr);
    }
    const bool atac = args.get("modality", "atac") == "atac";
    msa::Timer t;
    msa::ScrubletResult r;
    if (atac) {
      auto feats = msa::select_atac_features(counts, msa::parse_atac_select(args.get("select", "all")),
                                             args.get_double("value", 0));
      r = msa::scrublet_atac(msa::select_cols(counts, feats), o);
      r.record["n_features_used"] = static_cast<int64_t>(feats.size());
    } else {
      r = msa::scrublet_rna(counts, o);
    }
    r.record["seconds"] = t.seconds();
    std::ofstream out(args.require("out"));
    out << "cell\tdoublet_score\tdoublet_probability\tpredicted_doublet\n";
    out << std::setprecision(17);
    for (int64_t i = 0; i < counts.n_rows; ++i)
      out << a.obs.index[i] << '\t' << r.score[i] << '\t' << r.probability[i] << '\t' << (r.predicted[i] ? "True" : "False") << "\n";
    std::cout << r.record.to_json(2) << "\n";
    return 0;
  }
  msa::fail("unknown op: " + op);
}

msa::Value summarize_anndata(const msa::AnnData& a) {
  msa::Value v = msa::Value::dict();
  v["n_obs"] = a.n_obs();
  v["n_vars"] = a.n_vars();
  if (a.has_x) {
    v["X_nnz"] = a.X.nnz();
    double s = 0;
    for (float x : a.X.data) s += x;
    v["X_sum"] = s;
  }
  std::vector<std::string> cols, types;
  for (const auto& c : a.obs.columns) {
    cols.push_back(c.name);
    types.push_back(std::to_string(static_cast<int>(c.type)));
  }
  v["obs_columns"] = cols;
  v["obs_column_types"] = types;
  std::vector<std::string> layers, obsm, obsp;
  for (const auto& kv : a.layers) layers.push_back(kv.first);
  for (const auto& kv : a.obsm) obsm.push_back(kv.first);
  for (const auto& kv : a.obsp) obsp.push_back(kv.first);
  v["layers"] = layers;
  v["obsm"] = obsm;
  v["obsp"] = obsp;
  if (!a.obs.index.empty()) v["first_obs"] = a.obs.index.front();
  if (!a.var.index.empty()) v["first_var"] = a.var.index.front();
  for (const auto& c : a.obs.columns) {
    if (c.type == msa::Column::Type::Categorical) v["categories"][c.name] = c.categories;
  }
  v["uns"] = a.uns;
  return v;
}

// Options that name the assays of a Seurat object and the modalities they become.
msa::SeuratRdsOptions seurat_options(const msa::Args& args) {
  msa::SeuratRdsOptions o;
  o.assays = args.get_list("assays");
  for (const std::string& pair : args.get_list("modality-names")) {
    const size_t eq = pair.find('=');
    if (eq == std::string::npos || eq == 0 || eq + 1 == pair.size()) msa::fail("--modality-names takes ASSAY=modality pairs, got '" + pair + "'");
    o.modality_names.emplace_back(pair.substr(0, eq), pair.substr(eq + 1));
  }
  o.counts_only = args.get_bool("counts-only", false);
  return o;
}

msa::Value summarize_mudata(const msa::MuData& m) {
  msa::Value out = msa::Value::dict();
  out["n_obs"] = static_cast<int64_t>(m.obs.rows());
  std::vector<std::string> mods;
  for (const auto& kv : m.mods) {
    mods.push_back(kv.first);
    out["mod"][kv.first] = summarize_anndata(kv.second);
  }
  out["mod_order"] = mods;
  std::vector<std::string> obsm;
  for (const auto& kv : m.obsm) obsm.push_back(kv.first);
  out["obsm"] = obsm;
  return out;
}

// A Seurat object (.rds) written as MuData (.h5mu), or one of its assays as AnnData (.h5ad).
int cmd_convert(const msa::Args& args) {
  const std::string input = args.require("input"), out = args.require("out");
  if (!msa::ends_with(input, ".rds") && !msa::ends_with(input, ".RDS")) msa::fail("convert reads a Seurat object saved with saveRDS() (.rds)");
  msa::MuData m = msa::read_seurat_rds(input, seurat_options(args));
  msa::Value report = msa::Value::dict();
  if (msa::ends_with(out, ".h5mu")) {
    msa::write_h5mu(out, m);
  } else if (msa::ends_with(out, ".h5ad")) {
    std::string modality = args.get("modality", "");
    if (modality.empty()) {
      if (m.mods.size() != 1) msa::fail("the object has more than one assay: name the modality to write with --modality, or write a .h5mu");
      modality = m.mods[0].first;
    }
    msa::write_h5ad(out, msa::seurat_modality_alone(m, modality));
    report["modality"] = modality;
  } else {
    msa::fail("--out must end in .h5mu or .h5ad");
  }
  for (const auto& k : args.unused()) msa::log_warn("unused option --" + k);
  report["out"] = out;
  report["seurat_rds"] = m.uns["seurat_rds"];
  std::cout << report.to_json(2) << "\n";
  return 0;
}

int cmd_inspect(int argc, char** argv) {
  if (argc < 3) msa::fail("inspect needs a file");
  const std::string path = argv[2];
  msa::Value out = msa::Value::dict();
  if (msa::ends_with(path, ".rds") || msa::ends_with(path, ".RDS")) {
    const msa::Args args(argc, argv, 3);
    if (args.has("tree")) {
      msa::RPtr root = msa::read_rds(path);
      std::cout << msa::rds_dump(*root, static_cast<int>(args.get_int("show", 8)));
      return 0;
    }
    msa::MuData m = msa::read_seurat_rds(path, seurat_options(args));
    out = summarize_mudata(m);
    std::vector<std::string> cols;
    for (const auto& c : m.obs.columns) cols.push_back(c.name);
    out["obs_columns"] = cols;
    out["seurat_rds"] = m.uns["seurat_rds"];
    for (const auto& k : args.unused()) msa::log_warn("unused option --" + k);
  } else if (msa::ends_with(path, ".h5mu")) {
    msa::MuData m = msa::read_h5mu(path);
    out["n_obs"] = static_cast<int64_t>(m.obs.rows());
    std::vector<std::string> mods;
    for (const auto& kv : m.mods) {
      mods.push_back(kv.first);
      out["mod"][kv.first] = summarize_anndata(kv.second);
    }
    out["mod_order"] = mods;
    std::vector<std::string> obsm;
    for (const auto& kv : m.obsm) obsm.push_back(kv.first);
    out["obsm"] = obsm;
  } else {
    out = summarize_anndata(msa::read_h5ad(path));
  }
  std::cout << out.to_json(2) << "\n";
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    usage();
    return 2;
  }
  const std::string cmd = argv[1];
  try {
    if (cmd == "version" || cmd == "--version") {
      std::cout << msa::build_info().to_json(2) << "\n";
      return 0;
    }
    if (cmd == "--help" || cmd == "-h" || cmd == "help") {
      usage();
      return 0;
    }
    if (cmd == "--help-run") {
      std::cout << msa::run_usage();
      return 0;
    }
    if (cmd == "inspect") return cmd_inspect(argc, argv);
    if (cmd == "op") return cmd_op(argc, argv);
    msa::Args args(argc, argv, 2);
    if (cmd == "synth") return cmd_synth(args);
    if (cmd == "convert") return cmd_convert(args);
    if (cmd == "normalize") return cmd_normalize(args);
    if (cmd == "harmony") return cmd_harmony(args);
    if (cmd == "--help-spec") { std::cout << msa::spec_usage(); return 0; }
    if (cmd == "resolve-spec") return msa::inspect_spec(args);
    if (cmd == "run") return args.has("spec") ? msa::run_spec(args) : msa::run_pipeline(args);
    if (cmd == "--help-differential") { std::cout << msa::differential_usage(); return 0; }
    if (cmd == "differential") return msa::run_differential(args);
    if (cmd == "--help-association") { std::cout << msa::association_usage(); return 0; }
    if (cmd == "association") return msa::run_association(args);
    if (cmd == "--help-regulatory") { std::cout << msa::regulatory_usage(); return 0; }
    if (cmd == "regulatory") return msa::run_regulatory(args);
    if (cmd == "--help-perturbation") { std::cout << msa::perturbation_usage(); return 0; }
    if (cmd == "perturbation") return msa::run_perturbation(args);
    if (cmd == "--help-report") { std::cout << msa::report_usage(); return 0; }
    if (cmd == "report") return msa::run_report(args);
    usage();
    return 2;
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << "\n";
    return 1;
  }
}
