// Validation-only entry point for the SnapATAC2 steps after the ATAC chain: the doublet step
// (pp.scrublet, pp.filter_doublets), tl.marker_regions, tl.diff_test and tl.motif_enrichment. Runs
// the library's routines on exported inputs and writes each piece as raw little-endian arrays and
// text tables, so that every piece can be compared with SnapATAC2 on identical input
// (tests/python/test_snapatac2_steps.py, validation/snapatac2_compat).
//   msa_snapatac2_steps_probe mode=MODE out=DIR key=value ...
//   mode=pairs     n=CELLS seed=S [ratio=2]                      the simulated pairs
//   mode=scores    emb=FILE.f64 n=ROWS d=DIMS n_obs=CELLS [k=0] [rate=0.1] [threads=1]
//                  the neighbour counts and scores on a given embedding of the stacked matrix
//   mode=mixture   sim=FILE.f64 obs=FILE.f64 seed=S              the mixture fit and the probabilities
//   mode=scrublet  x=PREFIX n_cols=N [selected=FILE.i64] seed=S [threads=1]
//                  the whole step on a matrix (PREFIX_indptr.i64, PREFIX_indices.i32, PREFIX_data.f32);
//                  selected: the columns to keep first (indices, 64-bit)
//   mode=digamma   x=FILE.f64                                    the digamma function of each value
//   mode=markers   x=PREFIX n_cols=N peaks=FILE groups=FILE [pvalue=0.01]
//                  marker_regions: peaks = one name (chrom:start-end) per column, groups = one label per row
//   mode=difftest  x=PREFIX n_cols=N group1=FILE.i64 group2=FILE.i64 [features=FILE.i64] [names=FILE]
//                  [min_log_fc=0.25] [min_pct=0.05] [direction=both] [threads=1]
//   mode=motifs    meme=FILE seqs=FILE(region, sequence) regions=TSV(group, region) [threads=1]
//                  motif_enrichment on given sequences: thresholds, which sequences each motif is found in, tables
//   mode=suite_scan jaspar=FILE seqs=FILE [pvalue=] [threads=1]   the suite's existing scanner on the same sequences
//   mode=motif_convert jaspar=FILE meme=FILE     the count matrices of a JASPAR file as six-decimal probabilities
//                  (motif_from_counts) against the rows of a MEME file
//   mode=natural_order labels=FILE; mode=bh p=FILE.f64; mode=sum x=FILE.f64; mode=hypergeom cases=FILE(k M n N);
//   mode=logistic x=FILE.f64 p=COLUMNS y=FILE.f64    small pieces for the checks against the packages' values
#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "msa/common.hpp"
#include "msa/regulatory.hpp"
#include "msa/sklearn_logistic.hpp"
#include "msa/snapatac2_doublets.hpp"
#include "msa/snapatac2_markers.hpp"
#include "msa/snapatac2_motifs.hpp"
#include "msa/textio.hpp"
#include "msa/value.hpp"

namespace {
namespace fs = std::filesystem;

template <typename T>
void write_array(const fs::path& path, const std::vector<T>& v) {
  std::ofstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("cannot write " + path.string());
  f.write(reinterpret_cast<const char*>(v.data()), static_cast<std::streamsize>(v.size() * sizeof(T)));
}

template <typename T>
std::vector<T> read_array(const std::string& path) {
  std::ifstream f(path, std::ios::binary | std::ios::ate);
  if (!f) throw std::runtime_error("cannot open " + path);
  const std::streamsize bytes = f.tellg();
  f.seekg(0);
  std::vector<T> v(static_cast<size_t>(bytes) / sizeof(T));
  f.read(reinterpret_cast<char*>(v.data()), bytes);
  return v;
}

msa::CsrMatrix read_csr(const std::string& prefix, int64_t n_cols) {
  msa::CsrMatrix m;
  m.indptr = read_array<int64_t>(prefix + "_indptr.i64");
  m.indices = read_array<int32_t>(prefix + "_indices.i32");
  m.data = read_array<float>(prefix + "_data.f32");
  m.n_rows = static_cast<int64_t>(m.indptr.size()) - 1;
  m.n_cols = n_cols;
  if (m.indices.size() != m.data.size() || m.indptr.back() != static_cast<int64_t>(m.indices.size()))
    throw std::runtime_error("inconsistent matrix files: " + prefix);
  return m;
}

std::string get(const std::map<std::string, std::string>& a, const std::string& key, const std::string& fallback) {
  const auto it = a.find(key);
  return it == a.end() ? fallback : it->second;
}

std::string need(const std::map<std::string, std::string>& a, const std::string& key) {
  const auto it = a.find(key);
  if (it == a.end()) throw std::runtime_error("missing argument: " + key + "=");
  return it->second;
}

std::string g17(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

std::vector<std::string> read_lines(const std::string& path) {
  std::ifstream f(path);
  if (!f) throw std::runtime_error("cannot open " + path);
  std::vector<std::string> out;
  std::string line;
  while (std::getline(f, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    out.push_back(line);
  }
  while (!out.empty() && out.back().empty()) out.pop_back();
  return out;
}

msa::Value parameters(const msa::sklearn::MixtureParameters& p) {
  msa::Value v = msa::Value::dict();
  v["weight_a"] = p.weight_a;
  v["weight_b"] = p.weight_b;
  v["mean_precision"] = p.mean_precision;
  v["means"] = p.means;
  v["degrees_of_freedom"] = p.degrees_of_freedom;
  v["covariances"] = p.covariances;
  v["precisions_cholesky"] = p.precisions_cholesky;
  return v;
}

// One text line per start (the fields of validation/snapatac2_compat/export_doublet_steps.py) and
// the labels of every k-means start.
void write_mixture(const fs::path& out, const msa::snapatac2::DoubletProbability& d, msa::Value& record) {
  const msa::sklearn::BayesianMixture& m = d.mixture;
  std::vector<uint8_t> labels;
  std::ofstream f(out / "mixture_starts.tsv");
  f << "start\tkmeans_center_0\tkmeans_center_1\tkmeans_iterations\tkmeans_label_1\titerations\tconverged\tlower_bound\tmean_0\tmean_1\t"
       "covariance_0\tcovariance_1\tprecision_cholesky_0\tprecision_cholesky_1\tmean_precision_0\tmean_precision_1\t"
       "degrees_of_freedom_0\tdegrees_of_freedom_1\tweight_a_0\tweight_a_1\tweight_b_0\tweight_b_1\n";
  std::ofstream t(out / "mixture_lower_bounds.tsv");
  for (size_t s = 0; s < m.starts.size(); ++s) {
    const msa::sklearn::MixtureStart& st = m.starts[s];
    int64_t ones = 0;
    for (int32_t l : st.kmeans.labels) {
      labels.push_back(static_cast<uint8_t>(l));
      ones += l;
    }
    const msa::sklearn::MixtureParameters& p = st.parameters;
    f << s << '\t' << g17(st.kmeans.centers[0]) << '\t' << g17(st.kmeans.centers[1]) << '\t' << st.kmeans.n_iter << '\t' << ones
      << '\t' << st.n_iter << '\t' << int(st.converged) << '\t' << g17(st.lower_bound.back());
    for (const std::vector<double>* v : {&p.means, &p.covariances, &p.precisions_cholesky, &p.mean_precision, &p.degrees_of_freedom,
                                         &p.weight_a, &p.weight_b})
      f << '\t' << g17((*v)[0]) << '\t' << g17((*v)[1]);
    f << '\n';
    for (size_t i = 0; i < st.lower_bound.size(); ++i) t << (i ? "\t" : "") << g17(st.lower_bound[i]);
    t << '\n';
  }
  write_array(out / "kmeans_labels.u8", labels);
  write_array(out / "probability.f64", d.probability);
  {
    // the fit that is kept, at full precision (record.json rounds)
    std::ofstream k(out / "mixture_fit.tsv");
    const msa::sklearn::MixtureParameters& p = m.parameters;
    k << "mean_prior\t" << g17(m.mean_prior) << "\ncovariance_prior\t" << g17(m.covariance_prior) << "\nlower_bound\t" << g17(m.lower_bound) << '\n';
    const std::vector<std::pair<std::string, const std::vector<double>*>> rows = {
        {"means", &p.means}, {"covariances", &p.covariances}, {"precisions_cholesky", &p.precisions_cholesky},
        {"mean_precision", &p.mean_precision}, {"degrees_of_freedom", &p.degrees_of_freedom}, {"weight_a", &p.weight_a},
        {"weight_b", &p.weight_b}, {"weights", &m.weights}};
    for (const auto& row : rows) {
      k << row.first;
      for (double v : *row.second) k << '\t' << g17(v);
      k << '\n';
    }
  }
  msa::Value v = msa::Value::dict();
  v["mean_prior"] = m.mean_prior;
  v["covariance_prior"] = m.covariance_prior;
  v["weight_concentration_prior"] = m.weight_concentration_prior;
  v["kept_start"] = m.kept_start;
  v["iterations"] = m.n_iter;
  v["converged"] = m.converged;
  v["lower_bound"] = m.lower_bound;
  v["weights"] = m.weights;
  v["parameters"] = parameters(m.parameters);
  v["component_of_the_larger_mean"] = d.doublet_component;
  record["mixture"] = v;
}

void write_scores(const fs::path& out, const msa::snapatac2::DoubletScores& s, msa::Value& record) {
  std::vector<int64_t> counts(s.sim_neighbours.begin(), s.sim_neighbours.end());
  write_array(out / "sim_neighbours.i64", counts);
  write_array(out / "score_obs.f64", s.score_obs);
  write_array(out / "score_sim.f64", s.score_sim);
  msa::Value v = msa::Value::dict();
  v["n_neighbors"] = s.n_neighbors;
  v["k_adj"] = s.k_adj;
  v["rows_with_a_tie_at_the_last_place"] = s.ties_at_cut;
  v["of_these_between_a_cell_and_a_simulated_doublet"] = s.ties_between_kinds;
  record["scores"] = v;
}
}  // namespace

int main(int argc, char** argv) {
  try {
    std::map<std::string, std::string> a;
    for (int i = 1; i < argc; ++i) {
      const std::string s(argv[i]);
      const size_t eq = s.find('=');
      if (eq == std::string::npos) throw std::runtime_error("arguments are key=value: " + s);
      a[s.substr(0, eq)] = s.substr(eq + 1);
    }
    const std::string mode = get(a, "mode", "");
    const fs::path out(get(a, "out", ""));
    if (mode.empty() || out.empty()) throw std::runtime_error("mode= and out= are required");
    fs::create_directories(out);
    msa::set_log_level(std::stoi(get(a, "log", "0")));
    const int threads = std::stoi(get(a, "threads", "1"));
    msa::Value record = msa::Value::dict();
    record["mode"] = mode;
    record["threads"] = threads;
    namespace sa = msa::snapatac2;

    if (mode == "pairs") {
      const std::vector<int64_t> pairs = sa::simulate_pairs(std::stoll(need(a, "n")), std::stod(get(a, "ratio", "2")),
                                                            static_cast<uint32_t>(std::stoul(need(a, "seed"))));
      write_array(out / "pairs.i64", pairs);
      record["simulated"] = static_cast<int64_t>(pairs.size() / 2);
    } else if (mode == "scores") {
      msa::DenseMatrix e;
      e.rows = std::stoll(need(a, "n"));
      e.cols = std::stoll(need(a, "d"));
      e.values = read_array<double>(need(a, "emb"));
      if (static_cast<int64_t>(e.values.size()) != e.rows * e.cols) throw std::runtime_error("embedding: size does not match n x d");
      const int64_t n_obs = std::stoll(need(a, "n_obs"));
      int k = std::stoi(get(a, "k", "0"));
      if (k <= 0) k = static_cast<int>(std::nearbyint(0.5 * std::sqrt(static_cast<double>(n_obs))));
      write_scores(out, sa::doublet_scores(e, n_obs, k, std::stod(get(a, "rate", "0.1")), threads), record);
    } else if (mode == "mixture") {
      const std::vector<double> sim = read_array<double>(need(a, "sim"));
      const std::vector<double> obs = read_array<double>(need(a, "obs"));
      const sa::DoubletProbability d = sa::doublet_probability(sim, obs, static_cast<uint32_t>(std::stoul(need(a, "seed"))));
      write_mixture(out, d, record);
      const sa::DoubletFilter f = sa::filter_doublets(d.probability);
      write_array(out / "kept.u8", f.keep);
      record["removed"] = f.removed;
      record["doublet_rate"] = f.doublet_rate;
    } else if (mode == "scrublet") {
      msa::CsrMatrix x = read_csr(need(a, "x"), std::stoll(need(a, "n_cols")));
      if (a.count("selected")) x = msa::select_cols(x, read_array<int64_t>(a["selected"]));
      sa::ScrubletOptions o;
      o.random_state = static_cast<uint32_t>(std::stoul(need(a, "seed")));
      const sa::Scrublet s = sa::scrublet(x, o, threads);
      write_array(out / "pairs.i64", s.pairs);
      write_array(out / "merged_embedding.f64", s.spectral.embedding.values);
      write_array(out / "merged_eigenvalues.f64", s.spectral.eigenvalues);
      write_scores(out, s.scores, record);
      write_mixture(out, s.mixture, record);
      const sa::DoubletFilter f = sa::filter_doublets(s.probability());
      write_array(out / "kept.u8", f.keep);
      record["cells"] = s.n_obs;
      record["simulated"] = s.n_sim;
      record["components_kept"] = s.spectral.embedding.cols;
      record["spectral_converged"] = s.spectral.converged;
      record["spectral_operator_products"] = s.spectral.operator_products;
      record["removed"] = f.removed;
      record["kept"] = static_cast<int64_t>(f.keep.size()) - f.removed;
      record["doublet_rate"] = f.doublet_rate;
    } else if (mode == "digamma") {
      std::vector<double> v = read_array<double>(need(a, "x"));
      for (double& x : v) x = msa::sklearn::digamma(x);
      write_array(out / "digamma.f64", v);
    } else if (mode == "markers") {
      const msa::CsrMatrix x = read_csr(need(a, "x"), std::stoll(need(a, "n_cols")));
      const std::vector<std::string> peaks = read_lines(need(a, "peaks"));
      const std::vector<std::string> groups = read_lines(need(a, "groups"));
      sa::MarkerRegionsOptions o;
      o.pvalue = std::stod(get(a, "pvalue", "0.01"));
      const sa::MarkerRegions m = sa::marker_regions(x, groups, sa::region_lengths(peaks), o);
      {
        std::ofstream g(out / "groups.txt");
        for (const std::string& s : m.groups) g << s << '\n';
        std::ofstream t(out / "markers.tsv");
        t << "group\tpeak\n";
        for (size_t i = 0; i < m.groups.size(); ++i)
          for (int32_t j : m.markers[i]) t << m.groups[i] << '\t' << peaks[j] << '\n';
      }
      write_array(out / "rpkm.f64", m.rpkm.values);
      write_array(out / "z.f64", m.z.values);
      write_array(out / "sf.f64", m.sf.values);
      record["groups"] = static_cast<int64_t>(m.groups.size());
      record["rows"] = m.n_rows;
      record["features_without_z"] = m.features_without_z;
    } else if (mode == "natural_order") {
      const std::vector<std::string> order = sa::natural_order(read_lines(need(a, "labels")));
      std::ofstream g(out / "order.txt");
      for (const std::string& s : order) g << s << '\n';
    } else if (mode == "difftest") {
      const msa::CsrMatrix x = read_csr(need(a, "x"), std::stoll(need(a, "n_cols")));
      const std::vector<int64_t> g1 = read_array<int64_t>(need(a, "group1"));
      const std::vector<int64_t> g2 = read_array<int64_t>(need(a, "group2"));
      std::vector<int64_t> features;
      if (a.count("features")) features = read_array<int64_t>(a["features"]);
      std::vector<std::string> names;
      if (a.count("names")) names = read_lines(a["names"]);
      sa::DiffTestOptions o;
      o.min_log_fc = std::stod(get(a, "min_log_fc", "0.25"));
      o.min_pct = std::stod(get(a, "min_pct", "0.05"));
      const std::string direction = get(a, "direction", "both");
      o.direction = direction == "both" ? 0 : (direction == "positive" ? 1 : -1);
      const sa::DiffTest d = sa::diff_test(x, g1, g2, features, o, threads);
      std::ofstream t(out / "difftest.tsv");
      t << "feature\tfeature name\tlog2(fold_change)\tp-value\tadjusted p-value\tchi\tloglik_reduced\tloglik_full\t"
           "iterations_reduced\titerations_full\tstatus_reduced\tstatus_full\n";
      for (int64_t i : d.order_by_adjusted_p())
        t << d.feature[i] << '\t' << (names.empty() ? std::to_string(d.feature[i]) : names[d.feature[i]]) << '\t'
          << g17(d.log2_fold_change[i]) << '\t' << g17(d.p_value[i]) << '\t' << g17(d.adjusted_p_value[i]) << '\t' << g17(d.chi[i])
          << '\t' << g17(d.loglik_reduced[i]) << '\t' << g17(d.loglik_full[i]) << '\t' << d.iterations_reduced[i] << '\t'
          << d.iterations_full[i] << '\t' << int(d.status_reduced[i]) << '\t' << int(d.status_full[i]) << '\n';
      record["features_given"] = d.features_given;
      record["features_passing_min_pct"] = d.features_passing_min_pct;
      record["features_tested"] = static_cast<int64_t>(d.feature.size());
    } else if (mode == "motifs" || mode == "suite_scan") {
      // seqs: one line per distinct region, "region<TAB>sequence"
      std::vector<std::string> names, sequences;
      std::map<std::string, int64_t> at;
      for (const std::string& line : read_lines(need(a, "seqs"))) {
        const size_t tab = line.find('\t');
        if (tab == std::string::npos) throw std::runtime_error("seqs: region<TAB>sequence expected");
        at[line.substr(0, tab)] = static_cast<int64_t>(names.size());
        names.push_back(line.substr(0, tab));
        sequences.push_back(line.substr(tab + 1));
      }
      record["sequences"] = static_cast<int64_t>(sequences.size());
      if (mode == "suite_scan") {
        // the suite's existing scanner at its defaults on the same sequences, one bit per (motif, sequence)
        const std::vector<msa::Motif> motifs = msa::read_jaspar(need(a, "jaspar"));
        msa::MotifScanOptions so;
        so.threads = threads;
        if (a.count("pvalue")) so.pvalue = std::stod(a["pvalue"]);
        const msa::MotifMatches mm = msa::scan_motifs(sequences, motifs, so);
        const int64_t S = static_cast<int64_t>(sequences.size()), M = static_cast<int64_t>(motifs.size());
        if (mm.matrix.n_rows != S || mm.matrix.n_cols != M) throw std::runtime_error("suite_scan: unexpected shape of the match matrix");
        const size_t bytes = static_cast<size_t>((S + 7) / 8);
        std::vector<uint8_t> bits(static_cast<size_t>(M) * bytes, 0);
        for (int64_t s = 0; s < S; ++s)
          for (int64_t p = mm.matrix.indptr[s]; p < mm.matrix.indptr[s + 1]; ++p)
            if (mm.matrix.data[p] != 0.0f) bits[static_cast<size_t>(mm.matrix.indices[p]) * bytes + s / 8] |= static_cast<uint8_t>(0x80u >> (s % 8));
        write_array(out / "bound.u8", bits);
        std::ofstream ids(out / "motif_ids.txt");
        for (const msa::Motif& m : motifs) ids << m.id << ' ' << m.name << '\n';
        record["motifs"] = M;
        record["matches"] = mm.matrix.nnz();
      } else {
        const std::vector<sa::DnaMotif> motifs = sa::read_meme(need(a, "meme"));
        std::vector<std::pair<std::string, std::vector<int64_t>>> groups;
        {
          const std::vector<std::string> rows = read_lines(need(a, "regions"));
          std::map<std::string, size_t> where;
          for (size_t i = 1; i < rows.size(); ++i) {
            const size_t tab = rows[i].find('\t');
            const std::string g = rows[i].substr(0, tab), region = rows[i].substr(tab + 1);
            if (!where.count(g)) {
              where[g] = groups.size();
              groups.emplace_back(g, std::vector<int64_t>());
            }
            const auto it = at.find(region);
            if (it == at.end()) throw std::runtime_error("regions: no sequence for " + region);
            groups[where[g]].second.push_back(it->second);
          }
        }
        sa::MotifEnrichmentOptions o;
        o.threads = threads;
        const sa::MotifEnrichment e = sa::motif_enrichment(motifs, sequences, groups, o);
        write_array(out / "thresholds.f64", e.threshold);
        {
          std::vector<uint8_t> bits;
          for (const auto& b : e.bound_bits) bits.insert(bits.end(), b.begin(), b.end());
          write_array(out / "bound.u8", bits);
          std::ofstream ids(out / "motif_ids.txt");
          for (const sa::DnaMotif& m : motifs) ids << m.id << '\n';
        }
        for (const sa::MotifEnrichmentGroup& g : e.groups) {
          std::ofstream t(out / ("motif_enrichment_" + g.group + ".tsv"));
          t << "id\tlog2(fold change)\tp-value\tadjusted p-value\tn_fg\tN_fg\tn_bg\tN_bg\n";
          for (size_t m = 0; m < motifs.size(); ++m)
            t << motifs[m].id << '\t' << g17(g.log2_fold_change[m]) << '\t' << g17(g.p_value[m]) << '\t' << g17(g.adjusted_p_value[m])
              << '\t' << g.bound[m] << '\t' << g.n_regions << '\t' << e.bound_background[m] << '\t' << e.n_background << '\n';
        }
        record["motifs"] = static_cast<int64_t>(motifs.size());
        record["groups"] = static_cast<int64_t>(groups.size());
      }
    } else if (mode == "motif_convert") {
      // the count matrices of a JASPAR file through motif_from_counts against the probabilities of a MEME file
      const std::vector<msa::Motif> counts = msa::read_jaspar(need(a, "jaspar"));
      const std::vector<sa::DnaMotif> meme = sa::read_meme(need(a, "meme"));
      int64_t same = 0, same_width = 0, values = 0, values_equal = 0;
      for (size_t i = 0; i < counts.size() && i < meme.size(); ++i) {
        const sa::DnaMotif m = sa::motif_from_counts(counts[i].id, counts[i].counts);
        if (m.probability.size() != meme[i].probability.size()) continue;
        ++same_width;
        bool equal = meme[i].id.rfind(counts[i].id, 0) == 0;
        for (size_t p = 0; p < m.probability.size(); ++p)
          for (int k = 0; k < 4; ++k) {
            ++values;
            if (m.probability[p][k] == meme[i].probability[p][k])
              ++values_equal;
            else
              equal = false;
          }
        same += equal;
      }
      record["motifs_jaspar"] = static_cast<int64_t>(counts.size());
      record["motifs_meme"] = static_cast<int64_t>(meme.size());
      record["motifs_of_the_same_width"] = same_width;
      record["motifs_with_the_same_identifier_and_probabilities"] = same;
      record["probabilities"] = values;
      record["probabilities_equal"] = values_equal;
    } else if (mode == "bh") {
      write_array(out / "bh.f64", sa::p_adjust_bh(read_array<double>(need(a, "p"))));
    } else if (mode == "sum") {
      const std::vector<double> v = read_array<double>(need(a, "x"));
      write_array(out / "sum.f64", std::vector<double>{msa::sklearn::numpy_pairwise_sum(v.data(), static_cast<int64_t>(v.size()))});
    } else if (mode == "logistic") {
      // x: n x p row-major, y: n values of 0 or 1
      const std::vector<double> y = read_array<double>(need(a, "y"));
      const int p = std::stoi(need(a, "p"));
      const msa::sklearn::LogisticFit fit =
          msa::sklearn::logistic_regression(read_array<double>(need(a, "x")), static_cast<int64_t>(y.size()), p, y);
      std::ofstream t(out / "logistic.tsv");
      t << "intercept\t" << g17(fit.intercept) << "\niterations\t" << fit.n_iter << "\nstatus\t" << fit.status << "\nloglik\t"
        << g17(fit.log_likelihood) << "\nloss\t" << g17(fit.loss) << '\n';
      for (size_t k = 0; k < fit.coef.size(); ++k) t << "coef" << k << '\t' << g17(fit.coef[k]) << '\n';
    } else if (mode == "hypergeom") {
      // rows of "k M n N": the distribution function of each
      std::ofstream t(out / "hypergeom.tsv");
      for (const std::string& line : read_lines(need(a, "cases"))) {
        std::istringstream row(line);
        int64_t k, M, n, N;
        if (!(row >> k >> M >> n >> N)) continue;
        t << k << '\t' << M << '\t' << n << '\t' << N << '\t' << g17(sa::hypergeom_cdf(k, M, n, N)) << '\n';
      }
    } else {
      throw std::runtime_error("unknown mode: " + mode);
    }
    std::ofstream(out / "record.json") << record.to_json() << '\n';
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "snapatac2_steps_probe: " << e.what() << '\n';
    return 1;
  }
}
