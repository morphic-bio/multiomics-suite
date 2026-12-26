// Validation-only entry point for the SnapATAC2-style ATAC chain: runs the library's routines on
// a fragment file or on exported matrices and writes each step's output as text tables and raw
// little-endian arrays, so that every step can be compared with SnapATAC2 on identical input
// (tests/python/test_snapatac2_compat.py, validation/snapatac2_compat).
//   msa_snapatac2_compat_probe mode=MODE out=DIR key=value ...
//   mode=rng      [seed=2023] [n=256] [length=3000] [amount=2000]   Rust's StdRng and its index sample
//   mode=chain    fragments=FILE cells=FILE chrom_sizes=FILE gtf=FILE [steps=qc,tiles,spectral,knn,genes,peaks]
//                 [common=FILE] [kept=FILE] [groups=TSV] [sorted_by_barcode=no] [threads=1] [write_matrix=no]
//                 [joint_first=PREFIX joint_first_cols=N] [peak_min_fold=1]
//                 the chain from the fragment file. cells: the input cells (the whitelist). common: the cells
//                 of the tile matrix select_features reads (default: the cells filter_cells keeps). kept: the
//                 cells of the embedding, the gene matrix and the peaks (default: common). groups: barcode and
//                 group of each cell for the peak calls. joint_first: a matrix of the kept cells (the other
//                 modality) for multi_spectral with the selected tiles as the second matrix.
//   mode=select   x=PREFIX n_cols=N                    select_features on a matrix (PREFIX_indptr.i64,
//                                                      PREFIX_indices.i32, PREFIX_data.f32)
//   mode=spectral x=PREFIX n_cols=N [n_vars=N] [comps=30] [ncv=0] [threads=1]
//   mode=multi    x1=PREFIX n_cols1=N x2=PREFIX n_cols2=N [comps=30] [threads=1]
//   mode=knn      emb=FILE.f64 n=CELLS d=DIMS [k=50] [threads=1]
//   mode=merge    peaks=DIR groups=NAME,NAME,... chrom_sizes=FILE [half_width=250]
//                 merge_peaks on calls read from DIR/group_NAME.tsv (the columns of SnapATAC2's tables)
#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "msa/atac.hpp"
#include "msa/common.hpp"
#include "msa/fragments.hpp"
#include "msa/genome.hpp"
#include "msa/peaks.hpp"
#include "msa/snapatac2_atac.hpp"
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

void write_csr(const fs::path& dir, const std::string& name, const msa::CsrMatrix& m) {
  write_array(dir / (name + "_indptr.i64"), m.indptr);
  write_array(dir / (name + "_indices.i32"), m.indices);
  write_array(dir / (name + "_data.f32"), m.data);
}

std::string get(const std::map<std::string, std::string>& a, const std::string& key, const std::string& fallback) {
  const auto it = a.find(key);
  return it == a.end() ? fallback : it->second;
}

std::string g17(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

void write_spectral(const fs::path& out, const std::string& name, const msa::snapatac2::Spectral& s, msa::Value& record) {
  write_array(out / (name + "_eigenvalues.f64"), s.eigenvalues);
  write_array(out / (name + "_embedding.f64"), s.embedding.values);
  write_array(out / (name + "_all_eigenvalues.f64"), s.all_eigenvalues);
  write_array(out / (name + "_all_vectors.f64"), s.all_vectors.values);
  write_array(out / (name + "_residual.f64"), s.residual);
  msa::Value v = msa::Value::dict();
  v["cells"] = s.embedding.rows;
  v["components_kept"] = s.embedding.cols;
  v["components_computed"] = static_cast<int64_t>(s.all_eigenvalues.size());
  v["restarts"] = s.restarts;
  v["operator_products"] = s.operator_products;
  v["converged"] = s.converged;
  double worst = 0.0;
  for (double x : s.residual) worst = std::max(worst, x);
  v["largest_residual"] = worst;
  record[name] = v;
}

void write_knn(const fs::path& out, const std::string& name, const msa::snapatac2::Knn& k, msa::Value& record) {
  write_array(out / (name + "_indptr.i64"), k.indptr);
  write_array(out / (name + "_indices.i32"), k.indices);
  write_array(out / (name + "_dist.f64"), k.dist);
  const msa::snapatac2::LeidenGraph g = msa::snapatac2::leiden_graph(k);
  write_array(out / (name + "_edge_source.i32"), g.source);
  write_array(out / (name + "_edge_target.i32"), g.target);
  msa::Value v = msa::Value::dict();
  v["cells"] = k.n;
  v["k"] = k.k;
  v["cells_with_a_tie_at_the_last_place"] = k.ties_at_cut;
  v["edges"] = static_cast<int64_t>(g.source.size());
  record[name] = v;
}

void write_group_table(const fs::path& path, const msa::GroupPeaks& g, const msa::ChromSizes& chroms) {
  std::ofstream f(path);
  // SnapATAC2's score column is the caller's score cut at 1,000
  f << "chrom\tstart\tend\tscore\tsignal_value\tp_value\tq_value\tpeak\n";
  for (const msa::NarrowPeak& p : g.peaks)
    f << chroms.names[p.chrom] << '\t' << p.start << '\t' << p.end << '\t' << std::min(p.score, 1000) << '\t' << g17(p.fold) << '\t'
      << g17(p.neglog10p) << '\t' << g17(p.neglog10q) << '\t' << (p.summit - p.start) << '\n';
}

void write_merged(const fs::path& path, const msa::snapatac2::MergedPeaks& m, const std::vector<std::string>& groups) {
  std::ofstream f(path);
  f << "Peaks";
  for (const std::string& g : groups) f << '\t' << g;
  f << '\n';
  for (size_t i = 0; i < m.peaks.size(); ++i) {
    f << m.peaks[i].name;
    for (size_t g = 0; g < groups.size(); ++g) f << '\t' << (m.in_group[g][i] ? "True" : "False");
    f << '\n';
  }
}

std::vector<int64_t> positions(const std::vector<std::string>& all, const std::vector<std::string>& subset) {
  std::unordered_map<std::string, int64_t> at;
  for (size_t i = 0; i < all.size(); ++i) at[all[i]] = static_cast<int64_t>(i);
  std::vector<int64_t> out;
  for (const std::string& s : subset) {
    const auto it = at.find(s);
    if (it == at.end()) throw std::runtime_error("cell not among the input cells: " + s);
    out.push_back(it->second);
  }
  return out;
}

bool has_step(const std::string& steps, const std::string& step) {
  return ("," + steps + ",").find("," + step + ",") != std::string::npos;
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

    if (mode == "rng") {
      const uint64_t seed = std::stoull(get(a, "seed", "2023"));
      const int64_t n = std::stoll(get(a, "n", "256"));
      {
        sa::RustStdRng rng(seed);
        std::vector<uint32_t> v(n);
        for (auto& x : v) x = rng.next_u32();
        write_array(out / "next_u32.u32", v);
      }
      {
        sa::RustStdRng rng(seed);
        write_array(out / "index_sample.i64",
                    sa::rust_index_sample(rng, std::stoll(get(a, "length", "3000")), std::stoll(get(a, "amount", "2000"))));
      }
    } else if (mode == "chain") {
      const std::string steps = get(a, "steps", "qc,tiles,spectral,knn,genes,peaks");
      const std::vector<std::string> cells = msa::read_barcode_list(get(a, "cells", ""));
      const msa::ChromSizes chroms = sa::byte_ordered(msa::read_chrom_sizes(get(a, "chrom_sizes", "")));
      msa::FragmentInputOptions fo;
      fo.path = get(a, "fragments", "");
      fo.threads = threads;
      std::vector<int64_t> file_records;
      if (get(a, "sorted_by_barcode", "no") != "yes") {
        const msa::FragmentLengthCounts counts = msa::count_fragment_lengths(fo, cells, 0);
        file_records = counts.records;
        record["fragment_file_records"] = static_cast<int64_t>(counts.records_read);
      }
      const msa::FragmentStore store = msa::load_fragments(fo, cells, chroms);
      record["store"] = store.summary();
      record["sequences"] = static_cast<int64_t>(chroms.size());
      const std::vector<sa::Transcript> transcripts = sa::read_transcripts(get(a, "gtf", ""));
      record["transcripts"] = static_cast<int64_t>(transcripts.size());

      const sa::Qc qc = sa::qc(store, cells, file_records, transcripts, sa::QcOptions(), threads);
      {
        std::ofstream f(out / "qc.tsv");
        f << "barcode\tfile_records\tn_fragment\tn_mito\tn_total\tfrac_dup\tfrac_mito\ttsse\timported\tpass\n";
        for (size_t i = 0; i < cells.size(); ++i)
          f << cells[i] << '\t' << (file_records.empty() ? -1 : file_records[i]) << '\t' << qc.n_fragment[i] << '\t'
            << qc.n_mito[i] << '\t' << qc.n_total[i] << '\t' << g17(qc.frac_dup[i]) << '\t' << g17(qc.frac_mito[i])
            << '\t' << g17(qc.tsse[i]) << '\t' << int(qc.imported[i]) << '\t' << int(qc.pass[i]) << '\n';
        std::ofstream o(out / "import_order.txt");
        for (int64_t i : qc.order) o << cells[i] << '\n';
        std::ofstream p(out / "tss_profile.tsv");
        for (int64_t v : qc.tss_profile) p << v << '\n';
        std::ofstream s(out / "fragment_size_distribution.tsv");
        for (int64_t v : qc.frag_size_distr) s << v << '\n';
        std::ofstream l(out / "qc_library.tsv");
        l << "library_tsse\t" << g17(qc.library_tsse) << "\nfrac_overlap_TSS\t" << g17(qc.frac_overlap_tss) << '\n';
        msa::Value v = msa::Value::dict();
        v["library_tsse"] = qc.library_tsse;
        v["frac_overlap_TSS"] = qc.frac_overlap_tss;
        v["tss"] = static_cast<int64_t>(qc.n_tss);
        int64_t imported = 0, pass = 0;
        for (size_t i = 0; i < cells.size(); ++i) {
          imported += qc.imported[i];
          pass += qc.pass[i];
        }
        v["cells_imported"] = imported;
        v["cells_passing_filter_cells"] = pass;
        record["qc"] = v;
      }
      // the cells of each later step, in the order of the input cells (the chain's order)
      std::vector<int64_t> common, kept;
      if (a.count("common")) {
        common = positions(cells, msa::read_barcode_list(a["common"]));
      } else {
        for (size_t i = 0; i < cells.size(); ++i)
          if (qc.pass[i]) common.push_back(static_cast<int64_t>(i));
      }
      kept = a.count("kept") ? positions(cells, msa::read_barcode_list(a["kept"])) : common;
      {
        std::ofstream f(out / "cells_common.txt"), k(out / "cells_kept.txt");
        for (int64_t i : common) f << cells[i] << '\n';
        for (int64_t i : kept) k << cells[i] << '\n';
      }

      if (has_step(steps, "tiles")) {
        msa::RegionMatrix tiles = msa::tile_matrix(store, msa::TileOptions(), threads);
        record["tiles"] = static_cast<int64_t>(tiles.counts.n_cols);
        const msa::CsrMatrix on_common = msa::select_rows(tiles.counts, common);
        const sa::SelectFeatures sel = sa::select_features(on_common);
        std::vector<int64_t> selected;
        for (size_t j = 0; j < sel.selected.size(); ++j)
          if (sel.selected[j]) selected.push_back(static_cast<int64_t>(j));
        write_array(out / "selected_tile_indices.i64", selected);
        write_array(out / "tile_count.f64", sel.count);
        record["tiles_selected"] = sel.n_selected;
        record["tiles_with_counts"] = sel.n_nonzero;
        if (get(a, "write_matrix", "no") == "yes") {
          write_csr(out, "tile_matrix_common", on_common);
          msa::write_lines((out / "tile_names.txt").string(), tiles.names);
        }
        if (has_step(steps, "spectral")) {
          const msa::CsrMatrix x = msa::select_cols(msa::select_rows(tiles.counts, kept), selected);
          tiles = msa::RegionMatrix();
          sa::SpectralOptions so;
          so.n_vars = static_cast<int64_t>(sel.selected.size());
          const sa::Spectral sp = sa::spectral(x, so, threads);
          write_spectral(out, "spectral", sp, record);
          if (get(a, "write_matrix", "no") == "yes") write_csr(out, "tile_selected", x);
          if (a.count("joint_first")) {
            // multi_spectral of a supplied first modality (rows: the kept cells) and the selected tiles
            const msa::CsrMatrix first = read_csr(a["joint_first"], std::stoll(get(a, "joint_first_cols", "0")));
            if (first.n_rows != x.n_rows) throw std::runtime_error("joint_first: one row per kept cell is required");
            const sa::MultiSpectral ms = sa::multi_spectral({&first, &x}, sa::SpectralOptions(), threads);
            write_spectral(out, "joint", ms.spectral, record);
            write_array(out / "joint_norm.f64", ms.norm);
            write_array(out / "joint_scale.f64", ms.scale);
            write_array(out / "joint_sample.i64", ms.sample);
            if (has_step(steps, "knn")) write_knn(out, "joint_knn", sa::knn(ms.spectral.embedding, 50, threads), record);
          }
          if (has_step(steps, "knn")) write_knn(out, "knn", sa::knn(sp.embedding, 50, threads), record);
        }
      }
      if (has_step(steps, "genes")) {
        const sa::GeneMatrix gm = sa::gene_matrix(store, transcripts, sa::GeneMatrixOptions(), threads);
        write_csr(out, "gene_matrix", msa::select_rows(gm.counts, kept));
        msa::write_lines((out / "gene_names.txt").string(), gm.genes);
        record["genes"] = static_cast<int64_t>(gm.genes.size());
      }
      if (has_step(steps, "peaks")) {
        if (!a.count("groups")) throw std::runtime_error("steps=peaks needs groups=TSV (barcode, group)");
        std::unordered_map<std::string, std::string> group_of;
        {
          msa::LineReader reader(a["groups"]);
          std::string line;
          bool first = true;
          while (reader.next(line)) {
            const auto f = msa::split(line, '\t');
            if (f.size() < 2) continue;
            if (first && f[0] == "barcode") {
              first = false;
              continue;
            }
            first = false;
            group_of[f[0]] = f[1];
          }
        }
        std::vector<std::string> names;
        std::unordered_map<std::string, int32_t> index;
        std::vector<int32_t> group_of_cell(cells.size(), -1);
        for (int64_t i : kept) {
          const auto it = group_of.find(cells[i]);
          if (it == group_of.end()) continue;
          auto at = index.find(it->second);
          if (at == index.end()) {
            at = index.emplace(it->second, static_cast<int32_t>(names.size())).first;
            names.push_back(it->second);
          }
          group_of_cell[i] = at->second;
        }
        msa::PeakCallOptions po = sa::macs3_options(chroms);
        if (a.count("peak_min_fold")) po.min_fold = std::stod(a["peak_min_fold"]);  // for the test of the filter
        po.threads = threads;
        po.out_dir = (out / "macs3_files").string();
        po.temp_dir = (out / "macs3_tmp").string();
        const std::vector<msa::GroupPeaks> groups = msa::call_peaks_by_group(store, group_of_cell, names, po);
        fs::create_directories(out / "macs3");
        msa::Value per_group = msa::Value::dict();
        for (const msa::GroupPeaks& g : groups) {
          write_group_table(out / "macs3" / ("group_" + g.group + ".tsv"), g, chroms);
          msa::Value v = msa::Value::dict();
          v["cells"] = g.n_cells;
          v["fragments"] = static_cast<int64_t>(g.n_fragments);
          v["tags"] = static_cast<int64_t>(g.n_tags);
          v["tags_after_duplicates"] = static_cast<int64_t>(g.n_tags_after_duplicates);
          v["calls"] = static_cast<int64_t>(g.peaks.size());
          v["calls_below_min_fold"] = static_cast<int64_t>(g.n_calls_below_min_fold);
          per_group[g.group] = v;
        }
        record["macs3"] = per_group;
        record["macs3_gsize"] = po.genome_size;
        const sa::MergedPeaks merged = sa::merge_peaks(groups, chroms, 250);
        write_merged(out / "merged_peaks.tsv", merged, names);
        record["merged_peaks"] = static_cast<int64_t>(merged.peaks.size());
        record["merge_candidates"] = static_cast<int64_t>(merged.n_candidates);
        // the peak matrix on the merged peaks; region_matrix returns its columns by position, SnapATAC2's
        // are in the row order of merge_peaks
        const msa::RegionMatrix pm = msa::region_matrix(store, merged.peaks, msa::Counting::PairedInsertion, threads);
        std::unordered_map<std::string, int64_t> column;
        for (size_t j = 0; j < pm.names.size(); ++j) column[pm.names[j]] = static_cast<int64_t>(j);
        std::vector<int64_t> in_merge_order;
        for (const msa::Interval& p : merged.peaks) in_merge_order.push_back(column.at(p.name));
        write_csr(out, "peak_matrix", msa::select_cols(msa::select_rows(pm.counts, kept), in_merge_order));
      }
    } else if (mode == "select") {
      const msa::CsrMatrix x = read_csr(get(a, "x", ""), std::stoll(get(a, "n_cols", "0")));
      const sa::SelectFeatures sel = sa::select_features(x);
      std::vector<int64_t> selected;
      for (size_t j = 0; j < sel.selected.size(); ++j)
        if (sel.selected[j]) selected.push_back(static_cast<int64_t>(j));
      write_array(out / "selected_tile_indices.i64", selected);
      write_array(out / "tile_count.f64", sel.count);
      record["selected"] = sel.n_selected;
      record["features_with_counts"] = sel.n_nonzero;
    } else if (mode == "spectral") {
      const msa::CsrMatrix x = read_csr(get(a, "x", ""), std::stoll(get(a, "n_cols", "0")));
      sa::SpectralOptions so;
      so.n_comps = std::stoi(get(a, "comps", "30"));
      so.n_vars = std::stoll(get(a, "n_vars", "0"));
      so.ncv = std::stoi(get(a, "ncv", "0"));
      const sa::Spectral sp = sa::spectral(x, so, threads);
      write_spectral(out, "spectral", sp, record);
      if (get(a, "knn", "yes") == "yes" && sp.embedding.cols > 0 && sp.embedding.rows > 51)
        write_knn(out, "knn", sa::knn(sp.embedding, 50, threads), record);
    } else if (mode == "multi") {
      const msa::CsrMatrix x1 = read_csr(get(a, "x1", ""), std::stoll(get(a, "n_cols1", "0")));
      const msa::CsrMatrix x2 = read_csr(get(a, "x2", ""), std::stoll(get(a, "n_cols2", "0")));
      sa::SpectralOptions so;
      so.n_comps = std::stoi(get(a, "comps", "30"));
      so.ncv = std::stoi(get(a, "ncv", "0"));
      const sa::MultiSpectral ms = sa::multi_spectral({&x1, &x2}, so, threads);
      write_spectral(out, "joint", ms.spectral, record);
      write_array(out / "joint_norm.f64", ms.norm);
      write_array(out / "joint_scale.f64", ms.scale);
      write_array(out / "joint_sample.i64", ms.sample);
      if (get(a, "knn", "yes") == "yes" && ms.spectral.embedding.cols > 0 && ms.spectral.embedding.rows > 51)
        write_knn(out, "joint_knn", sa::knn(ms.spectral.embedding, 50, threads), record);
    } else if (mode == "knn") {
      const int64_t n = std::stoll(get(a, "n", "0"));
      const int64_t d = std::stoll(get(a, "d", "0"));
      msa::DenseMatrix e(n, d);
      e.values = read_array<double>(get(a, "emb", ""));
      if (static_cast<int64_t>(e.values.size()) != n * d) throw std::runtime_error("unexpected size of the embedding");
      write_knn(out, "knn", sa::knn(e, std::stoi(get(a, "k", "50")), threads), record);
    } else if (mode == "merge") {
      const msa::ChromSizes chroms = sa::byte_ordered(msa::read_chrom_sizes(get(a, "chrom_sizes", "")));
      const std::vector<std::string> names = msa::split(get(a, "groups", ""), ',');
      std::vector<msa::GroupPeaks> groups;
      for (const std::string& name : names) {
        msa::GroupPeaks g;
        g.group = name;
        msa::LineReader reader(get(a, "peaks", "") + "/group_" + name + ".tsv");
        std::string line;
        std::vector<std::string> header;
        while (reader.next(line)) {
          const auto f = msa::split(line, '\t');
          if (header.empty()) {
            header = f;
            continue;
          }
          std::map<std::string, std::string> row;
          for (size_t i = 0; i < header.size() && i < f.size(); ++i) row[header[i]] = f[i];
          msa::NarrowPeak p;
          p.chrom = chroms.find(row["chrom"]);
          p.start = std::stoll(row["start"]);
          p.end = std::stoll(row["end"]);
          p.fold = std::stod(row["signal_value"]);
          p.neglog10p = std::stod(row["p_value"]);
          p.neglog10q = std::stod(row["q_value"]);
          p.summit = p.start + std::stoll(row["peak"]);
          g.peaks.push_back(p);
        }
        groups.push_back(std::move(g));
      }
      const sa::MergedPeaks merged = sa::merge_peaks(groups, chroms, std::stoll(get(a, "half_width", "250")));
      write_merged(out / "merged_peaks.tsv", merged, names);
      record["merged_peaks"] = static_cast<int64_t>(merged.peaks.size());
      record["merge_candidates"] = static_cast<int64_t>(merged.n_candidates);
    } else {
      throw std::runtime_error("unknown mode: " + mode);
    }
    std::ofstream(out / "record.json") << record.to_json() << '\n';
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "snapatac2_compat_probe: " << e.what() << '\n';
    return 1;
  }
}
