// The ATAC chain as SnapATAC2 2.8.0 runs it at its defaults: fragment import and its metrics,
// TSS enrichment, filter_cells, select_features, the neighbour search, merge_peaks, the gene
// matrix, and the Rust generator multi_spectral samples with. See msa/snapatac2_atac.hpp.
//
// Written from the public source of SnapATAC2 2.8.0 (MIT; Copyright (c) 2022-2024 Kai Zhang):
//   snapatac2-core/src/preprocessing/import.rs, qc.rs   import, n_fragment, frac_dup, frac_mito, TSSe
//   snapatac2/preprocessing/_basic.py                   filter_cells, select_features
//   snapatac2-core/src/utils/knn.rs                     the neighbour matrix
//   snapatac2-core/src/utils/mod.rs                     merge_peaks, clip_peak
//   snapatac2-core/src/genome.rs, feature_count/        transcript regions, the gene matrix
// and of the Rust rand crates (MIT OR Apache-2.0; Copyright 2018 Developers of the Rand project,
// Copyright (c) 2014 The Rust Project Developers):
//   rand_core 0.6.4 src/lib.rs (seed_from_u64), rand_chacha 0.3.1 (the generator's layout),
//   rand 0.8.5 src/seq/index.rs (sample), src/distributions/uniform.rs (integer ranges).
// The notices are in analysis/licenses/SnapATAC2-MIT.txt and analysis/licenses/rand-MIT.txt.
#include "msa/snapatac2_atac.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <numeric>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

#include <omp.h>

#include "msa/common.hpp"
#include "msa/scanpy_rna.hpp"
#include "msa/textio.hpp"

namespace msa {
namespace snapatac2 {

namespace {

bool in_list(const std::vector<std::string>& list, const std::string& name) {
  return std::find(list.begin(), list.end(), name) != list.end();
}

// The value of `key "value";` in the attribute column of a GTF record; false when the key is absent.
bool gtf_attribute(const std::string& attributes, const std::string& key, std::string& value) {
  size_t pos = 0;
  while (pos < attributes.size()) {
    while (pos < attributes.size() && (attributes[pos] == ' ' || attributes[pos] == ';')) ++pos;
    const size_t key_end = attributes.find(' ', pos);
    if (key_end == std::string::npos) return false;
    const bool match = attributes.compare(pos, key_end - pos, key) == 0;
    size_t v = key_end + 1;
    size_t next;
    std::string found;
    if (v < attributes.size() && attributes[v] == '"') {
      const size_t close = attributes.find('"', v + 1);
      if (close == std::string::npos) return false;
      found = attributes.substr(v + 1, close - v - 1);
      next = close + 1;
    } else {
      const size_t semi = attributes.find(';', v);
      found = trim(attributes.substr(v, semi == std::string::npos ? std::string::npos : semi - v));
      next = semi == std::string::npos ? attributes.size() : semi;
    }
    if (match) {
      value = found;
      return true;
    }
    pos = next;
  }
  return false;
}

}  // namespace

// -------------------------------------------------------------------------------------------
ChromSizes byte_ordered(const ChromSizes& chroms) {
  std::vector<size_t> order(chroms.size());
  std::iota(order.begin(), order.end(), size_t{0});
  std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return chroms.names[a] < chroms.names[b]; });
  ChromSizes out;
  for (size_t i : order) out.add(chroms.names[i], chroms.lengths[i]);
  return out;
}

// -------------------------------------------------------------------------------------------
std::vector<Transcript> read_transcripts(const std::string& gtf) {
  std::vector<Transcript> out;
  LineReader reader(gtf);
  std::string line;
  while (reader.next(line)) {
    if (line.empty() || line[0] == '#') continue;
    // columns: sequence, source, feature, start, end, score, strand, frame, attributes
    size_t tab[8];
    size_t pos = 0;
    int n = 0;
    for (; n < 8; ++n) {
      const size_t t = line.find('\t', pos);
      if (t == std::string::npos) break;
      tab[n] = t;
      pos = t + 1;
    }
    if (n < 8) continue;
    if (line.compare(tab[1] + 1, tab[2] - tab[1] - 1, "transcript") != 0) continue;
    Transcript t;
    t.chrom = line.substr(0, tab[0]);
    t.left = std::strtoll(line.c_str() + tab[2] + 1, nullptr, 10) - 1;
    t.right = std::strtoll(line.c_str() + tab[3] + 1, nullptr, 10) - 1;
    t.strand = tab[6] - tab[5] - 1 == 1 ? line[tab[5] + 1] : '.';
    const std::string attributes = line.substr(tab[7] + 1);
    if (!gtf_attribute(attributes, "transcript_id", t.transcript_id))
      fail("transcript record without transcript_id in " + gtf + ": " + line.substr(0, 120));
    if (!gtf_attribute(attributes, "gene_name", t.gene_name))
      fail("transcript record without gene_name in " + gtf + ": " + line.substr(0, 120));
    if (!gtf_attribute(attributes, "gene_id", t.gene_id))
      fail("transcript record without gene_id in " + gtf + ": " + line.substr(0, 120));
    out.push_back(std::move(t));
  }
  return out;
}

// -------------------------------------------------------------------------------------------
Qc qc(const FragmentStore& store, const std::vector<std::string>& barcodes, const std::vector<int64_t>& file_records,
      const std::vector<Transcript>& transcripts, const QcOptions& options, int threads) {
  const int64_t n = static_cast<int64_t>(barcodes.size());
  if (store.n_cells != n) fail("snapatac2 qc: the fragment store and the barcode list differ in length");
  if (!file_records.empty() && static_cast<int64_t>(file_records.size()) != n)
    fail("snapatac2 qc: one record count per barcode is required");
  const size_t n_chroms = store.chroms.size();
  for (size_t c = 1; c < n_chroms; ++c)
    if (!(store.chroms.names[c - 1] < store.chroms.names[c]))
      fail("snapatac2 qc: the sequence table must be in byte order of the names (snapatac2::byte_ordered)");
  Qc r;
  r.n_fragment.assign(n, 0);
  r.n_mito.assign(n, 0);
  r.n_total.assign(n, 0);
  for (size_t c = 0; c < n_chroms; ++c) {
    const bool mito = in_list(options.mito, store.chroms.names[c]);
    for (const StoredFragment& f : store.by_chrom[c]) {
      r.n_total[f.cell] += f.count;
      if (mito)
        r.n_mito[f.cell] += 1;
      else
        r.n_fragment[f.cell] += 1;
    }
  }
  r.frac_dup.assign(n, std::numeric_limits<double>::quiet_NaN());
  r.frac_mito.assign(n, std::numeric_limits<double>::quiet_NaN());
  r.imported.assign(n, 0);
  for (int64_t i = 0; i < n; ++i) {
    const int64_t records = r.n_fragment[i] + r.n_mito[i];
    r.frac_dup[i] = 1.0 - static_cast<double>(records) / static_cast<double>(r.n_total[i]);
    r.frac_mito[i] = static_cast<double>(r.n_mito[i]) / static_cast<double>(records);
    const bool listed = file_records.empty() ? records > 0
                                             : (file_records[i] > 0 && file_records[i] >= options.min_num_fragments);
    r.imported[i] = listed && r.n_fragment[i] >= options.min_num_fragments;
    if (r.imported[i]) r.order.push_back(i);
  }
  std::sort(r.order.begin(), r.order.end(), [&](int64_t a, int64_t b) { return barcodes[a] < barcodes[b]; });

  // Promoters: distinct (sequence, position, strand) of the transcript records; a strand other
  // than '-' counts as forward. Window [tss - 2000 (not below 0), tss + 2001).
  const int64_t half = 2000;
  const int64_t width = 2 * half + 1;
  struct Promoter {
    int64_t start, end;
    bool forward;
  };
  std::vector<std::vector<Promoter>> promoters(n_chroms);
  {
    std::set<std::tuple<std::string, int64_t, bool>> seen;
    for (const Transcript& t : transcripts) {
      const bool forward = t.strand != '-';
      const int64_t tss = forward ? t.left : t.right;
      if (!seen.emplace(t.chrom, tss, forward).second) continue;
      if (in_list(options.tss_exclude, t.chrom)) continue;
      ++r.n_tss;
      const int c = store.chroms.find(t.chrom);
      if (c < 0) continue;
      promoters[c].push_back({std::max<int64_t>(tss - half, 0), tss + half + 1, forward});
    }
    for (auto& p : promoters)
      std::sort(p.begin(), p.end(), [](const Promoter& a, const Promoter& b) {
        return a.start != b.start ? a.start < b.start : (a.end != b.end ? a.end < b.end : a.forward < b.forward);
      });
  }
  const int T = std::max(1, threads);
  std::vector<std::vector<int64_t>> t_left(T), t_right(T), t_centre(T), t_profile(T), t_sizes(T);
  std::vector<int64_t> t_total(T, 0), t_overlap(T, 0);
  for (int t = 0; t < T; ++t) {
    t_left[t].assign(n, 0);
    t_right[t].assign(n, 0);
    t_centre[t].assign(n, 0);
    t_profile[t].assign(width, 0);
    t_sizes[t].assign(options.max_recorded_size + 1, 0);
  }
#pragma omp parallel for schedule(dynamic, 1) num_threads(T)
  for (size_t c = 0; c < n_chroms; ++c) {
    const int t = omp_get_thread_num();
    const std::vector<Promoter>& ps = promoters[c];
    auto& left = t_left[t];
    auto& right = t_right[t];
    auto& centre = t_centre[t];
    auto& profile = t_profile[t];
    auto& sizes = t_sizes[t];
    int64_t total = 0, overlap = 0;
    for (const StoredFragment& f : store.by_chrom[c]) {
      if (!r.imported[f.cell]) continue;
      if (f.length <= options.max_recorded_size)
        sizes[f.length] += 1;
      else
        sizes[0] += 1;
      const int64_t ends[2] = {f.start, static_cast<int64_t>(f.start) + f.length - 1};
      for (int e = 0; e < 2; ++e) {
        const int64_t x = ends[e];
        ++total;
        // promoters with start <= x: the last one is at index hi - 1
        size_t lo = 0, hi = ps.size();
        while (lo < hi) {
          const size_t mid = (lo + hi) / 2;
          if (ps[mid].start <= x)
            lo = mid + 1;
          else
            hi = mid;
        }
        bool any = false;
        for (size_t k = lo; k-- > 0;) {
          const Promoter& p = ps[k];
          if (p.start + width <= x) break;  // no promoter is longer than `width`
          if (x >= p.end) continue;
          any = true;
          const int64_t pos = p.forward ? x - p.start : p.end - 1 - x;
          profile[pos] += 1;
          if (pos < 100) left[f.cell] += 1;
          if (pos >= width - 100) right[f.cell] += 1;
          if (pos >= half - 5 && pos <= half + 5) centre[f.cell] += 1;
        }
        if (any) ++overlap;
      }
    }
    t_total[t] += total;
    t_overlap[t] += overlap;
  }
  r.tss_profile.assign(width, 0);
  r.frag_size_distr.assign(options.max_recorded_size + 1, 0);
  int64_t total = 0, overlap = 0;
  std::vector<int64_t> left(n, 0), right(n, 0), centre(n, 0);
  for (int t = 0; t < T; ++t) {
    for (int64_t i = 0; i < n; ++i) {
      left[i] += t_left[t][i];
      right[i] += t_right[t][i];
      centre[i] += t_centre[t][i];
    }
    for (int64_t i = 0; i < width; ++i) r.tss_profile[i] += t_profile[t][i];
    for (size_t i = 0; i < r.frag_size_distr.size(); ++i) r.frag_size_distr[i] += t_sizes[t][i];
    total += t_total[t];
    overlap += t_overlap[t];
  }
  auto score = [](int64_t centre_sum, int64_t flank_sum) {
    const double background = static_cast<double>(flank_sum) / 200.0 + 0.1;
    const double tss_count = static_cast<double>(centre_sum) / 11.0;
    return tss_count / background;
  };
  r.tsse.assign(n, std::numeric_limits<double>::quiet_NaN());
  r.pass.assign(n, 0);
  for (int64_t i = 0; i < n; ++i) {
    if (!r.imported[i]) continue;
    r.tsse[i] = score(centre[i], left[i] + right[i]);
    bool keep = true;
    if (options.min_counts != 0) keep = keep && r.n_fragment[i] >= options.min_counts;
    if (options.max_counts != 0) keep = keep && r.n_fragment[i] <= options.max_counts;
    if (options.min_tsse != 0.0) keep = keep && r.tsse[i] >= options.min_tsse;
    if (options.max_tsse != 0.0) keep = keep && r.tsse[i] <= options.max_tsse;
    r.pass[i] = keep;
  }
  {
    int64_t flank = 0, mid = 0;
    for (int64_t i = 0; i < 100; ++i) flank += r.tss_profile[i] + r.tss_profile[width - 1 - i];
    for (int64_t i = half - 5; i <= half + 5; ++i) mid += r.tss_profile[i];
    r.library_tsse = score(mid, flank);
    r.frac_overlap_tss = static_cast<double>(overlap) / static_cast<double>(total);
  }
  return r;
}

// -------------------------------------------------------------------------------------------
SelectFeatures select_features(const CsrMatrix& x, const SelectFeaturesOptions& options) {
  SelectFeatures r;
  r.count = col_sums(x);
  const int64_t m = static_cast<int64_t>(r.count.size());
  r.selected.assign(m, 0);
  if (m == 0) fail("snapatac2 select_features: the matrix has no features");
  const std::vector<int64_t> idx = scanpy::numpy_argsort(r.count);
  // the first feature of the sorted order with a count above 0; the last feature when there is none
  int64_t first = m - 1;
  for (int64_t i = 0; i < m; ++i)
    if (r.count[idx[i]] > 0) {
      first = i;
      break;
    }
  const int64_t n = m - first;
  for (int64_t i = 0; i < m; ++i)
    if (r.count[i] > 0) ++r.n_nonzero;
  const int64_t n_lower = static_cast<int64_t>(options.filter_lower_quantile * static_cast<double>(n));
  const int64_t n_upper = static_cast<int64_t>(options.filter_upper_quantile * static_cast<double>(n));
  const int64_t begin = first + n_lower, end = first + n - n_upper;  // [begin, end) of the sorted order
  int64_t taken = 0;
  for (int64_t i = end - 1; i >= begin && taken < options.n_features; --i, ++taken) r.selected[idx[i]] = 1;
  for (uint8_t s : r.selected) r.n_selected += s;
  return r;
}

// -------------------------------------------------------------------------------------------
Knn knn(const DenseMatrix& embedding, int n_neighbors, int threads) {
  const int64_t n = embedding.rows;
  const int64_t d = embedding.cols;
  if (n_neighbors < 1 || n_neighbors >= n) fail("snapatac2 knn: n_neighbors must be between 1 and cells - 1");
  Knn r;
  r.n = n;
  r.k = n_neighbors;
  r.indptr.resize(n + 1);
  for (int64_t i = 0; i <= n; ++i) r.indptr[i] = i * n_neighbors;
  r.indices.resize(n * n_neighbors);
  r.dist.resize(n * n_neighbors);
  int64_t ties = 0;
#pragma omp parallel num_threads(std::max(1, threads)) reduction(+ : ties)
  {
    std::vector<double> d2(n);
    std::vector<int32_t> order(n);
#pragma omp for schedule(dynamic, 16)
    for (int64_t i = 0; i < n; ++i) {
      const double* a = embedding.row(i);
      for (int64_t j = 0; j < n; ++j) {
        const double* b = embedding.row(j);
        double s = 0.0;
        for (int64_t c = 0; c < d; ++c) {
          const double diff = a[c] - b[c];
          s = s + diff * diff;
        }
        d2[j] = s;
      }
      d2[i] = std::numeric_limits<double>::infinity();  // the cell's own index is left out
      std::iota(order.begin(), order.end(), 0);
      auto less = [&](int32_t p, int32_t q) { return d2[p] != d2[q] ? d2[p] < d2[q] : p < q; };
      std::nth_element(order.begin(), order.begin() + n_neighbors, order.end(), less);
      // order[n_neighbors] is now the first cell left out
      double kth = -1.0;
      for (int k = 0; k < n_neighbors; ++k) kth = std::max(kth, d2[order[k]]);
      if (n_neighbors < n - 1 && d2[order[n_neighbors]] == kth) ++ties;
      std::sort(order.begin(), order.begin() + n_neighbors);
      for (int k = 0; k < n_neighbors; ++k) {
        r.indices[i * n_neighbors + k] = order[k];
        r.dist[i * n_neighbors + k] = std::sqrt(d2[order[k]]);
      }
    }
  }
  r.ties_at_cut = ties;
  return r;
}

LeidenGraph leiden_graph(const Knn& knn) {
  LeidenGraph g;
  g.n = knn.n;
  for (int64_t i = 0; i < knn.n; ++i)
    for (int64_t p = knn.indptr[i]; p < knn.indptr[i + 1]; ++p) {
      if (knn.dist[p] == 0.0) continue;  // scipy's nonzero() leaves stored zeros out
      g.source.push_back(static_cast<int32_t>(i));
      g.target.push_back(knn.indices[p]);
      g.distance.push_back(knn.dist[p]);
    }
  return g;
}

// -------------------------------------------------------------------------------------------
PeakCallOptions macs3_options(const ChromSizes& chroms) {
  PeakCallOptions o;
  o.pileup = PeakPileup::ShiftedTag;
  o.tag_ends = PeakTagEnds::Both;
  o.tag_keep_duplicates = true;
  o.call_summits = true;
  o.min_fold = 1.0;
  o.pvalue = 0.0;
  o.qvalue = 0.05;
  o.min_length = 200;
  o.max_gap = 30;
  o.tag_shift = -100;
  o.tag_extsize = 200;
  o.genome_size = 0;
  for (int64_t l : chroms.lengths) o.genome_size += l;
  o.exclude_mito = false;
  return o;
}

// -------------------------------------------------------------------------------------------
MergedPeaks merge_peaks(const std::vector<GroupPeaks>& groups, const ChromSizes& chroms, int64_t half_width) {
  for (size_t c = 1; c < chroms.size(); ++c)
    if (!(chroms.names[c - 1] < chroms.names[c]))
      fail("snapatac2 merge_peaks: the sequence table must be in byte order of the names (snapatac2::byte_ordered)");
  struct Window {
    int chrom;
    int64_t start, end;
    double p;
  };
  std::vector<Window> windows;
  for (const GroupPeaks& g : groups)
    for (const NarrowPeak& pk : g.peaks) {
      if (pk.chrom < 0) continue;
      windows.push_back({pk.chrom, std::max<int64_t>(pk.summit - half_width, 0), pk.summit + half_width + 1, pk.neglog10p});
    }
  MergedPeaks out;
  out.n_candidates = windows.size();
  std::stable_sort(windows.begin(), windows.end(), [](const Window& a, const Window& b) {
    if (a.chrom != b.chrom) return a.chrom < b.chrom;
    if (a.start != b.start) return a.start < b.start;
    return a.end < b.end;
  });
  std::vector<Window> cluster, rest;
  auto close_cluster = [&]() {
    while (!cluster.empty()) {
      size_t best = 0;
      for (size_t i = 1; i < cluster.size(); ++i)
        if (cluster[i].p >= cluster[best].p) best = i;  // of equal values the last
      const Window b = cluster[best];
      rest.clear();
      for (const Window& w : cluster)
        if (!(w.start < b.end && b.start < w.end)) rest.push_back(w);
      cluster.swap(rest);
      Interval iv;
      iv.chrom = b.chrom;
      const int64_t len = chroms.lengths[b.chrom];
      iv.start = std::min(b.start, len);
      iv.end = std::min(b.end, len);
      iv.score = b.p;
      out.peaks.push_back(iv);
    }
  };
  int cur_chrom = -1;
  int64_t cur_end = 0;
  for (const Window& w : windows) {
    if (!cluster.empty() && (w.chrom != cur_chrom || w.start > cur_end)) close_cluster();
    if (cluster.empty()) {
      cur_chrom = w.chrom;
      cur_end = w.end;
    } else {
      cur_end = std::max(cur_end, w.end);
    }
    cluster.push_back(w);
  }
  close_cluster();
  for (Interval& iv : out.peaks) iv.name = interval_name(iv, chroms);

  // A group's column: the merged peaks that one of the group's own calls overlaps.
  std::vector<std::vector<size_t>> by_chrom(chroms.size());
  for (size_t i = 0; i < out.peaks.size(); ++i) by_chrom[out.peaks[i].chrom].push_back(i);
  for (auto& ids : by_chrom)
    std::sort(ids.begin(), ids.end(), [&](size_t a, size_t b) { return out.peaks[a].start < out.peaks[b].start; });
  out.in_group.assign(groups.size(), std::vector<uint8_t>(out.peaks.size(), 0));
  for (size_t g = 0; g < groups.size(); ++g)
    for (const NarrowPeak& pk : groups[g].peaks) {
      if (pk.chrom < 0) continue;
      const std::vector<size_t>& ids = by_chrom[pk.chrom];
      // merged peaks do not overlap one another: the first with end > pk.start, then while start < pk.end
      size_t lo = 0, hi = ids.size();
      while (lo < hi) {
        const size_t mid = (lo + hi) / 2;
        if (out.peaks[ids[mid]].end > pk.start)
          hi = mid;
        else
          lo = mid + 1;
      }
      for (size_t k = lo; k < ids.size() && out.peaks[ids[k]].start < pk.end; ++k) out.in_group[g][ids[k]] = 1;
    }
  return out;
}

// -------------------------------------------------------------------------------------------
GeneMatrix gene_matrix(const FragmentStore& store, const std::vector<Transcript>& transcripts,
                       const GeneMatrixOptions& options, int threads) {
  GeneMatrix out;
  const size_t n_chroms = store.chroms.size();
  const int64_t n_cells = store.n_cells;
  // genes: names in the order of their first transcript
  std::unordered_map<std::string, int32_t> gene_index;
  std::vector<int32_t> gene_of(transcripts.size());
  std::vector<Interval> regions;
  std::vector<int32_t> region_transcript;
  regions.reserve(transcripts.size());
  for (size_t t = 0; t < transcripts.size(); ++t) {
    const Transcript& tr = transcripts[t];
    auto it = gene_index.find(tr.gene_name);
    if (it == gene_index.end()) {
      it = gene_index.emplace(tr.gene_name, static_cast<int32_t>(out.genes.size())).first;
      out.genes.push_back(tr.gene_name);
    }
    gene_of[t] = it->second;
    int64_t start, end;
    if (tr.strand == '+') {
      start = std::max<int64_t>(tr.left - options.upstream, 0);
      end = options.downstream + (options.include_gene_body ? tr.right : tr.left);
    } else if (tr.strand == '-') {
      start = std::max<int64_t>((options.include_gene_body ? tr.left : tr.right) - options.downstream, 0);
      end = tr.right + options.upstream;
    } else {
      fail("snapatac2 gene_matrix: transcript without a strand: " + tr.transcript_id);
    }
    const int c = store.chroms.find(tr.chrom);
    if (c < 0 || end <= start) continue;
    Interval iv;
    iv.chrom = c;
    iv.start = start;
    iv.end = end;
    regions.push_back(iv);
    region_transcript.push_back(static_cast<int32_t>(t));
  }
  const IntervalIndex index(regions, n_chroms);
  const int32_t n_genes = static_cast<int32_t>(out.genes.size());
  const int T = std::max(1, threads);
  struct Entry {
    uint32_t cell;
    int32_t gene;
    uint32_t value;
  };
  std::vector<std::vector<Entry>> entries(n_chroms);
#pragma omp parallel num_threads(T)
  {
    std::vector<uint32_t> count(regions.size(), 0), gene_max(n_genes, 0);
    std::vector<uint64_t> stamp(regions.size(), 0);
    std::vector<uint32_t> touched, touched_genes;
    uint64_t serial = 0;
#pragma omp for schedule(dynamic, 1)
    for (size_t c = 0; c < n_chroms; ++c) {
      const std::vector<StoredFragment>& frags = store.by_chrom[c];
      if (frags.empty()) continue;
      // the chromosome's fragments grouped by cell
      std::vector<uint32_t> first(n_cells + 1, 0);
      for (const StoredFragment& f : frags) first[f.cell + 1]++;
      for (int64_t i = 0; i < n_cells; ++i) first[i + 1] += first[i];
      std::vector<uint32_t> by_cell(frags.size());
      {
        std::vector<uint32_t> next(first.begin(), first.end() - 1);
        for (size_t k = 0; k < frags.size(); ++k) by_cell[next[frags[k].cell]++] = static_cast<uint32_t>(k);
      }
      std::vector<Entry>& out_c = entries[c];
      for (int64_t cell = 0; cell < n_cells; ++cell) {
        if (first[cell] == first[cell + 1]) continue;
        touched.clear();
        for (uint32_t p = first[cell]; p < first[cell + 1]; ++p) {
          const StoredFragment& f = frags[by_cell[p]];
          ++serial;
          auto hit = [&](uint32_t id) {
            if (stamp[id] == serial) return;  // both ends in one region: counted once
            stamp[id] = serial;
            if (count[id]++ == 0) touched.push_back(id);
          };
          index.query(static_cast<int>(c), f.start, hit);
          index.query(static_cast<int>(c), static_cast<int64_t>(f.start) + f.length - 1, hit);
        }
        touched_genes.clear();
        for (uint32_t id : touched) {
          const int32_t g = gene_of[region_transcript[id]];
          if (gene_max[g] == 0) touched_genes.push_back(static_cast<uint32_t>(g));
          gene_max[g] = std::max(gene_max[g], count[id]);
          count[id] = 0;
        }
        for (uint32_t g : touched_genes) {
          out_c.push_back({static_cast<uint32_t>(cell), static_cast<int32_t>(g), gene_max[g]});
          gene_max[g] = 0;
        }
      }
    }
  }
  // A gene name can have transcripts on more than one sequence: the largest value over all of them.
  std::vector<Entry> all;
  size_t total = 0;
  for (const auto& e : entries) total += e.size();
  all.reserve(total);
  for (auto& e : entries) {
    all.insert(all.end(), e.begin(), e.end());
    std::vector<Entry>().swap(e);
  }
  std::sort(all.begin(), all.end(), [](const Entry& a, const Entry& b) {
    if (a.cell != b.cell) return a.cell < b.cell;
    if (a.gene != b.gene) return a.gene < b.gene;
    return a.value > b.value;
  });
  CsrMatrix& m = out.counts;
  m.n_rows = n_cells;
  m.n_cols = n_genes;
  m.indptr.assign(n_cells + 1, 0);
  for (size_t i = 0; i < all.size(); ++i) {
    if (i > 0 && all[i].cell == all[i - 1].cell && all[i].gene == all[i - 1].gene) continue;
    m.indices.push_back(all[i].gene);
    m.data.push_back(static_cast<float>(all[i].value));
    m.indptr[all[i].cell + 1]++;
  }
  for (int64_t i = 0; i < n_cells; ++i) m.indptr[i + 1] += m.indptr[i];
  return out;
}

// -------------------------------------------------------------------------------------------
// Rust's StdRng (rand 0.8): ChaCha with 12 rounds, a 64-bit block counter from 0 and a zero
// stream identifier; four blocks are produced at a time and their 64 words handed out in order.
namespace {
inline uint32_t rotl32(uint32_t x, int k) { return (x << k) | (x >> (32 - k)); }
inline void quarter_round(uint32_t* s, int a, int b, int c, int d) {
  s[a] += s[b];
  s[d] = rotl32(s[d] ^ s[a], 16);
  s[c] += s[d];
  s[b] = rotl32(s[b] ^ s[c], 12);
  s[a] += s[b];
  s[d] = rotl32(s[d] ^ s[a], 8);
  s[c] += s[d];
  s[b] = rotl32(s[b] ^ s[c], 7);
}
}  // namespace

RustStdRng::RustStdRng(const uint8_t key[32], int rounds) : rounds_(rounds) {
  for (int i = 0; i < 8; ++i)
    key_[i] = static_cast<uint32_t>(key[4 * i]) | static_cast<uint32_t>(key[4 * i + 1]) << 8 |
              static_cast<uint32_t>(key[4 * i + 2]) << 16 | static_cast<uint32_t>(key[4 * i + 3]) << 24;
}

RustStdRng::RustStdRng(uint64_t seed) {
  // SeedableRng::seed_from_u64: a PCG32 sequence fills the 32 key bytes, four at a time.
  uint64_t state = seed;
  for (int i = 0; i < 8; ++i) {
    state = state * 6364136223846793005ULL + 11634580027462260723ULL;
    const uint32_t xorshifted = static_cast<uint32_t>(((state >> 18) ^ state) >> 27);
    const uint32_t rot = static_cast<uint32_t>(state >> 59);
    key_[i] = (xorshifted >> rot) | (xorshifted << ((32 - rot) & 31));
  }
}

void RustStdRng::refill() {
  for (int block = 0; block < 4; ++block) {
    uint32_t in[16] = {0x61707865u, 0x3320646eu, 0x79622d32u, 0x6b206574u,
                       key_[0],     key_[1],     key_[2],     key_[3],
                       key_[4],     key_[5],     key_[6],     key_[7],
                       static_cast<uint32_t>(counter_), static_cast<uint32_t>(counter_ >> 32), 0u, 0u};
    uint32_t s[16];
    std::memcpy(s, in, sizeof(s));
    for (int r = 0; r < rounds_; r += 2) {
      quarter_round(s, 0, 4, 8, 12);
      quarter_round(s, 1, 5, 9, 13);
      quarter_round(s, 2, 6, 10, 14);
      quarter_round(s, 3, 7, 11, 15);
      quarter_round(s, 0, 5, 10, 15);
      quarter_round(s, 1, 6, 11, 12);
      quarter_round(s, 2, 7, 8, 13);
      quarter_round(s, 3, 4, 9, 14);
    }
    for (int i = 0; i < 16; ++i) buffer_[16 * block + i] = s[i] + in[i];
    ++counter_;
  }
}

uint32_t RustStdRng::next_u32() {
  if (index_ >= 64) {
    refill();
    index_ = 0;
  }
  return buffer_[index_++];
}

uint64_t RustStdRng::next_u64() {
  // BlockRng::next_u64: two words, the low one first; a word left at the end of the buffer is the
  // low half and the first word of the next buffer the high half.
  if (index_ < 63) {
    const uint64_t lo = buffer_[index_], hi = buffer_[index_ + 1];
    index_ += 2;
    return hi << 32 | lo;
  }
  if (index_ >= 64) {
    refill();
    index_ = 2;
    return static_cast<uint64_t>(buffer_[1]) << 32 | buffer_[0];
  }
  const uint64_t lo = buffer_[63];
  refill();
  index_ = 1;
  return static_cast<uint64_t>(buffer_[0]) << 32 | lo;
}

uint32_t RustStdRng::gen_range(uint32_t low, uint32_t high) {
  // UniformInt<u32>::sample_single: a widening multiplication, rejected while the low half is
  // above a zone computed from the leading zeros of the range.
  if (!(low < high)) fail("RustStdRng::gen_range: low >= high");
  const uint32_t range = high - low;
  const uint32_t zone = (range << __builtin_clz(range)) - 1u;
  for (;;) {
    const uint64_t m = static_cast<uint64_t>(next_u32()) * range;
    if (static_cast<uint32_t>(m) <= zone) return low + static_cast<uint32_t>(m >> 32);
  }
}

std::vector<int64_t> rust_index_sample(RustStdRng& rng, int64_t length, int64_t amount) {
  if (amount > length) fail("rust_index_sample: more samples than items");
  if (amount < 163 || length > static_cast<int64_t>(std::numeric_limits<uint32_t>::max()))
    fail("rust_index_sample: only the routines rand uses for 163 or more samples of a 32-bit length are implemented");
  const float c = length < 500000 ? 270.0f : 330.0f / 9.0f;
  std::vector<int64_t> out;
  out.reserve(amount);
  if (static_cast<float>(length) < c * static_cast<float>(amount)) {
    // sample_inplace: a partial Fisher-Yates shuffle of 0 .. length - 1
    std::vector<uint32_t> indices(length);
    std::iota(indices.begin(), indices.end(), 0u);
    for (uint32_t i = 0; i < static_cast<uint32_t>(amount); ++i) {
      const uint32_t j = rng.gen_range(i, static_cast<uint32_t>(length));
      std::swap(indices[i], indices[j]);
    }
    for (int64_t i = 0; i < amount; ++i) out.push_back(indices[i]);
  } else {
    // sample_rejection: Uniform::new(0, length) draws, repeated while the index was drawn before
    const uint32_t range = static_cast<uint32_t>(length);
    const uint32_t ints_to_reject = (std::numeric_limits<uint32_t>::max() - range + 1u) % range;
    const uint32_t zone = std::numeric_limits<uint32_t>::max() - ints_to_reject;
    std::unordered_set<uint32_t> seen;
    while (static_cast<int64_t>(out.size()) < amount) {
      uint32_t pos;
      for (;;) {
        const uint64_t m = static_cast<uint64_t>(rng.next_u32()) * range;
        if (static_cast<uint32_t>(m) <= zone) {
          pos = static_cast<uint32_t>(m >> 32);
          break;
        }
      }
      if (seen.insert(pos).second) out.push_back(pos);
    }
  }
  return out;
}

}  // namespace snapatac2
}  // namespace msa
