#include "msa/atac.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <numeric>
#include <set>

#include "msa/common.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace msa {

namespace {
int thread_id() {
#ifdef _OPENMP
  return omp_get_thread_num();
#else
  return 0;
#endif
}

// Chromosome order for parallel work: largest first.
std::vector<int> chrom_order(const FragmentStore& store) {
  std::vector<int> order(store.by_chrom.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(),
            [&](int a, int b) { return store.by_chrom[a].size() > store.by_chrom[b].size(); });
  return order;
}

// Builds a CSR block (cells x n_cols) from sorted (cell << 32 | col) keys.
CsrMatrix block_from_keys(std::vector<uint64_t>& keys, int64_t n_cells, int64_t n_cols) {
  std::sort(keys.begin(), keys.end());
  CsrMatrix m;
  m.n_rows = n_cells;
  m.n_cols = n_cols;
  m.indptr.assign(n_cells + 1, 0);
  size_t i = 0;
  while (i < keys.size()) {
    size_t j = i;
    while (j < keys.size() && keys[j] == keys[i]) ++j;
    const uint32_t cell = static_cast<uint32_t>(keys[i] >> 32);
    m.indices.push_back(static_cast<int32_t>(keys[i] & 0xffffffffULL));
    m.data.push_back(static_cast<float>(j - i));
    m.indptr[cell + 1]++;
    i = j;
  }
  for (int64_t r = 0; r < n_cells; ++r) m.indptr[r + 1] += m.indptr[r];
  std::vector<uint64_t>().swap(keys);
  return m;
}

std::set<std::string> to_set(const std::vector<std::string>& v) { return std::set<std::string>(v.begin(), v.end()); }
}  // namespace

Counting parse_counting(const std::string& s) {
  if (s == "paired-insertion") return Counting::PairedInsertion;
  if (s == "insertion") return Counting::Insertion;
  if (s == "fragment") return Counting::Fragment;
  fail("unknown counting strategy: " + s + " (paired-insertion|insertion|fragment)");
}

std::string counting_name(Counting c) {
  switch (c) {
    case Counting::PairedInsertion: return "paired-insertion";
    case Counting::Insertion: return "insertion";
    case Counting::Fragment: return "fragment";
  }
  return "";
}

Value AtacQc::definition() const {
  Value v = Value::dict();
  v["tsse"] =
      "Per cell, Tn5 insertion sites (fragment start and end-1) within +/-2000 bp of unique transcript TSSs "
      "(strand-aware, chrM excluded) are tallied by offset. TSSe = (insertions at offsets -5..+5 / 11) / "
      "((insertions at the outer 100 bp of each flank) / 200 + 0.1).";
  v["nucleosome_signal"] =
      "Fragments of 147-294 bp divided by fragments shorter than 147 bp (non-mitochondrial; Signac's "
      "definition). 0/0 is reported as 0.";
  v["frac_dup"] = "1 - unique fragments / sum of duplicate counts (column 5).";
  v["frac_mito"] = "Mitochondrial unique fragments / all unique fragments.";
  v["n_fragment"] = "Unique fragments on non-mitochondrial chromosomes.";
  return v;
}

Value AtacQc::definition(const AtacQcColumns& columns) const {
  Value v = definition();
  if (columns.fragments_all)
    v["n_fragment"] = "Unique fragments on every chromosome of the table, the mitochondrial one included (the "
                      "frequency_count of Signac's CountFragments).";
  if (columns.signac_tss)
    v["tsse"] =
        "Signac's TSSEnrichment(fast = TRUE). One TSS per protein-coding gene (start of the gene record on +, its "
        "end on -; none on chrM, Mt, MT). For a TSS at 1-based position T a fragment [start, end) of the file adds "
        "to the centre count when T-498 <= start <= T+499 and when T-498 <= end <= T+502, and to the flank count "
        "when start is in T-998..T-902 or T+903..T+999 and when end is in T-998..T-899 or T+903..T+1002 (the "
        "offsets of Signac's cut-site code on a window of 1,001 bp and two of 100 bp), once for every TSS whose "
        "window holds the end. TSSe = (centre / (flank / 200)) / 1001; a cell without flank counts is divided by "
        "the mean of flank / 200 over the cells of the run. atac_tss_center_insertions and "
        "atac_tss_flank_insertions are these two counts. The library TSSe and the TSS profile keep the other "
        "definition (insertions around unique transcript TSSs).";
  if (columns.signac_nucleosome)
    v["nucleosome_signal"] =
        "Signac's NucleosomeSignal: fragments with 147 < length < 294 divided by fragments with length < 147, on "
        "every chromosome of the table, the mitochondrial one included. A cell without shorter fragments has no "
        "finite value (nan or inf) and fails a threshold.";
  return v;
}

AtacQc compute_atac_qc(const FragmentStore& store, const Annotation& anno, const AtacQcOptions& opt, int threads) {
  const int64_t n_cells = store.n_cells;
  const size_t n_chroms = store.chroms.size();
  const int T = std::max(1, threads);
  const int64_t W = opt.tss_half_window;
  const int64_t P = 2 * W + 1;

  // TSS per chromosome, sorted by position.
  const auto tss_excl = to_set(opt.tss_exclude_chroms);
  std::vector<std::vector<std::pair<int64_t, bool>>> tss(n_chroms);
  size_t n_tss = 0;
  for (const auto& t : anno.tss) {
    if (t.chrom < 0 || static_cast<size_t>(t.chrom) >= n_chroms) continue;
    if (tss_excl.count(store.chroms.names[t.chrom])) continue;
    tss[t.chrom].emplace_back(t.pos, t.forward);
    ++n_tss;
  }
  for (auto& v : tss) std::sort(v.begin(), v.end());

  // Signac's TSSEnrichment: one TSS per gene of the chosen type, 1-based, sorted (equal positions kept).
  std::vector<std::vector<int64_t>> gene_tss(n_chroms);
  size_t n_gene_tss = 0;
  if (opt.signac_tss) {
    const auto excl = to_set(opt.signac_tss_exclude_chroms);
    for (const auto& g : anno.genes) {
      if (g.type != opt.signac_gene_type || g.chrom < 0 || static_cast<size_t>(g.chrom) >= n_chroms) continue;
      if (excl.count(store.chroms.names[g.chrom])) continue;
      gene_tss[g.chrom].push_back(g.strand == '-' ? g.end : g.start + 1);
      ++n_gene_tss;
    }
    for (auto& v : gene_tss) std::sort(v.begin(), v.end());
  }

  struct Acc {
    std::vector<int64_t> nfrag, nmito, nreads, center, flank, nfr, mono;
    std::vector<int64_t> s_center, s_flank, s_nfr, s_mono;
    std::vector<int64_t> hist, profile;
    uint64_t ins_total = 0, ins_near = 0;
  };
  std::vector<Acc> acc(T);
  for (auto& a : acc) {
    if (opt.signac_tss) {
      a.s_center.assign(n_cells, 0);
      a.s_flank.assign(n_cells, 0);
    }
    if (opt.signac_nucleosome) {
      a.s_nfr.assign(n_cells, 0);
      a.s_mono.assign(n_cells, 0);
    }
    a.nfrag.assign(n_cells, 0);
    a.nmito.assign(n_cells, 0);
    a.nreads.assign(n_cells, 0);
    a.center.assign(n_cells, 0);
    a.flank.assign(n_cells, 0);
    a.nfr.assign(n_cells, 0);
    a.mono.assign(n_cells, 0);
    a.hist.assign(opt.size_hist_max + 1, 0);
    a.profile.assign(P, 0);
  }
  std::vector<std::vector<uint32_t>> per_chrom(n_chroms);
  const auto order = chrom_order(store);
  std::atomic<size_t> next{0};
#pragma omp parallel num_threads(T)
  {
    Acc& a = acc[thread_id()];
    for (;;) {
      const size_t k = next++;
      if (k >= order.size()) break;
      const int c = order[k];
      const auto& frags = store.by_chrom[c];
      if (frags.empty()) continue;
      const bool mito = is_mito_chrom(store.chroms.names[c]);
      std::vector<uint32_t> chrom_counts(n_cells, 0);
      const auto& tc = tss[c];
      auto add_insertion = [&](int64_t x, uint32_t cell) {
        ++a.ins_total;
        auto it = std::lower_bound(tc.begin(), tc.end(), std::make_pair(x - W, false));
        bool near = false;
        for (; it != tc.end() && it->first <= x + W; ++it) {
          near = true;
          const int64_t off = it->second ? x - it->first : it->first - x;
          const int64_t idx = off + W;
          a.profile[idx]++;
          if (off >= -opt.tss_center_half && off <= opt.tss_center_half) a.center[cell]++;
          if (idx < opt.tss_flank || idx >= P - opt.tss_flank) a.flank[cell]++;
        }
        if (near) ++a.ins_near;
      };
      const auto& gt = gene_tss[c];
      // TSSs with lo <= position <= hi.
      auto tss_between = [&](int64_t lo, int64_t hi) -> int64_t {
        if (hi < lo) return 0;
        return std::upper_bound(gt.begin(), gt.end(), hi) - std::lower_bound(gt.begin(), gt.end(), lo);
      };
      for (const auto& f : frags) {
        const uint32_t cell = f.cell;
        chrom_counts[cell]++;
        a.nreads[cell] += f.count;
        if (opt.signac_nucleosome) {
          if (f.length < 147) a.s_nfr[cell]++;
          else if (f.length > 147 && f.length < 294) a.s_mono[cell]++;
        }
        if (opt.signac_tss && !gt.empty()) {
          // The file's start s and end e of the fragment; T the 1-based TSS. Signac reads the fragments that
          // overlap a window [rs, rs + w - 1] and keeps an end x when 0 < x - (rs + 1) <= w.
          const int64_t s = f.start, e = f.end();
          auto first = std::lower_bound(gt.begin(), gt.end(), s - 1002);
          if (first != gt.end() && *first <= e + 998) {
            a.s_center[cell] += tss_between(s - 499, s + 498) + tss_between(std::max(e - 502, s - 499), e + 498);
            a.s_flank[cell] += tss_between(s + 902, s + 998) + tss_between(std::max(e + 899, s + 902), e + 998) +
                               tss_between(s - 999, s - 903) + tss_between(std::max(e - 1002, s - 999), e - 903);
          }
        }
        if (mito) {
          a.nmito[cell]++;
          continue;
        }
        a.nfrag[cell]++;
        const int64_t len = f.length;
        if (len < opt.nfr_max) {
          a.nfr[cell]++;
        } else if (len <= opt.mono_max) {
          a.mono[cell]++;
        }
        a.hist[len <= opt.size_hist_max ? len : 0]++;
        if (!tc.empty()) {
          add_insertion(f.start, cell);
          add_insertion(f.end() - 1, cell);
        }
      }
      per_chrom[c] = std::move(chrom_counts);
    }
  }
  AtacQc q;
  q.n_tss = n_tss;
  q.n_fragment.assign(n_cells, 0);
  q.n_mito.assign(n_cells, 0);
  q.n_reads.assign(n_cells, 0);
  q.tss_center.assign(n_cells, 0);
  q.tss_flank.assign(n_cells, 0);
  q.n_nfr.assign(n_cells, 0);
  q.n_mono.assign(n_cells, 0);
  q.size_hist.assign(opt.size_hist_max + 1, 0);
  q.tss_profile.assign(P, 0);
  uint64_t ins_total = 0, ins_near = 0;
  for (const auto& a : acc) {
    for (int64_t i = 0; i < n_cells; ++i) {
      q.n_fragment[i] += a.nfrag[i];
      q.n_mito[i] += a.nmito[i];
      q.n_reads[i] += a.nreads[i];
      q.tss_center[i] += a.center[i];
      q.tss_flank[i] += a.flank[i];
      q.n_nfr[i] += a.nfr[i];
      q.n_mono[i] += a.mono[i];
    }
    for (size_t j = 0; j < q.size_hist.size(); ++j) q.size_hist[j] += a.hist[j];
    for (int64_t j = 0; j < P; ++j) q.tss_profile[j] += a.profile[j];
    ins_total += a.ins_total;
    ins_near += a.ins_near;
  }
  q.frac_dup.resize(n_cells);
  q.frac_mito.resize(n_cells);
  q.tsse.resize(n_cells);
  q.nucleosome_signal.resize(n_cells);
  const double center_w = 2.0 * opt.tss_center_half + 1.0;
  const double flank_w = 2.0 * opt.tss_flank;
  for (int64_t i = 0; i < n_cells; ++i) {
    const double uniq = static_cast<double>(q.n_fragment[i] + q.n_mito[i]);
    q.frac_dup[i] = q.n_reads[i] > 0 ? 1.0 - uniq / q.n_reads[i] : 0.0;
    q.frac_mito[i] = uniq > 0 ? q.n_mito[i] / uniq : 0.0;
    q.tsse[i] = (q.tss_center[i] / center_w) / (q.tss_flank[i] / flank_w + opt.tss_pseudocount);
    q.nucleosome_signal[i] = q.n_nfr[i] > 0 ? static_cast<double>(q.n_mono[i]) / q.n_nfr[i] : 0.0;
  }
  {
    int64_t center = 0, flank = 0;
    for (int64_t j = W - opt.tss_center_half; j <= W + opt.tss_center_half; ++j) center += q.tss_profile[j];
    for (int64_t j = 0; j < opt.tss_flank; ++j) flank += q.tss_profile[j] + q.tss_profile[P - 1 - j];
    q.library_tsse = (center / center_w) / (flank / flank_w + opt.tss_pseudocount);
    q.frac_insertions_near_tss = ins_total ? static_cast<double>(ins_near) / ins_total : 0.0;
  }
  if (opt.signac_nucleosome) {
    q.signac_n_nfr.assign(n_cells, 0);
    q.signac_n_mono.assign(n_cells, 0);
    for (const auto& a : acc)
      for (int64_t i = 0; i < n_cells; ++i) {
        q.signac_n_nfr[i] += a.s_nfr[i];
        q.signac_n_mono[i] += a.s_mono[i];
      }
    q.signac_nucleosome_signal.resize(n_cells);
    // mononucleosomal / nucleosome_free as R divides: 0/0 is NaN, n/0 infinite.
    for (int64_t i = 0; i < n_cells; ++i)
      q.signac_nucleosome_signal[i] = static_cast<double>(q.signac_n_mono[i]) / static_cast<double>(q.signac_n_nfr[i]);
  }
  if (opt.signac_tss) {
    q.signac_n_tss = n_gene_tss;
    q.signac_tss_center.assign(n_cells, 0);
    q.signac_tss_flank.assign(n_cells, 0);
    for (const auto& a : acc)
      for (int64_t i = 0; i < n_cells; ++i) {
        q.signac_tss_center[i] += a.s_center[i];
        q.signac_tss_flank[i] += a.s_flank[i];
      }
    // flank.mean <- flank.counts / 200; cells without flank counts take the mean over all cells;
    // (center.counts / flank.mean) / 1001, with 0/0 set to 0.
    double sum = 0;
    for (int64_t i = 0; i < n_cells; ++i) sum += q.signac_tss_flank[i] / 200.0;
    const double mean = n_cells > 0 ? sum / static_cast<double>(n_cells) : 0.0;
    q.signac_tsse.resize(n_cells);
    for (int64_t i = 0; i < n_cells; ++i) {
      const double flank_mean = q.signac_tss_flank[i] == 0 ? mean : q.signac_tss_flank[i] / 200.0;
      double norm = static_cast<double>(q.signac_tss_center[i]) / flank_mean;
      if (std::isnan(norm)) norm = 0.0;
      q.signac_tsse[i] = norm / 1001.0;
    }
  }
  // Per-chromosome counts as a sparse cells x chromosomes matrix.
  std::vector<Triplet> trip;
  for (size_t c = 0; c < n_chroms; ++c) {
    if (per_chrom[c].empty()) continue;
    for (int64_t i = 0; i < n_cells; ++i)
      if (per_chrom[c][i]) trip.push_back({i, static_cast<int32_t>(c), static_cast<float>(per_chrom[c][i])});
  }
  q.per_chrom = csr_from_triplets(n_cells, static_cast<int64_t>(n_chroms), std::move(trip));
  return q;
}

RegionMatrix tile_matrix(const FragmentStore& store, const TileOptions& opt, int threads) {
  const int64_t n_cells = store.n_cells;
  const size_t n_chroms = store.chroms.size();
  const auto excl = to_set(opt.exclude_chroms);
  const int64_t B = opt.bin_size;
  std::vector<int64_t> n_bins(n_chroms, 0);
  for (size_t c = 0; c < n_chroms; ++c)
    if (!excl.count(store.chroms.names[c])) n_bins[c] = (store.chroms.lengths[c] + B - 1) / B;
  std::vector<CsrMatrix> blocks(n_chroms);
  const auto order = chrom_order(store);
  std::atomic<size_t> next{0};
  std::atomic<uint64_t> beyond{0};
#pragma omp parallel num_threads(std::max(1, threads))
  {
    for (;;) {
      const size_t k = next++;
      if (k >= order.size()) break;
      const int c = order[k];
      const int64_t nb = n_bins[c];
      if (nb == 0) continue;
      const auto& frags = store.by_chrom[c];
      std::vector<uint64_t> keys;
      keys.reserve(frags.size() * (opt.counting == Counting::Fragment ? 1 : 2));
      uint64_t out_of_range = 0;
      for (const auto& f : frags) {
        const int64_t b1 = f.start / B;
        const int64_t b2 = (f.end() - 1) / B;
        if (b2 >= nb) {
          ++out_of_range;
          continue;
        }
        const uint64_t base = static_cast<uint64_t>(f.cell) << 32;
        switch (opt.counting) {
          case Counting::PairedInsertion:
            keys.push_back(base | static_cast<uint64_t>(b1));
            if (b2 != b1) keys.push_back(base | static_cast<uint64_t>(b2));
            break;
          case Counting::Insertion:
            keys.push_back(base | static_cast<uint64_t>(b1));
            keys.push_back(base | static_cast<uint64_t>(b2));
            break;
          case Counting::Fragment:
            for (int64_t b = b1; b <= b2; ++b) keys.push_back(base | static_cast<uint64_t>(b));
            break;
        }
      }
      beyond += out_of_range;
      blocks[c] = block_from_keys(keys, n_cells, nb);
    }
  }
  if (beyond > 0) log_warn("tile matrix: " + std::to_string(beyond.load()) + " fragments beyond chromosome ends skipped");
  RegionMatrix out;
  std::vector<CsrMatrix> ordered;
  for (size_t c = 0; c < n_chroms; ++c) {
    if (n_bins[c] == 0) continue;
    if (blocks[c].n_rows == 0) blocks[c] = CsrMatrix::zeros(n_cells, n_bins[c]);
    ordered.push_back(std::move(blocks[c]));
    for (int64_t b = 0; b < n_bins[c]; ++b) {
      const int64_t s = b * B, e = std::min(s + B, store.chroms.lengths[c]);
      out.chrom.push_back(static_cast<int>(c));
      out.start.push_back(s);
      out.end.push_back(e);
      out.names.push_back(store.chroms.names[c] + ":" + std::to_string(s) + "-" + std::to_string(e));
    }
  }
  out.counts = hstack_consume(ordered);
  return out;
}

RegionMatrix region_matrix(const FragmentStore& store, const std::vector<Interval>& regions_in, Counting counting,
                           int threads) {
  const int64_t n_cells = store.n_cells;
  const size_t n_chroms = store.chroms.size();
  std::vector<Interval> regions = regions_in;
  std::stable_sort(regions.begin(), regions.end(), [](const Interval& a, const Interval& b) {
    return a.chrom != b.chrom ? a.chrom < b.chrom : a.start < b.start;
  });
  // Contiguous id range per chromosome.
  std::vector<int64_t> first(n_chroms + 1, 0);
  for (const auto& r : regions) first[r.chrom + 1]++;
  for (size_t c = 0; c < n_chroms; ++c) first[c + 1] += first[c];
  IntervalIndex index(regions, n_chroms);
  std::vector<CsrMatrix> blocks(n_chroms);
  const auto order = chrom_order(store);
  std::atomic<size_t> next{0};
#pragma omp parallel num_threads(std::max(1, threads))
  {
    std::vector<uint32_t> hits;
    for (;;) {
      const size_t k = next++;
      if (k >= order.size()) break;
      const int c = order[k];
      const int64_t n_local = first[c + 1] - first[c];
      if (n_local == 0) continue;
      const uint64_t off = static_cast<uint64_t>(first[c]);
      std::vector<uint64_t> keys;
      for (const auto& f : store.by_chrom[c]) {
        const uint64_t base = static_cast<uint64_t>(f.cell) << 32;
        hits.clear();
        if (counting == Counting::Fragment) {
          // Every region overlapping [start, end): point queries at both ends catch regions
          // containing an end; regions strictly inside the fragment are found via the index
          // bins spanned by the fragment.
          const int64_t a = f.start, b = f.end();
          index.query(c, a, [&](uint32_t id) { hits.push_back(id); });
          index.query(c, b - 1, [&](uint32_t id) { hits.push_back(id); });
          auto lo = std::lower_bound(regions.begin() + first[c], regions.begin() + first[c + 1], a,
                                     [](const Interval& r, int64_t v) { return r.start < v; });
          for (; lo != regions.begin() + first[c + 1] && lo->start < b; ++lo)
            hits.push_back(static_cast<uint32_t>(lo - regions.begin()));
          std::sort(hits.begin(), hits.end());
          hits.erase(std::unique(hits.begin(), hits.end()), hits.end());
          for (uint32_t id : hits) keys.push_back(base | (id - off));
        } else {
          index.query(c, f.start, [&](uint32_t id) { hits.push_back(id); });
          const size_t n_first = hits.size();
          index.query(c, f.end() - 1, [&](uint32_t id) { hits.push_back(id); });
          if (counting == Counting::PairedInsertion) {
            std::sort(hits.begin(), hits.end());
            hits.erase(std::unique(hits.begin(), hits.end()), hits.end());
          }
          (void)n_first;
          for (uint32_t id : hits) keys.push_back(base | (id - off));
        }
      }
      blocks[c] = block_from_keys(keys, n_cells, n_local);
    }
  }
  RegionMatrix out;
  std::vector<CsrMatrix> ordered;
  for (size_t c = 0; c < n_chroms; ++c) {
    const int64_t n_local = first[c + 1] - first[c];
    if (n_local == 0) continue;
    if (blocks[c].n_rows == 0) blocks[c] = CsrMatrix::zeros(n_cells, n_local);
    ordered.push_back(std::move(blocks[c]));
  }
  out.counts = ordered.empty() ? CsrMatrix::zeros(n_cells, 0) : hstack_consume(ordered);
  for (const auto& r : regions) {
    out.chrom.push_back(r.chrom);
    out.start.push_back(r.start);
    out.end.push_back(r.end);
    out.names.push_back(r.name.empty() ? interval_name(r, store.chroms) : r.name);
  }
  return out;
}

std::vector<Interval> gene_regions(const Annotation& anno, const ChromSizes& chroms, int64_t upstream,
                                   int64_t downstream, bool include_gene_body) {
  std::vector<Interval> out;
  out.reserve(anno.genes.size());
  for (const auto& g : anno.genes) {
    Interval iv;
    iv.chrom = g.chrom;
    const bool fwd = g.strand != '-';
    if (include_gene_body) {
      iv.start = fwd ? g.start - upstream : g.start - downstream;
      iv.end = fwd ? g.end + downstream : g.end + upstream;
    } else {
      const int64_t tss = fwd ? g.start : g.end - 1;
      iv.start = fwd ? tss - upstream : tss - downstream;
      iv.end = fwd ? tss + downstream + 1 : tss + upstream + 1;
    }
    iv.start = std::max<int64_t>(0, iv.start);
    iv.end = std::min<int64_t>(chroms.lengths[g.chrom], iv.end);
    if (iv.end <= iv.start) continue;
    iv.name = g.name;
    out.push_back(iv);
  }
  return out;
}

FripResult compute_frip(const FragmentStore& store, const std::vector<Interval>& regions_in, int threads) {
  const int64_t n_cells = store.n_cells;
  const size_t n_chroms = store.chroms.size();
  std::vector<Interval> regions = regions_in;
  std::stable_sort(regions.begin(), regions.end(), [](const Interval& a, const Interval& b) {
    return a.chrom != b.chrom ? a.chrom < b.chrom : a.start < b.start;
  });
  std::vector<int64_t> first(n_chroms + 1, 0);
  for (const auto& r : regions) first[r.chrom + 1]++;
  for (size_t c = 0; c < n_chroms; ++c) first[c + 1] += first[c];
  // Maximum region length bounds the backward search for overlaps.
  int64_t max_len = 0;
  for (const auto& r : regions) max_len = std::max(max_len, r.end - r.start);
  IntervalIndex index(regions, n_chroms);
  const int T = std::max(1, threads);
  std::vector<std::vector<int64_t>> in_frag(T, std::vector<int64_t>(n_cells, 0)),
      tot_frag(T, std::vector<int64_t>(n_cells, 0)), in_ins(T, std::vector<int64_t>(n_cells, 0));
  const auto order = chrom_order(store);
  std::atomic<size_t> next{0};
#pragma omp parallel num_threads(T)
  {
    const int t = thread_id();
    for (;;) {
      const size_t k = next++;
      if (k >= order.size()) break;
      const int c = order[k];
      const auto rb = regions.begin() + first[c], re = regions.begin() + first[c + 1];
      for (const auto& f : store.by_chrom[c]) {
        tot_frag[t][f.cell]++;
        if (rb == re) continue;
        bool a_in = false, b_in = false;
        index.query(c, f.start, [&](uint32_t) { a_in = true; });
        index.query(c, f.end() - 1, [&](uint32_t) { b_in = true; });
        in_ins[t][f.cell] += a_in + b_in;
        bool overlap = a_in || b_in;
        if (!overlap) {
          // A region strictly inside the fragment.
          auto lo = std::lower_bound(rb, re, static_cast<int64_t>(f.start),
                                     [](const Interval& r, int64_t v) { return r.start < v; });
          overlap = lo != re && lo->start < f.end();
        }
        if (overlap) in_frag[t][f.cell]++;
      }
    }
  }
  FripResult r;
  r.frip.assign(n_cells, 0.0);
  r.frac_insertions_in_regions.assign(n_cells, 0.0);
  r.n_fragments_in_regions.assign(n_cells, 0);
  for (int64_t i = 0; i < n_cells; ++i) {
    int64_t a = 0, b = 0, c = 0;
    for (int t = 0; t < T; ++t) {
      a += in_frag[t][i];
      b += tot_frag[t][i];
      c += in_ins[t][i];
    }
    r.n_fragments_in_regions[i] = a;
    r.frip[i] = b ? static_cast<double>(a) / b : 0.0;
    r.frac_insertions_in_regions[i] = b ? static_cast<double>(c) / (2.0 * b) : 0.0;
  }
  (void)max_len;
  return r;
}

}  // namespace msa
