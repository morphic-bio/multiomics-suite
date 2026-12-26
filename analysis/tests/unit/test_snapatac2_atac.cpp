#include "test.hpp"

#include <cmath>
#include <cstring>
#include <numeric>

#include "msa/numerics.hpp"

#include "msa/snapatac2_atac.hpp"

// Small checks of the SnapATAC2-style ATAC chain. The comparisons with SnapATAC2 itself are in
// tests/python/test_snapatac2_compat.py (reference files written by the package).

namespace sa = msa::snapatac2;

namespace {
msa::ChromSizes table(const std::vector<std::pair<std::string, int64_t>>& rows) {
  msa::ChromSizes c;
  for (const auto& r : rows) c.add(r.first, r.second);
  return c;
}

msa::CsrMatrix dense_to_csr(const std::vector<std::vector<float>>& rows) {
  std::vector<msa::Triplet> t;
  for (size_t i = 0; i < rows.size(); ++i)
    for (size_t j = 0; j < rows[i].size(); ++j)
      if (rows[i][j] != 0.0f) t.push_back({static_cast<int64_t>(i), static_cast<int32_t>(j), rows[i][j]});
  return msa::csr_from_triplets(static_cast<int64_t>(rows.size()), static_cast<int64_t>(rows[0].size()), t);
}

msa::GroupPeaks group(const std::string& name, const std::vector<std::tuple<int, int64_t, int64_t, double, int64_t>>& rows) {
  msa::GroupPeaks g;
  g.group = name;
  for (const auto& r : rows) {
    msa::NarrowPeak p;
    p.chrom = std::get<0>(r);
    p.start = std::get<1>(r);
    p.end = std::get<2>(r);
    p.neglog10p = std::get<3>(r);
    p.summit = p.start + std::get<4>(r);
    g.peaks.push_back(p);
  }
  return g;
}

std::vector<std::string> names(const sa::MergedPeaks& m) {
  std::vector<std::string> v;
  for (const auto& p : m.peaks) v.push_back(p.name);
  return v;
}

// A store of two cells on chrA (100,000 bp) and chrB (50,000 bp): the fragments of
// validation/snapatac2_compat/blackbox_points.py.
msa::FragmentStore toy_store() {
  msa::FragmentStore s;
  s.chroms = table({{"chrA", 100000}, {"chrB", 50000}});
  s.n_cells = 2;
  s.by_chrom.resize(2);
  const std::vector<std::tuple<int, int32_t, int32_t, uint32_t>> rows = {
      {0, 10100, 10200, 0}, {0, 10300, 10400, 0}, {0, 20100, 20200, 0}, {0, 30100, 30200, 0}, {0, 40100, 40200, 0},
      {0, 41500, 41600, 0}, {0, 41600, 41700, 0}, {0, 40600, 40700, 0}, {1, 5100, 5200, 0},   {0, 7990, 8001, 0},
      {0, 7900, 8000, 0},   {0, 11998, 12050, 0}, {0, 11999, 12050, 0}, {0, 31000, 31050, 0}, {0, 32998, 33050, 0},
      {0, 32999, 33050, 0}, {0, 30000, 30050, 0}, {0, 29990, 30000, 0}, {0, 60000, 60010, 0}, {0, 59990, 60000, 0},
      {0, 10, 20, 0},       {0, 99950, 99990, 0}, {0, 10500, 10600, 1}, {0, 20300, 20400, 1}, {0, 20500, 20600, 1}};
  for (const auto& r : rows) {
    msa::StoredFragment f;
    f.start = std::get<1>(r);
    f.length = static_cast<uint16_t>(std::get<2>(r) - std::get<1>(r));
    f.cell = std::get<3>(r);
    f.count = 1;
    s.by_chrom[std::get<0>(r)].push_back(f);
  }
  for (auto& v : s.by_chrom)
    std::sort(v.begin(), v.end(), [](const msa::StoredFragment& a, const msa::StoredFragment& b) { return a.start < b.start; });
  return s;
}

sa::Transcript transcript(const std::string& chrom, int64_t start, int64_t end, char strand, const std::string& gene,
                          const std::string& id) {
  sa::Transcript t;
  t.chrom = chrom;
  t.left = start - 1;
  t.right = end - 1;
  t.strand = strand;
  t.gene_name = gene;
  t.gene_id = gene + "_id";
  t.transcript_id = id;
  return t;
}

std::vector<sa::Transcript> toy_transcripts() {
  return {transcript("chrA", 10001, 12000, '+', "G1", "T1"),  transcript("chrA", 10001, 12000, '+', "G2", "T2"),
          transcript("chrA", 20001, 21000, '+', "G3", "T3"),  transcript("chrA", 30001, 31000, '-', "G4", "T4"),
          transcript("chrA", 30001, 31000, '-', "G4", "T5"),  transcript("chrA", 40001, 41000, '+', "G5", "T6"),
          transcript("chrA", 40501, 42000, '+', "G5", "T7"),  transcript("chrB", 5001, 6000, '-', "G6", "T8"),
          transcript("chrA", 60001, 60001, '+', "G7", "T9"),  transcript("chrA", 1001, 1500, '+', "G8", "T10"),
          transcript("chrA", 99001, 99900, '-', "G9", "T11")};
}
}  // namespace

TEST(snapatac2_sequences_in_byte_order) {
  const msa::ChromSizes c = sa::byte_ordered(table({{"chr1", 5}, {"chr2", 6}, {"chr10", 7}, {"chrX", 8}, {"chrM", 9}}));
  CHECK(c.names == std::vector<std::string>({"chr1", "chr10", "chr2", "chrM", "chrX"}));
  CHECK(c.lengths == std::vector<int64_t>({5, 7, 6, 9, 8}));
  CHECK_EQ(c.find("chr2"), 2);
}

TEST(snapatac2_rust_generator) {
  // rand_chacha's test of the 20-round generator with a zero key (the vectors of the ChaCha20 RFC draft)
  const uint8_t zero[32] = {0};
  sa::RustStdRng chacha20(zero, 20);
  const uint32_t expected[16] = {0xade0b876, 0x903df1a0, 0xe56a5d40, 0x28bd8653, 0xb819d2bd, 0x1aed8da0, 0xccef36a8,
                                 0xc70d778b, 0x7c5941da, 0x8d485751, 0x3fe02477, 0x374ad8b8, 0xf4b8436a, 0x1ca11815,
                                 0x69b687c3, 0x8665eeb2};
  for (uint32_t e : expected) CHECK_EQ(chacha20.next_u32(), e);
  CHECK_EQ(chacha20.next_u32(), 0xbee7079fu);  // the first word of the second block
  // rand's test of StdRng (12 rounds): the first 64-bit output for this key
  const uint8_t key[32] = {1, 0, 0, 0, 23, 0, 0, 0, 200, 1, 0, 0, 210, 30, 0, 0};
  sa::RustStdRng std_rng(key);
  CHECK_EQ(std_rng.next_u64(), 10719222850664546238ULL);
  // gen_range stays inside its range
  sa::RustStdRng a(7);
  for (int i = 0; i < 1000; ++i) {
    const uint32_t v = a.gen_range(10, 13);
    CHECK(v >= 10 && v < 13);
  }
}

TEST(snapatac2_index_sample_of_multi_spectral) {
  // The 2,000 of 2,718 cells that multi_spectral samples (seed 2023): with these cells the library's
  // joint eigenvalues equal SnapATAC2's to 2e-14 on the PBMC reference run, with any other 2,000 they
  // differ from 3e-4 (validation/snapatac2_compat/joint_norm_check.py).
  sa::RustStdRng rng(2023);
  const std::vector<int64_t> s = sa::rust_index_sample(rng, 2718, 2000);
  CHECK_EQ(s.size(), size_t{2000});
  const std::vector<int64_t> head = {465, 2055, 1066, 306, 2532, 773, 585, 1319};
  CHECK(std::vector<int64_t>(s.begin(), s.begin() + 8) == head);
  std::vector<int64_t> sorted = s;
  std::sort(sorted.begin(), sorted.end());
  CHECK(std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end());
  CHECK(sorted.front() >= 0 && sorted.back() < 2718);
}

TEST(snapatac2_select_features_rule) {
  // column sums 0 5 3 3 0 9 1 7 3 2: the two columns without counts go; of the other eight, sorted
  // ascending (6, 9, 2, 3, 8, 1, 7, 5), int(0.2 * 8) = 1 is cut at each end; the highest four of the
  // rest, taken from the top, are 7, 1, 8, 3 (of the three columns with a sum of 3 the two that sort last).
  std::vector<std::vector<float>> rows(2, std::vector<float>(10, 0.0f));
  const float sums[10] = {0, 5, 3, 3, 0, 9, 1, 7, 3, 2};
  for (int j = 0; j < 10; ++j) {
    rows[0][j] = sums[j] > 1 ? 1.0f : sums[j];
    rows[1][j] = sums[j] > 1 ? sums[j] - 1.0f : 0.0f;
  }
  sa::SelectFeaturesOptions o;
  o.n_features = 4;
  o.filter_lower_quantile = 0.2;
  o.filter_upper_quantile = 0.2;
  const sa::SelectFeatures s = sa::select_features(dense_to_csr(rows), o);
  CHECK_EQ(s.n_nonzero, int64_t{8});
  CHECK_EQ(s.n_selected, int64_t{4});
  CHECK(s.selected == std::vector<uint8_t>({0, 1, 0, 1, 0, 0, 0, 1, 1, 0}));
  // the defaults keep every column with counts here: 0.005 * 8 rounds down to no column
  const sa::SelectFeatures d = sa::select_features(dense_to_csr(rows));
  CHECK_EQ(d.n_selected, int64_t{8});
}

TEST(snapatac2_merge_peaks_rules) {
  // The cases of validation/snapatac2_compat/blackbox_points.py with SnapATAC2's own results.
  const msa::ChromSizes c = sa::byte_ordered(table({{"chr1", 1000000}, {"chr10", 1000000}, {"chr2", 1000000}, {"chrX", 3000}}));
  const int chr1 = c.find("chr1"), chr10 = c.find("chr10"), chr2 = c.find("chr2"), chrX = c.find("chrX");
  // windows that touch are one cluster (rows by decreasing P) and both are kept
  CHECK(names(sa::merge_peaks({group("g", {{chr1, 10000, 10400, 3.0, 100}, {chr1, 10501, 10900, 9.0, 100}})}, c)) ==
        std::vector<std::string>({"chr1:10351-10852", "chr1:9850-10351"}));
  // one base apart: two clusters, in the order of the positions
  CHECK(names(sa::merge_peaks({group("g", {{chr1, 10000, 10400, 3.0, 100}, {chr1, 10502, 10900, 9.0, 100}})}, c)) ==
        std::vector<std::string>({"chr1:9850-10351", "chr1:10352-10853"}));
  // windows that share one base: the higher P is kept
  CHECK(names(sa::merge_peaks({group("g", {{chr1, 10000, 10400, 3.0, 100}, {chr1, 10500, 10900, 9.0, 100}})}, c)) ==
        std::vector<std::string>({"chr1:10350-10851"}));
  // a chain whose middle window is the lowest: the outer two, by decreasing P
  CHECK(names(sa::merge_peaks({group("g", {{chr1, 10000, 10400, 3.0, 100}, {chr1, 10300, 10700, 1.0, 100}, {chr1, 10600, 11000, 5.0, 100}})}, c)) ==
        std::vector<std::string>({"chr1:10450-10951", "chr1:9850-10351"}));
  // equal P: the last window in sorted order
  CHECK(names(sa::merge_peaks({group("g", {{chr1, 10000, 10400, 4.0, 100}, {chr1, 10100, 10500, 4.0, 100}})}, c)) ==
        std::vector<std::string>({"chr1:9950-10451"}));
  CHECK(names(sa::merge_peaks({group("g", {{chr1, 10000, 10400, 4.0, 100}, {chr1, 10100, 10500, 4.0, 100}, {chr1, 10200, 10600, 4.0, 100}})}, c)) ==
        std::vector<std::string>({"chr1:10050-10551"}));
  // sequences in byte order, windows cut at 0 and at the sequence end; group columns
  const sa::MergedPeaks m = sa::merge_peaks(
      {group("a", {{chr2, 500, 900, 4.0, 100}, {chr10, 500, 900, 4.0, 100}, {chr1, 500, 900, 4.0, 100}}),
       group("b", {{chrX, 0, 300, 4.0, 100}, {chrX, 2700, 3000, 4.0, 200}, {chr1, 100, 300, 2.0, 0}})},
      c);
  CHECK(names(m) == std::vector<std::string>({"chr1:350-851", "chr10:350-851", "chr2:350-851", "chrX:0-351", "chrX:2650-3000"}));
  CHECK(m.in_group[0] == std::vector<uint8_t>({1, 1, 1, 0, 0}));
  CHECK(m.in_group[1] == std::vector<uint8_t>({0, 0, 0, 1, 1}));
  CHECK_EQ(m.n_candidates, size_t{6});
}

TEST(snapatac2_knn_rows_and_graph) {
  // five points on a line; cell 2 is a copy of cell 1
  msa::DenseMatrix e(5, 1);
  const double x[5] = {0.0, 1.0, 1.0, 3.0, 7.0};
  for (int i = 0; i < 5; ++i) e.at(i, 0) = x[i];
  const sa::Knn k = sa::knn(e, 2);
  CHECK(k.indptr == std::vector<int64_t>({0, 2, 4, 6, 8, 10}));
  CHECK(k.indices == std::vector<int32_t>({1, 2, 0, 2, 0, 1, 1, 2, 1, 3}));
  CHECK_NEAR(k.dist[0], 1.0, 0.0);
  CHECK_NEAR(k.dist[3], 0.0, 0.0);  // cell 1 to its copy
  CHECK_NEAR(k.dist[8], 6.0, 0.0);  // cell 4 to cell 1: of cells 1 and 2 at the same distance the lower index is kept
  // rows 3 and 4 have cells 1 and 2 at the same distance; only row 4 has them across the last place
  CHECK_EQ(k.ties_at_cut, int64_t{1});
  const sa::LeidenGraph g = sa::leiden_graph(k);
  // entries at distance 0 are not edges: 10 stored entries, 2 of them between the two copies
  CHECK_EQ(g.source.size(), size_t{8});
  CHECK(g.source == std::vector<int32_t>({0, 0, 1, 2, 3, 3, 4, 4}));
  CHECK(g.target == std::vector<int32_t>({1, 2, 0, 0, 1, 2, 1, 3}));
}

TEST(snapatac2_gene_matrix_rules) {
  // SnapATAC2's own result for these fragments and transcripts (blackbox_points.py):
  // G1..G9 for cell 0: 4 4 1 4 4 1 1 1 1; for cell 1: 1 1 2 0 0 0 0 0 0.
  const sa::GeneMatrix g = sa::gene_matrix(toy_store(), toy_transcripts());
  CHECK(g.genes == std::vector<std::string>({"G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9"}));
  CHECK_EQ(g.counts.n_rows, int64_t{2});
  CHECK(g.counts.indptr == std::vector<int64_t>({0, 9, 12}));
  CHECK(g.counts.indices == std::vector<int32_t>({0, 1, 2, 3, 4, 5, 6, 7, 8, 0, 1, 2}));
  CHECK(g.counts.data == std::vector<float>({4, 4, 1, 4, 4, 1, 1, 1, 1, 1, 1, 2}));
}

TEST(snapatac2_qc_counts_and_filter) {
  // two cells; cell 0 has 22 fragments on chrA and 1 on chrB, cell 1 has 3 on chrA
  const msa::FragmentStore store = toy_store();
  sa::QcOptions o;
  o.min_num_fragments = 2;
  o.min_counts = 4;
  o.min_tsse = 0.0;
  o.mito = {"chrB"};
  const sa::Qc q = sa::qc(store, {"zz", "aa"}, {30, 3}, toy_transcripts(), o);
  CHECK(q.n_fragment == std::vector<int64_t>({21, 3}));
  CHECK(q.n_mito == std::vector<int64_t>({1, 0}));
  CHECK_NEAR(q.frac_mito[0], 1.0 / 22.0, 0.0);
  CHECK_NEAR(q.frac_dup[0], 0.0, 0.0);
  CHECK(q.imported == std::vector<uint8_t>({1, 1}));
  CHECK(q.order == std::vector<int64_t>({1, 0}));  // byte order of the barcodes
  CHECK(q.pass == std::vector<uint8_t>({1, 0}));   // cell 1 has fewer than min_counts
  CHECK_EQ(q.tss_profile.size(), size_t{4001});
  CHECK_EQ(q.n_tss, size_t{9});  // eleven transcripts; T1/T2 and T4/T5 share a start
  // a barcode with too few lines in the file is not imported, whatever its fragments
  const sa::Qc r = sa::qc(store, {"zz", "aa"}, {30, 1}, toy_transcripts(), o);
  CHECK(r.imported == std::vector<uint8_t>({1, 0}));
  CHECK(std::isnan(r.tsse[1]));
}

TEST(snapatac2_spectral_against_a_dense_decomposition) {
  // 40 cells x 30 features with three groups of cells; the operator is formed and decomposed densely
  // here and the library's eigenpairs of largest magnitude compared with it
  const int n = 40, m = 30;
  std::vector<std::vector<float>> rows(n, std::vector<float>(m, 0.0f));
  uint64_t state = 12345;
  auto next = [&]() {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state >> 11) / 9007199254740992.0;
  };
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < m; ++j) {
      const bool open = (j / 10) == (i % 3);
      if (next() < (open ? 0.7 : 0.15)) rows[i][j] = static_cast<float>(1 + static_cast<int>(3 * next()));
    }
  for (int i = 0; i < n; ++i) rows[i][i % m] += 1.0f;  // no empty cell
  const msa::CsrMatrix x = dense_to_csr(rows);
  sa::SpectralOptions o;
  o.n_comps = 8;
  const sa::Spectral s = sa::spectral(x, o);
  CHECK(s.converged);
  CHECK_EQ(s.all_eigenvalues.size(), size_t{8});

  msa::DenseMatrix w(n, m);
  std::vector<double> idf(m, 0.0);
  for (int j = 0; j < m; ++j) {
    double c = 0;
    for (int i = 0; i < n; ++i) c += rows[i][j] != 0.0f;
    if (c == 0) c = 1;
    if (c == n) c = n - 1;
    idf[j] = std::log(n / c);
  }
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < m; ++j) w.at(i, j) = rows[i][j] * idf[j];
    const double norm = std::sqrt(msa::numerics::dot(w.row(i), w.row(i), m));
    for (int j = 0; j < m; ++j) w.at(i, j) /= norm;
  }
  std::vector<double> total(m, 0.0), d(n);
  for (int i = 0; i < n; ++i) for (int j = 0; j < m; ++j) total[j] += w.at(i, j);
  for (int i = 0; i < n; ++i) d[i] = 1.0 / (msa::numerics::dot(w.row(i), total.data(), m) - 1.0);
  msa::DenseMatrix a = msa::numerics::crossproduct(w, false);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) a.at(i, j) *= std::sqrt(d[i]) * std::sqrt(d[j]);
    a.at(i, i) -= d[i];
  }
  std::vector<double> ev = msa::numerics::symmetric_eigen(a).values;
  std::sort(ev.begin(), ev.end(), [](double p, double q) { return std::fabs(p) > std::fabs(q); });
  std::vector<double> top(ev.begin(), ev.begin() + 8);
  std::sort(top.begin(), top.end(), [](double p, double q) { return p > q; });
  int positive = 0;
  for (int c = 0; c < 8; ++c) {
    CHECK_NEAR(s.all_eigenvalues[c], top[c], 1e-12);
    CHECK(s.residual[c] < 1e-12);
    positive += top[c] > 0;
  }
  CHECK_NEAR(s.all_eigenvalues[0], 1.0, 1e-12);  // the trivial pair is kept
  CHECK_EQ(s.embedding.cols, int64_t{positive});
  CHECK_EQ(s.eigenvalues.size(), static_cast<size_t>(positive));
  // kept columns: unit eigenvectors times sqrt(eigenvalue), largest entry positive
  for (int64_t c = 0; c < s.embedding.cols; ++c) {
    double ss = 0.0, largest = 0.0;
    for (int i = 0; i < n; ++i) {
      ss += s.embedding.at(i, c) * s.embedding.at(i, c);
      if (std::fabs(s.embedding.at(i, c)) > std::fabs(largest)) largest = s.embedding.at(i, c);
    }
    CHECK_NEAR(ss, s.eigenvalues[c], 1e-12);
    CHECK(largest > 0.0);
  }
  // the same on two threads
  const sa::Spectral two = sa::spectral(x, o, 2);
  CHECK(two.all_eigenvalues == s.all_eigenvalues);
  CHECK(two.embedding.values == s.embedding.values);
}

TEST(snapatac2_multi_spectral_scaling) {
  // up to 2,000 cells no cells are sampled; a modality's norm is sqrt(sum_i (x_i . s)^2 - n) with s the
  // sum of its unit rows, and its rows are multiplied by sqrt((1 / norm) / sum of the reciprocal norms)
  const int n = 12;
  std::vector<std::vector<float>> a(n, std::vector<float>(6, 0.0f)), b(n, std::vector<float>(5, 0.0f));
  for (int i = 0; i < n; ++i) {
    a[i][i % 6] = 2.0f;
    a[i][(i * 5 + 1) % 6] += 1.0f;
    b[i][i % 5] = 1.0f;
    b[i][(i + 2) % 5] += static_cast<float>(1 + i % 3);
  }
  const msa::CsrMatrix xa = dense_to_csr(a), xb = dense_to_csr(b);
  sa::SpectralOptions o;
  o.n_comps = 3;
  const sa::MultiSpectral ms = sa::multi_spectral({&xa, &xb}, o);
  CHECK(ms.sample.empty());
  CHECK_EQ(ms.norm.size(), size_t{2});
  CHECK(ms.norm[0] > 0.0 && ms.norm[1] > 0.0);
  const double w0 = 1.0 / ms.norm[0], w1 = 1.0 / ms.norm[1];
  CHECK_NEAR(ms.scale[0], std::sqrt(w0 / (w0 + w1)), 1e-15);
  CHECK_NEAR(ms.scale[1], std::sqrt(w1 / (w0 + w1)), 1e-15);
  CHECK_NEAR(ms.scale[0] * ms.scale[0] + ms.scale[1] * ms.scale[1], 1.0, 1e-15);
  CHECK(ms.spectral.converged);
  CHECK_NEAR(ms.spectral.all_eigenvalues[0], 1.0, 1e-12);
}

TEST(snapatac2_macs3_options) {
  const msa::PeakCallOptions o = sa::macs3_options(table({{"chr1", 1000}, {"chrM", 200}}));
  CHECK(o.pileup == msa::PeakPileup::ShiftedTag);
  CHECK(o.tag_ends == msa::PeakTagEnds::Both);
  CHECK(o.tag_keep_duplicates);
  CHECK(o.call_summits);
  CHECK_NEAR(o.min_fold, 1.0, 0.0);
  CHECK_NEAR(o.qvalue, 0.05, 0.0);
  CHECK_EQ(o.genome_size, int64_t{1200});
  CHECK_EQ(o.min_length, 200);
  CHECK_EQ(o.max_gap, 30);
  CHECK(!o.exclude_mito);
  // the defaults of the peak caller are the earlier call
  const msa::PeakCallOptions d;
  CHECK(d.tag_ends == msa::PeakTagEnds::Start);
  CHECK(!d.tag_keep_duplicates);
  CHECK(!d.call_summits);
  CHECK_NEAR(d.min_fold, 0.0, 0.0);
  CHECK(msa::parse_peak_tag_ends("both") == msa::PeakTagEnds::Both);
  CHECK(msa::peak_tag_ends_name(msa::PeakTagEnds::Start) == "start");
}
