#include <algorithm>
#include <map>
#include <numeric>

#include "msa/analysis_stage.hpp"
#include "msa/common.hpp"
#include "msa/glm_seam.hpp"
#include "msa/markers.hpp"
#include "msa/normalize.hpp"
#include "msa/perturbation.hpp"
#include "msa/pipeline.hpp"
#include "mixscape_em_fixture.hpp"
#include "msa/regulatory.hpp"
#include "test.hpp"
using namespace msa;
TEST(motif_markers_finite_cells_match_R_and_exclude_invalid_from_BH) {
  const double na = std::numeric_limits<double>::quiet_NaN();
  DenseMatrix x(13, 5, na);
  std::vector<int32_t> groups{0,0,0,0,0,0,1,1,1,1,1,1,-1};
  const double first[] = {-2,-1,0,1,na,2,0,1,2,3,4,std::numeric_limits<double>::infinity()};
  for (int i = 0; i < 12; ++i) { x.at(i,0)=first[i]; x.at(i,1)=1; }
  for (int i = 0; i < 3; ++i) { x.at(i+3,2)=i+1; x.at(i+6,2)=i+5; }
  x.at(0,3)=1; x.at(1,3)=2;
  for (int i = 6; i < 12; ++i) x.at(i,3)=i;
  for (int j = 0; j < 5; ++j) x.at(12,j)=999; // excluded label cannot rescue a test
  auto a=finite_wilcoxon_markers(x,groups,2,3,1);
  auto b=finite_wilcoxon_markers(x,groups,2,3,2);
  CHECK_EQ(a.rows.size(),10);
  for (size_t i = 0; i < a.rows.size(); ++i) {
    const auto& r=a.rows[i];
    CHECK_EQ(r.valid,b.rows[i].valid);
    CHECK_EQ(r.marker.feature,b.rows[i].marker.feature);
    if (r.valid) {
      CHECK_EQ(r.marker.pval,b.rows[i].marker.pval);
      // R 4.5 stats::wilcox.test(exact=FALSE), default tie/continuity correction.
      CHECK_NEAR(r.marker.pval,r.marker.feature==0 ? .113846298006658075 : .080855598370052295,1e-12);
      CHECK_NEAR(r.marker.padj,.113846298006658075,1e-12);
      CHECK_EQ(r.n_group,r.marker.feature==0 ? 5 : 3);
      CHECK_EQ(r.n_rest,r.n_group);
    } else {
      CHECK(std::isnan(r.marker.pval)); CHECK(std::isnan(r.marker.padj));
      CHECK_EQ(r.status,r.marker.feature==1 ? "zero_variance" : "insufficient_finite_cells");
    }
  }
}
TEST(motif_scan_strands_and_ambiguous_bases) {
  Motif m;
  m.id = "test";
  m.name = "test";
  std::string consensus = "AAAACCGT";
  for (char c : consensus) {
    std::array<double, 4> row{0, 0, 0, 0};
    row[std::string("ACGT").find(c)] = 100;
    m.counts.push_back(row);
  }
  MotifScanOptions o;
  o.pvalue = .001;
  o.threads = 2;
  auto r = scan_motifs({"AAAACCGT", "ACGGTTTT", "AAAANCGT", "TTTTTTTT", "acggtttt"}, {m}, o);
  CHECK_EQ(r.matrix.n_rows, 5);
  CHECK_EQ(r.matrix.nnz(), 3);
  CHECK_EQ(r.matrix.indptr[3], 2);
  o.threads = 1;
  auto s = scan_motifs({"AAAACCGT", "ACGGTTTT", "AAAANCGT", "TTTTTTTT", "acggtttt"}, {m}, o);
  CHECK(r.matrix.indices == s.matrix.indices);
  CHECK(r.matrix.indptr == s.matrix.indptr);
}
TEST(enrichment_known_hypergeometric_tail) {
  auto hits = csr_from_triplets(10, 1, {{0, 0, 1}, {1, 0, 1}, {4, 0, 1}, {7, 0, 1}});
  std::vector<int64_t> universe(10);
  std::iota(universe.begin(), universe.end(), 0);
  auto t = motif_enrichment(hits, {{"M", "TF", {}}}, {0, 1, 2}, universe);
  CHECK_NEAR(t.find("pval")->f64[0], 1. / 3, 1e-12);
  CHECK_NEAR(t.find("fold_enrichment")->f64[0], 5. / 3, 1e-12);
  bool threw = false;
  try {
    motif_enrichment(hits, {{"M", "TF", {}}}, {0, 0}, universe);
  } catch (const Error&) {
    threw = true;
  }
  CHECK(threw);
}
TEST(chromvar_duplicate_background_and_missingness) {
  auto counts = csr_from_triplets(
      3, 4, {{0, 0, 4}, {0, 1, 2}, {0, 2, 1}, {0, 3, 3}, {1, 0, 1}, {1, 1, 3}, {1, 2, 4}, {1, 3, 2}});
  auto hits = csr_from_triplets(4, 2, {{0, 0, 1}, {1, 0, 1}});
  DenseMatrix bg(4, 3);
  bg.at(0, 0) = 2;
  bg.at(1, 0) = 2;
  bg.at(0, 1) = 3;
  bg.at(1, 1) = 3;
  bg.at(0, 2) = 2;
  bg.at(1, 2) = 3;
  auto r = chromvar(counts, hits, bg, 2);
  CHECK_NEAR(r.deviations.at(0, 0), .4, 1e-12);
  CHECK_NEAR(r.z.at(0, 0), 1.0, 1e-12);
  CHECK(std::isnan(r.z.at(2, 0)));
  CHECK(std::isnan(r.z.at(0, 1)));
  auto s = chromvar(counts, hits, bg, 1);
  CHECK_EQ(r.z.at(0, 0), s.z.at(0, 0));
  bg.at(0, 0) = 99;
  bool threw = false;
  try {
    chromvar(counts, hits, bg);
  } catch (const Error&) {
    threw = true;
  }
  CHECK(threw);
}
TEST(chromvar_background_seed_and_singular_gc) {
  auto counts = csr_from_triplets(2, 5, {{0, 0, 1}, {0, 1, 2}, {0, 2, 3}, {0, 3, 4}, {0, 4, 5}});
  BackgroundOptions o;
  o.seed = 19;
  o.iterations = 20;
  o.width = 1;
  auto a = background_peaks(counts, {.5, .5, .5, .5, .5}, o),
       b = background_peaks(counts, {.5, .5, .5, .5, .5}, o);
  CHECK(a.values == b.values);
  o.seed = 20;
  auto c = background_peaks(counts, {.5, .5, .5, .5, .5}, o);
  CHECK(a.values != c.values);
}
TEST(module_scores_shared_controls_and_phase) {
  auto x =
      csr_from_triplets(3, 4, {{0, 0, 4}, {0, 1, 2}, {0, 2, 1}, {1, 0, 1}, {1, 2, 3}, {2, 1, 2}, {2, 3, 4}});
  ModuleOptions o;
  o.bins = 2;
  o.controls = 1;
  auto r =
      module_scores(x, {"a", "b", "c", "d"}, {{"s", {"a", "b"}}, {"absent", {"none"}}}, o, {{2, 3}, {2}});
  CHECK_NEAR(r.scores.at(0, 0), 2.5, 1e-12);
  CHECK_NEAR(r.scores.at(1, 0), -1, 1e-12);
  CHECK(std::isnan(r.scores.at(0, 1)));
  DenseMatrix phases(5, 2);
  phases.values = {-1, -2, 2, 1, 1, 2, 0, 0, NAN, 1};
  auto p = cell_cycle_phase(phases, 0, 1);
  CHECK_EQ(p[0], "G1");
  CHECK_EQ(p[1], "S");
  CHECK_EQ(p[2], "G2M");
  CHECK_EQ(p[3], "Undecided");
  CHECK_EQ(p[4], "Unscored");
}
TEST(perturbation_neighbors_self_and_split) {
  auto x = csr_from_triplets(4, 2, {{0, 0, 2}, {1, 0, 4}, {2, 1, 4}, {3, 1, 2}});
  DenseMatrix embedding(4, 1);
  embedding.values = {0, 1, 2, 3};
  auto r = perturbation_signature(x, embedding, {"NT", "A", "A", "NT"}, "NT", {"x", "x", "y", "y"}, 1, 2);
  CHECK_EQ(r.neighbors.at(0, 0), 0);
  CHECK_EQ(r.neighbors.at(2, 0), 3);
  CHECK_NEAR(r.values.at(0, 0), 0, 0);
  CHECK_NEAR(r.values.at(1, 0), -2, 1e-12);
  CHECK_NEAR(r.values.at(2, 1), -2, 1e-12);
  bool threw = false;
  try {
    perturbation_signature(x, embedding, {"NT", "A", "A", "NT"}, "NT", {"x", "x", "y", "y"}, 2);
  } catch (const Error&) {
    threw = true;
  }
  CHECK(threw);
}
TEST(mixscape_no_differential_genes_keeps_nt_and_np) {
  DenseMatrix d(30, 10, 1), embedding(30, 2);
  std::vector<std::string> targets(30, "A"), splits(30, "all");
  for (int i = 0; i < 30; ++i) {
    embedding.at(i, 0) = i;
    embedding.at(i, 1) = i % 3;
    if (i < 15) targets[i] = "NT";
  }
  auto r = mixscape(dense_csr(d), embedding, targets, "NT", splits, splits, {}, 5);
  CHECK(r.features.empty());
  for (int i = 0; i < 30; ++i) CHECK_EQ(r.global[i], i < 15 ? "NT" : "NP");
  Value rec;
  auto lda = mixscape_lda(r, targets, "NT", 2, 0, 1, &rec);
  CHECK_EQ(lda.cols, 0);
}
TEST(mixscape_recovers_injected_response_and_finite_lda) {
  const int n = 320, p = 40;
  DenseMatrix expression(n, p), embedding(n, 2);
  std::vector<std::string> targets(n, "A"), splits(n, "all");
  Rng rng(73);
  for (int i = 0; i < n; ++i) {
    if (i < 120) targets[i] = "NT";
    embedding.at(i, 0) = rng.normal();
    embedding.at(i, 1) = rng.normal();
    for (int j = 0; j < p; ++j) expression.at(i, j) = 3 + .2 * rng.normal() + ((i >= 220 && j < 8) ? 1.5 : 0);
  }
  MixscapeOptions o;
  o.threads = 2;
  auto r = mixscape(dense_csr(expression), embedding, targets, "NT", splits, splits, o, 10);
  int positives = 0, negatives = 0;
  for (int i = 220; i < n; ++i) positives += r.global[i] == "KO";
  for (int i = 120; i < 220; ++i) negatives += r.global[i] == "NP";
  CHECK(positives >= 90);
  CHECK(negatives >= 90);
  CHECK_EQ(r.models.find("status")->str[0], "converged");
  Value record;
  auto lda = mixscape_lda(r, targets, "NT", 3, 1, 2, &record);
  CHECK_EQ(lda.rows, n);
  CHECK_EQ(lda.cols, 1);
  for (double v : lda.values) CHECK(std::isfinite(v));
  o.threads = 1;
  auto one = mixscape(dense_csr(expression), embedding, targets, "NT", splits, splits, o, 10);
  CHECK(one.global == r.global);
  CHECK(one.probability == r.probability);
  o.perturbation_type = "perturbed";
  auto generic = mixscape(dense_csr(expression), embedding, targets, "NT", splits, splits, o, 10);
  CHECK(generic.probability == r.probability);
  for (int i = 0; i < n; ++i) CHECK_EQ(generic.global[i], r.global[i] == "KO" ? "perturbed" : r.global[i]);
  auto generic_lda = mixscape_lda(generic, targets, "NT", 3, 1, 2, &record);
  CHECK_EQ(generic_lda.rows, lda.rows);
  CHECK_EQ(generic_lda.cols, lda.cols);
  CHECK(generic_lda.values == lda.values);
}
TEST(mixscape_em_options_follow_runmixscape) {
  // The data of the case above: 100 of 200 target cells respond on eight genes.
  const int n = 320, p = 40;
  DenseMatrix expression(n, p), embedding(n, 2);
  std::vector<std::string> targets(n, "A"), splits(n, "all");
  Rng rng(73);
  for (int i = 0; i < n; ++i) {
    if (i < 120) targets[i] = "NT";
    embedding.at(i, 0) = rng.normal();
    embedding.at(i, 1) = rng.normal();
    for (int j = 0; j < p; ++j) expression.at(i, j) = 3 + .2 * rng.normal() + ((i >= 220 && j < 8) ? 1.5 : 0);
  }
  const CsrMatrix x = dense_csr(expression);
  MixscapeOptions o;
  const auto three = mixscape(x, embedding, targets, "NT", splits, splits, o, 10);
  CHECK(three.models.find("em_fits_at_cap") == nullptr);  // the table of earlier builds
  CHECK(three.record.find("em_at_iteration_cap") == nullptr);
  // RunMixscape's start: one fit from proportions 0.41640 and 0.58360. Where the fits meet their
  // tolerance the classes are those of the three starts and the probabilities agree closely.
  o.em_start_r = true;
  const auto one = mixscape(x, embedding, targets, "NT", splits, splits, o, 10);
  CHECK(one.global == three.global);
  for (int i = 120; i < n; ++i) CHECK_NEAR(one.probability[i], three.probability[i], 1e-4);
  CHECK(one.record.find("em_initialization")->as_string().find("0.41640") != std::string::npos);
  CHECK(three.record.find("em_initialization")->as_string().find("0.25,0.5,0.75") != std::string::npos);
  CHECK(one.models.find("em_fits_at_cap") == nullptr);
  // Classification from a fit at its cap is a separate choice; here no fit is at the cap.
  o.em_classify_at_cap = true;
  const auto at_cap = mixscape(x, embedding, targets, "NT", splits, splits, o, 10);
  CHECK(at_cap.global == one.global);
  CHECK(at_cap.probability == one.probability);
  CHECK_EQ(at_cap.models.find("em_fits_at_cap")->i64[0], 0);
  CHECK_EQ(at_cap.models.find("status")->str[0], "converged");
  CHECK(at_cap.record.find("em_at_iteration_cap") != nullptr);
}
TEST(mixscape_lda_class_genes_as_preplda) {
  // Two targets, 100 responders each: A on genes 0-7, B on genes 8-19; 120 controls.
  const int n = 520, p = 40;
  DenseMatrix expression(n, p), embedding(n, 2);
  std::vector<std::string> targets(n, "B"), splits(n, "all");
  Rng rng(73);
  for (int i = 0; i < n; ++i) {
    if (i < 120) targets[i] = "NT";
    else if (i < 320) targets[i] = "A";
    embedding.at(i, 0) = rng.normal();
    embedding.at(i, 1) = rng.normal();
    const bool a = i >= 220 && i < 320, b = i >= 420;
    for (int j = 0; j < p; ++j) expression.at(i, j) = 3 + .2 * rng.normal() + ((a && j < 8) || (b && j >= 8 && j < 20) ? 1.5 : 0);
  }
  const CsrMatrix x = dense_csr(expression);
  MixscapeOptions o;
  const auto r = mixscape(x, embedding, targets, "NT", splits, splits, o, 10);
  Value plain_record, class_record;
  const auto plain = mixscape_lda(r, targets, "NT", 3, 1, 1, &plain_record);
  CHECK(plain_record.find("class_genes") == nullptr && plain_record.find("gene_sets") == nullptr);  // the record of earlier builds
  DenseMatrix components;
  const auto by_class = mixscape_lda(r, targets, "NT", 3, 1, 1, &class_record, &x, &o, &components);
  CHECK(class_record.find("gene_sets")->as_string().find("PrepLDA") != std::string::npos);
  const auto& classes = class_record.find("component_classes")->as_string_array();
  CHECK_EQ(classes.size(), 2u);
  CHECK_EQ(components.rows, n);
  CHECK_EQ(components.cols, 6);  // three components for each class
  CHECK_EQ(by_class.rows, n);
  CHECK_EQ(by_class.cols, plain.cols);
  // The genes of a class: differential between its classified cells and the controls. Here they
  // are the injected genes, and they hold the genes Mixscape found from all cells of the target.
  const auto& genes_a = class_record.find("class_genes")->find("A")->as_int_array();
  const auto& genes_b = class_record.find("class_genes")->find("B")->as_int_array();
  for (int j = 0; j < 8; ++j) CHECK(std::count(genes_a.begin(), genes_a.end(), j) == 1);
  for (int j = 8; j < 20; ++j) CHECK(std::count(genes_b.begin(), genes_b.end(), j) == 1);
  const auto& mixscape_a = r.markers.at("3:all:A");
  for (auto j : mixscape_a) CHECK(std::count(genes_a.begin(), genes_a.end(), j) == 1);
  // With the same genes the recomputed signature is the stored one, and so are the axes.
  if (std::vector<int64_t>(genes_a) == mixscape_a && std::vector<int64_t>(genes_b) == r.markers.at("3:all:B"))
    for (size_t k = 0; k < plain.values.size(); ++k) CHECK_NEAR(by_class.values[k], plain.values[k], 1e-9);
  for (double v : by_class.values) CHECK(std::isfinite(v));
  // Class gene sets need the expression matrix and the options together.
  bool threw = false;
  try {
    mixscape_lda(r, targets, "NT", 3, 1, 1, nullptr, &x, nullptr);
  } catch (const Error&) {
    threw = true;
  }
  CHECK(threw);
}
TEST(mixscape_signature_features_and_seurat_gene_test) {
  // The data of the cases above: 100 of 200 target cells respond on eight genes of 40.
  const int n = 320, p = 40;
  DenseMatrix expression(n, p), embedding(n, 2);
  std::vector<std::string> targets(n, "A"), splits(n, "all");
  Rng rng(73);
  for (int i = 0; i < n; ++i) {
    if (i < 120) targets[i] = "NT";
    embedding.at(i, 0) = rng.normal();
    embedding.at(i, 1) = rng.normal();
    for (int j = 0; j < p; ++j) expression.at(i, j) = 3 + .2 * rng.normal() + ((i >= 220 && j < 8) ? 1.5 : 0);
  }
  const CsrMatrix x = dense_csr(expression);
  MixscapeOptions o;
  const auto de = mixscape(x, embedding, targets, "NT", splits, splits, o, 10);
  CHECK(std::is_sorted(de.features.begin(), de.features.end()));  // the Mixscape genes only, as before
  CHECK_EQ(de.signature.values.cols, static_cast<int64_t>(de.features.size()));
  // Features asked for come first in their order, the Mixscape genes outside them after; the signature
  // of a gene and the classes are the same.
  o.signature_features = {30, 2, 39, 17};
  const auto held = mixscape(x, embedding, targets, "NT", splits, splits, o, 10);
  CHECK(held.features.size() > 4 && held.features[0] == 30 && held.features[1] == 2 && held.features[2] == 39 && held.features[3] == 17);
  CHECK(std::is_sorted(held.features.begin() + 4, held.features.end()));
  CHECK_EQ(std::set<int64_t>(held.features.begin(), held.features.end()).size(), held.features.size());
  for (auto j : de.features) CHECK(std::count(held.features.begin(), held.features.end(), j) == 1);
  CHECK(held.global == de.global && held.classes == de.classes && held.probability == de.probability);
  CHECK(held.markers == de.markers);
  for (size_t a = 0; a < de.features.size(); ++a) {
    const auto b = std::find(held.features.begin(), held.features.end(), de.features[a]) - held.features.begin();
    for (int i = 0; i < n; ++i) CHECK_EQ(held.signature.values.at(i, b), de.signature.values.at(i, a));
  }
  // The LDA reads the Mixscape genes from the wider signature.
  Value record;
  const auto lda_de = mixscape_lda(de, targets, "NT", 3, 1, 1, &record), lda_held = mixscape_lda(held, targets, "NT", 3, 1, 1, &record);
  CHECK(lda_de.values == lda_held.values);
  // Every feature: the whole matrix, in its order.
  o.signature_features.resize(p);
  std::iota(o.signature_features.begin(), o.signature_features.end(), int64_t(0));
  const auto all = mixscape(x, embedding, targets, "NT", splits, splits, o, 10);
  CHECK_EQ(all.features.size(), static_cast<size_t>(p));
  CHECK(all.global == de.global && all.probability == de.probability);
  // A feature twice, or out of range, is refused.
  for (const std::vector<int64_t>& bad : {std::vector<int64_t>{1, 1}, std::vector<int64_t>{p}}) {
    o.signature_features = bad;
    bool threw = false;
    try {
      mixscape(x, embedding, targets, "NT", splits, splits, o, 10);
    } catch (const Error&) {
      threw = true;
    }
    CHECK(threw);
  }
  // Seurat's test of the Mixscape genes: the same genes here, where no gene is near a threshold, and
  // the record says which test ran.
  o.signature_features.clear();
  o.de_seurat = true;
  const auto seurat = mixscape(x, embedding, targets, "NT", splits, splits, o, 10);
  CHECK(seurat.markers == de.markers && seurat.global == de.global);
  CHECK(seurat.record.find("de")->as_string().find("continuity correction") != std::string::npos);
  CHECK(de.record.find("de")->as_string().find("continuity") == std::string::npos);
}
TEST(enrichment_background_matches_gc_and_keeps_foreground) {
  std::vector<double> gc(20, .2);
  for (int i = 10; i < 20; ++i) gc[i] = .8;
  auto pop = enrichment_universe(gc, {10, 11}, 8, 42);
  CHECK_EQ(pop.size(), 10);
  for (auto i : pop) CHECK(i >= 10);
  CHECK(pop == enrichment_universe(gc, {10, 11}, 8, 42));
}
TEST(short_motif_unattainable_tail_is_explicit) {
  Motif motif{"M", "short", {{100, 0, 0, 0}}};
  MotifScanOptions options;
  auto strict = scan_motifs({"ACGT"}, {motif}, options);
  CHECK_EQ(strict.matrix.nnz(), 0);
  CHECK_EQ(strict.record.find("motif_status")->as_string_array()[0], "unattainable_pvalue");
  options.allow_max_score = true;
  auto compat = scan_motifs({"ACGT"}, {motif}, options);
  CHECK_EQ(compat.matrix.nnz(), 1);
  CHECK_NEAR(compat.record.find("actual_null_tail")->as_float_array()[0], .25, 1e-12);
}
TEST(enrichment_unscorable_motif_is_missing_not_zero) {
  // Motif U could not be scored: it must not appear as a tested p = 1 and must not enter BH.
  auto hits = csr_from_triplets(10, 3, {{0, 0, 1}, {1, 0, 1}, {4, 0, 1}, {7, 0, 1}, {0, 2, 1}, {5, 2, 1}});
  std::vector<int64_t> universe(10);
  std::iota(universe.begin(), universe.end(), 0);
  std::vector<Motif> motifs{{"M", "TF", {}}, {"U", "short", {}}, {"N", "other", {}}};
  auto all = motif_enrichment(hits, motifs, {0, 1, 2}, universe);
  auto t = motif_enrichment(hits, motifs, {0, 1, 2}, universe, {true, false, true});
  CHECK_EQ(t.find("status")->str[1], std::string("unscorable"));
  CHECK_EQ(t.find("status")->str[0], std::string("ok"));
  CHECK(std::isnan(t.find("pval")->f64[1]));
  CHECK(std::isnan(t.find("padj")->f64[1]));
  CHECK(std::isnan(t.find("fold_enrichment")->f64[1]));
  CHECK_NEAR(t.find("pval")->f64[0], all.find("pval")->f64[0], 1e-15);
  CHECK_NEAR(t.find("pval")->f64[2], all.find("pval")->f64[2], 1e-15);
  // BH over the two tested motifs only.
  double p0 = t.find("pval")->f64[0], p2 = t.find("pval")->f64[2];
  double lo = std::min(p0, p2), hi = std::max(p0, p2);
  double adj_hi = hi, adj_lo = std::min(adj_hi, lo * 2);
  CHECK_NEAR(t.find("padj")->f64[p0 < p2 ? 0 : 2], adj_lo, 1e-15);
  CHECK_NEAR(t.find("padj")->f64[p0 < p2 ? 2 : 0], adj_hi, 1e-15);
  CHECK_EQ(all.find("status")->str[1], std::string("ok"));
  bool threw = false;
  try {
    motif_enrichment(hits, motifs, {0, 1, 2}, universe, {true, false});
  } catch (const Error&) {
    threw = true;
  }
  CHECK(threw);
}
TEST(new_options_pass_the_stage_validation_entry_points) {
  // The count driver validates forwarded options through these entry points, without inputs.
  auto accepts = [](void (*validate)(const Args&), std::map<std::string, std::string> options) {
    try {
      validate(Args(options));
      return true;
    } catch (const Error&) {
      return false;
    }
  };
  const std::map<std::string, std::string> run_base = {{"out-dir", "unused"}, {"input-h5mu", "unused.h5mu"}};
  auto run_with = [&](std::map<std::string, std::string> extra) {
    extra.insert(run_base.begin(), run_base.end());
    return accepts(validate_pipeline_options, extra);
  };
  CHECK(run_with({}));
  CHECK(run_with({{"atac-compat", "signac"}, {"seed", "3"}}));
  CHECK(run_with({{"atac-lsi-start", "r"}, {"atac-lsi-precision", "double"}, {"atac-lsi-drop-first", "1"}}));
  CHECK(run_with({{"atac-lsi-drop-first", "rule"}, {"lsi-depth-cor-max", "0.4"}}));
  CHECK(run_with({{"doublet-compat", "doubletfinder"}, {"doublet-loess-cut", "after"}, {"doublet-pca-extra-work", "7"}}));
  CHECK(!run_with({{"atac-lsi-start", "signac"}}));
  CHECK(!run_with({{"atac-lsi-precision", "half"}}));
  CHECK(!run_with({{"atac-lsi-drop-first", "1"}, {"lsi-depth-cor-max", "0.4"}}));
  CHECK(!run_with({{"atac-lsi-drop-first", "50"}}));
  CHECK(!run_with({{"atac-compat", "signac"}, {"seed", "2147483648"}}));
  CHECK(!run_with({{"doublet-loess-cut", "after"}}));  // needs the DoubletFinder caller
  CHECK(!run_with({{"doublet-compat", "doubletfinder"}, {"doublet-pca-extra-work", "0"}}));
  const std::map<std::string, std::string> perturbation_base = {
      {"input", "unused.h5mu"}, {"out-dir", "unused"}, {"target-column", "target"}};
  auto perturbation_with = [&](std::map<std::string, std::string> extra) {
    extra.insert(perturbation_base.begin(), perturbation_base.end());
    return accepts(validate_perturbation_options, extra);
  };
  CHECK(perturbation_with({}));
  for (const char* set : {"none", "seurat5", "seurat4"}) CHECK(perturbation_with({{"effect-compat", set}}));
  CHECK(perturbation_with({{"effect-pct-round", "3"}, {"effect-continuity", "yes"}, {"effect-min-group-cells", "3"},
                           {"effect-atac-depth", "log1p"}, {"effect-atac-fold-change", "seurat5"}}));
  CHECK(perturbation_with({{"mixscape-compat", "seurat5"}}));
  CHECK(perturbation_with({{"mixscape-em-start", "r"}, {"mixscape-em-at-cap", "classify"}, {"mixscape-lda-genes", "class"}}));
  CHECK(!perturbation_with({{"effect-compat", "seurat3"}}));
  CHECK(!perturbation_with({{"effect-pct-round", "2"}}));
  CHECK(!perturbation_with({{"effect-min-group-cells", "0"}}));
  CHECK(!perturbation_with({{"effect-atac-depth", "log2"}}));
  CHECK(!perturbation_with({{"effect-atac-depth", "log1p"}, {"effect-atac-test", "wilcoxon"}}));
  CHECK(!perturbation_with({{"effect-atac-fold-change", "counts"}}));
  CHECK(!perturbation_with({{"mixscape-compat", "seurat4"}}));
  CHECK(!perturbation_with({{"mixscape-em-start", "random"}}));
  CHECK(!perturbation_with({{"mixscape-em-at-cap", "np"}}));
  CHECK(!perturbation_with({{"mixscape-lda-genes", "all"}}));
  CHECK(!perturbation_with({{"mixscape-compat", "seurat5"}, {"mixscape", "no"}, {"effects", "yes"}}));
  // The options that carry Seurat's own defaults: the accessibility threshold, the features of the
  // signature, the test of the Mixscape genes, the embedding spelled out; and the earlier chain's calls
  // as single options over the values.
  CHECK(perturbation_with({{"effect-atac-logfc", "0.1"}, {"signature-features", "variable"}, {"mixscape-de-test", "seurat5"},
                           {"embedding", "computed"}}));
  CHECK(perturbation_with({{"signature-features", "all"}, {"mixscape-de-test", "suite"}, {"embedding", "X_pca"}, {"pcs", "15"}}));
  CHECK(perturbation_with({{"mixscape-compat", "seurat5"}, {"pcs", "10"}, {"signature-features", "all"}}));
  CHECK(perturbation_with({{"effect-compat", "seurat5"}, {"effect-atac-test", "lr"}, {"effect-atac-min-pct", "0.05"},
                           {"effect-atac-logfc", "0"}, {"effect-atac-depth", "log1p"}}));
  CHECK(perturbation_with({{"effect-compat", "seurat4"}, {"effect-atac-fold-change", "mean-diff"}, {"effect-atac-logfc", "0"}}));
  CHECK(!perturbation_with({{"effect-atac-logfc", "-0.1"}}));
  CHECK(!perturbation_with({{"signature-features", "hvg"}}));
  CHECK(!perturbation_with({{"mixscape-de-test", "seurat4"}}));
  CHECK(!perturbation_with({{"signature-features", "variable"}, {"mixscape", "no"}, {"effects", "yes"}}));
  CHECK(!perturbation_with({{"effect-compat", "seurat5"}, {"effect-atac-depth", "log1p"}}));  // the set's test is Wilcoxon
}
TEST(mixscape_mixture_is_the_fit_runmixscape_gets) {
  // The values of validation/mixscape_compat/export_mixtools_reference.R: 200 control values, 80 target
  // values, half of them shifted by 2 (separated) or all by 0.15 (near_null).
  std::vector<double> control(200), separated(80), near_null(80);
  for (int i = 1; i <= 200; ++i) control[i - 1] = 1.2 * std::sin(0.7 * i) + 0.3 * std::cos(1.9 * i);
  for (int j = 1; j <= 80; ++j) {
    const double base = 0.9 * std::sin(1.3 * j) + 0.4 * std::cos(0.5 * j);
    separated[j - 1] = base + (j % 2 == 1 ? 2 : 0);
    near_null[j - 1] = base + 0.15;
  }
  auto mean_sd = [](const std::vector<double>& v) {
    double m = 0, s = 0;
    for (double x : v) m += x / v.size();
    for (double x : v) s += (x - m) * (x - m);
    return std::make_pair(m, std::sqrt(s / (v.size() - 1)));
  };
  const auto c = mean_sd(control);
  int at_cap = 0, met = 0;
  for (const auto& f : mixscape_em_fixture::fits) {
    const auto& target = std::string(f.data) == "separated" ? separated : near_null;
    std::vector<double> x = target;
    x.insert(x.end(), control.begin(), control.end());
    const auto t = mean_sd(target);
    const MixtureFit fit = mixscape_mixture_as_r(x, c.first, c.second, t.first, t.second, f.max_iterations);
    CHECK_EQ(fit.converged, f.converged);
    CHECK_EQ(fit.iterations, f.iterations);
    CHECK_NEAR(fit.weight, f.weight, 1e-9);
    CHECK_NEAR(fit.mu, f.mu, 1e-9);
    CHECK_NEAR(fit.sd, f.sd, 1e-9);
    CHECK_NEAR(fit.loglik, f.loglik, 1e-8);
    CHECK_EQ(fit.first_logliks.size(), 3u);
    for (int k = 0; k < 3; ++k) CHECK_NEAR(fit.first_logliks[k], f.first_logliks[k], 1e-8);
    (f.converged ? met : at_cap)++;
  }
  // Both outcomes are covered: fits that meet the tolerance, and fits returned at the cap with the
  // parameters of the last update.
  CHECK_EQ(at_cap, 2);
  CHECK_EQ(met, 2);
}
TEST(effect_compat_sets_resolve) {
  const auto none = effect_compat("none"), s5 = effect_compat("seurat5"), s4 = effect_compat("seurat4");
  // none, the default: the suite's set, Seurat 5's thresholds and fold change with a floor of ten
  // detecting cells, unrounded fractions, no continuity correction, --min-cells cells per arm.
  CHECK_EQ(EffectOptions().compat, std::string("none"));
  CHECK_EQ(none.min_pct, .01);
  CHECK_EQ(none.logfc, .1);
  CHECK_EQ(none.min_feature_cells, 10);
  CHECK_EQ(none.min_group_cells, -1);
  CHECK(none.rna_fold_change == FoldChange::Log1pSum && !none.round_pct && !none.continuity);
  // seurat5 and seurat4: FindMarkers' own parameters and nothing else.
  CHECK_EQ(s5.min_pct, .01);
  CHECK_EQ(s5.logfc, .1);
  CHECK(s5.rna_fold_change == FoldChange::Log1pSum);
  CHECK_EQ(s4.min_pct, .1);
  CHECK_EQ(s4.logfc, .25);
  CHECK(s4.rna_fold_change == FoldChange::Log1pMean);
  for (const auto& o : {s5, s4}) {
    CHECK_EQ(o.min_feature_cells, 0);
    CHECK_EQ(o.min_group_cells, 3);
    CHECK(o.round_pct && o.continuity);
    const auto rna = effect_test(o, "rna", 2), atac = effect_test(o, "atac", 2);
    CHECK(rna.round_pct && rna.continuity && atac.round_pct && atac.continuity);
  }
  for (const auto& o : {none, s5, s4}) {
    CHECK(!o.atac_log1p_depth && !effect_test(o, "atac", 2).log1p_depth);  // no set changes the depth covariate
    const auto rna = effect_test(o, "rna", 2), protein = effect_test(o, "protein", 2), atac = effect_test(o, "atac", 2);
    CHECK(rna.fold_change == o.rna_fold_change && protein.fold_change == FoldChange::MeanDiff);
    CHECK(!rna.lr && !protein.lr);
    CHECK_EQ(rna.min_pct, o.min_pct);
    CHECK_EQ(rna.logfc, o.logfc);
    CHECK_EQ(rna.logfc_scale, 1);
    CHECK_EQ(rna.min_feature_cells, o.min_feature_cells);
    CHECK_EQ(protein.logfc, o.logfc);
    CHECK_EQ(protein.min_feature_cells, o.min_feature_cells);
    CHECK_NEAR(protein.logfc_scale, 1 / std::log(2.0), 1e-15);
  }
  {
    // Accessibility under none, the suite's set: LR, 5%, three cells, the mean difference, no threshold.
    const auto atac = effect_test(none, "atac", 2);
    CHECK_EQ(none.atac_test, std::string("lr"));
    CHECK(atac.lr && none.atac_fold_change == FoldChange::MeanDiff && atac.fold_change == FoldChange::MeanDiff);
    CHECK_EQ(atac.min_pct, .05);
    CHECK_EQ(atac.min_feature_cells, 3);
    CHECK_EQ(atac.logfc, 0);
    CHECK_EQ(none.atac_logfc, 0);
  }
  for (const auto& o : {s5, s4}) {
    // Under a Seurat set the same FindMarkers call serves a peak assay: Wilcoxon on the log-TF-IDF
    // values, the set's minimum fraction and threshold, no cell floor, Seurat's fold change.
    const auto atac = effect_test(o, "atac", 2);
    CHECK_EQ(o.atac_test, std::string("wilcoxon"));
    // Signac supplies the fold change of a peak assay, whatever Seurat's version.
    CHECK(!atac.lr && atac.fold_change == o.atac_fold_change && atac.fold_change == FoldChange::PeakMean);
    CHECK_EQ(atac.min_pct, o.min_pct);
    CHECK_EQ(atac.min_feature_cells, 0);
    CHECK_EQ(atac.logfc, o.logfc);
    CHECK_EQ(atac.logfc_scale, 1);
    // The tie term of FindMarkers' test, for every modality.
    CHECK(o.tie_skip_largest && atac.tie_skip_largest && effect_test(o, "rna", 2).tie_skip_largest);
  }
  CHECK(!none.tie_skip_largest && !effect_test(none, "rna", 2).tie_skip_largest && !effect_test(none, "atac", 2).tie_skip_largest);
  {
    // A threshold on the mean difference of log-TF-IDF values is read in log2 units, as for protein.
    auto o = none;
    o.atac_logfc = .2;
    CHECK_EQ(effect_test(o, "atac", 2).logfc, .2);
    CHECK_NEAR(effect_test(o, "atac", 2).logfc_scale, 1 / std::log(2.0), 1e-15);
  }
  bool threw = false;
  try {
    effect_compat("seurat3");
  } catch (const Error&) {
    threw = true;
  }
  CHECK(threw);
}
TEST(wilcoxon_tie_term_without_the_largest_group_and_log_mean_fold_change) {
  // One feature, eleven cells. Group 0: 0, 0, 1, 3, 3. Group 1: 0, 2, 3, 3, 3, 0. A second feature
  // has the same values except that one cell of group 1 holds 4, so that its largest value is not shared.
  const double a[] = {0, 0, 1, 3, 3}, b[] = {0, 2, 3, 3, 3, 0};
  DenseMatrix d(11, 2);
  std::vector<int32_t> groups(11, 1);
  for (int i = 0; i < 5; ++i) {
    groups[i] = 0;
    d.at(i, 0) = d.at(i, 1) = a[i];
  }
  for (int i = 0; i < 6; ++i) d.at(5 + i, 0) = d.at(5 + i, 1) = b[i];
  d.at(9, 1) = 4;
  const CsrMatrix x = dense_csr(d);
  auto row = [&](const MarkerOptions& o, int feature) {
    for (const auto& r : wilcoxon_markers(x, groups, 2, o).rows)
      if (r.group == 0 && r.feature == feature) return r;
    fail("row not found");
  };
  MarkerOptions all;
  all.top = 0;
  all.continuity_correct = true;
  all.fold_change = FoldChange::PeakMean;
  MarkerOptions below = all;
  below.ties_below_largest = true;
  // Feature 0. Ranks: the four zeros 2.5, the value 1 rank 5, the value 2 rank 6, the five threes 9.
  // U of group 0 = 28 - 15 = 13 against an expectation of 15; half a rank towards it: -1.5.
  // Tie term: 4^3 - 4 = 60 for the zeros and 5^3 - 5 = 120 for the threes, the largest value.
  auto z = [](double delta, double ties) { return delta / std::sqrt(5 * 6 / 12.0 * (12 - ties / (11 * 10.0))); };
  CHECK_NEAR(row(all, 0).z, z(-1.5, 180), 1e-12);
  CHECK_NEAR(row(below, 0).z, z(-1.5, 60), 1e-12);
  CHECK(row(below, 0).pval > row(all, 0).pval);
  CHECK_NEAR(row(below, 0).pval, std::erfc(std::abs(z(-1.5, 60)) / std::sqrt(2.0)), 1e-15);
  // Feature 1: the largest value, 4, is held by one cell, so both terms are 60 + (4^3 - 4) for the four threes.
  CHECK_EQ(row(all, 1).z, row(below, 1).z);
  CHECK_EQ(row(all, 1).pval, row(below, 1).pval);
  // The fold change of a peak assay as Signac computes it: log2(mean + 1e-4) of each arm.
  CHECK_NEAR(row(all, 0).logfc, std::log2(7 / 5.0 + 1e-4) - std::log2(11 / 6.0 + 1e-4), 1e-12);
  CHECK_EQ(row(all, 0).logfc, row(below, 0).logfc);
  // Values at or below zero only: nothing is left out (the rule reads the largest value above zero).
  DenseMatrix neg(6, 1);
  for (int i = 0; i < 6; ++i) neg.at(i, 0) = i < 2 ? -1 : 0;
  const std::vector<int32_t> g6 = {0, 1, 0, 1, 0, 1};
  const CsrMatrix xn = dense_csr(neg);
  CHECK_EQ(wilcoxon_markers(xn, g6, 2, all).rows[0].z, wilcoxon_markers(xn, g6, 2, below).rows[0].z);
}
namespace {
// 40 target cells (0-39), 200 control cells (40-239), 10 cells left out (240-249).
// Features 0, 1, 2 and 6: one count in 1, 2, 3 and 10 target cells and in no control cell.
// Feature 3: every cell. Feature 4: higher in target cells. Feature 5: every third cell, both
// arms alike. balanced adds feature 7, which brings every compared cell to a depth of 100.
CsrMatrix effect_fixture(std::vector<int32_t>* codes, bool balanced) {
  std::vector<Triplet> v;
  codes->assign(250, -1);
  for (int i = 0; i < 250; ++i) {
    int depth = 20 + i % 5 + 2 + i % 3 + (i < 40) + 2 * (i % 3 == 0) + (i < 3 ? 3 - i : 0) + (i < 10);
    v.push_back({i, 3, float(20 + i % 5)});
    v.push_back({i, 4, float(2 + i % 3 + (i < 40))});
    if (i % 3 == 0) v.push_back({i, 5, 2});
    if (i < 10) v.push_back({i, 6, 1});
    if (i < 240) {
      (*codes)[i] = i < 40 ? 0 : 1;
      if (balanced) v.push_back({i, 7, float(100 - depth)});
    } else
      for (int j : {0, 1, 2, 6}) v.push_back({i, j, 50});  // left-out cells cannot rescue a feature
  }
  for (int j = 0; j < 3; ++j)
    for (int i = 0; i <= j; ++i) v.push_back({i, j, 1});
  return csr_from_triplets(250, balanced ? 8 : 7, v);
}
const EffectRow* effect_row(const EffectResult& r, int feature) {
  for (const auto& e : r.rows)
    if (e.feature == feature) return &e;
  return nullptr;
}
// z of a feature with one count in k target cells and in no control cell: U - mean = 100 k;
// tie-corrected variance 8000/12 * (241 - ((240-k)^3 - (240-k) + k^3 - k) / (240 * 239)).
double one_arm_z(double k) {
  return 100 * k / std::sqrt(8000 / 12. * (241 - (std::pow(240 - k, 3) - (240 - k) + k * k * k - k) / (240. * 239)));
}
}  // namespace
TEST(effect_tests_sparse_target_only_features_under_each_set) {
  std::vector<int32_t> codes;
  const auto x = shifted_log(effect_fixture(&codes, true), 1e4);
  // none: 1, 2 and 3 detecting cells pass the 0.01 fraction and fall to the floor of 10
  // cells. The ten-cell feature is tested and, with no detection among 200 controls, called;
  // the record counts such calls (one_arm). Features 3, 5 and 7 are under the fold-change
  // threshold: not listed, P = 1 in the BH family of five.
  auto r = effect_tests(x, codes, effect_test(effect_compat("none"), "rna", 2));
  CHECK_EQ(r.n_target, 40);
  CHECK_EQ(r.n_control, 200);
  CHECK_EQ(r.features, 8);
  CHECK_EQ(r.dropped_min_pct, 0);
  CHECK_EQ(r.dropped_min_feature_cells, 3);
  CHECK_EQ(r.dropped_logfc, 3);
  CHECK_EQ(r.rows.size(), 2u);
  CHECK_EQ(r.bh_family, 5);
  const auto* ten = effect_row(r, 6);
  const auto* shift = effect_row(r, 4);
  CHECK(ten && shift && !effect_row(r, 0) && !effect_row(r, 1) && !effect_row(r, 2));
  CHECK_NEAR(ten->pct_target, 10 / 40., 1e-15);
  CHECK_EQ(ten->pct_control, 0);
  CHECK_NEAR(ten->z, one_arm_z(10), 1e-12);
  CHECK_NEAR(ten->pval / std::erfc(one_arm_z(10) / std::sqrt(2.0)), 1, 1e-10);
  const auto* low = ten->pval < shift->pval ? ten : shift;
  const auto* high = low == ten ? shift : ten;
  CHECK_NEAR(high->padj / (high->pval * 5 / 2), 1, 1e-12);
  CHECK_NEAR(low->padj / std::min(low->pval * 5, high->pval * 5 / 2), 1, 1e-12);
  CHECK_NEAR(ten->padj_bonferroni / (ten->pval * 8), 1, 1e-12);  // all eight features
  CHECK(ten->padj < .05 && ten->padj_bonferroni < .05);
  CHECK_EQ(r.called_bh, 2);
  CHECK_EQ(r.called_bh_one_arm, 1);
  CHECK_EQ(r.called_bonferroni_one_arm, 1);
  // Seurat 5 fold change: the pseudocount is added to each arm's sum (ten cells at CP10K 100).
  CHECK_NEAR(ten->effect, std::log2((1000 + 1) / 40.) - std::log2(1 / 200.), 1e-5);
  // none without the floor: all four are tested. BH family of eight.
  auto own = effect_compat("none");
  own.min_feature_cells = 0;
  r = effect_tests(x, codes, effect_test(own, "rna", 2));
  CHECK_EQ(r.dropped_min_pct + r.dropped_min_feature_cells, 0);
  CHECK_EQ(r.rows.size(), 5u);
  CHECK_EQ(r.bh_family, 8);
  const auto* one = effect_row(r, 0);
  const auto* two = effect_row(r, 1);
  const auto* three = effect_row(r, 2);
  CHECK(one && two && three && effect_row(r, 6));
  CHECK_NEAR(one_arm_z(1), std::sqrt(5.0), 1e-12);  // one cell: z = sqrt(n_control / n_target)
  CHECK_NEAR(one->z, one_arm_z(1), 1e-12);
  CHECK_NEAR(two->z, one_arm_z(2), 1e-12);
  CHECK_NEAR(three->z, one_arm_z(3), 1e-12);
  CHECK_NEAR(one->padj, one->pval * 8 / 5, 1e-15);
  CHECK_NEAR(two->padj, two->pval * 8 / 4, 1e-15);
  CHECK_NEAR(three->padj, three->pval * 8 / 3, 1e-15);
  // Here the one-cell feature (P 0.025) is called at BH and not at Bonferroni; the others at both.
  CHECK(one->padj < .05 && one->padj_bonferroni > .05 && two->padj_bonferroni < .05 && three->padj_bonferroni < .05);
  CHECK_EQ(r.called_bh_one_arm, 4);
  CHECK_EQ(r.called_bonferroni_one_arm, 3);
  // seurat5 is that set with the continuity correction (the fractions of this fixture have at
  // most three decimals): the same rows, each z half a rank nearer to zero.
  const auto r5 = effect_tests(x, codes, effect_test(effect_compat("seurat5"), "rna", 2));
  CHECK_EQ(r5.rows.size(), r.rows.size());
  CHECK_EQ(r5.bh_family, r.bh_family);
  for (const auto& e : r5.rows) {
    const auto* plain = effect_row(r, e.feature);
    CHECK(plain != nullptr);
    CHECK(std::fabs(e.z) < std::fabs(plain->z) && e.pval > plain->pval);
    CHECK_EQ(e.effect, plain->effect);
  }
  // one target cell among 40 against 200 controls without a count: U - mu = n_control / 2 = 100
  // before the correction, 99.5 after it.
  CHECK_NEAR(effect_row(r5, 0)->z, one_arm_z(1) * 99.5 / 100, 1e-12);
  // seurat4: 1, 2 and 3 of 40 cells are under the 0.1 fraction; the ten-cell feature is tested.
  auto r4 = effect_tests(x, codes, effect_test(effect_compat("seurat4"), "rna", 2));
  CHECK_EQ(r4.dropped_min_pct, 3);
  CHECK_EQ(r4.dropped_min_feature_cells, 0);
  CHECK_EQ(r4.dropped_logfc, 3);
  CHECK_EQ(r4.rows.size(), 2u);
  CHECK_EQ(r4.bh_family, 5);
  CHECK(effect_row(r4, 4) && effect_row(r4, 6));
  // U - mu = 1000, less half a rank. The ten target cells share the largest value, and the tie term
  // of FindMarkers' test leaves that group out: only the 230 zeros are in it.
  const double z_below = 999.5 / std::sqrt(8000 / 12. * (241 - (std::pow(230, 3) - 230) / (240. * 239)));
  CHECK_NEAR(effect_row(r4, 6)->z, z_below, 1e-12);
  CHECK(std::fabs(z_below) < one_arm_z(10) * 999.5 / 1000);
  auto every_tie = effect_compat("seurat4");
  every_tie.tie_skip_largest = false;  // --effect-ties all: the term of R's wilcox.test
  CHECK_NEAR(effect_row(effect_tests(x, codes, effect_test(every_tie, "rna", 2)), 6)->z, one_arm_z(10) * 999.5 / 1000, 1e-12);
  // Seurat 4 fold change: the pseudocount is added to each arm's mean.
  CHECK_NEAR(effect_row(r4, 6)->effect, std::log2(1000 / 40. + 1), 1e-5);
  CHECK_EQ(r4.called_bh_one_arm, 1);
  // Each rule alone.
  EffectTest t;
  t.fold_change = FoldChange::Log1pSum;
  t.min_feature_cells = 2;
  CHECK_EQ(effect_tests(x, codes, t).dropped_min_feature_cells, 1);
  t.min_feature_cells = 3;
  CHECK_EQ(effect_tests(x, codes, t).dropped_min_feature_cells, 2);
  CHECK(effect_row(effect_tests(x, codes, t), 2));
  t.min_feature_cells = 11;
  CHECK_EQ(effect_tests(x, codes, t).dropped_min_feature_cells, 4);
  t.min_feature_cells = 0;
  t.min_pct = .06;
  CHECK_EQ(effect_tests(x, codes, t).dropped_min_pct, 2);
  t.min_pct = 0;
  t.logfc = .1;
  CHECK_EQ(effect_tests(x, codes, t).dropped_logfc, 3);
  t.logfc_scale = 1e6;  // a scale applies to the effect before the threshold
  CHECK_EQ(effect_tests(x, codes, t).dropped_logfc, 0);
}
TEST(effect_tests_without_filters_equal_the_unfiltered_wilcoxon_table) {
  std::vector<int32_t> codes;
  const auto x = shifted_log(effect_fixture(&codes, true), 1e4);
  auto off = effect_compat("seurat4");
  off.min_pct = off.logfc = 0;
  off.min_feature_cells = 0;
  off.continuity = off.round_pct = off.tie_skip_largest = false;
  const auto r = effect_tests(x, codes, effect_test(off, "rna", 1));
  MarkerOptions mo;
  mo.top = 0;
  const auto w = wilcoxon_markers(x, codes, 2, mo);
  CHECK_EQ(r.rows.size(), 8u);
  CHECK_EQ(r.bh_family, 8);
  CHECK_EQ(r.dropped_min_pct + r.dropped_min_feature_cells + r.dropped_logfc, 0);
  for (int k = 0; k < 8; ++k) {  // same order and the same values, bit for bit
    const auto& a = r.rows[k];
    const auto& b = w.rows[k];
    CHECK_EQ(b.group, 0);
    CHECK_EQ(a.feature, b.feature);
    CHECK(a.mean_target == b.mean_in && a.mean_control == b.mean_out && a.effect == b.logfc && a.z == b.z &&
          a.pval == b.pval && a.padj == b.padj && a.pct_target == b.pct_in && a.pct_control == b.pct_out);
  }
  const auto two = effect_tests(x, codes, effect_test(off, "rna", 2));
  for (int k = 0; k < 8; ++k) CHECK(two.rows[k].feature == r.rows[k].feature && two.rows[k].z == r.rows[k].z);
}
#ifdef MSA_WITH_RAPIDGLM
TEST(effect_tests_lr_matches_peak_lr_and_tests_one_arm_peaks) {
  // Peaks 0, 1, 2 and 6 (1, 2, 3 and 10 target cells, no control cell); peak 3 separates the arms
  // together with depth and has no test; peak 4 is higher in target cells; peak 5 is alike in both.
  std::vector<int32_t> codes;
  const auto raw = effect_fixture(&codes, false);
  const auto x = tfidf(raw, TfIdf::LogTfIdf, 1e4);
  const auto depth = row_sums(raw);
  const auto t = effect_test(effect_compat("none"), "atac", 2);
  const auto r = effect_tests(x, codes, t, &raw, &depth);
  CHECK_EQ(r.dropped_min_pct, 1);            // 1/40 is under the 5% floor
  CHECK_EQ(r.dropped_min_feature_cells, 1);  // 2/40 is at the floor, in two cells
  CHECK_EQ(r.dropped_logfc, 0);
  CHECK_EQ(r.rows.size(), 5u);
  CHECK_EQ(r.bh_family, 5);
  CHECK_EQ(r.separation_limit, 2);
  CHECK_EQ(r.invalid, 1);
  std::vector<int64_t> cells(240), features{2, 3, 4, 5, 6};
  std::iota(cells.begin(), cells.end(), 0);
  std::vector<double> group(240, 0), cell_depth(depth.begin(), depth.begin() + 240);
  std::fill(group.begin(), group.begin() + 40, 1);
  const auto expected = glm::da_lr(select_cols(select_rows(raw, cells), features), cell_depth, group, 1);
  for (int k = 0; k < 5; ++k) {
    const auto* e = effect_row(r, features[k]);
    CHECK(e);
    CHECK_EQ(e->status, expected[k].status);
    CHECK_EQ(e->valid, expected[k].valid);
    CHECK_NEAR(e->padj, expected[k].padj, 1e-12);  // BH over the five tested peaks, the one without a test as P = 1
    if (!e->valid) continue;
    CHECK_NEAR(e->statistic, expected[k].statistic, 1e-9);
    CHECK_NEAR(e->pval, expected[k].pval, 1e-12);
    CHECK_NEAR(std::abs(e->z), std::sqrt(expected[k].statistic), 1e-9);
    CHECK_NEAR(e->padj_bonferroni, std::min(1.0, e->pval * 7), 1e-15);
  }
  for (int j : {2, 6}) {  // counts in the target arm only: the limiting likelihood
    const auto* one_arm = effect_row(r, j);
    CHECK_EQ(one_arm->status, std::string("separation_limit"));
    CHECK(std::isnan(one_arm->coefficient) && std::isnan(one_arm->standard_error));
    CHECK(one_arm->valid && one_arm->z > 0 && one_arm->pval < .05);
    CHECK_EQ(one_arm->pct_control, 0);
  }
  CHECK(effect_row(r, 6)->pval < effect_row(r, 2)->pval);
  CHECK(effect_row(r, 4)->z > 0 && effect_row(r, 4)->coefficient > 0);
  // A row without a test has no z, P or Bonferroni value, is listed last and is never called.
  const auto& none = r.rows.back();
  CHECK_EQ(none.feature, 3);
  CHECK_EQ(none.status, std::string("separation"));
  CHECK(!none.valid && std::isnan(none.z) && std::isnan(none.pval) && std::isnan(none.padj_bonferroni));
  CHECK_EQ(none.padj, 1);
  CHECK_EQ(r.called_bh_one_arm, (effect_row(r, 2)->padj < .05) + (effect_row(r, 6)->padj < .05));
  for (size_t k = 1; k + 1 < r.rows.size(); ++k) CHECK(r.rows[k - 1].z >= r.rows[k].z);
  // The Wilcoxon test of accessibility has no LR columns and takes the floors of the Wilcoxon tests.
  auto eo = effect_compat("none");
  eo.atac_test = "wilcoxon";
  eo.atac_min_pct = eo.min_pct;
  eo.atac_min_feature_cells = eo.min_feature_cells;
  const auto w = effect_tests(x, codes, effect_test(eo, "atac", 2), &raw, &depth);
  CHECK_EQ(w.dropped_min_feature_cells, 3);
  CHECK_EQ(w.rows.size(), 4u);
  CHECK(effect_row(w, 6) && std::isnan(effect_row(w, 6)->statistic));
}
#endif
