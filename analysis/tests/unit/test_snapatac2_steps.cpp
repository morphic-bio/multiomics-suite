#include "test.hpp"

#include <cmath>
#include <limits>
#include <numeric>

#include "msa/sklearn_logistic.hpp"
#include "msa/sklearn_mixture.hpp"
#include "msa/snapatac2_doublets.hpp"
#include "msa/snapatac2_markers.hpp"
#include "msa/snapatac2_motifs.hpp"

// Small checks of the SnapATAC2 steps after the ATAC chain (doublets, marker regions, the
// two-group test, motif enrichment) and of the scikit-learn pieces they call. The comparisons
// with the packages themselves are in tests/python/test_snapatac2_steps.py (reference files
// written by the packages); the expected orders of labels below are natsort's
// (validation/snapatac2_compat/blackbox_natsort.py) and the first simulated pairs numpy's.

namespace sa = msa::snapatac2;
namespace sk = msa::sklearn;

namespace {
msa::CsrMatrix dense_csr(const std::vector<std::vector<float>>& rows) {
  std::vector<msa::Triplet> t;
  for (size_t i = 0; i < rows.size(); ++i)
    for (size_t j = 0; j < rows[i].size(); ++j)
      if (rows[i][j] != 0.0f) t.push_back({static_cast<int64_t>(i), static_cast<int32_t>(j), rows[i][j]});
  return msa::csr_from_triplets(static_cast<int64_t>(rows.size()), static_cast<int64_t>(rows[0].size()), t);
}
}  // namespace

TEST(snapatac2_steps_numpy_sum_order) {
  // under 8 values in sequence; up to 128 eight partial sums by position modulo 8
  const std::vector<double> a = {1e16, 1.0, -1e16, 1.0};
  CHECK_EQ(sk::numpy_pairwise_sum(a.data(), 4), 1.0);
  std::vector<double> b(16, 0.0);
  b[0] = 1e16;
  b[1] = 1.0;
  b[8] = -1e16;
  b[9] = 1.0;
  CHECK_EQ(sk::numpy_pairwise_sum(b.data(), 16), 2.0);
  double sequential = 0.0;
  for (double v : b) sequential += v;
  CHECK_EQ(sequential, 1.0);
}

TEST(snapatac2_steps_digamma) {
  CHECK_NEAR(sk::digamma(1.0), -0.5772156649015329, 3e-15);
  CHECK_NEAR(sk::digamma(0.5), -0.5772156649015329 - 2.0 * std::log(2.0), 5e-15);
  // the recurrence psi(x + 1) = psi(x) + 1 / x across the switch to the series at 10
  CHECK_NEAR(sk::digamma(10.25), sk::digamma(9.25) + 1.0 / 9.25, 2e-15);
  CHECK_NEAR(sk::digamma(2809.5), std::log(2809.5) - 0.5 / 2809.5 - 1.0 / (12.0 * 2809.5 * 2809.5), 1e-13);
}

TEST(snapatac2_steps_simulated_pairs) {
  // numpy.random.seed(2); numpy.random.randint(0, 270, size=(540, 2))
  const std::vector<int64_t> p = sa::simulate_pairs(270, 2.0, 2);
  CHECK_EQ(p.size(), size_t(1080));
  const int64_t first[] = {168, 15, 72, 22, 75, 263, 162, 95};
  for (int i = 0; i < 8; ++i) CHECK_EQ(p[i], first[i]);
  CHECK_EQ(sa::simulate_pairs(7, 2.5, 0).size(), size_t(34));  // int(7 * 2.5) = 17 pairs
}

TEST(snapatac2_steps_stacked_matrix) {
  const msa::CsrMatrix x = dense_csr({{1, 0, 2, 0}, {0, 3, 1, 0}, {0, 0, 0, 5}});
  const msa::CsrMatrix s = sa::stack_with_doublets(x, {0, 1, 2, 2, 1, 0});
  CHECK_EQ(s.n_rows, int64_t(6));
  s.validate("stacked");
  // row 3 = rows 0 + 1; row 4 = twice row 2; row 5 = rows 1 + 0
  CHECK_EQ(s.indptr[4] - s.indptr[3], int64_t(3));
  CHECK_EQ(s.data[s.indptr[3] + 2], 3.0f);  // column 2: 2 + 1
  CHECK_EQ(s.indptr[5] - s.indptr[4], int64_t(1));
  CHECK_EQ(s.data[s.indptr[4]], 10.0f);
  for (int64_t k = 0; k < 3; ++k) CHECK_EQ(s.data[s.indptr[3] + k], s.data[s.indptr[5] + k]);
}

TEST(snapatac2_steps_doublet_scores) {
  // one dimension: two cells at 0 and 10, four simulated rows next to the second cell
  msa::DenseMatrix e(6, 1);
  const double at[] = {0.0, 10.0, 10.1, 10.2, 9.9, 9.8};
  for (int i = 0; i < 6; ++i) e.at(i, 0) = at[i];
  const sa::DoubletScores s = sa::doublet_scores(e, 2, 1, 0.1, 1);
  CHECK_EQ(s.k_adj, 3);  // round(1 * (1 + 4 / 2))
  CHECK_EQ(s.sim_neighbours[0], 2);  // the cell at 0: the other cell is 10 away, the nearest three are 9.8, 9.9 and the cell at 10
  CHECK_EQ(s.sim_neighbours[1], 3);
  CHECK(s.score_obs[1] > s.score_obs[0]);
  const double q = (3.0 + 1) / (3.0 + 2), r = 2.0;
  CHECK_EQ(s.score_obs[1], q * 0.1 / r / (1 - 0.1 - q * (1 - 0.1 - 0.1 / r)));
  const sa::DoubletFilter f = sa::filter_doublets({0.2, 0.5, 0.5000001, 0.9});
  CHECK_EQ(f.removed, int64_t(2));  // above the threshold only
  CHECK(f.keep[1] == 1 && f.keep[2] == 0);
  CHECK_NEAR(f.doublet_rate, 0.5, 0.0);
}

TEST(snapatac2_steps_kmeans_and_mixture) {
  // two groups of values, as discrete as doublet scores are
  std::vector<double> x;
  for (int i = 0; i < 300; ++i) x.push_back(0.05 + 0.01 * (i % 7));
  for (int i = 0; i < 60; ++i) x.push_back(0.55 + 0.02 * (i % 5));
  msa::NumpyRandomState rs(11);
  const sk::KMeans km = sk::kmeans_1d(x, rs);
  int64_t ones = 0;
  for (int32_t l : km.labels) ones += l;
  CHECK(ones == 60 || ones == 300);
  CHECK(km.labels[0] != km.labels[359]);
  CHECK_NEAR(km.centers[km.labels[0]], 0.05 + 0.01 * 3.0, 0.005);
  sk::MixtureOptions o;
  o.random_state = 11;
  const sk::BayesianMixture m = sk::bayesian_gaussian_mixture_1d(x, o);
  CHECK_EQ(m.starts.size(), size_t(10));
  CHECK(m.converged);
  const int hi = m.component_of_largest_mean();
  CHECK_NEAR(m.parameters.means[hi], 0.59, 0.01);
  CHECK_NEAR(m.parameters.means[1 - hi], 0.08, 0.01);
  CHECK_NEAR(m.weights[0] + m.weights[1], 1.0, 1e-15);
  const std::vector<double> p = m.predict_proba({0.06, 0.58, 0.3});
  CHECK_NEAR(p[0] + p[1], 1.0, 1e-12);
  CHECK(p[0 * 2 + hi] < 1e-6 && p[1 * 2 + hi] > 1.0 - 1e-6);
  // the kept start is the first with the largest final lower bound
  for (size_t s = 0; s < m.starts.size(); ++s) CHECK(m.starts[s].lower_bound.back() <= m.lower_bound);
  CHECK_EQ(m.starts[m.kept_start].lower_bound.back(), m.lower_bound);
}

TEST(snapatac2_steps_natural_order) {
  const std::vector<std::string> a = sa::natural_order({"c10", "c2", "c1", "b3", "a", "a1", "a01", "A2", "c2x", "c2x10", "c2x9", "c", "c2"});
  const std::vector<std::string> ea = {"A2", "a", "a01", "a1", "b3", "c", "c1", "c2", "c2x", "c2x9", "c2x10", "c10"};
  CHECK(a == ea);
  const std::vector<std::string> b = sa::natural_order({"01", "1", "001", "10", "010"});
  const std::vector<std::string> eb = {"001", "01", "1", "010", "10"};
  CHECK(b == eb);
  const std::vector<std::string> c = sa::natural_order({"3", "-1", "10", "0", "2", "1"});
  const std::vector<std::string> ec = {"0", "1", "2", "3", "10", "-1"};
  CHECK(c == ec);
  const std::vector<int64_t> l = sa::region_lengths({"chr1:100-601", "chrX:5-25"});
  CHECK_EQ(l[0], int64_t(501));
  CHECK_EQ(l[1], int64_t(20));
}

TEST(snapatac2_steps_marker_regions) {
  // eight groups of one cell; feature 0 is open in group "10" only, feature 1 the same in all
  std::vector<std::vector<float>> rows(8, std::vector<float>{0, 4, 2});
  rows[7][0] = 9;
  for (int g = 0; g < 8; ++g) rows[g][2] = static_cast<float>(1 + g);
  const std::vector<std::string> groups = {"0", "1", "2", "3", "4", "5", "6", "10"};
  const sa::MarkerRegions m = sa::marker_regions(dense_csr(rows), groups, {500, 500, 500});
  CHECK(m.groups == groups);  // natural order: "10" last
  CHECK_EQ(m.markers[7].size(), size_t(1));
  CHECK_EQ(m.markers[7][0], 0);
  CHECK_EQ(m.n_rows, int64_t(1));
  // a z-score over G groups is at most sqrt(G - 1)
  CHECK_NEAR(m.z.at(7, 0), std::sqrt(7.0), 1e-12);
  CHECK(m.sf.at(7, 0) < 0.01);
  // seven groups can reach the default threshold (the upper tail of sqrt(6) is 0.0072), six cannot (0.0127)
  CHECK(0.5 * std::erfc(std::sqrt(6.0) / std::sqrt(2.0)) < 0.01);
  CHECK(0.5 * std::erfc(std::sqrt(5.0) / std::sqrt(2.0)) > 0.01);
}

TEST(snapatac2_steps_benjamini_hochberg) {
  const std::vector<double> q = sa::p_adjust_bh({0.01, 0.04, 0.03, 0.5});
  CHECK_NEAR(q[0], 0.04, 1e-15);
  CHECK_NEAR(q[1], 0.04 * 4.0 / 3.0, 1e-15);
  CHECK_EQ(q[2], q[1]);  // the running minimum from the largest P down
  CHECK_NEAR(q[3], 0.5, 0.0);
  const std::vector<double> one = sa::p_adjust_bh({0.9, 0.8});
  CHECK_EQ(one[0], 0.9);
  CHECK_EQ(one[1], 0.9);
}

TEST(snapatac2_steps_lbfgs_and_logistic) {
  // a quadratic bowl: the iteration ends at its minimum
  const auto bowl = [](const std::vector<double>& x, std::vector<double>& g) {
    g[0] = 2.0 * (x[0] - 3.0);
    g[1] = 20.0 * (x[1] + 1.0);
    return (x[0] - 3.0) * (x[0] - 3.0) + 10.0 * (x[1] + 1.0) * (x[1] + 1.0);
  };
  sk::LbfgsOptions o;
  o.pgtol = 1e-10;
  const sk::LbfgsResult r = sk::lbfgsb_unconstrained(bowl, {0.0, 0.0}, o);
  CHECK(r.status == 0 || r.status == 1);
  CHECK_NEAR(r.x[0], 3.0, 1e-6);
  CHECK_NEAR(r.x[1], -1.0, 1e-6);
  // presence more frequent in the second group: a positive coefficient, a likelihood above the reduced fit's
  const int n = 80;
  std::vector<double> x0(n), x1(2 * n), y(n);
  for (int i = 0; i < n; ++i) {
    x0[i] = 5.0 + 0.03 * (i % 11);
    x1[2 * i] = x0[i];
    x1[2 * i + 1] = i < 40 ? 0.0 : 1.0;
    y[i] = (i < 40 ? i % 5 == 0 : i % 5 != 0) ? 1.0 : 0.0;
  }
  const sk::LogisticFit reduced = sk::logistic_regression(x0, n, 1, y);
  const sk::LogisticFit full = sk::logistic_regression(x1, n, 2, y);
  CHECK_EQ(reduced.status, 0);
  CHECK_EQ(full.status, 0);
  CHECK(full.coef[1] > 1.0);
  CHECK(full.log_likelihood > reduced.log_likelihood + 5.0);
}

TEST(snapatac2_steps_diff_test_filters) {
  // 20 cells per group; feature 0 open in 15 cells of group 1 and 2 of group 2, feature 1 in every other
  // cell of both, feature 2 in no cell; feature 3 makes the totals of the two groups equal (78 with the + 1)
  std::vector<std::vector<float>> rows;
  for (int i = 0; i < 40; ++i) {
    std::vector<float> r(4, 0.0f);
    r[0] = (i < 20 && i % 4 != 0) ? 1.0f : (i >= 20 && i % 10 == 0 ? 1.0f : 0.0f);
    r[1] = i % 2 == 0 ? 2.0f : 0.0f;
    r[3] = static_cast<float>(1 + i % 3 + (i >= 20 && i < 32 ? 1 : 0));
    rows.push_back(r);
  }
  std::vector<int64_t> g1(20), g2(20);
  std::iota(g1.begin(), g1.end(), 0);
  std::iota(g2.begin(), g2.end(), 20);
  // feature 3 is present in every cell: a fit on one class is refused, so it is not given
  const sa::DiffTest d = sa::diff_test(dense_csr(rows), g1, g2, {0, 1, 2});
  CHECK_EQ(d.features_given, int64_t(3));
  CHECK_EQ(d.features_passing_min_pct, int64_t(2));  // feature 2 is in no cell
  CHECK_EQ(d.feature.size(), size_t(1));             // feature 1: the same in both groups, under the fold-change bound
  CHECK_EQ(d.feature[0], int64_t(0));
  CHECK_NEAR(d.log2_fold_change[0], std::log2(16.0 / 3.0), 1e-14);
  CHECK(d.p_value[0] < 1e-3);
  CHECK_EQ(d.adjusted_p_value[0], d.p_value[0]);
  CHECK_EQ(int(d.status_reduced[0]), 0);
  CHECK_EQ(int(d.status_full[0]), 0);
}

TEST(snapatac2_steps_hypergeometric) {
  // 4 regions, 2 with the motif, 2 drawn: P(0) = 1/6, P(1) = 4/6, P(2) = 1/6
  CHECK_NEAR(sa::hypergeom_cdf(0, 4, 2, 2), 1.0 / 6.0, 1e-16);
  CHECK_NEAR(sa::hypergeom_cdf(1, 4, 2, 2), 5.0 / 6.0, 2e-16);
  CHECK_EQ(sa::hypergeom_cdf(2, 4, 2, 2), 1.0);
  CHECK_EQ(sa::hypergeom_cdf(-1, 4, 2, 2), 0.0);
  CHECK_EQ(sa::hypergeom_cdf(0, 50, 0, 10), 1.0);  // no region with the motif
  // far in the upper tail the function is 1 to the last place, and 1 - it is 0
  CHECK_EQ(sa::hypergeom_cdf(40, 100000, 400, 500), 1.0);
}

TEST(snapatac2_steps_motif_scanner) {
  sa::DnaMotif m;
  m.id = "toy";
  m.probability = {{0.97, 0.01, 0.01, 0.01}, {0.0, 1.0, 0.0, 0.0}, {0.01, 0.01, 0.97, 0.01}, {0.01, 0.01, 0.01, 0.97},
                   {0.97, 0.01, 0.01, 0.01}, {0.0, 1.0, 0.0, 0.0}, {0.01, 0.01, 0.97, 0.01}, {0.01, 0.01, 0.01, 0.97}};
  const sa::MotifScanner s(m);
  CHECK_EQ(s.size(), size_t(8));
  const double t5 = s.threshold(1e-5), t3 = s.threshold(1e-3);
  CHECK(t5 > t3);  // a smaller P value needs a higher score
  CHECK(s.cdf().back().second > 1.0 - 1e-9 && s.cdf().back().second < 1.0 + 1e-9);
  const std::string hit = "TTTTACGTACGTTTTT";
  const auto sites = s.find(hit, t5);
  CHECK_EQ(sites.size(), size_t(1));
  CHECK_EQ(sites[0].first, size_t(4));
  // the best score: the sum of ln(p / 0.25) of the consensus (the zeros became 0.0001 and the row was divided by its sum)
  const double exact = 6.0 * std::log(0.97 / 0.25) + 2.0 * std::log((1.0 / 1.0003) / 0.25);
  CHECK_NEAR(sites[0].second, exact, 1e-12);
  CHECK(s.exists("ttttacgtacgttttt", t5));           // lower case counts
  CHECK(s.exists("AAAAACGTACGTAAAA", t5, false));
  CHECK(!s.exists("AAAAACGTACGAAAAA", t5, false));
  CHECK(s.exists("TTTTACGTACGTTTTT", t5, true));
  // the reverse complement of the site is found through the second strand only
  // (ACGTACGT is its own reverse complement, so a motif without that symmetry is used)
  sa::DnaMotif a;
  a.id = "asym";
  a.probability = std::vector<std::array<double, 4>>(10, std::array<double, 4>{0.97, 0.01, 0.01, 0.01});
  const sa::MotifScanner sa_scan(a);
  const double ta = sa_scan.threshold(1e-5);
  CHECK(sa_scan.exists("CCAAAAAAAAAACC", ta, false));
  CHECK(!sa_scan.exists("CCTTTTTTTTTTCC", ta, false));
  CHECK(sa_scan.exists("CCTTTTTTTTTTCC", ta, true));
  // N scores 0: a site with one N has a lower score than without
  const auto with_n = sa_scan.find("CCAAAAANAAAACC", -1e9);
  const auto without = sa_scan.find("CCAAAAAAAAAACC", -1e9);
  CHECK_NEAR(without[2].second - with_n[2].second, std::log(0.97 / 0.25), 1e-12);
  // the six-decimal conversion of a count matrix
  const sa::DnaMotif c = sa::motif_from_counts("c", {{1, 2, 0, 0}});
  CHECK_EQ(c.probability[0][0], 0.333333);
  CHECK_EQ(c.probability[0][1], 0.666667);
}

TEST(snapatac2_steps_motif_enrichment) {
  sa::DnaMotif a;
  a.id = "A10";
  a.probability = std::vector<std::array<double, 4>>(10, std::array<double, 4>{0.97, 0.01, 0.01, 0.01});
  std::vector<std::string> seqs;
  for (int i = 0; i < 12; ++i) seqs.push_back(i < 4 ? "GGCCAAAAAAAAAACCGG" : (i == 4 ? "GGCCTTTTTTTTTTCCGG" : "GGCCGGCCGGCCGGCCGG"));
  const sa::MotifEnrichment e = sa::motif_enrichment({a}, seqs, {{"first", {0, 1, 2, 3}}, {"rest", {4, 5, 6, 7, 8, 9, 10, 11}}});
  CHECK_EQ(e.n_background, int64_t(12));
  CHECK_EQ(e.bound_background[0], int64_t(5));
  CHECK_EQ(e.groups[0].bound[0], int64_t(4));
  CHECK_EQ(e.groups[1].bound[0], int64_t(1));
  CHECK_NEAR(e.groups[0].log2_fold_change[0], std::log2((4.0 / 4.0) / (5.0 / 12.0)), 1e-15);
  // enriched: 1 - P(X <= 4) = P(more than 4 of 4) = 0
  CHECK_EQ(e.groups[0].p_value[0], 0.0);
  // depleted: P(X <= 1) with 8 drawn of 12, 5 with the motif: C(5,1)C(7,7)/C(12,8) (0 is impossible)
  CHECK_NEAR(e.groups[1].p_value[0], 5.0 / 495.0, 1e-16);
  CHECK_EQ(e.bound_bits[0][0], uint8_t(0xF8));  // the first five sequences
}
