// --motif-scoring moods against values produced by upstream MOODS 1.9.4.1 through its public API, on the same
// log2-odds matrices, with the forward matrix's threshold on both strands.
#include "msa/motif_moods.hpp"
#include "msa/regulatory.hpp"
#include "test.hpp"

#include <array>
#include <cmath>
#include <string>
#include <vector>

using namespace msa;

namespace {
const std::vector<std::string> kSequences = {"CCGATACCTTAGGCAT", "CCCCTTCCAAGCGATA", "AAGCGATANCCTTGCA", "TTTGACTCATTTCCGG",
                                             "TGACTCATGGCCAACC", "CCAAGGTTATGAGTCA", "ACGTTGCAACGTTGCA", "CCTATCAACCGGTTAA"};
const std::array<double, 4> kBackground{0.25984251968503935, 0.2992125984251969, 0.1889763779527559, 0.25196850393700787};

std::vector<Motif> test_motifs() {
  Motif site;
  site.id = "M1";
  site.name = "site8";
  site.counts = {{0, 1, 0, 19}, {1, 0, 18, 1}, {19, 0, 1, 0}, {0, 19, 0, 1}, {1, 0, 1, 18}, {0, 19, 1, 0}, {18, 1, 0, 1}, {1, 0, 0, 19}};
  Motif gata;
  gata.id = "M2";
  gata.name = "gata4";
  gata.counts = {{0, 0, 20, 0}, {20, 0, 0, 0}, {0, 0, 0, 20}, {20, 0, 0, 0}};
  return {site, gata};
}
}  // namespace

TEST(moods_thresholds_match_upstream) {
  const auto motifs = test_motifs();
  const auto site = moods_profile(motifs[0], kBackground, 0.8, 5e-5);
  CHECK(!site.unattainable);
  CHECK(site.threshold == 10.9875);
  const auto gata = moods_profile(motifs[1], kBackground, 0.8, 5e-5);
  CHECK(gata.unattainable);  // a 4-base profile cannot reach P = 5e-5: the best score less half the smallest gap
  CHECK(std::abs(gata.threshold - 4.808289002916496) < 1e-12);
}

TEST(moods_scan_matches_upstream_sites) {
  MotifScanOptions o;
  o.scoring = "moods";
  o.short_policy = "max-score";
  o.background = "sequence";
  o.gc_denominator = "all";
  const auto out = scan_motifs(kSequences, test_motifs(), o);
  std::vector<std::vector<int>> by_motif(2);
  for (int64_t row = 0; row < out.matrix.n_rows; ++row)
    for (int64_t x = out.matrix.indptr[row]; x < out.matrix.indptr[row + 1]; ++x) by_motif[out.matrix.indices[x]].push_back(int(row));
  // The 8-base site on either strand, including a reverse-strand site ending on the last base.
  CHECK((by_motif[0] == std::vector<int>{3, 4, 5}));
  // The 4-base site on either strand. Sequences 1 and 2 hold it on the last base of an A/C/G/T run, which MOODS does not report.
  CHECK((by_motif[1] == std::vector<int>{0, 7}));
}

TEST(moods_scoring_needs_max_score_policy) {
  MotifScanOptions o;
  o.scoring = "moods";
  o.background = "sequence";
  bool failed = false;
  try {
    scan_motifs(kSequences, test_motifs(), o);
  } catch (const std::exception&) {
    failed = true;
  }
  CHECK(failed);
}
