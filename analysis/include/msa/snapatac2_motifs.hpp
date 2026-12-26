// tl.motif_enrichment of SnapATAC2 2.8.0 at its defaults, with its motif scanner.
//
//   motifs = snap.read_motifs(meme_file)
//   snap.tl.motif_enrichment(motifs, regions, genome_fasta, background=None, method=None)
//
// Written from the public source of SnapATAC2 2.8.0 (MIT): snapatac2/tools/_motif.py,
// snapatac2-core/src/motif.rs (the scanner, its score distribution and its threshold) and
// snapatac2-python/src/motif.rs (the search on both strands). Checked on identical sequences
// against SnapATAC2 (validation/snapatac2_compat/export_motif_steps.py, compare_motif_steps.py;
// tests/python/test_snapatac2_steps.py).
//
// The scanner is not the suite's existing one (msa/regulatory.hpp): another pseudocount, another
// background, another threshold, another way to the threshold. METHODS.md has the comparison.
// The regulatory command calls them for --enrichment snapatac2 (set by --enrichment-compat snapatac2;
// src/regulatory_snapatac2.cpp).
#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace msa {
namespace snapatac2 {

struct DnaMotif {
  std::string id;                                  // the text after "MOTIF" on its line
  std::vector<std::array<double, 4>> probability;  // A, C, G, T per position
};
// snap.read_motifs: the motifs of a MEME file (the letter-probability matrices; the header and the
// background line of the file are not read).
std::vector<DnaMotif> read_meme(const std::string& path);
// The conversion the Python reference chain applies to a count matrix before SnapATAC2 reads it:
// every row divided by its sum and written with six decimals.
DnaMotif motif_from_counts(const std::string& id, const std::vector<std::array<double, 4>>& counts);

// motif.with_nucl_prob(a, c, g, t): the scanner of one motif. Probabilities of exactly 0 become
// 0.0001 and the row is divided by its sum when that is not 1; a position's score for a base is
// ln(probability / background), N scores 0, and a site's score is the sum over the motif. The
// distribution of the score under the background is built position by position on a grid of at
// most 200,000 bins of width 1e-5 or more, and the threshold for a P value is the score at which
// that distribution reaches 1 - P, interpolated between grid points.
class MotifScanner {
 public:
  explicit MotifScanner(const DnaMotif& motif, const std::array<double, 4>& background = {0.25, 0.25, 0.25, 0.25});
  size_t size() const { return score_.size(); }
  // cdf.prob_inverse(1 - pvalue)
  double threshold(double pvalue = 1e-5) const;
  // find(seq, pvalue): the start and the score of every site on the given strand whose score is at
  // least the threshold, in order.
  std::vector<std::pair<size_t, double>> find(const std::string& seq, double threshold) const;
  // exist(seq, pvalue, rc=True): a site on the sequence or on its reverse complement.
  bool exists(const std::string& seq, double threshold, bool reverse_complement = true) const;
  const std::vector<std::pair<double, double>>& cdf() const { return cdf_; }

 private:
  bool any_site(const char* seq, size_t length, double threshold) const;
  std::vector<std::array<double, 4>> score_;   // ln(p / background) per position and base
  std::vector<double> remaining_best_;         // the best score of the positions after each one
  std::vector<std::pair<double, double>> cdf_; // (score, cumulative probability), runs of equal values cut to their ends
};

struct MotifEnrichmentOptions {
  double pvalue = 1e-5;   // of a site (the default of exists())
  int threads = 1;
};
struct MotifEnrichmentGroup {
  std::string group;
  int64_t n_regions = 0;                 // N_fg
  std::vector<int64_t> bound;            // per motif: regions of the group with a site (n_fg)
  std::vector<double> log2_fold_change;  // +/- infinity where one of the two counts is 0
  std::vector<double> p_value;
  std::vector<double> adjusted_p_value;  // Benjamini-Hochberg over the motifs, within the group
};
struct MotifEnrichment {
  int64_t n_background = 0;              // N_bg: the distinct regions of all groups
  std::vector<int64_t> bound_background; // per motif (n_bg)
  std::vector<double> threshold;         // per motif
  std::vector<MotifEnrichmentGroup> groups;
  // per motif, one bit per sequence (bit 7 of the first byte is the first sequence): a site exists
  std::vector<std::vector<uint8_t>> bound_bits;
};
// motif_enrichment(background=None), hence method="hypergeometric": `sequences` are the distinct
// regions of all groups (the background), `groups` the indices of each group's regions. Per motif
// and group, with n_fg of N_fg regions of the group and n_bg of N_bg regions of the background
// holding a site: log2 fold change = log2((n_fg / N_fg) / (n_bg / N_bg)) (0 when both counts are 0,
// -inf or +inf when one is); P = 1 - hypergeom.cdf(n_fg, N_bg, n_bg, N_fg) when the fold change
// is >= 0, that is the probability of MORE than n_fg, and hypergeom.cdf otherwise.
// Not written: a separate `background` and method="binomial".
MotifEnrichment motif_enrichment(const std::vector<DnaMotif>& motifs, const std::vector<std::string>& sequences,
                                 const std::vector<std::pair<std::string, std::vector<int64_t>>>& groups,
                                 const MotifEnrichmentOptions& options = MotifEnrichmentOptions());

// scipy.stats.hypergeom.cdf(k, M, n, N) as scipy evaluates it (the shorter tail is summed and, on
// the upper side, taken from 1).
double hypergeom_cdf(int64_t k, int64_t M, int64_t n, int64_t N);

}  // namespace snapatac2
}  // namespace msa
