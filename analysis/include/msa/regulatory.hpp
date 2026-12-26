// Native motif scanning, chromVAR deviations and matched-background peak/gene links.
#pragma once
#include <array>
#include <memory>

#include "msa/anndata.hpp"
#include "msa/cli_args.hpp"
#include "msa/genome.hpp"

namespace msa {
struct Motif {
  std::string id, name;
  std::vector<std::array<double, 4>> counts;
};
struct MotifScanOptions {
  double pvalue = 5e-5, pseudocount = 0.8;
  int precision = 1000, threads = 1;
  bool allow_max_score = false;  // source compatibility; use short_policy in new callers
  std::string short_policy = "strict";
  int summit_window = 50, max_mismatches = 0;
  std::vector<int64_t> summits;  // offsets within each peak
  std::string background = "gc-symmetric", gc_denominator = "acgt";
  std::string scoring = "native";  // native (integer log odds) or moods (see motif_moods.hpp)
};
struct ShortPeak;
struct ShortMotifDetails {
  size_t motif;
  std::vector<ShortPeak> peaks;
};
struct MotifMatches {
  CsrMatrix matrix, rules;
  std::vector<std::shared_ptr<ShortMotifDetails>> short_details;
  std::vector<double> gc;
  Value record;
};
std::vector<Motif> read_jaspar(const std::string& path);
MotifMatches scan_motifs(const std::vector<std::string>& sequences, const std::vector<Motif>& motifs,
                         const MotifScanOptions& options = {});
std::vector<std::string> peak_sequences(const std::string& fasta, const std::vector<Interval>& peaks,
                                        const ChromSizes& chroms);
struct BackgroundOptions {
  int iterations = 50, bins = 50;
  double width = 0.1;
  uint64_t seed = 0;
  std::string draw = "native";
};
// Matrix is peaks x iterations, zero-based indices. Empty peaks map to themselves but are
// excluded from the sampling population. Degenerate bias dimensions are explicitly regularized.
DenseMatrix background_peaks(const CsrMatrix& counts, const std::vector<double>& gc,
                             const BackgroundOptions& options = {});
DenseMatrix chromvar_background_peaks(const CsrMatrix& counts, const std::vector<double>& gc,
                                     const BackgroundOptions& options);
struct ChromvarResult {
  DenseMatrix deviations, z;
  std::vector<int64_t> valid_cells;
  Value record;
};
ChromvarResult chromvar(const CsrMatrix& counts, const CsrMatrix& matches, const DenseMatrix& backgrounds,
                        int threads = 1, double min_expected = 1);
std::vector<int64_t> enrichment_universe(const std::vector<double>& gc,
                                         const std::vector<int64_t>& foreground, int64_t background_size,
                                         uint64_t seed);
// Motifs with testable[j] == false (profiles that could not be scored, e.g. a strict tail that
// is unattainable) get status "unscorable", missing fold/p-values, and are excluded from the BH
// family. An empty vector means every motif is testable.
Frame motif_enrichment(const CsrMatrix& matches, const std::vector<Motif>& motifs,
                       const std::vector<int64_t>& foreground, const std::vector<int64_t>& universe,
                       const std::vector<bool>& testable = {});
// Signac's default LinkPeaks rule: a pair gets a background and a z-score when |correlation| >
// min_correlation, and is returned when its one-sided normal p-value (half of the two-sided pval
// column) < pvalue. min_correlation 0 with pvalue 1 tests and returns every pair.
struct LinkOptions {
  int64_t distance = 500000;
  int backgrounds = 200, min_cells = 10, threads = 1;
  uint64_t seed = 0;
  double min_correlation = 0.05, pvalue = 0.05;
  std::string window = "midpoint", detection = "at-least", sampler = "native", rng = "native";
  std::string pcolumn = "two-sided", adjustment = "bh", trans = "chromosome";
  int min_peaks = 1;
  bool configured = false, capture_backgrounds = false;
  std::vector<std::string> chromosome_names;
};
// The table holds the returned pairs; its index is the pair's place among the correlated pairs, so
// a pair has the same index whatever the cutoffs. padj is BH over every correlated pair, a pair
// without a z-score counting as p = 1. The record holds the pair counts, cutoffs and family size.
struct LinkResult {
  Frame table;
  Value record;
  // Validation-only diagnostics, populated only on explicit request.
  std::vector<std::pair<int64_t,int64_t>> tested_pairs;
  std::vector<std::vector<int64_t>> background_draws;
};
LinkResult peak_gene_links(const CsrMatrix& atac, const CsrMatrix& rna, const std::vector<Interval>& peaks,
                           const std::vector<Gene>& genes, const std::vector<double>& gc,
                           const LinkOptions& options = {});
LinkResult configured_peak_gene_links(const CsrMatrix& atac, const CsrMatrix& rna,
                           const std::vector<Interval>& peaks, const std::vector<Gene>& genes,
                           const std::vector<double>& gc, const LinkOptions& options);
std::string regulatory_usage();
int run_regulatory(const Args& args);
// Validate CLI options without opening biological inputs or creating outputs.
void validate_regulatory_options(const Args& args);
}  // namespace msa
