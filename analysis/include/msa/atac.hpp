// ATAC QC metrics and feature matrices computed from the fragment store.
#pragma once

#include <string>
#include <vector>

#include "msa/fragments.hpp"
#include "msa/genome.hpp"
#include "msa/sparse.hpp"
#include "msa/value.hpp"

namespace msa {

// How a fragment contributes to a feature (tile, peak, gene region).
//   paired-insertion: +1 for each distinct feature containing either Tn5 insertion site
//                     (a fragment with both sites in one feature counts once) [default];
//   insertion:        +1 per insertion site (a fragment can add 2 to one feature);
//   fragment:         +1 for each feature the fragment interval overlaps.
enum class Counting { PairedInsertion, Insertion, Fragment };
Counting parse_counting(const std::string& s);
std::string counting_name(Counting c);

struct AtacQcOptions {
  int64_t tss_half_window = 2000;  // profile spans TSS +/- this
  int64_t tss_center_half = 5;     // centre = mean over TSS +/- 5 bp (11 positions)
  int64_t tss_flank = 100;         // background = outermost 100 bp at each end
  double tss_pseudocount = 0.1;
  std::vector<std::string> tss_exclude_chroms = {"chrM", "M", "MT"};
  int64_t nfr_max = 147;   // nucleosome-free: length < 147
  int64_t mono_max = 294;  // mono-nucleosome: 147 <= length <= 294
  int64_t size_hist_max = 1000;
  // Signac's per-cell definitions, computed in addition when set (METHODS.md, "QC metrics as Signac
  // computes them").
  //   signac_tss: TSSEnrichment(fast = TRUE). One TSS per protein-coding gene (start of the gene
  //   record on +, its end on -), none on the chromosomes of signac_tss_exclude_chroms; fragment
  //   ends counted in a window of 1,001 bp around each TSS and in two 100-bp windows 901 to 1,000 bp
  //   away, once for every TSS whose window holds them, with the offsets of Signac's cut-site code.
  //   signac_nucleosome: NucleosomeSignal. Fragments with 147 < length < 294 over fragments with
  //   length < 147, every chromosome of the table, the mitochondrial one included; 0/0 is NaN.
  bool signac_tss = false;
  bool signac_nucleosome = false;
  std::vector<std::string> signac_tss_exclude_chroms = {"chrM", "Mt", "MT"};
  std::string signac_gene_type = "protein_coding";
};

// What the per-cell QC columns of a run hold (the default is every field false).
struct AtacQcColumns {
  bool fragments_all = false;      // atac_n_fragment counts mitochondrial fragments too
  bool signac_tss = false;         // atac_tsse and the two insertion counts are Signac's
  bool signac_nucleosome = false;  // atac_nucleosome_signal is Signac's
};

struct AtacQc {
  std::vector<int64_t> n_fragment;  // unique fragments on non-mitochondrial chromosomes
  std::vector<int64_t> n_mito;
  std::vector<int64_t> n_reads;     // sum of duplicate counts (all chromosomes in the table)
  std::vector<double> frac_dup;
  std::vector<double> frac_mito;
  std::vector<double> tsse;
  std::vector<int64_t> tss_center;  // insertions within TSS +/- center_half
  std::vector<int64_t> tss_flank;   // insertions in the two flanks
  std::vector<int64_t> n_nfr;
  std::vector<int64_t> n_mono;
  std::vector<double> nucleosome_signal;
  CsrMatrix per_chrom;              // cells x chromosomes, fragment counts
  std::vector<int64_t> size_hist;   // index = length; [0] = longer than size_hist_max
  std::vector<int64_t> tss_profile; // library insertion profile, length 2*half+1
  double library_tsse = 0.0;
  double frac_insertions_near_tss = 0.0;
  size_t n_tss = 0;
  // Filled when AtacQcOptions asks for Signac's definitions.
  std::vector<int64_t> signac_tss_center;  // fragment ends counted in the 1,001-bp windows
  std::vector<int64_t> signac_tss_flank;   // fragment ends counted in the flank windows
  std::vector<double> signac_tsse;
  std::vector<int64_t> signac_n_nfr;       // length < 147, every chromosome
  std::vector<int64_t> signac_n_mono;      // 147 < length < 294, every chromosome
  std::vector<double> signac_nucleosome_signal;  // NaN for 0/0, infinite for n/0
  size_t signac_n_tss = 0;
  Value definition() const;
  // The definitions of the columns as a run writes them.
  Value definition(const AtacQcColumns& columns) const;
};

AtacQc compute_atac_qc(const FragmentStore& store, const Annotation& anno, const AtacQcOptions& opt, int threads);

struct RegionMatrix {
  CsrMatrix counts;  // cells x regions
  std::vector<std::string> names;
  std::vector<int> chrom;
  std::vector<int64_t> start, end;
};

struct TileOptions {
  int64_t bin_size = 500;
  std::vector<std::string> exclude_chroms = {"chrM", "chrY", "M", "Y", "MT"};
  Counting counting = Counting::PairedInsertion;
};

// Genome-wide fixed-width tiles over the chromosome table (last tile of a chromosome is
// clipped to its length); tile names are chr:start-end.
RegionMatrix tile_matrix(const FragmentStore& store, const TileOptions& opt, int threads);

// Counts over arbitrary (possibly overlapping) regions: peaks or gene regions.
RegionMatrix region_matrix(const FragmentStore& store, const std::vector<Interval>& regions, Counting counting,
                           int threads);

// Gene regions: gene body extended `upstream` bp 5' of the TSS (strand-aware) and
// `downstream` bp 3' of the gene end, clipped to the chromosome.
std::vector<Interval> gene_regions(const Annotation& anno, const ChromSizes& chroms, int64_t upstream,
                                   int64_t downstream, bool include_gene_body);

// Fraction of each cell's fragments (all chromosomes in the table) whose interval overlaps
// any region (the SnapATAC2 `frip` default), and the fraction of insertion sites in regions.
struct FripResult {
  std::vector<double> frip;
  std::vector<double> frac_insertions_in_regions;
  std::vector<int64_t> n_fragments_in_regions;
};
FripResult compute_frip(const FragmentStore& store, const std::vector<Interval>& regions, int threads);

}  // namespace msa
