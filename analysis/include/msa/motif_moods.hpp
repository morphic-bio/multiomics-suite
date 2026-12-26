// Motif scoring by the rules of MOODS 1.9.4.1 (--motif-scoring moods), the scanner behind motifmatchr.
// The threshold and boundary rules follow MOODS, Copyright (C) 2007-2015 Pasi Rastas, Janne H. Korhonen,
// Petri Martinmäki, used under the Biopython License. See licenses/MOODS-Biopython.txt.
#pragma once
#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "msa/regulatory.hpp"

namespace msa {
struct MoodsProfile {
  std::vector<std::array<double, 4>> score;  // positions x A, C, G, T: log2 odds
  double threshold = 0, threshold_tail = 0, minimum_tail = 0;
  bool unattainable = false;  // the best score's null probability is above the requested P
};

// Log2-odds scores and the score threshold for P, from the null distribution of the scores rounded to 1/2000.
MoodsProfile moods_profile(const Motif& motif, const std::array<double, 4>& background, double pseudocount, double pvalue);

// Sets hit[i] for each sequence with a site of this strand's scores at or above the threshold. Sites lie within one
// run of A/C/G/T bases, and a profile shorter than the k-mer index cannot end on the last base of a run.
void moods_scan_strand(const std::vector<std::array<double, 4>>& score, double threshold,
                       const std::vector<std::string>& sequences, const std::vector<std::vector<uint64_t>>& kmer_index,
                       int k, const std::array<double, 4>& background, std::vector<uint8_t>& hit);
}  // namespace msa
