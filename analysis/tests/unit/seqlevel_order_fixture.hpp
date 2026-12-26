// Sets of sequence names in the order in which R ranks them (GenomeInfoDb::rankSeqlevels), and the sequences of
// two groups of intervals combined as Signac's CallPeaks combines its groups (makeGRangesFromDataFrame, c,
// reduce). Written by validation/atac_compat/export_seqlevel_order.R; names separated by spaces.
// GenomeInfoDb 1.44.2, GenomicRanges 1.60.0, R version 4.5.0 (2025-04-11)
#pragma once

namespace seqlevel_order_fixture {
struct Set {
  const char* label;
  const char* ordered;
};
const Set sets[] = {
    {"ucsc", "chr1 chr2 chr9 chr10 chr11 chr21 chr22 chrX chrY chrM"},
    {"ucsc_mt", "chr1 chr2 chr9 chr10 chr11 chr21 chr22 chrX chrY chrM chrMT"},
    {"gencode_human", "chr1 chr2 chr9 chr10 chr11 chr21 chr22 chrX chrY chrM GL000008.2 GL000194.1 KI270337.1 KI270442.1 KI270708.1 KI270728.1"},
    {"gencode_human_patches", "chr1 chr10 chrX chrY chrM ML143341.1 MU273330.1 GL000008.2 KI270442.1 KI270728.1 KN196472.1 KQ031383.1 KV575243.1 KZ208904.1"},
    {"gencode_mouse", "chr1 chr2 chr19 chrX chrY chrM MU069434.1 MU069435.1 GL456210.1 GL456211.1 JH584299.1 JH584304.1"},
    {"ucsc_scaffolds", "chr1 chr2 chr9 chr10 chr11 chr21 chr22 chrX chrY chrM chr1_GL383518v1_alt chr1_KI270706v1_random chr1_KI270762v1_alt chr2_KI270715v1_random chr4_GL000008v2_random chr11_KI270721v1_random chr22_KI270879v1_alt chrUn_GL000195v1 chrUn_KI270302v1 chrUn_KI270742v1 chrEBV"},
    {"ucsc_mouse", "chr1 chr2 chr10 chr19 chrX chrY chrM chr1_GL456210_random chrUn_JH584304 GL456216.1 JH584304.1"},
    {"ensembl", "1 2 9 10 22 X Y MT GL000195.1 KI270442.1"},
    {"chr_other", "chr1 chrX chrY chrM chr3_alt chr9_a_random chr9_y_alt chr10_x_random chrXY chrX_x_random chrY_x_random chrUn_a chrUn_x chrUnknown chrM_x chrMito chrA chrEBV AB1 GL000008.2"},
    {"first_letters", "chr1 chrX chrM M MT W1 Z1 X1 XA Y1 M1 MA MU1 MZ Mito Mt Mx AB1 GL1 KI1 L1 N1 m mt mu1"},
};
const char* const first_group = "GL000008.2 chr10 chr2 chrM chrX";
const char* const second_group = "KI270442.1 chr1 chrY chr2 GL000001.1";
const char* const combined_rows = "chr2 chr10 chrX chrM GL000008.2 chr1 chrY GL000001.1 KI270442.1";
// order(c(5, 7, 5, 7, 5, 1), decreasing = TRUE), 1-based: equal values keep their order
const int decreasing_order_of_5_7_5_7_5_1[] = {2, 4, 1, 3, 5, 6};
}  // namespace seqlevel_order_fixture
