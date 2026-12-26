#!/usr/bin/env Rscript
# The order of the rows of the peak set that Signac's CallPeaks returns for groups, for
# analysis/tests/unit/test_algorithms.cpp (run --atac-lsi-start r): which sequence comes before which.
# usage: export_seqlevel_order.R OUT.hpp
# Public calls only, by their arguments and return values: GenomeInfoDb::rankSeqlevels (the order that
# GenomicRanges::makeGRangesFromDataFrame gives the sequences of a peak file), and makeGRangesFromDataFrame,
# c() and reduce() on two groups of intervals, which is how CallPeaks combines its groups.
out <- commandArgs(TRUE)[1]
suppressPackageStartupMessages({library(GenomeInfoDb); library(GenomicRanges)})
ucsc <- c('chrM', 'chrY', 'chrX', 'chr10', 'chr2', 'chr1', 'chr22', 'chr9', 'chr21', 'chr11')
sets <- list(
  ucsc = ucsc,
  ucsc_mt = c(ucsc, 'chrMT'),
  gencode_human = c('KI270442.1', 'GL000008.2', 'GL000194.1', 'KI270337.1', 'KI270728.1', 'KI270708.1', ucsc),
  gencode_human_patches = c('KZ208904.1', 'MU273330.1', 'KI270442.1', 'ML143341.1', 'KN196472.1', 'GL000008.2', 'KQ031383.1',
                            'KV575243.1', 'KI270728.1', 'chrM', 'chrY', 'chrX', 'chr10', 'chr1'),
  gencode_mouse = c('MU069435.1', 'MU069434.1', 'JH584299.1', 'GL456210.1', 'chrM', 'chrY', 'chrX', 'chr19', 'chr2', 'chr1',
                    'GL456211.1', 'JH584304.1'),
  ucsc_scaffolds = c('chrEBV', 'chrUn_KI270742v1', 'chr22_KI270879v1_alt', 'chr1_KI270762v1_alt', 'chr11_KI270721v1_random',
                     'chrUn_GL000195v1', 'chr4_GL000008v2_random', 'chr2_KI270715v1_random', 'chr1_KI270706v1_random',
                     'chrUn_KI270302v1', 'chr1_GL383518v1_alt', ucsc),
  ucsc_mouse = c('chrUn_JH584304', 'chr1_GL456210_random', 'JH584304.1', 'GL456216.1', 'chrM', 'chrY', 'chrX', 'chr19', 'chr2',
                 'chr1', 'chr10'),
  ensembl = c('KI270442.1', 'GL000195.1', 'MT', 'Y', 'X', '10', '2', '1', '22', '9'),
  chr_other = c('chrEBV', 'chrUn_x', 'chr1', 'GL000008.2', 'chrM', 'chr3_alt', 'chrA', 'chrUnknown', 'chr10_x_random',
                'chr9_y_alt', 'chr9_a_random', 'chrUn_a', 'AB1', 'chrX_x_random', 'chrY_x_random', 'chrX', 'chrY', 'chrM_x',
                'chrXY', 'chrMito'),
  first_letters = c('GL1', 'MU1', 'MA', 'Mx', 'mu1', 'N1', 'L1', 'MZ', 'M1', 'KI1', 'AB1', 'Z1', 'W1', 'X1', 'Y1', 'XA', 'chr1',
                    'chrX', 'chrM', 'M', 'MT', 'Mito', 'Mt', 'mt', 'm'))
lines <- c('// Sets of sequence names in the order in which R ranks them (GenomeInfoDb::rankSeqlevels), and the sequences of',
           '// two groups of intervals combined as Signac\'s CallPeaks combines its groups (makeGRangesFromDataFrame, c,',
           '// reduce). Written by validation/atac_compat/export_seqlevel_order.R; names separated by spaces.',
           paste0('// GenomeInfoDb ', packageVersion('GenomeInfoDb'), ', GenomicRanges ', packageVersion('GenomicRanges'), ', ', R.version.string),
           '#pragma once', '', 'namespace seqlevel_order_fixture {', 'struct Set {', '  const char* label;', '  const char* ordered;', '};',
           'const Set sets[] = {')
for (name in names(sets)) {
  x <- sets[[name]]; r <- rankSeqlevels(x); stopifnot(!anyDuplicated(r))
  lines <- c(lines, sprintf('    {"%s", "%s"},', name, paste(x[order(r)], collapse = ' ')))
}
lines <- c(lines, '};')
d1 <- data.frame(chr = c('GL000008.2', 'chr10', 'chr2', 'chrM', 'chrX'), start = c(5, 10, 30, 1, 2), end = c(9, 20, 40, 3, 4))
d2 <- data.frame(chr = c('KI270442.1', 'chr1', 'chrY', 'chr2', 'GL000001.1'), start = c(5, 10, 30, 35, 2), end = c(9, 20, 40, 45, 4))
g <- suppressWarnings(reduce(Reduce(c, list(makeGRangesFromDataFrame(d1, starts.in.df.are.0based = TRUE),
                                            makeGRangesFromDataFrame(d2, starts.in.df.are.0based = TRUE)))))
lines <- c(lines, sprintf('const char* const first_group = "%s";', paste(d1$chr, collapse = ' ')),
           sprintf('const char* const second_group = "%s";', paste(d2$chr, collapse = ' ')),
           sprintf('const char* const combined_rows = "%s";', paste(as.character(seqnames(g)), collapse = ' ')),
           '// order(c(5, 7, 5, 7, 5, 1), decreasing = TRUE), 1-based: equal values keep their order',
           sprintf('const int decreasing_order_of_5_7_5_7_5_1[] = {%s};', paste(order(c(5, 7, 5, 7, 5, 1), decreasing = TRUE), collapse = ', ')),
           '}  // namespace seqlevel_order_fixture')
writeLines(lines, out)
