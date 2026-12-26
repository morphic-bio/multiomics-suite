#!/usr/bin/env Rscript
# What Signac returns for the constructed fragments and annotation of analysis/tests/python/test_qc_compat.py
# (reference file qc_compat/signac_qc.tsv): CountFragments, NucleosomeSignal(n = NULL) and TSSEnrichment(fast = TRUE),
# as the reference chain calls them.
# usage: export_signac_reference.R TEST_DIR OUT.tsv
#   TEST_DIR is the output directory of the test (fragments.tsv.gz, genes.gtf, cells.txt). The fragment file is
#   compressed with bgzip and indexed in a temporary directory.
# Public calls only: Signac, Seurat, rtracklayer and Rsamtools functions.
a <- commandArgs(TRUE); stopifnot(length(a) == 2)
suppressPackageStartupMessages({library(Signac); library(Seurat); library(Matrix); library(GenomicRanges); library(Rsamtools); library(rtracklayer)})
options(Seurat.object.assay.version = 'v3')
tmp <- tempfile('qc'); dir.create(tmp)
plain <- file.path(tmp, 'fragments.tsv'); writeLines(readLines(gzfile(file.path(a[1], 'fragments.tsv.gz'))), plain)
bg <- bgzip(plain, file.path(tmp, 'fragments.tsv.gz')); invisible(indexTabix(bg, format = 'bed'))
cells <- readLines(file.path(a[1], 'cells.txt'))
annotation <- import(file.path(a[1], 'genes.gtf'))
if (!'gene_biotype' %in% colnames(mcols(annotation))) annotation$gene_biotype <- annotation$gene_type
# two peaks with a count in every cell, so that the object holds every cell
counts <- sparseMatrix(i = rep(1:2, each = length(cells)), j = rep(seq_along(cells), 2), x = 1,
                       dims = c(2L, length(cells)), dimnames = list(c('chr1:1001-1500', 'chr2:1001-1500'), cells))
o <- CreateSeuratObject(CreateChromatinAssay(counts, sep = c(':', '-'), fragments = bg, annotation = annotation,
                                              min.cells = 0, min.features = 0), assay = 'ATAC')
o <- NucleosomeSignal(o, n = NULL, verbose = FALSE)
o <- TSSEnrichment(o, fast = TRUE, verbose = FALSE)
f <- CountFragments(bg, cells = cells, verbose = FALSE)
m <- match(cells, f$CB)
num <- function(v) ifelse(is.na(v), ifelse(is.nan(v), 'NaN', 'NA'), sprintf('%.17g', v))
out <- data.frame(cell = cells, fragment_count = ifelse(is.na(m), 0, f$frequency_count[m]),
                  mononucleosomal = ifelse(is.na(m), 0, f$mononucleosomal[m]), nucleosome_free = ifelse(is.na(m), 0, f$nucleosome_free[m]),
                  nucleosome_signal = num(o$nucleosome_signal[cells]), tss_enrichment = num(o$TSS.enrichment[cells]))
con <- file(a[2], 'w')
writeLines(paste('# Signac', packageVersion('Signac'), 'Seurat', packageVersion('Seurat'), R.version.string), con)
write.table(out, con, sep = '\t', quote = FALSE, row.names = FALSE); close(con)
