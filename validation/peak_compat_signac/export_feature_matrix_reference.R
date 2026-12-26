#!/usr/bin/env Rscript
# What Signac's FeatureMatrix counts on constructed fragments, for analysis/tests/python/test_peak_compat_signac.py
# (reference file peak_compat_signac/feature_matrix.tsv).
# usage: export_feature_matrix_reference.R TEST_DIR OUT.tsv
#   TEST_DIR is the output directory of the test, which writes spanning.tsv.gz (the fragments: the test's rows plus
#   fragments that span whole peaks or end at a peak's first or last base), union_peaks.bed (0-based) and cells.txt.
#   The fragment file is compressed with bgzip and indexed in a temporary directory.
# Public calls only: Signac's CreateFragmentObject and FeatureMatrix, GenomicRanges, Rsamtools.
a <- commandArgs(TRUE); stopifnot(length(a) == 2)
suppressPackageStartupMessages({library(Signac); library(GenomicRanges); library(Rsamtools); library(Matrix)})
tmp <- tempfile('fm'); dir.create(tmp)
rows <- readLines(gzfile(file.path(a[1], 'spanning.tsv.gz')))
plain <- file.path(tmp, 'fragments.tsv'); writeLines(rows, plain)
bg <- bgzip(plain, file.path(tmp, 'fragments.tsv.gz')); invisible(indexTabix(bg, format = 'bed'))
cells <- readLines(file.path(a[1], 'cells.txt'))
t <- read.table(file.path(a[1], 'union_peaks.bed'), sep = '\t')
peaks <- GRanges(t$V1, IRanges(t$V2 + 1L, t$V3))
fragments <- CreateFragmentObject(bg, cells = cells, validate.fragments = FALSE, verbose = FALSE)
m <- as(FeatureMatrix(fragments, features = peaks, cells = cells, verbose = FALSE), 'TsparseMatrix')
# names in the suite's form: chrom:start-end with the 0-based start
parts <- do.call(rbind, strsplit(rownames(m), '-'))
name <- paste0(parts[, 1], ':', as.integer(parts[, 2]) - 1L, '-', parts[, 3])
out <- data.frame(peak = name[m@i + 1L], cell = colnames(m)[m@j + 1L], count = m@x)
out <- out[order(match(out$peak, name), match(out$cell, cells)), ]
con <- file(a[2], 'w')
writeLines(c(paste('# Signac', packageVersion('Signac'), 'FeatureMatrix;', length(peaks), 'peaks;', length(rows), 'fragment rows; sum', sum(m@x)),
             'peak\tcell\tcount'), con)
write.table(out, con, sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE); close(con)
