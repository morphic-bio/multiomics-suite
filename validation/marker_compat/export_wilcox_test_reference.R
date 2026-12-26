#!/usr/bin/env Rscript
# Reference for analysis/tests/python/test_marker_compat.py: writes DIR/r_wilcox_test_peaks.tsv (per group and peak the P
# value of presto::wilcoxauc, which Seurat calls, and of stats::wilcox.test on the same values).
# Behaviour of the Wilcoxon test Seurat calls (presto::wilcoxauc, used through its documented interface only) against
# R's own stats::wilcox.test(exact = FALSE, correct = TRUE) on the TF-IDF values of the constructed peak counts of the
# marker test: for which rows do the two P values differ, and how do the values of those rows tie?
# usage: export_wilcox_test_reference.R DIR   (DIR holds atac_counts.tsv and groups.tsv of validation/marker_compat/make_counts.py)
dir <- commandArgs(TRUE)[1]
suppressPackageStartupMessages({library(Seurat); library(Signac); library(Matrix)})
n <- 800L; n_peaks <- 140L
t <- read.table(file.path(dir, 'atac_counts.tsv'), sep = '\t', col.names = c('cell', 'feature', 'count'))
atac <- sparseMatrix(i = t$feature + 1L, j = t$cell + 1L, x = as.numeric(t$count), dims = c(n_peaks, n),
                     dimnames = list(paste0('peak', seq_len(n_peaks) - 1L), paste0('cell', seq_len(n) - 1L)))
groups <- read.table(file.path(dir, 'groups.tsv'), sep = '\t')$V2
x <- suppressWarnings(RunTFIDF(atac, method = 1, scale.factor = 10000, verbose = FALSE))      # Signac's values (doubles)
# the same expression with a division by the cell total in place of the multiplication by its reciprocal
tot <- Matrix::colSums(atac); idf <- ncol(atac) / Matrix::rowSums(atac); d <- as.matrix(atac)
by_division <- log1p(sweep(sweep(d, 2, tot, '/'), 1, idf, '*') * 10000); by_division[!is.finite(by_division)] <- 0
by_reciprocal <- log1p(sweep(sweep(d, 2, 1 / tot, '*'), 1, idf, '*') * 10000); by_reciprocal[!is.finite(by_reciprocal)] <- 0
xm <- as.matrix(x)
cat('entries where Signac differs from the division form:', sum(xm != by_division), '; from the reciprocal form:', sum(xm != by_reciprocal), '\n')
ties <- function(v) { v <- v[v > 0]; sum(table(v)^3 - table(v)) }
rows <- list()
for (g in c('A', 'B', 'C')) {
  y <- factor(ifelse(groups == g, 'in', 'out'), levels = c('in', 'out'))
  p <- presto::wilcoxauc(x, y)
  p <- p[p$group == 'in', ]
  for (j in seq_len(n_peaks)) {
    v <- xm[j, ]; if (all(v == 0)) next
    w <- suppressWarnings(stats::wilcox.test(v[y == 'in'], v[y == 'out'], exact = FALSE, correct = TRUE)$p.value)
    wd <- suppressWarnings(stats::wilcox.test(by_division[j, y == 'in'], by_division[j, y == 'out'], exact = FALSE, correct = TRUE)$p.value)
    rows[[length(rows) + 1L]] <- data.frame(group = g, feature = rownames(xm)[j], presto = p$pval[j], wilcox_test = w, wilcox_test_division = wd,
      ties_signac = ties(v), ties_division = ties(by_division[j, ]), distinct_signac = length(unique(v[v > 0])), distinct_division = length(unique(by_division[j, by_division[j, ] > 0])))
  }
}
r <- do.call(rbind, rows)
r$rel <- abs(r$presto - r$wilcox_test) / r$wilcox_test
cat('rows', nrow(r), '; presto differs from wilcox.test on the same values by more than 1e-12 (relative):', sum(r$rel > 1e-12), '\n')
cat('rows where the tie structure of Signac\'s values differs from the division form:', sum(r$ties_signac != r$ties_division), '\n')
cat('rows where wilcox.test on the division form differs from wilcox.test on Signac\'s values:', sum(abs(r$wilcox_test_division - r$wilcox_test) / r$wilcox_test > 1e-12), '\n')
options(digits = 15, width = 250)
print(head(r[order(-r$rel), ], 8), row.names = FALSE)
write.table(r, file.path(dir, 'r_wilcox_test_peaks.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
cat('presto', as.character(packageVersion('presto')), 'Signac', as.character(packageVersion('Signac')), 'Matrix', as.character(packageVersion('Matrix')), '\n')
