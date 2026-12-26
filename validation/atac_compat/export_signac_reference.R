#!/usr/bin/env Rscript
# What Signac returns for the constructed peak counts of make_counts.py, for
# analysis/tests/python/test_atac_compat.py.
# usage: export_signac_reference.R DIR   (DIR holds counts.tsv; the reference files are written beside it)
# Public calls only: Signac's RunTFIDF, FindTopFeatures and RunSVD; irlba::irlba and base::svd as black boxes
# (their arguments and what they return).
dir <- commandArgs(TRUE)[1]
suppressPackageStartupMessages({library(Signac); library(Seurat); library(Matrix)})
options(Seurat.object.assay.version = 'v3')
num <- function(v) sprintf('%.17g', v)
n_cells <- 400L; n_peaks <- 3000L; n <- 10L
t <- read.table(file.path(dir, 'counts.tsv'), sep = '\t', col.names = c('cell', 'peak', 'count'))
peak_names <- paste0('chr1-', (seq_len(n_peaks) - 1L) * 1000L + 1L, '-', (seq_len(n_peaks) - 1L) * 1000L + 500L)
counts <- sparseMatrix(i = t$peak + 1L, j = t$cell + 1L, x = as.numeric(t$count), dims = c(n_peaks, n_cells),
                       dimnames = list(peak_names, paste0('cell', seq_len(n_cells) - 1L)))
o <- CreateSeuratObject(CreateChromatinAssay(counts, sep = c('-', '-'), min.cells = 0, min.features = 0), assay = 'ATAC')
o <- RunTFIDF(o, method = 1, scale.factor = 10000, verbose = FALSE)
o <- FindTopFeatures(o, min.cutoff = 'q5', verbose = FALSE)
kept <- VariableFeatures(o)
writeLines(as.character(match(kept, peak_names) - 1L), file.path(dir, 'signac_kept_peaks.txt'))   # 0-based, Signac's order
emb <- function(e, name) write.table(apply(e, 2, num), file.path(dir, name), sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
standardized <- function(u) t((t(u) - colMeans(u)) / apply(u, 2, sd))
# The start vector of the decomposition in RunSVD: R's draws after set.seed(1), one per kept peak in Signac's order.
# Written before the call; the call below then starts from the same state of the generator.
set.seed(1)
writeLines(num(rnorm(length(kept))), file.path(dir, 'r_start_seed1.txt'))
set.seed(1)
o <- RunSVD(o, n = n, verbose = FALSE)
emb(Embeddings(o, 'lsi'), 'signac_lsi.tsv')
# RunSVD's decomposition given that vector returns the same embedding: the start is those draws.
set.seed(2)
given <- irlba::irlba(t(GetAssayData(o, assay = 'ATAC', layer = 'data')[kept, ]), nv = n, work = n * 3, tol = 1e-5,
                      v = as.numeric(readLines(file.path(dir, 'r_start_seed1.txt'))))
stopifnot(max(abs(standardized(given$u) - Embeddings(o, 'lsi'))) < 1e-12)
writeLines(num(Misc(o[['lsi']])$d), file.path(dir, 'signac_singular_values.txt'))
# The same matrix: R's irlba in its default working dimension (nv + 7), and a full decomposition.
x <- t(GetAssayData(o, assay = 'ATAC', layer = 'data')[kept, ])
set.seed(1)
d7 <- irlba::irlba(x, nv = n, tol = 1e-5)
emb(standardized(d7$u), 'irlba_default_work.tsv')
s <- svd(as.matrix(x), nu = n, nv = 0)
emb(standardized(s$u), 'svd_full.tsv')
writeLines(num(s$d[seq_len(n + 5L)]), file.path(dir, 'svd_full_singular_values.txt'))
writeLines(c(paste('Signac', packageVersion('Signac')), paste('Seurat', packageVersion('Seurat')), paste('irlba', packageVersion('irlba')),
             paste('Matrix', packageVersion('Matrix')), R.version.string), file.path(dir, 'versions.txt'))
