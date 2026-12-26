#!/usr/bin/env Rscript
# What Seurat's FindMarkers returns for the constructed counts of make_counts.py, called as the reference chain calls
# it, for analysis/tests/python/test_marker_compat.py; and R's round() on fractions that are halves in the third
# decimal, for the unit case r_round3_is_rs_round.
# usage: export_seurat_reference.R DIR   (DIR holds rna_counts.tsv, atac_counts.tsv, groups.tsv)
# Public calls only: Seurat's CreateSeuratObject, NormalizeData and FindMarkers; base::round.
dir <- commandArgs(TRUE)[1]
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
options(Seurat.object.assay.version = 'v3'); future::plan('sequential')
num <- function(v) sprintf('%.17g', v)
n <- 800L; n_genes <- 90L; n_peaks <- 140L; min_pct <- 0.048
cells <- paste0('cell', seq_len(n) - 1L)
read <- function(name, p, prefix) { t <- read.table(file.path(dir, name), sep = '\t', col.names = c('cell', 'feature', 'count'))
  sparseMatrix(i = t$feature + 1L, j = t$cell + 1L, x = as.numeric(t$count), dims = c(p, n), dimnames = list(paste0(prefix, seq_len(p) - 1L), cells)) }
rna <- read('rna_counts.tsv', n_genes, 'gene'); atac <- read('atac_counts.tsv', n_peaks, 'peak')
groups <- read.table(file.path(dir, 'groups.tsv'), sep = '\t')$V2
o <- CreateSeuratObject(rna, assay = 'RNA', min.cells = 0, min.features = 0)
o[['ATAC']] <- CreateAssayObject(atac, min.cells = 0, min.features = 0)
o <- NormalizeData(o, assay = 'RNA', scale.factor = 10000, verbose = FALSE)
o <- NormalizeData(o, assay = 'ATAC', scale.factor = 10000, verbose = FALSE)
o$log_depth <- log1p(o$nCount_ATAC)
Idents(o) <- factor(groups)
marker_table <- function(assay, method, min_pct, latent = NULL, slot = 'data') do.call(rbind, lapply(levels(Idents(o)), function(group) {
  x <- FindMarkers(o, ident.1 = group, assay = assay, test.use = method, slot = slot, latent.vars = latent, min.pct = min_pct,
                   logfc.threshold = 0, min.cells.feature = 0, min.cells.group = 3, only.pos = FALSE, verbose = FALSE)
  data.frame(group = group, feature = rownames(x), p_val = num(x$p_val), pct_1 = num(x$pct.1), pct_2 = num(x$pct.2)) }))
write.table(marker_table('RNA', 'wilcox', 0), file.path(dir, 'seurat_rna_markers.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
write.table(marker_table('ATAC', 'LR', min_pct, latent = 'log_depth', slot = 'counts'), file.path(dir, 'seurat_atac_markers.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
# round(k / n, 3) for every fraction that is a half in the third decimal, n = 400, 2000, 4000, 6000 and 10000:
# one character per fraction in increasing k, 1 when R rounds up.
lines <- vapply(c(400L, 2000L, 4000L, 6000L, 10000L), function(m) { k <- seq_len(m - 1L)
  half <- (k * 2000L) %% m == 0L & ((k * 2000L) %/% m) %% 2L == 1L
  paste(m, paste(as.integer(round(k[half] / m, 3) > k[half] / m), collapse = '')) }, '')
writeLines(lines, file.path(dir, 'r_round3_halves.txt'))
writeLines(c(paste('Seurat', packageVersion('Seurat')), paste('presto', packageVersion('presto')), paste('lmtest', packageVersion('lmtest')), R.version.string),
           file.path(dir, 'versions.txt'))
