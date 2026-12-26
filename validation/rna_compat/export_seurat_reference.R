#!/usr/bin/env Rscript
# What Seurat returns for the constructed counts of make_counts.py, for analysis/tests/python/test_rna_compat.py,
# and what R's loess returns for a constructed set of points, for the unit test of the interpolated fit.
# usage: export_seurat_reference.R DIR   (DIR holds counts.tsv; the reference files are written beside it)
# Public calls only: Seurat's NormalizeData, FindVariableFeatures, ScaleData and RunPCA, and stats::loess
# and base::svd as black boxes (their arguments and what they return).
dir <- commandArgs(TRUE)[1]
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
options(Seurat.object.assay.version = 'v3')
num <- function(v) sprintf('%.17g', v)
n_cells <- 200L; n_genes <- 300L; n_hvg <- 100L; npcs <- 4L
t <- read.table(file.path(dir, 'counts.tsv'), sep = '\t', col.names = c('cell', 'gene', 'count'))
counts <- sparseMatrix(i = t$gene + 1L, j = t$cell + 1L, x = as.numeric(t$count), dims = c(n_genes, n_cells),
                       dimnames = list(paste0('gene', seq_len(n_genes) - 1L), paste0('cell', seq_len(n_cells) - 1L)))
o <- CreateSeuratObject(counts, assay = 'RNA', min.cells = 0, min.features = 0)
o <- NormalizeData(o, scale.factor = 10000, verbose = FALSE)
o <- FindVariableFeatures(o, selection.method = 'vst', nfeatures = n_hvg, verbose = FALSE)
mf <- o[['RNA']][[]]
write.table(data.frame(gene = rownames(counts), mean = num(mf$vst.mean), variance = num(mf$vst.variance),
                       expected = num(mf$vst.variance.expected), standardized = num(mf$vst.variance.standardized)),
            file.path(dir, 'seurat_vst.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
writeLines(VariableFeatures(o), file.path(dir, 'seurat_hvg.txt'))
o <- ScaleData(o, scale.max = 10, verbose = FALSE)
o <- RunPCA(o, npcs = npcs, seed.use = 0, verbose = FALSE)
emb <- function(e, name) write.table(apply(e, 2, num), file.path(dir, name), sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
emb(Embeddings(o, 'pca'), 'seurat_pca.tsv')
# The same matrix decomposed without an iterative method: as ScaleData left it, and centred again.
x <- t(GetAssayData(o, layer = 'scale.data')[VariableFeatures(o), ])
s <- svd(x, nu = npcs, nv = 0); emb(s$u %*% diag(s$d[seq_len(npcs)]), 'svd_as_scaled.tsv')
xc <- scale(x, center = TRUE, scale = FALSE)
s <- svd(xc, nu = npcs, nv = 0); emb(s$u %*% diag(s$d[seq_len(npcs)]), 'svd_centred_again.tsv')
summary <- c(values_at_limit = sum(x >= 10), genes_at_limit = sum(colSums(x >= 10) > 0), largest_abs_gene_mean = max(abs(colMeans(x))))
writeLines(paste(names(summary), num(summary), sep = '\t'), file.path(dir, 'scaled_summary.tsv'))
# ---- loess on constructed points: 161 values, the 80th to 83rd equal, so that the first cut of the
# interpolation tree has a run of equal values centred on the median; further equal pairs below.
i <- 0:160
px <- as.numeric(i); px[80:83] <- px[80]; px[c(21, 41, 121)] <- px[c(20, 40, 120)]
py <- (px - 80)^2 / 400 + ((i * 7919) %% 13) / 20
fit <- loess(py ~ px, span = 0.3)
write.table(data.frame(x = num(px), y = num(py), fitted = num(fit$fitted)), file.path(dir, 'loess_points.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
writeLines(num(sort(fit$kd$xi[fit$kd$a > 0])), file.path(dir, 'loess_cuts.txt'))
writeLines(c(paste('Seurat', packageVersion('Seurat')), paste('SeuratObject', packageVersion('SeuratObject')), paste('irlba', packageVersion('irlba')),
             paste('Matrix', packageVersion('Matrix')), R.version.string), file.path(dir, 'versions.txt'))
