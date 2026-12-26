#!/usr/bin/env Rscript
# What Seurat's FindAllMarkers returns at its own defaults for the constructed counts of make_counts.py, for
# analysis/tests/python/test_marker_compat.py (what `run --marker-compat seurat5` sets): test.use = "wilcox" on the
# data layer, min.pct = 0.01, logfc.threshold = 0.1, min.cells.group = 3, return.thresh = 0.01, for the RNA assay
# (LogNormalize) and for a peak assay (Signac's ChromatinAssay normalized by RunTFIDF(method = 1), whose fold
# change is Signac's FoldChange.ChromatinAssay: the log2 ratio of mean(x) + 1/10000 over the data layer).
# usage: export_findallmarkers_reference.R DIR   (DIR holds rna_counts.tsv, atac_counts.tsv, groups.tsv)
# Public calls only: Seurat's CreateSeuratObject, NormalizeData and FindAllMarkers; Signac's CreateChromatinAssay and
# RunTFIDF.
dir <- commandArgs(TRUE)[1]
suppressPackageStartupMessages({library(Seurat); library(Signac); library(Matrix)})
options(Seurat.object.assay.version = 'v3'); future::plan('sequential')
num <- function(v) sprintf('%.17g', v)
f <- formals(FindAllMarkers)
stopifnot(f$logfc.threshold == 0.1, f$test.use == 'wilcox', f$min.pct == 0.01, f$min.cells.group == 3, f$return.thresh == 0.01, f$slot == 'data')
n <- 800L; n_genes <- 90L; n_peaks <- 140L
cells <- paste0('cell', seq_len(n) - 1L)
read <- function(name, p, prefix) { t <- read.table(file.path(dir, name), sep = '\t', col.names = c('cell', 'feature', 'count'))
  sparseMatrix(i = t$feature + 1L, j = t$cell + 1L, x = as.numeric(t$count), dims = c(p, n), dimnames = list(paste0(prefix, seq_len(p) - 1L), cells)) }
rna <- read('rna_counts.tsv', n_genes, 'gene'); atac <- read('atac_counts.tsv', n_peaks, 'peak')
groups <- read.table(file.path(dir, 'groups.tsv'), sep = '\t')$V2
o <- CreateSeuratObject(rna, assay = 'RNA', min.cells = 0, min.features = 0)
o <- NormalizeData(o, assay = 'RNA', verbose = FALSE)
# peak j of the test is chr1:1000j-(1000j+500) (0-based start); here it is named by the same interval, 1-based
peak_of <- setNames(rownames(atac), paste0('chr1-', 1000L * (seq_len(n_peaks) - 1L) + 1L, '-', 1000L * (seq_len(n_peaks) - 1L) + 500L))
rownames(atac) <- names(peak_of)
o[['ATAC']] <- CreateChromatinAssay(counts = atac, sep = c('-', '-'), min.cells = 0, min.features = 0)
o <- RunTFIDF(o, assay = 'ATAC', method = 1, scale.factor = 10000, verbose = FALSE)
stopifnot(inherits(o[['ATAC']], 'ChromatinAssay'), !any(grepl('NormalizeData.ATAC', names(o@commands))))
Idents(o) <- factor(groups)
table_of <- function(assay) { x <- FindAllMarkers(o, assay = assay, verbose = FALSE)
  data.frame(group = as.character(x$cluster), feature = x$gene, p_val = num(x$p_val), avg_log2FC = num(x$avg_log2FC), pct_1 = num(x$pct.1), pct_2 = num(x$pct.2)) }
r <- table_of('RNA'); a <- table_of('ATAC'); a$feature <- unname(peak_of[a$feature]); stopifnot(!anyNA(a$feature))
write.table(r, file.path(dir, 'seurat_findallmarkers_rna.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
write.table(a, file.path(dir, 'seurat_findallmarkers_atac.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
writeLines(c(paste('Seurat', packageVersion('Seurat')), paste('Signac', packageVersion('Signac')), paste('presto', packageVersion('presto')), R.version.string,
             paste('rna rows', nrow(r), 'of', 3 * n_genes), paste('peak rows', nrow(a), 'of', 3 * n_peaks)), file.path(dir, 'versions_findallmarkers.txt'))
