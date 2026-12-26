#!/usr/bin/env Rscript
# What Seurat's FindMarkers returns for a target against control cells on the constructed counts of
# validation/marker_compat/make_counts.py, for analysis/tests/python/test_effect_compat.py.
# usage: export_seurat_reference.R DIR   (DIR holds rna_counts.tsv, atac_counts.tsv, groups.tsv)
# Group A is the control; B and C are the targets.
#   RNA:   FindMarkers(ident.1 = target, ident.2 = "A", assay = "RNA"), every other argument the default of the
#          installed Seurat (test.use = "wilcox", min.pct = 0.01, logfc.threshold = 0.1, min.cells.group = 3).
#   Peaks: the reference chain's accessibility call, FindMarkers(test.use = "LR", slot = "counts", latent.vars =
#          "log_depth", min.pct = 0.048, logfc.threshold = 0, min.cells.feature = 0, min.cells.group = 3) with
#          log_depth = log1p(peak counts of the cell) and the data layer holding Signac's RunTFIDF(method = 1) values,
#          from which FindMarkers takes its fold change and its detection fractions.
#   Peaks at the defaults: FindMarkers(ident.1 = target, ident.2 = "A", assay = "ATAC"), every other argument the
#          default, as for RNA: the Wilcoxon test and the detection fractions of the data layer (the TF-IDF values),
#          min.pct = 0.01 and logfc.threshold = 0.1. Twice, because the fold change depends on the class of the assay:
#          - the values in a plain Seurat assay, where Seurat's own fold change applies, log2((sum(expm1(x)) + 1) / n)
#            (seurat_atac_effects_default.tsv);
#          - the same values in Signac's ChromatinAssay (the peaks given coordinates on one sequence), as a reference
#            chain holds them, where Signac's fold-change method applies, log2(mean(x) + 1e-4)
#            (seurat_atac_effects_chromatin.tsv). The P values and fractions of a peak are the same in both; the
#            rows differ where the threshold meets another fold change.
# Public calls only: Seurat's CreateSeuratObject, NormalizeData, SetAssayData and FindMarkers; Signac's RunTFIDF and
# CreateChromatinAssay; GenomicRanges' GRanges.
dir <- commandArgs(TRUE)[1]
suppressPackageStartupMessages({library(Seurat); library(Signac); library(Matrix)})
options(Seurat.object.assay.version = 'v3'); future::plan('sequential')
num <- function(v) sprintf('%.17g', v)
n <- 800L; n_genes <- 90L; n_peaks <- 140L; min_pct <- 0.048; control <- 'A'
cells <- paste0('cell', seq_len(n) - 1L)
read <- function(name, p, prefix) { t <- read.table(file.path(dir, name), sep = '\t', col.names = c('cell', 'feature', 'count'))
  sparseMatrix(i = t$feature + 1L, j = t$cell + 1L, x = as.numeric(t$count), dims = c(p, n), dimnames = list(paste0(prefix, seq_len(p) - 1L), cells)) }
rna <- read('rna_counts.tsv', n_genes, 'gene'); atac <- read('atac_counts.tsv', n_peaks, 'peak')
groups <- read.table(file.path(dir, 'groups.tsv'), sep = '\t')$V2
o <- CreateSeuratObject(rna, assay = 'RNA', min.cells = 0, min.features = 0)
o[['ATAC']] <- CreateAssayObject(atac, min.cells = 0, min.features = 0)
o <- NormalizeData(o, assay = 'RNA', scale.factor = 10000, verbose = FALSE)
o <- SetAssayData(o, assay = 'ATAC', layer = 'data', new.data = RunTFIDF(atac, method = 1, scale.factor = 10000, verbose = FALSE))
o$log_depth <- log1p(o$nCount_ATAC)
Idents(o) <- factor(groups)
table_of <- function(f) do.call(rbind, lapply(setdiff(levels(Idents(o)), control), function(target) { x <- f(target)
  data.frame(target = target, feature = rownames(x), p_val = num(x$p_val), avg_log2FC = num(x$avg_log2FC), pct_1 = num(x$pct.1),
             pct_2 = num(x$pct.2), p_val_adj = num(x$p_val_adj)) }))
rna_table <- table_of(function(target) FindMarkers(o, ident.1 = target, ident.2 = control, assay = 'RNA'))
atac_table <- table_of(function(target) FindMarkers(o, ident.1 = target, ident.2 = control, assay = 'ATAC', test.use = 'LR', slot = 'counts',
  latent.vars = 'log_depth', min.pct = min_pct, logfc.threshold = 0, min.cells.feature = 0, min.cells.group = 3, only.pos = FALSE, verbose = FALSE))
write.table(rna_table, file.path(dir, 'seurat_rna_effects.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
write.table(atac_table, file.path(dir, 'seurat_atac_effects.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
atac_default <- table_of(function(target) FindMarkers(o, ident.1 = target, ident.2 = control, assay = 'ATAC'))
write.table(atac_default, file.path(dir, 'seurat_atac_effects_default.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
# The same values as a ChromatinAssay: peak j is chr1:(1000 j + 1)-(1000 j + 500); the rows are named back.
ranges <- GenomicRanges::GRanges('chr1', IRanges::IRanges(start = 1000L * seq_len(n_peaks) + 1L, width = 500L))
named <- atac; rownames(named) <- paste0('chr1-', 1000L * seq_len(n_peaks) + 1L, '-', 1000L * seq_len(n_peaks) + 500L)
o[['PEAKS']] <- CreateChromatinAssay(counts = named, ranges = ranges, min.cells = 0, min.features = 0)
o <- RunTFIDF(o, assay = 'PEAKS', method = 1, scale.factor = 10000, verbose = FALSE)
stopifnot(inherits(o[['PEAKS']], 'ChromatinAssay'), max(abs(GetAssayData(o, assay = 'PEAKS', layer = 'data') - GetAssayData(o, assay = 'ATAC', layer = 'data'))) == 0)
back <- setNames(rownames(atac), rownames(named))
atac_chromatin <- table_of(function(target) { x <- FindMarkers(o, ident.1 = target, ident.2 = control, assay = 'PEAKS'); rownames(x) <- back[rownames(x)]; x })
write.table(atac_chromatin, file.path(dir, 'seurat_atac_effects_chromatin.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
writeLines(c(paste('Seurat', packageVersion('Seurat')), paste('Signac', packageVersion('Signac')), paste('presto', packageVersion('presto')),
             paste('lmtest', packageVersion('lmtest')), R.version.string), file.path(dir, 'effect_versions.txt'))
