#!/usr/bin/env Rscript
# What Seurat returns for the constructed protein counts of make_counts.py when the dsb values are scaled and
# decomposed at the functions' own defaults: ScaleData() (do.scale = TRUE, do.center = TRUE, scale.max = 10) and
# RunPCA(), for analysis/tests/python/test_protein_compat.py (the scaling that --protein-compat dsb sets).
# The dsb values are computed as export_dsb_reference.R computes them.
# usage: export_scaled_pca_reference.R DIR   (DIR holds raw/ and cells.txt)
# Public calls only: dsb::DSBNormalizeProtein, Seurat's CreateSeuratObject, CreateAssayObject, SetAssayData,
# ScaleData and RunPCA.
a <- commandArgs(TRUE); dir <- a[1]
suppressPackageStartupMessages({library(Matrix); library(Seurat)})
options(Seurat.object.assay.version = 'v3')
num <- function(v) sprintf('%.17g', v)
seed <- 3L; npcs <- 10L
stopifnot(formals(Seurat:::ScaleData.default)$scale.max == 10, isTRUE(formals(Seurat:::ScaleData.default)$do.scale),
          isTRUE(formals(Seurat:::ScaleData.default)$do.center), formals(Seurat:::RunPCA.default)$npcs == 50)
raw <- as(readMM(gzfile(file.path(dir, 'raw/matrix.mtx.gz'))), 'CsparseMatrix')
rownames(raw) <- read.table(gzfile(file.path(dir, 'raw/features.tsv.gz')), sep = '\t')$V1
colnames(raw) <- readLines(gzfile(file.path(dir, 'raw/barcodes.tsv.gz')))
cells <- readLines(file.path(dir, 'cells.txt'))
totals <- log10(Matrix::colSums(raw))
empty <- which(is.finite(totals) & totals >= 1.5 & totals <= 3 & !colnames(raw) %in% cells)
isotypes <- rownames(raw)[grepl('igg|isotype', rownames(raw), ignore.case = TRUE)]
background <- as.matrix(raw[, empty, drop = FALSE])
norm <- dsb::DSBNormalizeProtein(cell_protein_matrix = as.matrix(raw[, cells, drop = FALSE]), empty_drop_matrix = background,
  denoise.counts = TRUE, use.isotype.control = TRUE, isotype.control.name.vec = isotypes, quantile.clipping = FALSE)
features <- rownames(norm)[!grepl('igg|isotype', rownames(norm), ignore.case = TRUE)]
o <- CreateSeuratObject(raw[, cells], assay = 'ADT', min.cells = 0, min.features = 0)
o[['DSB']] <- CreateAssayObject(raw[, cells])
key <- rownames(o[['DSB']]); stopifnot(length(key) == nrow(norm)); normk <- norm; rownames(normk) <- key
o[['DSB']] <- SetAssayData(o[['DSB']], layer = 'data', new.data = normk)
DefaultAssay(o) <- 'DSB'; fk <- key[match(features, rownames(norm))]
VariableFeatures(o[['DSB']]) <- fk
o <- ScaleData(o, features = fk, verbose = FALSE)                       # the function's defaults
scaled <- GetAssayData(o, assay = 'DSB', layer = 'scale.data')[fk, ]
o <- RunPCA(o, assay = 'DSB', features = fk, npcs = npcs, seed.use = seed, reduction.name = 'protein.pca', reduction.key = 'PROTEIN_', verbose = FALSE)
write.table(apply(Embeddings(o, 'protein.pca'), 2, num), file.path(dir, 'seurat_protein_pca_scaled.tsv'), sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(apply(t(scaled), 2, num), file.path(dir, 'seurat_protein_scale_data.tsv'), sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
# RunPCA's own number of components (npcs = 50), bounded as the reference chain bounds it: the proteins less one and
# the cells less one.
dims <- min(formals(Seurat:::RunPCA.default)$npcs, length(fk) - 1L, length(cells) - 1L)
o50 <- RunPCA(o, assay = 'DSB', features = fk, npcs = dims, seed.use = seed, reduction.name = 'protein.pca50', reduction.key = 'PROTEINB_', verbose = FALSE)
write.table(apply(Embeddings(o50, 'protein.pca50'), 2, num), file.path(dir, 'seurat_protein_pca_scaled_default.tsv'), sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
s <- svd(t(scaled), nu = dims, nv = 0)
write.table(apply(s$u %*% diag(s$d[seq_len(dims)]), 2, num), file.path(dir, 'svd_protein_pca_scaled.tsv'), sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
cat('components at the default:', dims, '\n')
# the number of components RunPCA takes by default here: npcs = 50, bounded as the reference chain bounds it
writeLines(c(paste('Seurat', packageVersion('Seurat')), paste('dsb', packageVersion('dsb')), paste('irlba', packageVersion('irlba')), R.version.string,
             paste('proteins decomposed', length(fk)), paste('cells', length(cells)), paste('values at the clip (10)', sum(scaled == 10)),
             paste('largest scaled value', num(max(scaled))), paste('seed.use', seed), paste('npcs', npcs)), file.path(dir, 'versions_scaled.txt'))
