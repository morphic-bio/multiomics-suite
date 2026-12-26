#!/usr/bin/env Rscript
# What dsb and Seurat return for the constructed protein counts of make_counts.py, called as the reference chain calls
# them, for analysis/tests/python/test_protein_compat.py; and what mclust's Mclust(x, G = 2) reports for the values of
# each cell, for the unit case mixture2_first_mean_is_mclusts.
# usage: export_dsb_reference.R DIR FIXTURE.hpp   (DIR holds raw/ and cells.txt)
# Public calls only: dsb::DSBNormalizeProtein, mclust::Mclust, Seurat's CreateSeuratObject, CreateAssayObject,
# SetAssayData, ScaleData and RunPCA.
a <- commandArgs(TRUE); dir <- a[1]
suppressPackageStartupMessages({library(Matrix); library(Seurat); library(mclust)})
options(Seurat.object.assay.version = 'v3')
num <- function(v) sprintf('%.17g', v)
seed <- 3L; npcs <- 10L
raw <- as(readMM(gzfile(file.path(dir, 'raw/matrix.mtx.gz'))), 'CsparseMatrix')
rownames(raw) <- read.table(gzfile(file.path(dir, 'raw/features.tsv.gz')), sep = '\t')$V1
colnames(raw) <- readLines(gzfile(file.path(dir, 'raw/barcodes.tsv.gz')))
cells <- readLines(file.path(dir, 'cells.txt'))
totals <- log10(Matrix::colSums(raw))
empty <- which(is.finite(totals) & totals >= 1.5 & totals <= 3 & !colnames(raw) %in% cells)
isotypes <- rownames(raw)[grepl('igg|isotype', rownames(raw), ignore.case = TRUE)]
background <- as.matrix(raw[, empty, drop = FALSE])
stopifnot(all(apply(log(background + 10), 1, sd) > 0), length(isotypes) == 4)
res <- dsb::DSBNormalizeProtein(cell_protein_matrix = as.matrix(raw[, cells, drop = FALSE]), empty_drop_matrix = background,
  denoise.counts = TRUE, use.isotype.control = TRUE, isotype.control.name.vec = isotypes, quantile.clipping = FALSE, return.stats = TRUE)
norm <- res$dsb_normalized_matrix
write.table(data.frame(protein = rownames(norm), apply(norm, 2, num), check.names = FALSE), file.path(dir, 'dsb_normalized.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
ts <- res$technical_stats
write.table(data.frame(cell = rownames(ts), background_mean = num(ts[, 'cellwise_background_mean']), technical_component = num(ts[, 'dsb_technical_component'])),
            file.path(dir, 'dsb_technical.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
# Seurat's protein decomposition as the chain runs it: centred, not scaled, the proteins that are not isotype controls.
features <- rownames(norm)[!grepl('igg|isotype', rownames(norm), ignore.case = TRUE)]
o <- CreateSeuratObject(raw[, cells], assay = 'ADT', min.cells = 0, min.features = 0)
o[['DSB']] <- CreateAssayObject(raw[, cells])
key <- rownames(o[['DSB']]); stopifnot(length(key) == nrow(norm)); normk <- norm; rownames(normk) <- key
o[['DSB']] <- SetAssayData(o[['DSB']], layer = 'data', new.data = normk)
DefaultAssay(o) <- 'DSB'; fk <- key[match(features, rownames(norm))]
VariableFeatures(o[['DSB']]) <- fk
o <- ScaleData(o, features = fk, do.center = TRUE, do.scale = FALSE, scale.max = Inf, verbose = FALSE)
o <- RunPCA(o, assay = 'DSB', features = fk, npcs = npcs, seed.use = seed, reduction.name = 'protein.pca', reduction.key = 'PROTEIN_', verbose = FALSE)
write.table(apply(Embeddings(o, 'protein.pca'), 2, num), file.path(dir, 'seurat_protein_pca.tsv'), sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
x <- t(GetAssayData(o, assay = 'DSB', layer = 'scale.data')[fk, ]); s <- svd(x, nu = npcs, nv = 0)
write.table(apply(s$u %*% diag(s$d[seq_len(npcs)]), 2, num), file.path(dir, 'svd_protein_pca.tsv'), sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
# The values before the technical component is removed, and what Mclust reports for each cell's values.
before <- dsb::DSBNormalizeProtein(cell_protein_matrix = as.matrix(raw[, cells, drop = FALSE]), empty_drop_matrix = background, denoise.counts = FALSE)
m <- t(sapply(seq_len(40), function(i) { g <- mclust::Mclust(before[, i], G = 2, warn = FALSE, verbose = FALSE); c(g$parameters$mean[1], g$modelName == 'V') }))
stopifnot(max(abs(m[, 1] - ts[seq_len(40), 'cellwise_background_mean'])) == 0)
con <- file(a[2], 'w')
writeLines(c("// The values of 40 cells (60 proteins each, dsb's values before its technical component is removed) and what",
             '// mclust::Mclust(x, G = 2) reports for each: the mean of the first component and whether the model with unequal',
             '// variances was taken. Written by validation/protein_compat/export_dsb_reference.R (mclust called through its',
             '// documented interface).', '#pragma once', '', 'namespace mixture2_fixture {', 'const int n_cases = 40, n_values = 60;',
             'const double values[40][60] = {'), con)
for (i in seq_len(40)) writeLines(paste0('    {', paste(num(before[, i]), collapse = ', '), '},'), con)
writeLines(c('};', paste0('const double mclust_mean[40] = {', paste(num(m[, 1]), collapse = ', '), '};'),
             paste0('const bool mclust_unequal[40] = {', paste(ifelse(m[, 2] == 1, 'true', 'false'), collapse = ', '), '};'), '}  // namespace mixture2_fixture'), con)
close(con)
writeLines(c(paste('dsb', packageVersion('dsb')), paste('mclust', packageVersion('mclust')), paste('limma', packageVersion('limma')), paste('Seurat', packageVersion('Seurat')),
             paste('irlba', packageVersion('irlba')), R.version.string, paste('empty droplets', length(empty)), paste('seed.use', seed)), file.path(dir, 'versions.txt'))
