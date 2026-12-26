#!/usr/bin/env Rscript
# The annotation clusters and the homotypic share of the reference chain's DoubletFinder step on the constructed
# counts of make_annotation_counts.py, for analysis/tests/python/test_doubletfinder.py.
# usage: export_annotation_reference.R DIR SEED   (DIR holds counts.tsv; the reference files are written beside it)
# The steps are those of the chain (validation/reference_chains/reference_scripts/doubletfinder.R) up to the share,
# with 200 variable genes and 15 components (more than the groups carry, so that the last components have close
# singular values and the working dimension of the decomposition matters): NormalizeData, FindVariableFeatures("vst", loess.span = 0.3), ScaleData
# (scale.max = 10), RunPCA(seed.use = seed, tol = 1e-5), FindNeighbors(k.param = 20, exact search, prune.SNN = 1/15),
# FindClusters(algorithm = 1, resolution = 0.8, n.start = 10, n.iter = 10) with the seed forwarded to Seurat's
# singleton step. Public calls of Seurat only.
a <- commandArgs(TRUE); dir <- a[1]; seed <- as.integer(a[2])
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
options(Seurat.object.assay.version = 'v3'); future::plan('sequential')
n_cells <- 600L; n_genes <- 500L; nfeatures <- 200L; dims <- 15L
t <- read.table(file.path(dir, 'counts.tsv'), sep = '\t', col.names = c('cell', 'gene', 'count'))
counts <- sparseMatrix(i = t$gene + 1L, j = t$cell + 1L, x = as.numeric(t$count), dims = c(n_genes, n_cells),
                       dimnames = list(paste0('gene', seq_len(n_genes) - 1L), paste0('cell', seq_len(n_cells) - 1L)))
RNGkind('Mersenne-Twister', 'Inversion', 'Rejection'); set.seed(seed)
obj <- CreateSeuratObject(counts)
obj <- NormalizeData(obj, scale.factor = 10000, verbose = FALSE)
obj <- FindVariableFeatures(obj, selection.method = 'vst', nfeatures = nfeatures, loess.span = 0.3, verbose = FALSE)
obj <- ScaleData(obj, scale.max = 10, verbose = FALSE)
obj <- RunPCA(obj, npcs = dims, seed.use = seed, tol = 1e-5, verbose = FALSE)
set.seed(seed)
obj <- FindNeighbors(obj, dims = seq_len(dims), k.param = 20L, nn.method = 'rann', nn.eps = 0, prune.SNN = 1/15, verbose = FALSE)
cluster_env <- new.env(parent = asNamespace('Seurat'))
singleton <- get('GroupSingletons', asNamespace('Seurat')); environment(singleton) <- cluster_env
cluster_env$GroupSingletons <- singleton
cluster_env$set.seed <- function(seed_, ...) base::set.seed(seed, ...)
cluster_fun <- getS3method('FindClusters', 'default', envir = asNamespace('Seurat')); environment(cluster_fun) <- cluster_env
labels <- cluster_fun(obj[['RNA_snn']], resolution = 0.8, algorithm = 1L, random.seed = seed, n.start = 10L, n.iter = 10L, verbose = FALSE)[[1]]
tab <- table(labels)
writeLines(VariableFeatures(obj), file.path(dir, 'annotation_features.txt'))
write.table(data.frame(barcode = colnames(obj), cluster = as.character(labels)), file.path(dir, 'annotation_clusters.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
writeLines(c(paste('seed', seed), paste('homotypic', sprintf('%.17g', sum((tab / sum(tab))^2))), paste('clusters', length(tab)),
             paste('Seurat', packageVersion('Seurat')), paste('irlba', packageVersion('irlba')), R.version.string), file.path(dir, 'annotation_record.txt'))
