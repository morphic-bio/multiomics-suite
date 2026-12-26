#!/usr/bin/env Rscript
# As export_annotation_reference.R, with the annotation neighbours of FindNeighbors at its own defaults (its
# approximate search: annoy, 50 trees, euclidean) in place of the exact search: the step of the reference chain at
# the packages' defaults, which `run --doublet-compat doubletfinder` sets with --doublet-cluster-knn annoy.
# usage: export_annotation_annoy_reference.R DIR SEED   (DIR holds counts.tsv of make_annotation_counts.py)
#   -> DIR/annotation_clusters_annoy.tsv, DIR/annotation_record_annoy.txt
# The variable genes and the PCA are those of export_annotation_reference.R (the same calls); only the search of
# FindNeighbors differs: no search argument is passed. Public calls of Seurat only.
a <- commandArgs(TRUE); dir <- a[1]; seed <- as.integer(a[2])
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
options(Seurat.object.assay.version = 'v3'); future::plan('sequential')
stopifnot(identical(formals(Seurat:::FindNeighbors.default)$nn.method, 'annoy'), formals(Seurat:::FindNeighbors.default)$n.trees == 50)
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
obj <- FindNeighbors(obj, dims = seq_len(dims), k.param = 20L, verbose = FALSE)
cluster_env <- new.env(parent = asNamespace('Seurat'))
singleton <- get('GroupSingletons', asNamespace('Seurat')); environment(singleton) <- cluster_env
cluster_env$GroupSingletons <- singleton
cluster_env$set.seed <- function(seed_, ...) base::set.seed(seed, ...)
cluster_fun <- getS3method('FindClusters', 'default', envir = asNamespace('Seurat')); environment(cluster_fun) <- cluster_env
labels <- cluster_fun(obj[['RNA_snn']], resolution = 0.8, algorithm = 1L, random.seed = seed, n.start = 10L, n.iter = 10L, verbose = FALSE)[[1]]
tab <- table(labels)
exact <- read.table(file.path(dir, 'annotation_clusters.tsv'), sep = '\t', header = TRUE, colClasses = 'character')
stopifnot(identical(exact$barcode, colnames(obj)), identical(readLines(file.path(dir, 'annotation_features.txt')), VariableFeatures(obj)))
write.table(data.frame(barcode = colnames(obj), cluster = as.character(labels)), file.path(dir, 'annotation_clusters_annoy.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
writeLines(c(paste('seed', seed), paste('homotypic', sprintf('%.17g', sum((tab / sum(tab))^2))), paste('clusters', length(tab)),
             paste('cells_in_another_cluster_than_with_the_exact_search', sum(as.character(labels) != exact$cluster)),
             paste('Seurat', packageVersion('Seurat')), paste('irlba', packageVersion('irlba')), paste('RcppAnnoy', packageVersion('RcppAnnoy')),
             R.version.string), file.path(dir, 'annotation_record_annoy.txt'))
