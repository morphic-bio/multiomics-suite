# What Seurat's Leiden call returns on the test graphs: leidenbase::leiden_find_partition with the arguments
# Seurat:::RunLeiden passes (RBConfigurationVertexPartition, no edge weights, num_iter = 10), on the graph
# RunLeiden builds from an SNN matrix (graph_from_adjacency_matrix(weighted = TRUE): both directions and the
# diagonal as a self-edge). Public calls only.
# usage: export_leidenbase_partitions.R GRAPH_DIR OUT_DIR [PBMC_EMBEDDING.bin CELLS COLS]
args <- commandArgs(TRUE); src <- args[1]; out <- args[2]
suppressPackageStartupMessages({library(Matrix)})
call_library <- function(m, seed, res) leidenbase::leiden_find_partition(igraph::graph_from_adjacency_matrix(m, weighted = TRUE),
  partition_type = 'RBConfigurationVertexPartition', initial_membership = NULL, edge_weights = NULL, node_sizes = NULL,
  seed = seed, resolution_parameter = res, num_iter = 10)$membership
G <- read.table(file.path(src, 'graphs.tsv'), sep = '\t', stringsAsFactors = FALSE)
rows <- character(0)
for (r in seq_len(nrow(G))) {
  name <- G[r, 1]; n <- G[r, 2]
  e <- read.table(file.path(src, paste0(name, '.edges')), sep = '\t')
  m <- as(sparseMatrix(i = c(e[, 1], e[, 2], seq_len(n) - 1L) + 1L, j = c(e[, 2], e[, 1], seq_len(n) - 1L) + 1L, x = 1, dims = c(n, n)), 'CsparseMatrix')
  for (res in c(0.5, 1, 2)) for (seed in 1:5)
    rows <- c(rows, paste(name, res, seed, paste(call_library(m, seed, res), collapse = ','), sep = '\t'))
}
writeLines(rows, file.path(out, 'small_partitions.tsv'))
if (length(args) >= 5) {
  # a real neighbour graph, small: the first cells of an RNA embedding, Seurat's FindNeighbors(k.param = 15)
  suppressPackageStartupMessages(library(Seurat))
  n <- as.integer(args[4]); cols <- as.integer(args[5]); keep <- 400L
  x <- matrix(readBin(args[3], 'double', n * cols, size = 8), nrow = n, byrow = TRUE)[seq_len(keep), ]
  rownames(x) <- paste0('c', seq_len(keep))
  snn <- FindNeighbors(x, k.param = 15, verbose = FALSE)$snn
  m <- as(as(as(snn, 'dMatrix'), 'generalMatrix'), 'CsparseMatrix')
  s <- summary(as(m, 'TsparseMatrix')); s <- s[s$i < s$j, ]
  write.table(cbind(s$i - 1L, s$j - 1L, 1L), file.path(out, 'pbmc400_snn.tsv'), sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
  lab <- sapply(1:10, function(seed) call_library(m, seed, 1))
  # the same through Seurat itself for seed 1: FindClusters(algorithm = 4) on the graph
  g <- as.Graph(snn); fc <- FindClusters(g, algorithm = 4, resolution = 1, random.seed = 1, verbose = FALSE)[[1]]
  stopifnot(identical(as.integer(as.character(fc)), as.integer(lab[, 1])))
  write.table(lab, file.path(out, 'pbmc400_leiden_labels.tsv'), sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
  writeLines(c(paste('Seurat', packageVersion('Seurat')), paste('leidenbase', packageVersion('leidenbase')), paste('igraph', packageVersion('igraph')),
    paste('R', getRversion()), 'FindClusters(algorithm = 4, random.seed = 1) labels equal the direct call for seed 1: TRUE'), file.path(out, 'versions.txt'))
}
