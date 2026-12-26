#!/usr/bin/env Rscript
# Reference values from Seurat for analysis/tests/python/test_graph_cluster_compat.py.
#
#   Rscript export_seurat_reference.R DIR      (DIR holds emb_a.tsv ... emb_t.tsv; files are added to it)
#
# Two references. The first uses exact neighbours (emb_a, emb_b, emb_c): nn.method = "rann" in
# FindNeighbors, and, because FindMultiModalNeighbors has no argument for the search, its internal
# search helper is pointed at the exact search for the duration of the call. The second is Seurat as
# shipped, with its approximate search (annoy), on emb_p, emb_q and emb_t (files annoy_*). Nothing
# else in Seurat is changed. leidenbase, RANN and RcppAnnoy are used through Seurat or their
# documented calls only.
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
dir <- commandArgs(TRUE)[1]
read_emb <- function(name, key) {
  x <- as.matrix(read.table(file.path(dir, paste0('emb_', name, '.tsv')), sep='\t', colClasses='numeric'))
  rownames(x) <- paste0('cell', seq_len(nrow(x)) - 1L); colnames(x) <- paste0(key, seq_len(ncol(x))); x
}
emb <- list(a=read_emb('a', 'A_'), b=read_emb('b', 'B_'), c=read_emb('c', 'C_'))
n <- nrow(emb$a)
edges <- function(g, name) {
  g <- as(as(as(g, 'dMatrix'), 'generalMatrix'), 'TsparseMatrix')
  keep <- g@i < g@j
  o <- order(g@i[keep], g@j[keep])
  write.table(data.frame(g@i[keep][o], g@j[keep][o], formatC(g@x[keep][o], digits=7, format="g")), file.path(dir, name),
    sep='\t', quote=FALSE, row.names=FALSE, col.names=FALSE)
}
# ---- FindNeighbors(k.param = 15): the cell and 14 others; SNN graph pruned at 1/15
g <- FindNeighbors(emb$a, k.param=15, nn.method='rann', verbose=FALSE)
edges(g$snn, 'snn_a.tsv')
# ---- FindClusters(algorithm = 4) on that graph, and the quality the library reports for its partition
counts <- Matrix(1, nrow=2, ncol=n, sparse=TRUE, dimnames=list(c('f1', 'f2'), rownames(emb$a)))
obj <- CreateSeuratObject(counts, assay='RNA', min.cells=0, min.features=0)
for (m in names(emb)) obj[[m]] <- CreateDimReducObject(embeddings=emb[[m]], key=sub('1$', '', colnames(emb[[m]])[1]), assay='RNA')
obj[['a_snn']] <- as.Graph(g$snn)
set.seed(1)
obj <- FindClusters(obj, graph.name='a_snn', algorithm=4, resolution=1, random.seed=1, verbose=FALSE)
labels <- as.integer(as.character(Idents(obj)))
ig <- igraph::graph_from_adjacency_matrix(as(as(as(g$snn, 'dMatrix'), 'generalMatrix'), 'CsparseMatrix'), weighted=TRUE)
res <- leidenbase::leiden_find_partition(ig, partition_type='RBConfigurationVertexPartition', edge_weights=NULL,
  resolution_parameter=1, seed=1, num_iter=10)
stopifnot(identical(as.integer(res$membership), labels))
writeLines(as.character(labels), file.path(dir, 'leiden_a_labels.tsv'))
writeLines(format(res$modularity, digits=17), file.path(dir, 'leiden_a_modularity.txt'))
# ---- FindMultiModalNeighbors with exact neighbours: two and three modalities
helper <- get('NNHelper', envir=asNamespace('Seurat'))
exact <- function(data, query = data, k, method, cache.index = FALSE, ...) helper(data=data, query=query, k=k, method='rann', cache.index=cache.index, ...)
joint <- function(mods, tag) {
  utils::assignInNamespace('NNHelper', exact, ns='Seurat')
  on.exit(utils::assignInNamespace('NNHelper', helper, ns='Seurat'))
  o <- FindMultiModalNeighbors(obj, reduction.list=as.list(mods), dims.list=lapply(mods, function(m) seq_len(ncol(emb[[m]]))),
    k.nn=10, knn.range=50, return.intermediate=TRUE, verbose=FALSE)
  w <- Misc(o, 'modality.weight')
  tab <- do.call(cbind, lapply(seq_along(mods), function(i) cbind(w@modality.weight.list[[i]], w@params$sigma.list[[i]])))
  write.table(format(tab, digits=17), file.path(dir, paste0(tag, '_weights.tsv')), sep='\t', quote=FALSE, row.names=FALSE, col.names=FALSE)
  write.table(Indices(o[['weighted.nn']]) - 1L, file.path(dir, paste0(tag, '_neighbors.tsv')), sep='\t', quote=FALSE, row.names=FALSE, col.names=FALSE)
  edges(o[['wsnn']], paste0(tag, '_wsnn.tsv'))
}
joint(c('a', 'b'), 'wnn2')
joint(c('a', 'b', 'c'), 'wnn3')
# ---- Seurat as shipped: annoy (50 trees, default search-k) on the larger embeddings p and q and on the lattice t
big <- list(p=read_emb('p', 'P_'), q=read_emb('q', 'Q_'), t=read_emb('t', 'T_'))
ints <- function(x, name) write.table(x, file.path(dir, name), sep='\t', quote=FALSE, row.names=FALSE, col.names=FALSE)
differ <- function(a, b) sum(rowSums(a != b) > 0)
summary_lines <- character()
note <- function(name, value) summary_lines <<- c(summary_lines, paste(name, format(value, digits=15), sep='\t'))
graph_note <- function(g, name) {
  g <- as(as(as(g, 'dMatrix'), 'generalMatrix'), 'TsparseMatrix'); keep <- g@i < g@j
  note(paste0(name, '_edges'), sum(keep)); note(paste0(name, '_weight_sum'), sum(g@x[keep]))
}
# FindNeighbors(k.param = 15): the lists as returned (the cell itself is one of the 15) and the SNN graph
for (m in c('p', 't')) {
  nn <- FindNeighbors(big[[m]], k.param=15, return.neighbor=TRUE, verbose=FALSE)
  ints(Indices(nn) - 1L, paste0('annoy_', m, '_neighbors.tsv'))
  nx <- FindNeighbors(big[[m]], k.param=15, return.neighbor=TRUE, nn.method='rann', verbose=FALSE)
  note(paste0(m, '_rows'), nrow(big[[m]]))
  note(paste0(m, '_rows_differing_from_exact'), differ(Indices(nn), Indices(nx)))
  note(paste0(m, '_rows_cell_not_first'), sum(Indices(nn)[, 1] != seq_len(nrow(big[[m]]))))
  note(paste0(m, '_rows_with_equal_distances'), sum(apply(Distances(nn), 1, function(x) any(diff(x) == 0))))
  graph_note(FindNeighbors(big[[m]], k.param=15, verbose=FALSE)$snn, paste0(m, '_snn'))
}
edges(FindNeighbors(big$t, k.param=15, verbose=FALSE)$snn, 'annoy_t_snn.tsv')
# FindMultiModalNeighbors(k.nn = 10, knn.range = 40) on p and q. Its two searches per modality are
# repeated here with Seurat's own helpers, on the rows scaled to length one, and written as returned.
nb <- nrow(big$p)
counts <- Matrix(1, nrow=2, ncol=nb, sparse=TRUE, dimnames=list(c('f1', 'f2'), rownames(big$p)))
objb <- CreateSeuratObject(counts, assay='RNA', min.cells=0, min.features=0)
for (m in c('p', 'q')) objb[[m]] <- CreateDimReducObject(embeddings=big[[m]], key=sub('1$', '', colnames(big[[m]])[1]), assay='RNA')
o <- FindMultiModalNeighbors(objb, reduction.list=list('p', 'q'), dims.list=list(seq_len(ncol(big$p)), seq_len(ncol(big$q))),
  k.nn=10, knn.range=40, return.intermediate=TRUE, verbose=FALSE)
w <- Misc(o, 'modality.weight')
search <- function(x, k, method='annoy') Seurat:::NNHelper(data=x, query=x, k=k, method=method, metric='euclidean')
for (i in 1:2) {
  m <- c('p', 'q')[i]; unit <- Seurat:::L2Norm(big[[m]])
  first <- search(unit, 10); second <- search(unit, 40)
  stopifnot(identical(as.numeric(Distances(first)[, 2]), as.numeric(w@params$nearest.dist[[i]])))
  stopifnot(all(Indices(first)[, 1] == seq_len(nb)), all(Indices(second)[, 1] == seq_len(nb)))
  ints(Indices(first) - 1L, paste0('annoy_wnn_', m, '_first.tsv'))
  if (m == 'p') ints(Indices(second) - 1L, paste0('annoy_wnn_', m, '_second.tsv'))
  note(paste0('wnn_', m, '_first_rows_differing_from_exact'), differ(Indices(first), Indices(search(unit, 10, 'rann'))))
  note(paste0('wnn_', m, '_second_rows_differing_from_exact'), differ(Indices(second), Indices(search(unit, 40, 'rann'))))
  note(paste0('wnn_', m, '_second_rows_first_10_differing_from_first'), differ(Indices(second)[, 1:10], Indices(first)))
}
tab <- do.call(cbind, lapply(1:2, function(i) cbind(w@modality.weight.list[[i]], w@params$sigma.list[[i]], w@params$nearest.dist[[i]])))
write.table(format(tab, digits=17), file.path(dir, 'annoy_wnn_weights.tsv'), sep='\t', quote=FALSE, row.names=FALSE, col.names=FALSE)
ints(Indices(o[['weighted.nn']]) - 1L, 'annoy_wnn_neighbors.tsv')
graph_note(o[['wsnn']], 'wnn_wsnn')
utils::assignInNamespace('NNHelper', exact, ns='Seurat')
ox <- FindMultiModalNeighbors(objb, reduction.list=list('p', 'q'), dims.list=list(seq_len(ncol(big$p)), seq_len(ncol(big$q))),
  k.nn=10, knn.range=40, verbose=FALSE)
utils::assignInNamespace('NNHelper', helper, ns='Seurat')
note('wnn_weighted_rows_differing_from_exact', differ(Indices(o[['weighted.nn']]), Indices(ox[['weighted.nn']])))
writeLines(summary_lines, file.path(dir, 'annoy_summary.tsv'))
writeLines(c(paste('Seurat', packageVersion('Seurat')), paste('SeuratObject', packageVersion('SeuratObject')),
  paste('leidenbase', packageVersion('leidenbase')), paste('igraph', packageVersion('igraph')), paste('RANN', packageVersion('RANN')),
  paste('RcppAnnoy', packageVersion('RcppAnnoy')), R.version.string), file.path(dir, 'versions.txt'))
