#!/usr/bin/env Rscript
# What Seurat 5.3.0 does with one-cell clusters whose candidate clusters tie, for the unit case
# group_singletons_draws_as_r in analysis/tests/unit/test_algorithms.cpp (the numbers are copied into the test).
# usage: export_group_singletons_reference.R OUT.txt
# Seurat's GroupSingletons is not exported; it is called by name (MIT). Its rule, read from the function: for each
# one-cell cluster, in the order of the cells, the mean weight to every cluster that had more than one cell (in the
# order in which those clusters first appear among the cells, a moved cell counting in its new cluster), then
# set.seed(1) and sample() of the clusters that share the highest mean.
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
out <- file(commandArgs(TRUE)[1], 'w')
# 1. The draw itself: which of k tied candidates sample() returns right after set.seed(1).
picks <- vapply(1:16, function(k) { set.seed(1); match(sample(letters[seq_len(k)], 1), letters) }, 1L)
writeLines(paste('draw after set.seed(1) among k = 1..16 candidates (1-based):', paste(picks, collapse = ' ')), out)
# 2. A constructed graph: 14 cells in four clusters that first appear in the order c, a, d, b, and four cells alone.
#    (All weights are sums of powers of two, so the means are exact in single and in double precision.)
#    cell (0-based): 0 1 2 = c; 3 4 5 6 = a; 7 8 = d; 9 10 11 12 13 = b; 14 15 16 17 alone
ids <- c(rep('c', 3), rep('a', 4), rep('d', 2), rep('b', 5), 's1', 's2', 's3', 's4')
n <- length(ids); cells <- paste0('cell', seq_len(n) - 1L); names(ids) <- cells
edges <- rbind(c(15, 0, 0.5), c(15, 1, 0.5),                    # s2: 1.0 to c, which has four cells once s1 has joined ...
               c(15, 9, 0.5), c(15, 10, 0.5), c(15, 11, 0.25),  #     ... and 1.25 to the five cells of b: 0.25 and 0.25
               c(16, 9, 0.5), c(16, 3, 0.25))                   # s3: 0.1 to b, 0.0625 to a: no tie
# s1 (cell 14) and s4 (cell 17) have no edge: every cluster ties.
snn <- sparseMatrix(i = c(edges[, 1], edges[, 2]) + 1, j = c(edges[, 2], edges[, 1]) + 1, x = c(edges[, 3], edges[, 3]),
                    dims = c(n, n), dimnames = list(cells, cells))
diag(snn) <- 1
res <- Seurat:::GroupSingletons(ids = ids, SNN = snn, group.singletons = TRUE, verbose = FALSE)
writeLines(paste('constructed case, clusters of cells 14..17 after GroupSingletons:', paste(res[cells[15:18]], collapse = ' ')), out)
# 3. Nine clusters of two cells and one cell without edges: the ninth cluster in order of appearance.
ids9 <- c(rep(paste0('g', c(4, 1, 7, 2, 9, 3, 8, 5, 6)), each = 2), 'alone')
cells9 <- paste0('cell', seq_along(ids9) - 1L); names(ids9) <- cells9
snn9 <- sparseMatrix(i = seq_along(ids9), j = seq_along(ids9), x = 1, dimnames = list(cells9, cells9))
res9 <- Seurat:::GroupSingletons(ids = ids9, SNN = snn9, group.singletons = TRUE, verbose = FALSE)
writeLines(paste('nine clusters in the order g4 g1 g7 g2 g9 g3 g8 g5 g6, a cell without edges joins:', res9[['cell18']]), out)
writeLines(paste('Seurat', packageVersion('Seurat'), R.version.string), out)
close(out)
