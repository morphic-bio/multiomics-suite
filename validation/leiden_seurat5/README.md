# `--leiden-engine seurat5`: partitions returned by Seurat's Leiden call

Files for the tests of `--leiden-engine seurat5` (`analysis/tests/unit/test_leiden_seurat5.cpp`, and the
engine's part of `analysis/tests/python/test_graph_cluster_compat.py`). The provenance of the engine is
recorded in `analysis/src/leiden_seurat5.PROVENANCE.md`.

- `make_graphs.py OUT_DIR` writes six small graphs as edge lists.
- `export_leidenbase_partitions.R GRAPH_DIR OUT_DIR [EMBEDDING.bin CELLS COLS]` calls
  `leidenbase::leiden_find_partition` with the arguments `Seurat:::RunLeiden` passes, on the graph
  `RunLeiden` builds (both directions of every edge and the diagonal as a self-edge), for resolutions
  0.5, 1 and 2 and seeds 1 to 5 (`small_partitions.tsv`). With an embedding (float64, row-major) it also
  takes the first 400 cells, makes Seurat's `FindNeighbors(k.param = 15)` graph (`pbmc400_snn.tsv`,
  0-based pairs with weight 1, each once, diagonal left out) and writes the library's labels for seeds 1 to 10
  (`pbmc400_leiden_labels.tsv`, one column per seed, 1 = largest cluster), after checking that
  `FindClusters(algorithm = 4, random.seed = 1)` returns the labels of seed 1.
- `make_fixtures.py WORK_DIR OUT.hpp` writes `analysis/tests/unit/leiden_seurat5_fixtures.hpp`.

The files in the repository were written with Seurat 5.3.0, leidenbase 0.1.35, igraph 2.1.4 and R 4.5.0;
the embedding was the first ten principal components of an RNA assay of 2,822 PBMC cells from the R
reference chain. Only public calls of the packages were used; no source of leidenbase, leidenalg or
igraph was read.
