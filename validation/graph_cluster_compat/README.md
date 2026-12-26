# Neighbours, clustering and joint graph: reference values from Seurat

Files for `analysis/tests/python/test_graph_cluster_compat.py` (ctest `graph_cluster_compat`),
which checks `run --cluster-compat seurat5` and `run --joint-compat seurat5` against Seurat 5.3.0.

- `make_embeddings.py OUT_DIR` writes three constructed embeddings of 150 cells (`emb_a.tsv`,
  `emb_b.tsv`, `emb_c.tsv`) with 17 significant digits, two of 600 cells for the annoy
  reference (`emb_p.tsv`, `emb_q.tsv`, five decimals) and a lattice of 127 cells with equal
  distances and two repeated cells (`emb_t.tsv`).
- `export_seurat_reference.R DIR` reads them and writes what Seurat returns:
  - `snn_a.tsv`: the SNN graph of `FindNeighbors(k.param = 15, nn.method = "rann")` on `a`
    (cell, cell, weight; each pair once; the diagonal is left out);
  - `leiden_a_labels.tsv`, `leiden_a_modularity.txt`: the labels of `FindClusters(algorithm = 4,
    resolution = 1, random.seed = 1)` on that graph, and the modularity the Leiden library
    (leidenbase, through its documented call with the arguments Seurat passes) reports for them;
  - `wnn2_*`, `wnn3_*`: modality weights and kernel bandwidths (`*_weights.tsv`, one pair of
    columns per modality), weighted neighbours (`*_neighbors.tsv`, 0-based) and the `wsnn` graph
    (`*_wsnn.tsv`) of `FindMultiModalNeighbors(k.nn = 10, knn.range = 50)` for modalities a, b
    and a, b, c;
  - `annoy_*`: Seurat as shipped, with its approximate search (annoy, 50 trees, default
    search-k), on `p`, `q` and `t`:
    - `annoy_p_neighbors.tsv`, `annoy_t_neighbors.tsv`: the lists of `FindNeighbors(k.param =
      15, return.neighbor = TRUE)` as returned (0-based; the cell itself is one of the 15);
      `annoy_t_snn.tsv`: the SNN graph of the lattice;
    - `annoy_wnn_p_first.tsv`, `annoy_wnn_q_first.tsv`, `annoy_wnn_p_second.tsv`: the lists of
      the two searches of `FindMultiModalNeighbors(k.nn = 10, knn.range = 40)` on `p` and `q`
      (10 and 40 items on the rows scaled to length one), repeated with Seurat's own search
      helper; the script stops unless the distance to the second item of the first list is the
      nearest distance `FindMultiModalNeighbors` itself reports;
    - `annoy_wnn_weights.tsv` (per modality: weight, bandwidth, distance to the first
      neighbour), `annoy_wnn_neighbors.tsv` (weighted neighbours);
    - `annoy_summary.tsv`: edges and summed weights of the SNN graphs and of `wsnn`, and how
      many rows differ from the exact search (16 of 600 for the 15 items on `p`; 64 of 600
      weighted neighbour lists).
  - `versions.txt`: the package versions.

The files in `analysis/tests/python/graph_cluster_compat/` were written with Seurat 5.3.0,
SeuratObject 5.2.0, leidenbase 0.1.35, igraph 2.1.4, RANN 2.6.2, RcppAnnoy 0.0.22 and R 4.5.0.
Running the script again reproduces every file byte for byte.

Seurat's neighbour searches are approximate (annoy). The first reference (`a`, `b`, `c`) uses
exact neighbours: `nn.method = "rann"` in `FindNeighbors`, and, because
`FindMultiModalNeighbors` has no argument for the search, Seurat's internal search helper is
pointed at the exact search for the duration of that call. Nothing else in Seurat is changed.
The suite equals it with `--knn-method exact`. The second reference (`annoy_*`) is Seurat
unchanged; the suite equals it with `--knn-method annoy`, which the two compatibility values
set.

`msa_graph_compat_probe` (built with the analysis layer) runs the neighbour, graph, clustering
and joint-analysis steps on supplied embeddings (float64, row-major) or on a supplied graph, and
writes the graph, the labels and a record, for comparisons on identical input:

    msa_graph_compat_probe mode=cluster out=DIR n=150 emb=a:emb_a.bin:6 k=14 graph=snn weights=unit loops=yes singletons=merge seeds=0,1,2
    msa_graph_compat_probe mode=wnn out=DIR n=150 emb=a:emb_a.bin:6 emb=b:emb_b.bin:5 wnn_k=10 wnn_krange=50 bandwidth=snn-far scores=pairwise kself=yes wgraph=snn
    msa_graph_compat_probe mode=graph out=DIR n=150 edges=snn_a.tsv labels=leiden_a_labels.tsv weights=unit loops=yes
    msa_graph_compat_probe mode=lists out=DIR n=600 emb=p:emb_p.bin:8 items=15
    msa_graph_compat_probe mode=cluster out=DIR n=600 emb=p:emb_p.bin:8 knn=annoy k=14 graph=snn
    msa_graph_compat_probe mode=wnn out=DIR n=600 emb=p:emb_p.bin:8 emb=q:emb_q.bin:6 knn=annoy wnn_k=10 wnn_krange=40 bandwidth=snn-far scores=pairwise kself=yes wgraph=snn

`export_group_singletons_reference.R OUT.txt` writes what Seurat 5.3.0's `GroupSingletons` does
with one-cell clusters whose candidate clusters tie: the draw after `set.seed(1)` for 1 to 16
candidates, and the result for two constructed graphs. The numbers are the expected values of
the unit case `group_singletons_draws_as_r`. `GroupSingletons` is not exported; the script calls
it by name.
