# `--leiden-engine seurat5`: provenance, scope and limits

Record of 2026-10-13 for `leiden_seurat5.hpp` and the part of `leiden_reference.cpp` that calls it.

## What the engine is

For a seed, the engine returns the partition that Seurat 5.3.0's Leiden call returns on the same
graph: `FindClusters(algorithm = 4)`, which calls `leidenbase::leiden_find_partition` with the RB
configuration objective, no edge weights and `num_iter` = 10. It does not link, include or call
leidenbase, leidenalg or igraph.

## Where each part comes from

**Translated from MIT code.** The network and clustering structures, fast local moving from a
queue, aggregation, and the start of an aggregate level from the non-refined clusters are the
networkanalysis package's (CWTS, Leiden University; release 1.3.0; MIT), translated from Java:
`src/community_leiden.hpp`, recorded in `VENDORED.txt` there. With
`java.util.Random` that translation returns the Java program's clusters (`--leiden-engine
reference` and its tests).

**Established from the library's documentation and by running it.** Six rules differ from the
package. Each was found through public interfaces only: the R function
`leidenbase::leiden_find_partition` (leidenbase 0.1.35, which according to its description builds
in leidenalg 0.8.10 and C igraph 0.9.8), and the documented methods of the Python package
leidenalg 0.10.2 with python-igraph 0.11.9 (`Optimiser.move_nodes`, `merge_nodes_constrained`,
`set_rng_seed`, `aggregate_partition`, `from_coarse_partition`, `find_partition`).

| Rule | How it was established |
|---|---|
| 1. Random numbers: MT19937 with standard seeding from the seed; an integer below b is floor(draw x b / 2^32); a permutation is a Fisher-Yates shuffle from the last position down. R's own stream takes no part. | leidenbase on perfect matchings under the Constant Potts Model: in each pair one vertex moves, and the surviving cluster id shows which. Round-robin matchings give the whole visiting order for a seed and a number of vertices; 60 of 60 orders (6 to 32 vertices, seeds 1 to 12) equal this shuffle; of 40 generic candidates (five shuffles, eight ways to an integer) only this one and its variants with one more draw or with rejection do, and the full runs below separate those. `set.seed` does not change a seeded call and the call leaves R's stream where it was. Without rejection: the Python package differs from leidenbase exactly where an unbiased method would reject a draw, and this rule gives leidenbase's result there. |
| 2. Local moving is the package's, with the empty cluster looked at after the neighbouring clusters. | The first local-moving pass of the translated code with rule 1 equals `move_nodes` on four neighbour graphs, 20 seeds each (80 of 80). The order of the empty cluster showed on a 12-vertex graph where a neighbouring cluster had a gain of exactly zero: the library moved the vertex there. |
| 3. Refinement: one permutation of all vertices of the level; a vertex still alone joins the refined cluster of a neighbour inside its cluster with the largest positive gain, the last met among equals; no cluster is drawn; no well-connectedness test. | The library's documentation says its refinement does not test whether clusters are well connected. `merge_nodes_constrained` on constructed graphs: the visiting order with a fresh generator is the shuffle of rule 1 (40 of 40); with gains of 0.251 and 0.250 the larger was taken 188 of 188 times; a star whose leaves fail the package's test was merged 200 of 200 times. The rule equals `merge_nodes_constrained` on the four graphs (78 of 80; the two others are the rejected draw of rule 1). |
| 4. Aggregate vertices are numbered by decreasing size in original vertices, then by decreasing number of vertices of the level, then by cluster id. | The aggregate graph returned by `aggregate_partition` (vertex sizes are public): sizes decrease; of 8 adjacent pairs of equal size at the second level, 8 had the one with more members first. |
| 5. The neighbours of an aggregate vertex are in increasing order. | With rules 1 to 4 and this order, one iteration equals leidenbase on 60 of 60 graph-seeds (three graphs); with the package's order of first meeting one of 20 seeds on the PBMC joint graph differed. Edge order of the input does not change leidenbase's result (10 of 10). |
| 6. Every level is refined after local moving, and an iteration ends when a refinement merges nothing. | One iteration rebuilt from the documented single steps equals `find_partition` with this end (12 of 12 with two iterations) and not with the package's end (4 of 12). |

No source of leidenbase, leidenalg, libleidenalg, igraph or the R igraph package was read, copied
or translated, and nothing was written from memory of such source.

## What it was checked on

The same partition as leidenbase 0.1.35 for the same seed, 10 iterations, unit weights, one
self-edge per vertex (the call Seurat makes):

- ten neighbour graphs with exact neighbours (PBMC, CAT-ATAC, an HIV sample; RNA, ATAC, protein and
  joint; 2,822 to 10,687 cells), 100 seeds each: 1,000 of 1,000;
- Seurat's own graphs of the same ten (approximate neighbours), 20 seeds each: 200 of 200;
- resolutions 0.3, 0.5, 2 and 4 on two of the graphs, 20 seeds each: 160 of 160;
- 65 constructed graphs of 2 to 500 vertices, 20 seeds each: 1,294 of 1,300.

## What is known not to match, or is not covered

- **Exact ties on small graphs.** In 6 of the 1,300 runs on constructed graphs the partition
  differs. On graphs this small, two moves can have exactly equal gains, or a gain of exactly
  zero, and the library's arithmetic then decides. One such case led to rule 2; the others were
  not traced. None occurred on the neighbour graphs.
- **Weighted graphs** were not checked: Seurat hands over no weights. The engine accepts weights
  and optimizes the objective, but nothing says it returns the library's partition then.
- **Other versions of the library.** The Python packages leidenalg 0.10.2 and 0.12.0 return
  another partition than leidenbase 0.1.35 for the same seed in 9 and 182 of 200 cases on the ten
  graphs. The engine follows leidenbase 0.1.35.
- **Other settings.** Only the RB configuration objective, no initial membership, no vertex
  sizes and 10 iterations were checked (1 and 2 iterations on three graphs, 20 seeds: 120 of 120).
- **Cluster numbers.** The library numbers clusters by decreasing size, as the suite does. Where
  two clusters have the same size the order between them is the library's own and is not
  reproduced (40 of the 1,000 runs above; half of them agree by chance). Seurat's labels start
  at 1, the suite's at 0.
- **Seurat's step after the library**, the joining of one-cell clusters with a draw among tied
  clusters (R's `sample` after `set.seed(1)`), is `--cluster-singletons merge` with
  `--cluster-singleton-ties r`; `largest` gives a tie to the largest cluster.
