# Human cell cycle genes

`cell_cycle_human_seurat_2019.gmt` contains Seurat 5.3.0's pinned
`cc.genes.updated.2019` S and G2M sets, exported on 2026-09-28. These are reference
gene lists, not a runtime dependency. Source: Seurat 5.3.0, MIT; see
[`chromVAR-Seurat-MIT.txt`](../../licenses/chromVAR-Seurat-MIT.txt).

Use `--cell-cycle analysis/data/gene_sets/cell_cycle_human_seurat_2019.gmt`.
Symbol matching is exact, missing genes are recorded, and entirely absent sets
produce missing scores and `Unscored` phases. Users can supply species-appropriate
sets in the same two-row GMT format.
