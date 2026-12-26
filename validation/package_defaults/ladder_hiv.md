# HIV at the packages' defaults: the suite against the R chain of the same seed, seeds 1 and 2

Every compatibility value, nothing else; the R chain is Seurat 5.3.0, Signac 1.15.0, DoubletFinder 2.0.6, dsb 2.0.1 and MACS3 3.0.3 at the functions' defaults with the same seed. Designs (a) and (b) were run with the build before the tie rule and the fold-change sums of the marker tables, which change the marker tables only; design (d), seed 1, with the final build.

`=` equal; `*` a difference made in the stage itself (everything it reads was equal); no mark: inherited. Embeddings: `=` when every coordinate is within 1e-5 after aligning signs (single-precision storage).

## (a) from the cells before QC (suite: one thread)

| stage | s1 | s2 | equal |
|---|---|---|---|
| doublets: pK (suite/R) | = | = | 2/2 |
| doublet scores: cells with another score (largest difference) | = | = | 2/2 |
| doublets: annotation clusters, ARI (clusters suite/R) | 0.860 (12/12)* | = | 1/2 |
| doublets: homotypic share (suite/R) | 0.105296/0.107113 | = | 1/2 |
| doublet calls: cells called by one only | 1 | = | 1/2 |
| nucleosome signal: cells with another value | = | = | 2/2 |
| QC fragment count: cells decided otherwise | = | = | 2/2 |
| QC TSS enrichment: cells decided otherwise | = | = | 2/2 |
| QC nucleosome signal: cells decided otherwise | = | = | 2/2 |
| cells kept: in one only | 1 | = | 1/2 |
| variable genes: in one list only (of 2000 each) | 1 | = | 1/2 |
| variable genes: positions that differ | 994 | 121* | 0/2 |
| RNA embedding (50 comp.): largest difference; first component beyond 1e-5 | 3e+00; c1 | 1e-03; c47 | 0/2 |
| RNA neighbour lists: cells with another list | 3393 | = | 1/2 |
| RNA graph: edges in one only | 24530 | = | 1/2 |
| RNA clusters: ARI (clusters suite/R) | 0.881 (12/12) | = | 1/2 |
| protein values: largest difference | 2e-02 | = | 1/2 |
| protein embedding (50 comp.): largest difference; first beyond 1e-5 | 6e-01; c1 | = | 1/2 |
| protein neighbour lists: cells with another list | 1282 | = | 1/2 |
| protein clusters: ARI | 0.925 | = | 1/2 |
| peaks, one call on the fragment file: rows suite/R; rows with another printed statistic | = | = | 2/2 |
| peak set: identical / R (base Jaccard) | = | = | 2/2 |
| peak matrix: entries that differ | = | = | 2/2 |
| peaks kept for the LSI: suite - R | -1* | = | 1/2 |
| TF-IDF (= R's in single precision) | 19199529 of 19199529 values* | = | 1/2 |
| LSI components retained (suite / R) | = | = | 2/2 |
| LSI (49 retained): largest difference; first component beyond 1e-5 | 1e+01; c2 | = | 1/2 |
| ATAC neighbour lists: cells with another list | 6791 | = | 1/2 |
| ATAC graph: edges in one only | 187132 | = | 1/2 |
| ATAC clusters: ARI (clusters suite/R) | 0.519 (8/10) | = | 1/2 |
| modality weights: largest difference | 0.13 | 0.056 | 0/2 |
| joint graph: edges in one only | 40486 | 12591 | 0/2 |
| joint clusters: ARI (clusters suite/R) | 0.858 (13/13) | 0.821 (13/13) | 0/2 |
| gene activity: genes suite/R | = | = | 2/2 |
| gene activity: entries that differ (genes matched by name); total suite - R | = | = | 2/2 |
| RNA markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.950; rows 33272/33056) | other clusters (top-100 agreement 0.905; rows 32800/33305) | 0/2 |
| gene-activity markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.892; rows 24370/23561) | other clusters (top-100 agreement 0.859; rows 24202/23130) | 0/2 |
| peak markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.996; rows 55314/53765) | other clusters (top-100 agreement 0.990; rows 53430/51790) | 0/2 |

Cluster ARI, suite against R for the same seed (each seed): RNA 0.881, 1.000; ATAC 0.519, 1.000; joint 0.858, 0.821.

## (b) on R's kept cells (suite: one thread)

| stage | s1 | s2 | equal |
|---|---|---|---|
| cells kept: in one only | = | = | 2/2 |
| variable genes: in one list only (of 2000 each) | = | = | 2/2 |
| variable genes: positions that differ | 155* | 121* | 0/2 |
| RNA embedding (50 comp.): largest difference; first component beyond 1e-5 | 4e-03; c47 | 1e-03; c47 | 0/2 |
| RNA neighbour lists: cells with another list | = | = | 2/2 |
| RNA graph: edges in one only | = | = | 2/2 |
| RNA clusters: ARI (clusters suite/R) | = | = | 2/2 |
| protein values: largest difference | = | = | 2/2 |
| protein embedding (50 comp.): largest difference; first beyond 1e-5 | = | = | 2/2 |
| protein neighbour lists: cells with another list | = | = | 2/2 |
| protein clusters: ARI | = | = | 2/2 |
| peaks, one call on the fragment file: rows suite/R; rows with another printed statistic | = | = | 2/2 |
| peak set: identical / R (base Jaccard) | = | = | 2/2 |
| peak matrix: entries that differ | = | = | 2/2 |
| peaks kept for the LSI: suite - R | = | = | 2/2 |
| TF-IDF (= R's in single precision) | = | = | 2/2 |
| LSI components retained (suite / R) | = | = | 2/2 |
| LSI (49 retained): largest difference; first component beyond 1e-5 | = | = | 2/2 |
| ATAC neighbour lists: cells with another list | = | = | 2/2 |
| ATAC graph: edges in one only | = | = | 2/2 |
| ATAC clusters: ARI (clusters suite/R) | = | = | 2/2 |
| modality weights: largest difference | 0.066 | 0.056 | 0/2 |
| joint graph: edges in one only | 11863 | 12591 | 0/2 |
| joint clusters: ARI (clusters suite/R) | 0.778 (13/13) | 0.821 (13/13) | 0/2 |
| gene activity: genes suite/R | = | = | 2/2 |
| gene activity: entries that differ (genes matched by name); total suite - R | = | = | 2/2 |
| RNA markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.919; rows 32803/33056) | other clusters (top-100 agreement 0.905; rows 32800/33305) | 0/2 |
| gene-activity markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.861; rows 24378/23561) | other clusters (top-100 agreement 0.859; rows 24202/23130) | 0/2 |
| peak markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.990; rows 55284/53765) | other clusters (top-100 agreement 0.990; rows 53430/51790) | 0/2 |

Cluster ARI, suite against R for the same seed (each seed): RNA 1.000, 1.000; ATAC 1.000, 1.000; joint 0.778, 0.821.

## (d) on R's kept cells with R's clusters as groups (suite: one thread)

| stage | s1 | equal |
|---|---|---|
| cells kept: in one only | = | 1/1 |
| variable genes: in one list only (of 2000 each) | = | 1/1 |
| variable genes: positions that differ | 155* | 0/1 |
| RNA embedding (50 comp.): largest difference; first component beyond 1e-5 | 4e-03; c47 | 0/1 |
| RNA neighbour lists: cells with another list | = | 1/1 |
| RNA graph: edges in one only | = | 1/1 |
| RNA clusters: ARI (clusters suite/R) | = | 1/1 |
| protein values: largest difference | = | 1/1 |
| protein embedding (50 comp.): largest difference; first beyond 1e-5 | = | 1/1 |
| protein neighbour lists: cells with another list | = | 1/1 |
| protein clusters: ARI | = | 1/1 |
| peaks, one call on the fragment file: rows suite/R; rows with another printed statistic | = | 1/1 |
| peak set: identical / R (base Jaccard) | = | 1/1 |
| peak matrix: entries that differ | = | 1/1 |
| peaks kept for the LSI: suite - R | = | 1/1 |
| TF-IDF (= R's in single precision) | = | 1/1 |
| LSI components retained (suite / R) | = | 1/1 |
| LSI (49 retained): largest difference; first component beyond 1e-5 | = | 1/1 |
| ATAC neighbour lists: cells with another list | = | 1/1 |
| ATAC graph: edges in one only | = | 1/1 |
| ATAC clusters: ARI (clusters suite/R) | = | 1/1 |
| modality weights: largest difference | 0.066 | 0/1 |
| joint graph: edges in one only | 11863 | 0/1 |
| joint clusters: ARI (clusters suite/R) | 0.778 (13/13) | 0/1 |
| gene activity: genes suite/R | = | 1/1 |
| gene activity: entries that differ (genes matched by name); total suite - R | = | 1/1 |
| RNA markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | = | 1/1 |
| gene-activity markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | 1 / 1 (of 23561); 2e-06; 5e-06 | 0/1 |
| peak markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | = | 1/1 |

Cluster ARI, suite against R for the same seed (each seed): RNA 1.000; ATAC 1.000; joint 0.778.

