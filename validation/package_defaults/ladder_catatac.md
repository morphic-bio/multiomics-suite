# CAT-ATAC at the packages' defaults: the suite against the R chain of the same seed, seeds 1 and 2

Every compatibility value, nothing else; the R chain is Seurat 5.3.0, Signac 1.15.0, DoubletFinder 2.0.6, dsb 2.0.1 and MACS3 3.0.3 at the functions' defaults with the same seed. Designs (a) and (b) were run with the build before the tie rule and the fold-change sums of the marker tables, which change the marker tables only; design (d), seed 1, with the final build.

`=` equal; `*` a difference made in the stage itself (everything it reads was equal); no mark: inherited. Embeddings: `=` when every coordinate is within 1e-5 after aligning signs (single-precision storage).

## (a) from the cells before QC (suite: one thread)

| stage | s1 | s2 | equal |
|---|---|---|---|
| doublets: pK (suite/R) | = | = | 2/2 |
| doublet scores: cells with another score (largest difference) | 4657 (0.003)* | 1880 (0.012)* | 0/2 |
| doublets: annotation clusters, ARI (clusters suite/R) | 0.822 (13/13)* | 0.868 (13/14)* | 0/2 |
| doublets: homotypic share (suite/R) | 0.098272/0.101742 | 0.104865/0.100198 | 0/2 |
| doublet calls: cells called by one only | 7 | 5 | 0/2 |
| nucleosome signal: cells with another value | = | = | 2/2 |
| QC fragment count: cells decided otherwise | = | = | 2/2 |
| QC TSS enrichment: cells decided otherwise | = | = | 2/2 |
| QC nucleosome signal: cells decided otherwise | = | = | 2/2 |
| cells kept: in one only | 7 | 5 | 0/2 |
| variable genes: in one list only (of 2000 each) | 5 | 5 | 0/2 |
| variable genes: positions that differ | 1547 | 1538 | 0/2 |
| RNA embedding (50 comp.): largest difference; first component beyond 1e-5 | 2e+01; c1 | 2e+01; c1 | 0/2 |
| RNA neighbour lists: cells with another list | 7759 | 6297 | 0/2 |
| RNA graph: edges in one only | 60651 | 47295 | 0/2 |
| RNA clusters: ARI (clusters suite/R) | 0.729 (10/10) | 0.622 (10/11) | 0/2 |
| peaks, one call on the fragment file: rows suite/R; rows with another printed statistic | = | = | 2/2 |
| peak set: identical / R (base Jaccard) | = | = | 2/2 |
| peak matrix: entries that differ | = | = | 2/2 |
| peaks kept for the LSI: suite - R | -32* | +29* | 0/2 |
| TF-IDF (= R's in single precision) | 42879234 of 42880254 values* | 42885360 of 42886169 values* | 0/2 |
| LSI components retained (suite / R) | = | = | 2/2 |
| LSI (49 retained): largest difference; first component beyond 1e-5 | 3e+01; c2 | 7e+00; c2 | 0/2 |
| ATAC neighbour lists: cells with another list | 11032 | 10859 | 0/2 |
| ATAC graph: edges in one only | 382254 | 358614 | 0/2 |
| ATAC clusters: ARI (clusters suite/R) | 0.664 (13/12) | 0.698 (11/14) | 0/2 |
| modality weights: largest difference | 0.37 | 0.2 | 0/2 |
| joint graph: edges in one only | 175381 | 136400 | 0/2 |
| joint clusters: ARI (clusters suite/R) | 0.831 (12/12) | 0.804 (12/11) | 0/2 |
| gene activity: genes suite/R | = | = | 2/2 |
| gene activity: entries that differ (genes matched by name); total suite - R | = | = | 2/2 |
| RNA markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.942; rows 51664/51703) | other clusters (top-100 agreement 0.915; rows 51994/50326) | 0/2 |
| gene-activity markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.766; rows 55922/55263) | other clusters (top-100 agreement 0.765; rows 56735/52982) | 0/2 |
| peak markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.958; rows 187400/185520) | other clusters (top-100 agreement 0.993; rows 184923/180617) | 0/2 |

Cluster ARI, suite against R for the same seed (each seed): RNA 0.729, 0.622; ATAC 0.664, 0.698; joint 0.831, 0.804.

## (b) on R's kept cells (suite: one thread)

| stage | s1 | s2 | equal |
|---|---|---|---|
| cells kept: in one only | = | = | 2/2 |
| variable genes: in one list only (of 2000 each) | = | 4* | 1/2 |
| variable genes: positions that differ | 333* | 333* | 0/2 |
| RNA embedding (50 comp.): largest difference; first component beyond 1e-5 | 2e-02; c47 | 2e+00; c1 | 0/2 |
| RNA neighbour lists: cells with another list | = | 1348 | 1/2 |
| RNA graph: edges in one only | = | 9350 | 1/2 |
| RNA clusters: ARI (clusters suite/R) | = | 0.707 (12/11) | 1/2 |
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
| modality weights: largest difference | 0.15 | 0.13 | 0/2 |
| joint graph: edges in one only | 33941 | 35444 | 0/2 |
| joint clusters: ARI (clusters suite/R) | 0.893 (13/12) | 0.891 (12/11) | 0/2 |
| gene activity: genes suite/R | = | = | 2/2 |
| gene activity: entries that differ (genes matched by name); total suite - R | = | = | 2/2 |
| RNA markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.955; rows 51555/51703) | other clusters (top-100 agreement 0.959; rows 53335/50326) | 0/2 |
| gene-activity markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.835; rows 55394/55263) | other clusters (top-100 agreement 0.847; rows 56181/52982) | 0/2 |
| peak markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.978; rows 187069/185520) | other clusters (top-100 agreement 0.995; rows 187855/180617) | 0/2 |

Cluster ARI, suite against R for the same seed (each seed): RNA 1.000, 0.707; ATAC 1.000, 1.000; joint 0.893, 0.891.

## (d) on R's kept cells with R's clusters as groups (suite: one thread)

| stage | s1 | equal |
|---|---|---|
| cells kept: in one only | = | 1/1 |
| variable genes: in one list only (of 2000 each) | = | 1/1 |
| variable genes: positions that differ | 333* | 0/1 |
| RNA embedding (50 comp.): largest difference; first component beyond 1e-5 | 2e-02; c47 | 0/1 |
| RNA neighbour lists: cells with another list | = | 1/1 |
| RNA graph: edges in one only | = | 1/1 |
| RNA clusters: ARI (clusters suite/R) | = | 1/1 |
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
| modality weights: largest difference | 0.15 | 0/1 |
| joint graph: edges in one only | 33941 | 0/1 |
| joint clusters: ARI (clusters suite/R) | 0.893 (13/12) | 0/1 |
| gene activity: genes suite/R | = | 1/1 |
| gene activity: entries that differ (genes matched by name); total suite - R | = | 1/1 |
| RNA markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | = | 1/1 |
| gene-activity markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | 5 / 5 (of 55263); 2e-06; 5e-06 | 0/1 |
| peak markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | = | 1/1 |

Cluster ARI, suite against R for the same seed (each seed): RNA 1.000; ATAC 1.000; joint 0.893.

