# PBMC 3k at the packages' defaults: the suite against the R chain of the same seed, seeds 1 to 5

Every compatibility value, nothing else; the R chain is Seurat 5.3.0, Signac 1.15.0, DoubletFinder 2.0.6 and MACS3 3.0.3 at the functions' defaults with the same seed. Designs (a) and (b) were run with the build before the marker precision, tie and fold-change-sum changes, which change the marker tables only; design (d) with the build after the tie rule (the fold-change sums of the last change differ from it in the protein table only).

`=` equal; `*` a difference made in the stage itself (everything it reads was equal); no mark: inherited. Embeddings: `=` when every coordinate is within 1e-5 after aligning signs (single-precision storage).

## (a) from the cells before QC (suite: one thread)

| stage | s1 | s2 | s3 | s4 | s5 | equal |
|---|---|---|---|---|---|---|
| doublets: pK (suite/R) | = | = | = | = | = | 5/5 |
| doublet scores: cells with another score (largest difference) | 23 (0.050)* | 33 (0.050)* | 32 (0.025)* | 27 (0.050)* | 31 (0.100)* | 0/5 |
| doublets: annotation clusters, ARI (clusters suite/R) | 0.970 (15/15)* | 0.976 (15/15)* | 0.934 (15/14)* | 0.899 (16/15)* | 0.953 (15/15)* | 0/5 |
| doublets: homotypic share (suite/R) | 0.107495/0.107490 | 0.107421/0.107403 | 0.112881/0.111460 | 0.102838/0.112797 | 0.107584/0.112840 | 0/5 |
| doublet calls: cells called by one only | = | = | = | 2 | = | 4/5 |
| nucleosome signal: cells with another value | = | = | = | = | = | 5/5 |
| QC fragment count: cells decided otherwise | = | = | = | = | = | 5/5 |
| QC TSS enrichment: cells decided otherwise | = | = | = | = | = | 5/5 |
| QC nucleosome signal: cells decided otherwise | = | = | = | = | = | 5/5 |
| cells kept: in one only | = | = | = | 2 | = | 4/5 |
| variable genes: in one list only (of 2000 each) | = | = | = | 20 | = | 4/5 |
| variable genes: positions that differ | 310* | 223* | 309* | 1914 | 294* | 0/5 |
| RNA embedding (50 comp.): largest difference; first component beyond 1e-5 | 2e-03; c46 | 2e-02; c46 | 5e-03; c45 | 3e+01; c1 | 5e-03; c47 | 0/5 |
| RNA neighbour lists: cells with another list | = | = | = | 2421 | = | 4/5 |
| RNA graph: edges in one only | = | = | = | 18460 | = | 4/5 |
| RNA clusters: ARI (clusters suite/R) | = | = | = | 0.835 (11/11) | = | 4/5 |
| peaks, one call on the fragment file: rows suite/R; rows with another printed statistic | = | = | = | = | = | 5/5 |
| peak set: identical / R (base Jaccard) | = | = | = | = | = | 5/5 |
| peak matrix: entries that differ | = | = | = | = | = | 5/5 |
| peaks kept for the LSI: suite - R | = | = | = | -3* | = | 4/5 |
| TF-IDF (= R's in single precision) | = | = | = | 7129600 of 14388043 values* | = | 4/5 |
| LSI components retained (suite / R) | = | = | = | = | = | 5/5 |
| LSI (49 retained): largest difference; first component beyond 1e-5 | = | = | = | 9e+00; c2 | = | 4/5 |
| ATAC neighbour lists: cells with another list | = | = | = | 2395 | = | 4/5 |
| ATAC graph: edges in one only | = | = | = | 38732 | = | 4/5 |
| ATAC clusters: ARI (clusters suite/R) | = | = | = | 0.923 (9/9) | = | 4/5 |
| modality weights: largest difference | 0.096 | 0.16 | 0.042 | 0.52 | 0.21 | 0/5 |
| joint graph: edges in one only | 5885 | 4865 | 2378 | 44438 | 5525 | 0/5 |
| joint clusters: ARI (clusters suite/R) | 0.999 (11/11) | 0.998 (11/11) | 0.994 (11/11) | 0.988 (11/11) | 0.997 (11/11) | 0/5 |
| gene activity: genes suite/R | = | = | = | = | = | 5/5 |
| gene activity: entries that differ (genes matched by name); total suite - R | = | = | = | = | = | 5/5 |
| RNA markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.999; rows 44143/44148) | other clusters (top-100 agreement 0.995; rows 44100/44127) | other clusters (top-100 agreement 0.997; rows 44110/44138) | other clusters (top-100 agreement 0.983; rows 44220/44151) | other clusters (top-100 agreement 0.997; rows 44435/44462) | 0/5 |
| gene-activity markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.997; rows 54845/54851) | other clusters (top-100 agreement 0.991; rows 55316/55376) | other clusters (top-100 agreement 0.986; rows 56292/56349) | other clusters (top-100 agreement 0.967; rows 55313/54955) | other clusters (top-100 agreement 0.991; rows 55357/55398) | 0/5 |
| peak markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 1.000; rows 193811/193775) | other clusters (top-100 agreement 1.000; rows 193552/193593) | other clusters (top-100 agreement 1.000; rows 196117/196140) | other clusters (top-100 agreement 1.000; rows 194352/193603) | other clusters (top-100 agreement 1.000; rows 193767/193736) | 0/5 |

Cluster ARI, suite against R for the same seed (each seed): RNA 1.000, 1.000, 1.000, 0.835, 1.000; ATAC 1.000, 1.000, 1.000, 0.923, 1.000; joint 0.999, 0.998, 0.994, 0.988, 0.997.

## (b) on R's kept cells (suite: one thread)

| stage | s1 | s2 | s3 | s4 | s5 | equal |
|---|---|---|---|---|---|---|
| cells kept: in one only | = | = | = | = | = | 5/5 |
| variable genes: in one list only (of 2000 each) | = | = | = | = | = | 5/5 |
| variable genes: positions that differ | 310* | 223* | 309* | 295* | 294* | 0/5 |
| RNA embedding (50 comp.): largest difference; first component beyond 1e-5 | 2e-03; c46 | 2e-02; c46 | 5e-03; c45 | 7e-02; c46 | 5e-03; c47 | 0/5 |
| RNA neighbour lists: cells with another list | = | = | = | = | = | 5/5 |
| RNA graph: edges in one only | = | = | = | = | = | 5/5 |
| RNA clusters: ARI (clusters suite/R) | = | = | = | = | = | 5/5 |
| peaks, one call on the fragment file: rows suite/R; rows with another printed statistic | = | = | = | = | = | 5/5 |
| peak set: identical / R (base Jaccard) | = | = | = | = | = | 5/5 |
| peak matrix: entries that differ | = | = | = | = | = | 5/5 |
| peaks kept for the LSI: suite - R | = | = | = | = | = | 5/5 |
| TF-IDF (= R's in single precision) | = | = | = | = | = | 5/5 |
| LSI components retained (suite / R) | = | = | = | = | = | 5/5 |
| LSI (49 retained): largest difference; first component beyond 1e-5 | = | = | = | = | = | 5/5 |
| ATAC neighbour lists: cells with another list | = | = | = | = | = | 5/5 |
| ATAC graph: edges in one only | = | = | = | = | = | 5/5 |
| ATAC clusters: ARI (clusters suite/R) | = | = | = | = | = | 5/5 |
| modality weights: largest difference | 0.096 | 0.16 | 0.042 | 0.074 | 0.21 | 0/5 |
| joint graph: edges in one only | 5885 | 4865 | 2378 | 6939 | 5525 | 0/5 |
| joint clusters: ARI (clusters suite/R) | 0.999 (11/11) | 0.998 (11/11) | 0.994 (11/11) | 0.998 (11/11) | 0.997 (11/11) | 0/5 |
| gene activity: genes suite/R | = | = | = | = | = | 5/5 |
| gene activity: entries that differ (genes matched by name); total suite - R | = | = | = | = | = | 5/5 |
| RNA markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.999; rows 44143/44148) | other clusters (top-100 agreement 0.995; rows 44100/44127) | other clusters (top-100 agreement 0.997; rows 44110/44138) | other clusters (top-100 agreement 0.995; rows 44174/44151) | other clusters (top-100 agreement 0.997; rows 44435/44462) | 0/5 |
| gene-activity markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 0.997; rows 54845/54851) | other clusters (top-100 agreement 0.991; rows 55316/55376) | other clusters (top-100 agreement 0.986; rows 56292/56349) | other clusters (top-100 agreement 0.995; rows 54989/54955) | other clusters (top-100 agreement 0.991; rows 55357/55398) | 0/5 |
| peak markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | other clusters (top-100 agreement 1.000; rows 193811/193775) | other clusters (top-100 agreement 1.000; rows 193552/193593) | other clusters (top-100 agreement 1.000; rows 196117/196140) | other clusters (top-100 agreement 1.000; rows 193489/193603) | other clusters (top-100 agreement 1.000; rows 193767/193736) | 0/5 |

Cluster ARI, suite against R for the same seed (each seed): RNA 1.000, 1.000, 1.000, 1.000, 1.000; ATAC 1.000, 1.000, 1.000, 1.000, 1.000; joint 0.999, 0.998, 0.994, 0.998, 0.997.

## (d) on R's kept cells with R's clusters as groups (suite: one thread)

| stage | s1 | s2 | s3 | s4 | s5 | equal |
|---|---|---|---|---|---|---|
| cells kept: in one only | = | = | = | = | = | 5/5 |
| variable genes: in one list only (of 2000 each) | = | = | = | = | = | 5/5 |
| variable genes: positions that differ | 310* | 223* | 309* | 295* | 294* | 0/5 |
| RNA embedding (50 comp.): largest difference; first component beyond 1e-5 | 2e-03; c46 | 2e-02; c46 | 5e-03; c45 | 7e-02; c46 | 5e-03; c47 | 0/5 |
| RNA neighbour lists: cells with another list | = | = | = | = | = | 5/5 |
| RNA graph: edges in one only | = | = | = | = | = | 5/5 |
| RNA clusters: ARI (clusters suite/R) | = | = | = | = | = | 5/5 |
| peaks, one call on the fragment file: rows suite/R; rows with another printed statistic | = | = | = | = | = | 5/5 |
| peak set: identical / R (base Jaccard) | = | = | = | = | = | 5/5 |
| peak matrix: entries that differ | = | = | = | = | = | 5/5 |
| peaks kept for the LSI: suite - R | = | = | = | = | = | 5/5 |
| TF-IDF (= R's in single precision) | = | = | = | = | = | 5/5 |
| LSI components retained (suite / R) | = | = | = | = | = | 5/5 |
| LSI (49 retained): largest difference; first component beyond 1e-5 | = | = | = | = | = | 5/5 |
| ATAC neighbour lists: cells with another list | = | = | = | = | = | 5/5 |
| ATAC graph: edges in one only | = | = | = | = | = | 5/5 |
| ATAC clusters: ARI (clusters suite/R) | = | = | = | = | = | 5/5 |
| modality weights: largest difference | 0.096 | 0.16 | 0.042 | 0.074 | 0.21 | 0/5 |
| joint graph: edges in one only | 5885 | 4865 | 2378 | 6939 | 5525 | 0/5 |
| joint clusters: ARI (clusters suite/R) | 0.999 (11/11) | 0.998 (11/11) | 0.994 (11/11) | 0.998 (11/11) | 0.997 (11/11) | 0/5 |
| gene activity: genes suite/R | = | = | = | = | = | 5/5 |
| gene activity: entries that differ (genes matched by name); total suite - R | = | = | = | = | = | 5/5 |
| RNA markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | = | = | = | = | = | 5/5 |
| gene-activity markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | 4 / 4 (of 54851); 2e-06; 5e-06 | 4 / 4 (of 55376); 2e-06; 5e-06 | 4 / 4 (of 56349); 2e-06; 5e-06 | 4 / 4 (of 54955); 2e-06; 5e-06 | 4 / 4 (of 55398); 2e-06; 5e-06 | 0/5 |
| peak markers: rows in suite only / in R only (of R's); largest difference of log10 P; of the fold change (relative) | = | = | = | = | = | 5/5 |

Cluster ARI, suite against R for the same seed (each seed): RNA 1.000, 1.000, 1.000, 1.000, 1.000; ATAC 1.000, 1.000, 1.000, 1.000, 1.000; joint 0.999, 0.998, 0.994, 0.998, 0.997.

