# RNA variable genes and PCA centring: reference values from Seurat

Files for `analysis/tests/python/test_rna_compat.py` (ctest `rna_compat`) and for the unit test
`loess_interpolated_equals_r_on_constructed_points`, which check `run --rna-compat seurat5` and
its single options `--rna-hvg-fit` and `--rna-pca-center` against Seurat 5.3.0.

- `make_counts.py OUT_DIR` writes `counts.tsv`: constructed counts of 200 cells in five groups
  and 300 genes (cell, gene, count; 0-based). Gene rates span 0.02 to 20 counts per cell; each
  group raises its own 30 genes; the last 40 genes have counts in one cell only, which
  `ScaleData` clips at 10.
- `export_seurat_reference.R DIR` reads `counts.tsv` and writes what Seurat returns:
  - `seurat_vst.tsv`: per gene, the mean, variance, expected variance and standardized variance
    of `FindVariableFeatures(selection.method = "vst", nfeatures = 100)` (17 significant digits);
  - `seurat_hvg.txt`: the 100 variable genes in the order `VariableFeatures` returns them;
  - `seurat_pca.tsv`: the embedding of `ScaleData(scale.max = 10)` and `RunPCA(npcs = 4,
    seed.use = 0)` as returned;
  - `svd_as_scaled.tsv`, `svd_centred_again.tsv`: the first four components of R's `svd` of the
    scaled matrix of those genes, as `ScaleData` left it and with every gene centred again;
  - `scaled_summary.tsv`: how many scaled values are at the limit of 10, in how many genes, and
    the largest absolute gene mean after the clip;
  - `loess_points.tsv`: 161 constructed points and the fitted values of R's `loess(y ~ x, span =
    0.3)` for them; `loess_cuts.txt`: the cuts of its interpolation tree. The 80th to 83rd x are
    equal, so the median of the first cell lies in a run of equal values whose two ends are
    equally far from it;
  - `versions.txt`: the package versions.
- `make_loess_fixture.py DIR OUT.hpp` writes `analysis/tests/unit/loess_interpolated_fixture.hpp`
  from `loess_points.tsv`.

The files in `analysis/tests/python/rna_compat/` and the fixture header were written with Seurat
5.3.0, SeuratObject 5.2.0, irlba 2.3.5.1, Matrix 1.6.4 and R 4.5.0.

## What the reference shows

- On the constructed counts 19 of the 100 variable genes have a value at the limit, and the
  largest gene mean after the clip is 0.020 in absolute value. Seurat's `RunPCA` (its default,
  `approx = TRUE`) equals the decomposition of the matrix as `ScaleData` left it to 2e-6 and
  differs from the decomposition of the matrix centred again by 1.5e-3 to 3.9e-2 per component.
  `--rna-pca-center no` gives the first, `yes` (the default) the second.
- R's `loess` is used as a black box: its documented arguments, the fitted values and the
  fields of the object it returns. No loess source was read. The interpolated fit of the suite
  (`loess_fit_interpolated`) was written from the published description of the method (cells cut
  at medians until none holds more than `floor(n * span * cell)` points, a value and a slope at
  each vertex, cubic blending between vertices).
- One rule was found by running R. When the median of a cell lies in a run of equal x values, the
  cut goes to the nearer end of the run. When the two ends are equally far, R cuts after the run.
  Checked on 120 constructed cases (runs of two to nine equal values around the median of 2,001,
  2,000, 1,999, 1,998, 501 and 500 points): the nearer end in all 96 cases that have one, after
  the run in all 24 cases with the ends equally far. With the cut before the run in those cases, one
  vertex of the tree was misplaced on the PBMC cells and three on the CAT-ATAC cells of the
  reference chain, and the expected variance of 1,686 and 3,369 genes differed from Seurat's by
  up to 4.0e-5 and 5.5e-5 (relative). With R's rule every vertex is at R's position and the
  expected variance agrees to 5.6e-14, 7.2e-14 and 4.5e-14 on PBMC, CAT-ATAC and HIV.
- The DoubletFinder caller uses the same function with the cut before the run, as it was
  released, so that its calls do not change. On the cells before QC the two rules give the same
  tree for PBMC and different trees for CAT-ATAC, HIV and the CRISPRa data.
- The start of the decomposition. `RunPCA` seeds R's generator with `seed.use`, and the
  iterative decomposition (the irlba package, a black box here: its documented arguments and
  what it returns) then draws its first vector: one normal per gene, the genes in the order of
  the variable genes. `--rna-pca-start r` draws the same vector, and `--rna-pca-extra-work 7`
  is irlba's documented default working dimension (`work = nv + 7`). On the PBMC cells of the
  reference chain, against `RunPCA(seed.use = 0)`, the last of ten components differs by 6.5e-4
  of a coordinate from the suite's own start, 7.7e-4 with R's start alone, 9.4e-4 with the
  working dimension alone, 6.0e-4 with R's draws assigned in another gene order, and 2.6e-5
  with R's start and R's working dimension (CAT-ATAC: 2.0e-4 and 4.9e-6). irlba reports 5 to 7
  restarts for seeds 0 to 10 on that matrix and the suite takes the same number for each seed;
  the last component still differs by 2.6e-5 to 6.3e-4, less than irlba's own two code paths
  (`fastpath` on and off) differ from each other (2.4e-4 to 1.6e-3).
