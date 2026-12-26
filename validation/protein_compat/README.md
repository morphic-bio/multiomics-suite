# Reference files of `run --protein-compat dsb`

`analysis/tests/python/test_protein_compat.py` compares the protein values and the protein
embedding of the run stage with what dsb and Seurat return for a constructed raw matrix.

1. `make_counts.py DIR` writes `DIR/raw` (10x MEX: 60 proteins, four of them isotype controls,
   over 300 cells and 1,500 empty droplets) and `DIR/cells.txt`. The test builds the same files
   with the same generator.
2. `export_dsb_reference.R DIR FIXTURE.hpp` (dsb 2.0.1, mclust 6.1.2, limma 3.64.3, Seurat
   5.3.0, irlba 2.3.5.1, R 4.5.0) writes
   - `dsb_normalized.tsv`: `DSBNormalizeProtein(denoise.counts = TRUE, use.isotype.control =
     TRUE, quantile.clipping = FALSE)` with the empty droplets and the isotype controls chosen
     as the reference chain chooses them;
   - `dsb_technical.tsv`: its per-cell background mean and technical component
     (`return.stats = TRUE`);
   - `seurat_protein_pca.tsv`: `ScaleData(do.center = TRUE, do.scale = FALSE)` and `RunPCA(npcs
     = 10, seed.use = 3)` on the proteins that are not isotype controls; `svd_protein_pca.tsv`:
     R's `svd` of the same matrix;
   - `FIXTURE.hpp` (`analysis/tests/unit/mixture2_fixture.hpp`): the values of 40 cells before
     the technical component is removed, and the mean and the model `Mclust(x, G = 2)` reports
     for each, for the unit case `mixture2_first_mean_is_mclusts`;
   - `versions.txt`.

Only public calls are made. dsb's R code (CC0) was read. mclust and limma were used through
their documented functions only: the rules of the mixture fit in `analysis/METHODS.md` were
found by comparing a re-implementation with the results of `Mclust`, `me`, `mstep` and `estep`
under different tolerances and iteration limits.
