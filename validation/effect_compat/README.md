# Reference files of `perturbation --effect-compat seurat5`

`analysis/tests/python/test_effect_compat.py` compares the effect tables of the perturbation
stage with what Seurat 5.3.0's `FindMarkers` returns for a target against control cells on
constructed counts. The reference files in `analysis/tests/python/effect_compat/` are written
here:

1. `../marker_compat/make_counts.py DIR` writes `rna_counts.tsv`, `atac_counts.tsv` and
   `groups.tsv`: 800 cells in three groups (A 400, B 240, C 160), 90 genes and 140 peaks, with
   peaks that have a count in 17 to 22 cells of A. The test builds the same matrices with the
   same generator. Group A is the control; B and C are the targets.
2. `export_seurat_reference.R DIR` (Seurat 5.3.0, Signac 1.15.0, presto 1.0.0, lmtest 0.9.40,
   R 4.5.0) writes
   - `seurat_rna_effects.tsv`: `FindMarkers(ident.1 = target, ident.2 = "A", assay = "RNA")`,
     every other argument the default (`test.use = "wilcox"`, `min.pct = 0.01`,
     `logfc.threshold = 0.1`);
   - `seurat_atac_effects.tsv`: the earlier reference chain's accessibility call,
     `FindMarkers(test.use = "LR", slot = "counts", latent.vars = "log_depth", min.pct = 0.048,
     logfc.threshold = 0, min.cells.feature = 0, min.cells.group = 3)` with
     `log_depth = log1p(peak counts)` and the data layer holding `RunTFIDF(method = 1)` values,
     in a plain Seurat assay;
   - `seurat_atac_effects_chromatin.tsv`: `FindMarkers(ident.1 = target, ident.2 = "A", assay)`
     at its defaults for the same TF-IDF values held in Signac's `ChromatinAssay` (the peaks
     given coordinates on one sequence), as a reference chain holds its peak assay. Signac
     supplies the fold change of that class, `log2(mean(x) + 1e-4)`; this is what
     `--effect-compat seurat5` reproduces for accessibility;
   - `seurat_atac_effects_default.tsv`: the same call for the same values in a plain Seurat
     assay, where Seurat's own fold change applies, `log2((sum(expm1(x)) + 1) / n)`
     (`--effect-atac-fold-change seurat5`). A peak has the same P and detection fractions in
     both files; the rows differ where the threshold of 0.1 meets another fold change;
   - `effect_versions.txt` (kept as `versions.txt`).

Only public calls are made: Seurat's `CreateSeuratObject`, `NormalizeData`, `SetAssayData` and
`FindMarkers`, Signac's `RunTFIDF` and `CreateChromatinAssay`, and GenomicRanges' `GRanges`.

The P values in these files are those `FindMarkers` returns through presto 1.0.0. They equal
R's `wilcox.test(correct = TRUE, exact = FALSE)` on the same values except for the features
whose largest value is shared by several of the compared cells: there the tie term lacks the
group of the largest value (one gene row and 35 to 37 peak rows of these files). The stage
follows that under `--effect-ties below-largest`, which the Seurat sets select; the test
checks that the rows whose P moves between the two settings are exactly those rows.
