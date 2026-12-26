# Reference files of `run --marker-compat seurat5`

`analysis/tests/python/test_marker_compat.py` compares the marker tables of the run stage with
what Seurat's `FindMarkers` returns for constructed counts.

1. `make_counts.py DIR` writes `rna_counts.tsv`, `atac_counts.tsv` (cell, feature, count;
   0-based) and `groups.tsv`: 800 cells in three groups, 90 genes, 140 peaks, eight of them
   with a count in 17 to 22 of the 400 cells of group A. The test builds the same matrices with
   the same generator.
2. `export_seurat_reference.R DIR` (Seurat 5.3.0, presto 1.0.0, lmtest 0.9.40, R 4.5.0) writes
   - `seurat_rna_markers.tsv`: `FindMarkers(test.use = "wilcox", min.pct = 0, logfc.threshold =
     0)` on the normalized RNA values, each group against the other cells;
   - `seurat_atac_markers.tsv`: `FindMarkers(test.use = "LR", slot = "counts", latent.vars =
     "log_depth", min.pct = 0.048)` with `log_depth = log1p(nCount_ATAC)`;
   - `r_round3_halves.txt`: R's `round(k / n, 3)` for every fraction that is a half in the third
     decimal, n = 400, 2,000, 4,000, 6,000 and 10,000 (1 when it rounds up);
   - `versions.txt`.
3. `make_round_fixture.py r_round3_halves.txt analysis/tests/unit/r_round3_fixture.hpp` turns
   the third file into the header of the unit case `r_round3_is_rs_round`.

Only public calls are made. The rounding rule in `analysis/METHODS.md` is the one R's
documentation of `round` describes; the rule that `FindMarkers` rounds before `min.pct` was read
from Seurat's R functions (MIT).
