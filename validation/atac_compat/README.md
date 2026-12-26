# Reference files of `run --atac-compat signac`

`analysis/tests/python/test_atac_compat.py` compares the LSI of the run stage with what Signac
returns for constructed peak counts. The reference files in
`analysis/tests/python/atac_compat/` are written here:

1. `make_counts.py DIR` writes `counts.tsv` (cell, peak, count; 0-based), 400 cells of 14 groups
   over 3,000 peaks. The test builds the same matrix with the same generator.
2. `export_signac_reference.R DIR` (Signac 1.15.0, Seurat 5.3.0, irlba 2.3.5.1, R 4.5.0) writes
   - `signac_kept_peaks.txt`: the peaks `FindTopFeatures(min.cutoff = "q5")` keeps;
   - `signac_lsi.tsv`, `signac_singular_values.txt`: `RunTFIDF(method = 1)` and
     `RunSVD(n = 10)` after `set.seed(1)`;
   - `r_start_seed1.txt`: R's draws after `set.seed(1)`, one per kept peak in Signac's order of
     the kept peaks. The script checks that the decomposition of `RunSVD` given this vector
     returns the stored embedding;
   - `irlba_default_work.tsv`: R's irlba on the same TF-IDF matrix in its default working
     dimension (`nv + 7`), standardized as `RunSVD` standardizes;
   - `svd_full.tsv`, `svd_full_singular_values.txt`: R's `svd` of the same matrix;
   - `versions.txt`.

Only public calls are made: Signac's and Seurat's functions, and `irlba::irlba` and `base::svd`
by their arguments and return values.

`export_seqlevel_order.R OUT.hpp` (GenomeInfoDb 1.44.2, GenomicRanges 1.60.0) writes
`analysis/tests/unit/seqlevel_order_fixture.hpp`: sets of sequence names in the order of
`GenomeInfoDb::rankSeqlevels`, and the sequences of two groups of intervals combined as Signac's
`CallPeaks` combines its groups. `run --atac-lsi-start r` orders peaks with equal counts by the
rows of that peak set.
