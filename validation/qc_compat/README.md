# Reference file of `run --qc-compat signac`

`analysis/tests/python/test_qc_compat.py` writes constructed fragments, a small annotation and a
cell list to its output directory and compares the three ATAC QC metrics of the run stage with
`analysis/tests/python/qc_compat/signac_qc.tsv`.

`export_signac_reference.R TEST_DIR OUT.tsv` (Signac 1.15.0, Seurat 5.3.0, R 4.5.0) writes that
file from the test's output directory: `CountFragments`, `NucleosomeSignal(n = NULL)` and
`TSSEnrichment(fast = TRUE)`, as the reference chain calls them. Run the test once to create the
inputs (it stops at the missing reference), then the script, then the test again.

Only public calls are made. The rules in `analysis/METHODS.md` were read from Signac's R
functions (MIT) and confirmed on the reference chain's exported values.
