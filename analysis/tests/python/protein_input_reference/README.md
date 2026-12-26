# Protein input oracle

`protein_input_fixture.py` creates counts once for both the suite and the R
reference. All 230 barcodes are input RNA cells; RNA thresholds retain 80.
Forty proteins are selected in reverse order, excluding six antibody-labelled
hashtags before calculating the background range. The 150 rejected RNA cells
include total protein counts of 31, 32, 1000 and 1001 to test the boundaries.

`export_reference.R` invokes the unchanged chain's `normalize_protein` through
public Seurat and dsb interfaces. `protein_dsb.tsv` and `background.txt` are its
exports. `licenses.json` is installed metadata checked before the calls.
The fixture only compares input selection and normalization, not downstream
protein clustering. Source and output checksums are recorded in `provenance.json`.
