# Multiomics Suite 1.2.2

Multiomics Suite 1.2.1 with corrections to how files are matched by cell barcode. The components are the same.
`compatibility_manifest.json` has the exact commits.

## Fixed

- **Text fragments with the suite's own objects.** `multiomics count` writes the barcodes of
  `fragments.tsv.gz` with a `-1` suffix and names the cells of its objects without it.
  `multiomics analyze run --fragments fragments.tsv.gz` found no fragment for any cell and stopped.
  Barcodes that differ from the cell names only by `-1` now match, in either direction, for text
  files with and without an index, with and without `--barcode-translate`. This also applies to the
  accessibility tests at guide sites (`multiomics analyze association --tests sites`) and to
  `--qc-nucleosome-signal signac`. An equal name still comes first.
- **Cell lists.** `--cells` with a list that names cells without `-1`, as the suite's `cells.tsv` does,
  dropped every cell of a matrix that names them with it, as the suite's `raw_feature_bc_matrix` does. The
  same rule now applies here, and to `--cells` with `--input-h5mu`.

Results of `multiomics count` do not change: it reads the binary fragment file and the packaged object, which
were not affected.

## Changed

- `multiomics analyze` warns when no fragment belongs to a cell.
- Every build now tests that the files one command writes work in each command that reads them.
