# Seurat `.rds` reader: how it was established and checked

The reader is `analysis/src/rds.cpp` and `analysis/src/seurat_rds.cpp`. Its record of sources, scope
and limits is `analysis/src/rds.PROVENANCE.md`. This directory holds the scripts behind that record.
They use R through public functions only; none reads package source.

## Establishing the layout

| Script | What it prints |
|---|---|
| `probe_serialization.R` (output: `probe_serialization.txt`) | The bytes R writes for small objects of each kind |
| `inspect_layouts.R` (output: `inspect_layouts.txt`) | Slot names, classes and attributes of Seurat, Signac and Matrix objects, as R reports them |

## Checking the reader

All three need R with SeuratObject, Seurat, Signac and GenomicRanges, and R 4.5 or later
(`tools::sha256sum(bytes = )`). The Python script needs `mudata`, `anndata`, `h5py`, `scipy`.

```bash
EXE=path/to/multiomics-analyze

# 1. Any R object: the reader's list of values against R's, with a checksum of every vector
Rscript make_dump_cases.R cases && ./check_dumps.sh cases $EXE

# 2. Seurat objects: the converted object against what R's accessors report
Rscript make_objects.R objects && python check_objects.py objects $EXE

# 3. The same for an object of real size, from a 10x multiome filtered feature-barcode matrix
Rscript make_pbmc_object.R filtered_feature_bc_matrix.h5 pbmc && python check_objects.py pbmc $EXE

# 4. The run stage from the object and from its conversion
$EXE run --input-rds pbmc/pbmc10k.rds --out-dir run_rds
$EXE convert --input pbmc/pbmc10k.rds --out counts.h5mu --counts-only
$EXE run --input-h5mu counts.h5mu --out-dir run_h5mu
python compare_runs.py run_rds/analysis.h5mu run_h5mu/analysis.h5mu
```

| File | Role |
|---|---|
| `dump_object.R` | Writes from R the text `inspect X.rds --tree` writes: one line per value |
| `expected_view.R` | Writes what R's accessors report for a Seurat object, next to the saved object |
| `make_unit_fixture.R` | Writes `analysis/tests/unit/seurat_rds_fixture.hpp`, the files and R's view of them that the unit tests hold |

The unit tests (`analysis/tests/unit/test_rds.cpp`) need no R.

Results of 2026-11-25 are in the provenance file.
