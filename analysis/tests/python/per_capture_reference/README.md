# Per-capture R-chain reference

The TSV call files and retained-cell lists were written by the reference chain,
using the counts from `../per_capture_fixture.py`. `export_reference.R` sources
the existing chain's capture wrapper and DoubletFinder protocol and evaluates
its unchanged `filter_cells` expression. Suite outputs were not used to produce
these expectations. The JSON limits contain the same binary64 values exported
by R with `sprintf('%.17g', limit)`; the suite test reads its full precision HDF5
limits because its JSON run record prints ten significant digits.

| Fixture | Cells | Genes | R doublet calls | R retained cells |
|---|---:|---:|---:|---:|
| `multi` | 1200 (600 per capture) | 500 | 4 | 1164 |
| `small` | 400 (200 per capture), counts thinned to 25% | 500 | 0 | 389 |

Capture rows alternate DMSO1/DASA1. The sample column says `pooled` for every
cell. Both runs use run seed 1 and the existing capture seeds DMSO1 59088371,
DASA1 153713598. The small fixture's default expected doublet count rounds to
zero; its nontrivial pANN scores and QC exclusions are still checked. Annotation
assigns the first feature to chrM, with symbol MT-CO1, so annotation and symbol
rules identify exactly the same mitochondrial counts. ATAC metrics are fixed
passing values in the R fixture; the suite's RNA-only input omits these criteria.
These are QC/doublet checks, not whole multimodal-chain or fragment-QC checks.

`provenance.json` records the package versions, licences, original chain hashes,
shared-input hashes and reference hashes. The nested doublet records are copied
unchanged from R. The exporter uses package public interfaces through the
existing chain (Seurat 5.3.0, SeuratObject 5.2.0, DoubletFinder 2.0.6); no R is
needed to run the C++ implementation or its ctest regression.

To regenerate, supply the chain directory whose hashes match the provenance:

```sh
python export_inputs.py /absolute/output
Rscript export_reference.R /absolute/output/multi /absolute/chain
Rscript export_reference.R /absolute/output/small /absolute/chain
```

Set BLAS and OpenMP to one thread. The exporter's existing-output branch only
reloads its own R-written doublet calls to repeat QC exports. Use a fresh output
directory when changing counts, seeds or DoubletFinder parameters.
