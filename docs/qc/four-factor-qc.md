# Four-Factor QC

This is the protein-aware QC endpoint for MuData objects with:

```text
RNA + ATAC + protein/ADT + guide/hash/state identity
```

The reusable renderer is:

```text
scripts/generate_four_factor_qc.py
```

It reads an assembled `.h5mu` and writes:

```text
<prefix>.html
<prefix>.json
<prefix>.summary.json
<prefix>.png          # skipped with --no-png
```

Generated outputs stay out of git.

## Usage

```bash
python3 scripts/generate_four_factor_qc.py \
  --mudata sample.h5mu \
  --output-prefix qc/sample_four_factor_qc \
  --identity-mod guide \
  --protein-marker CD29 \
  --rna-marker ITGB1 \
  --no-png
```

If `--identity-mod` is omitted, the script looks for `guide`, `state`, and
`hash` modalities. `--identity-mod` may be repeated for custom layouts.

## Panels

The HTML dashboard has eight panels:

1. GEX UMIs vs detected genes, colored by mitochondrial fraction.
2. ATAC in-peak depth vs detected peaks, colored by FRiP when available.
3. Protein UMIs vs detected ADTs, colored by top-feature fraction.
4. Identity assignment status.
5. Cells per modality and four-factor overlap.
6. RNA UMAP colored by selected protein marker.
7. RNA UMAP colored by guide/hash/state identity.
8. RNA/protein marker concordance when a marker pair is available.

The script reuses `rna.obsm["X_umap"]` when present. Otherwise it computes a
quick RNA-only UMAP.

## Summary JSON

`<prefix>.summary.json` contains the small machine-readable QC contract:

```json
{
  "n_rna_cells": 0,
  "n_atac_cells": 0,
  "n_protein_barcodes_present": 0,
  "n_identity_barcodes_present": 0,
  "n_identity_assigned": 0,
  "n_four_factor_overlap": 0,
  "n_four_factor_assigned": 0,
  "identity_modalities": [],
  "protein_marker": "",
  "rna_marker": ""
}
```

`n_four_factor_overlap` means a cell is on the RNA/ATAC joined basis and has
protein plus at least one identity barcode present. `n_four_factor_assigned`
adds a minimum-count identity feature assignment.

## Current Status

The regression test is:

```bash
python3 -m pytest tests/test_generate_four_factor_qc.py -q
```

The first synthetic fixture exercises RNA/ATAC/protein/guide packaging, CD29
protein coloring, ITGB1/CD29 concordance, and the summary counts.
