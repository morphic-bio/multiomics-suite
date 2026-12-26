# Four-Factor Intake Manifest

Multiomics Suite owns the assay-profile and command-rendering layer for
four-factor datasets:

```text
RNA + ATAC + protein/ADT + guide/hash/state identity
```

The first intake implementation is JSON-based to avoid adding YAML
dependencies. A manifest describes one sample's processed inputs and renders
commands for:

- `scripts/build_multiome_mudata.py`
- `scripts/generate_four_factor_qc.py`

Raw ADT FASTQ quantification is owned by STAR-suite `process_features` and
emits the protein MEX surface documented in
`docs/runbooks/RUNBOOK_FOUR_FACTOR_STAR_ADT_PROTEIN_LINK_20260614.md`. The
manifest references that output as `protein.mex_dir`; CLR normalization and
MuData/QC remain Multiomics Suite responsibilities.

## Files

| path | purpose |
|---|---|
| `manifests/templates/four_factor_intake_manifest.json` | Annotated template with all supported fields |
| `manifests/examples/eccite_k562_protein_guide_manifest.json` | ECCITE K562 `rna + atac + protein + guide` example |
| `manifests/examples/hiv_dogma_yw8_relaxed_four_factor_manifest.json` | HIV DOGMA YW8 `rna + atac + protein + state` example |
| `scripts/render_four_factor_manifest.py` | Validator and command renderer |
| `scripts/validate_star_adt_protein_mex.py` | STAR ADT protein MEX intake validator |
| `compatibility_manifest.json` | Pinned component revisions and ADT MEX capability contract |

## Required Fields

Top level:

- `sample_id`
- `assay_profile`
- `cell_basis`
- `output_h5mu` or `output_prefix`

Modality blocks:

| block | required fields | notes |
|---|---|---|
| `rna` | `source`, plus `mex_dir` or `h5ad` | GEX or downstream h5ad |
| `atac` | `mex_dir`, `source` | peak MEX; optional `metrics`, `metrics_barcode_column`, `metrics_frip_column` |
| `protein` | `mex_dir`, `feature_ref`, `source`, `normalization` | `normalization` is `none` or `clr` |
| `identity` | `modality`, `mex_dir`, `feature_ref`, `source` | `modality` is `guide`, `hash`, `state`, or `custom` |

Optional:

- `filtered_barcodes` — finalized cell basis list
- `qc` — `identity_mod`, `protein_marker`, `rna_marker`, `no_png`, `output_prefix`
- `build_options` — `strip_barcode_suffix`, `cell_call_source`, etc.
- `components` — STAR-suite, Chromap-suite, librapidmacs paths/revisions
- `expected_biology` — marker pairs and expected identity/protein signals for review

## Renderer Behavior

```bash
python3 scripts/render_four_factor_manifest.py \
  --manifest manifests/examples/eccite_k562_protein_guide_manifest.json \
  --output-dir /tmp/four_factor_render/eccite \
  --allow-missing-paths
```

Defaults:

- Dry-run only: writes `rendered_commands.sh` and `compatibility_manifest.json`
- Validates required fields and fails with explicit errors
- Validates input paths exist unless `--allow-missing-paths` is set

Outputs in `--output-dir`:

- `rendered_commands.sh` — shell script with build then QC commands
- `compatibility_manifest.json` — manifest path, SHA256, rendered commands,
  component pins (merged from repo `compatibility_manifest.json` when present),
  protein intake validation and barcode overlap, STAR ADT provenance when
  detected, modality contract, and expected biology

Pass `--execute` to run the rendered commands after writing outputs. Tests and
committed examples should use dry-run mode only.

## Execution Smoke

`tests/test_render_four_factor_manifest.py::test_manifest_execute_smoke_builds_h5mu_and_qc`
covers `--execute` end-to-end with tiny synthetic RNA, ATAC, protein, and guide
MEX fixtures written under pytest `tmp_path`. Generated `.h5mu`, QC HTML/JSON, and
render outputs stay in temp directories and are not committed.

## Identity Modality Mapping

| `identity.modality` | build flags | default QC `--identity-mod` |
|---|---|---|
| `guide` | `--guide-mex-dir`, `--guide-feature-ref`, `--guide-source` | `guide` |
| `hash` | `--hash-mex-dir`, ... | `hash` |
| `state` | `--state-mex-dir`, ... | `state` |
| `custom` | stored through `--state-mex-dir`, `--state-feature-ref`, `--state-source` | `state` |

`identity.min_umis` maps to QC `--min-identity-umis`.
`identity.custom_mod` is retained as a semantic label in
`compatibility_manifest.json`; until the builder has arbitrary modality support,
custom identity matrices are stored in the existing `state` modality.

When `atac.metrics` is present, the renderer passes the metrics file to both
the MuData builder and the QC renderer. The QC command defaults to
`--frip-column atac_peak_fraction` so the dashboard can use the builder-attached
ATAC peak fraction when present, and falls back to the metrics file otherwise.

## Boundary With STAR-suite

This manifest layer consumes processed MEX (or RNA h5ad) inputs. When raw ADT
FASTQs are available, STAR-suite `process_features/assignBarcodes` emits protein
MEX via `--output-mode adt_mex` (pinned in repo `compatibility_manifest.json`).
See `docs/runbooks/RUNBOOK_FOUR_FACTOR_STAR_ADT_PROTEIN_LINK_20260614.md` and
`docs/runbooks/RUNBOOK_FOUR_FACTOR_MANIFEST_EXECUTION_20260614.md`.

## Compatibility Manifest

`compatibility_manifest.json` is the per-run composition record Multiomics Suite
owns. It pins:

- manifest path and SHA256
- rendered build and QC commands
- optional component checkout paths/revisions
- selected modality contract (`rna`, `atac`, `protein`, `identity_mod`)
- `expected_biology` for reviewer context
- renderer provenance: Multiomics Suite git revision (and dirty flag when
  available), Python executable/version, and renderer script path

Generated `.h5mu`, HTML, JSON, PNG, and shell outputs stay out of git. Only
manifests, templates, examples, and this architecture note belong in the repo.

## DOGMA-plex: paired hash and CellTag identities

`identity` accepts either the original single object or a nonempty list of
objects. Each object still requires `modality`, `mex_dir`, `feature_ref` and
`source`. `celltag` is an additional storage modality; duplicate storage
modalities are rejected. Both `hash` and `celltag` are retained in the example
`manifests/examples/dogmaplex_lane01_manifest.json`.

Optional top-level fields `condition_table`, `hash_pair_table` and `celltag_map`
record the decoded observations and decoding references. `condition_table`
is forwarded as `--obs-table`; it must have a unique `barcode` column. The
builder joins it to the selected cell universe and rejects conflicting existing
observations. It does not infer a compound from a CellTag alone.

A CellTag identity may specify `ambient_fdr_dir`. The builder attaches native
`feature_qvalues.mtx` with its barcode/feature axes as the `qvalue` layer;
missing entries mean q=1, while stored q=0 is retained. Counts remain separate.
Use `build_options.subset_to_filtered_barcodes: true` with a finalized
`filtered_barcodes` list. Set `qc.condition_obs_column: "compound"` and
`qc.dose_obs_column: "dose"` to use decoded condition status and the condition
panel. Valid two-hashtag pairs then count as one assigned identity.

For DOGMA-plex, also set `build_options.cell_join: "filtered"`. This uses every
finalized barcode, requires it to exist in RNA, and zero-fills missing ATAC rows;
otherwise the legacy default remains the RNA/ATAC intersection. The lane
packaging command sets this explicitly so a valid RNA cell is not discarded
because its shallow ATAC library has no peak counts.
