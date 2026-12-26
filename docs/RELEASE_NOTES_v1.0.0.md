# Multiomics Suite 1.0.0

Released on 1 October 2026 (tag `v1.0.0`), together with STAR Suite v1.11.0.
Every gate passed on binary `55313985…` (input digest `a595d4b1…`), and the
`--release` build reproduces it; see [Release gates](#release-gates).

Multiomics Suite 1.0.0 adds `multiomics count`: one command that takes an
experiment file and a reference manifest and runs processing, packaging and
analysis, writing one run directory with one run record. Processing options,
packaging and analysis are those of 0.10.0's separate steps; `count` runs
them as child processes of the same executable and needs no Python.

## What is new

- **`multiomics count`.**
  `multiomics count --experiment EXPERIMENT.csv --out-dir DIR [--reference R]
  [--threads N] [--stop-after processing|package|analysis] [--resume]
  [--dry-run] [--verify-reference quick|full]`.
  - The experiment file is a sectioned CSV. `[libraries]` is STAR Suite's
    `--pfMultiConfig` library table plus the ATAC row (`Chromatin
    Accessibility`); `[run]` holds the run settings; `[design]` the DOGMA-plex
    condition tables; `[analysis]` the analysis spec and stage switches;
    `[processing-options]` replaces, adds or removes (`!--name`) processing
    options.
  - The library types choose one of four compiled-in profiles: `multiome`
    (RNA + ATAC), `protein` (+ Antibody Capture, optional Custom state rows),
    `catatac` (+ CRISPR Guide Capture) and `dogmaplex` (+ Antibody Capture,
    Multiplexing Capture, Custom CellTags). Each profile is the option template
    of the runner it replaces, in that runner's order; its SHA-256 is in the
    run record.
  - Stages: processing; `fragments.tsv.gz` and its tabix index from the ATAC
    sidecar (on by default); the native packager; `analyze run`, then
    `regulatory` (reference with FASTA and GTF) and `perturbation` (target
    column and control given).
  - `DIR/multiomics_run.json` (schema `multiomics-run/1`) records the
    executable identity, the input SHA-256s, each command's argv, exit status
    or signal, times and peak RSS, and each stage's own record. `DIR/outs/`
    links the final outputs and holds `summary.json`.
  - `--dry-run` writes every rendered command, the library table and the plan
    to `DIR/rendered/` and runs nothing. `--stop-after` and `--resume`
    continue a stopped, interrupted or failed run; resume refuses a different
    executable, experiment file, reference, analysis spec or rendered command.
    A run directory is locked while `count` runs.
- **`multiomics reference init|check`.** A reference manifest
  (`reference.json`) names the STAR genome, the Chromap FASTA and index, the
  whitelists, the ATAC-to-GEX table and, for analysis, the chromosome sizes and
  GTF, with sizes, modification times and SHA-256s. `check` compares them
  (`--full` rehashes every file).
- **`multiomics package`.** A native packager for the `.h5mu` that
  `scripts/build_multiome_mudata.py` and `scripts/build_dogmaplex_lane_mudata.py`
  write: RNA, ATAC peaks, protein (counts and CLR), state, guide, hash and
  CellTag arms, final cells and DOGMA-plex condition decode. Output is
  byte-identical run to run. The Python packagers remain as its test oracle.
- **`multiomics atac-fragments`.** A BGZF `fragments.tsv.gz` and its tabix
  index from the AEV1 sidecar, barcodes translated to GEX as the peak step
  translates them and suffixed `-1`. The bytes do not depend on the thread
  count.
- **Peak step on STAR's permits.** With STAR Suite's permit pool
  (`--dynamicThreadInterface 1`) the inline peak and matrix step runs on
  External-domain permits and starts as soon as ATAC mapping finishes; the
  External domain is marked complete after it. Outputs are unchanged.
- **STAR Suite v1.11.0** (`0a66c47`). The release was gated against this
  commit before it was tagged; the tag is a label and does not enter the
  input digest. STAR Suite's own release notes describe its changes (among
  them RNA mate reader threads, `--readFilesMateThreads auto|off|on`).
- **Chromap Suite 1.2.0** (`v1.2.0`, `843f3dd`): the low-memory ATAC merge
  runs one task per reference; its output is byte-identical to the serial
  merge. New option `--chromapAtacLowMemFinalizeThreads N` (Chromap's
  `MappingParameters::low_mem_finalize_threads`): 0, the default, uses
  `--chromapAtacThreads` tasks; 1 keeps the serial merge. Under the permit
  pool each merge task holds an External permit. The ATAC parameter table has
  59 entries (the 58 of STAR Suite plus this one).
- **`analyze perturbation --unlabelled-cells error|drop`.** Cells with an
  empty or missing target label stop the run (`error`, the default, as
  before) or are left out of every step (`drop`); the number left out is in
  the run record, `uns` and the log. `count` passes `drop` and reports the
  number in `outs/summary.json`.
- **MCP recipe `multiomics-count`** for the count command.

## Compatibility

- **`chromap_summary.csv` is opt-in.** The lane runner, the multiome lane
  recipe and the HIV and CAT-ATAC smoke tests no longer pass
  `--chromapAtacSummary` by default; each has a `--chromap-summary` option.
  The HIV four-arm and CAT-ATAC full benchmark recipes keep it on. In `count`,
  `[run] atac_summary` defaults to `no`.
- **Processing command lines are unchanged.** `count` renders the command line
  of today's runners (checked by G-S0 and G-S1); the separate recipes still
  work as before.
- **One capture per run.** Several captures are analysed together with
  `analyze run --samples`.
- **Runtime requirements.** No Python. Processing needs `/bin/sh` and the
  coreutils `mkdir`, `rm` and `ls`: STAR Suite runs them through `system()`
  (read-file listings and feature-assignment directories). A later STAR Suite
  release is to replace these calls with native code.
- **Open files.** `multiomics count`, the processing command and
  `atac-contract-runner` raise the open-file soft limit to the hard limit at
  start, as the `chromap` command line does, because Chromap caps the
  parallel merge by the soft limit. The limit is never lowered or raised past
  the hard limit; the old and new values are logged (stderr, and `Log.out` for
  processing); if the raise fails, a warning is logged and the run continues.

## Known limitations

- The five-arm DOGMA-plex fixture has no CellTag calls; `count` stops at
  packaging with the CellTag no-calls message and records the stage as failed,
  as the Python packager fails.
- The packaged `uns` records the split MEX directory names that the Python
  packager writes; the native packager does not write those directories yet.

## Release gates

On the release candidate, G-M3 build A: binary `55313985…c7eb8`, input
digest `a595d4b1…`, build-source commit `6ce89fd`, built from `582fe83`.
Records: [`releases/v1.0.0/`](../releases/v1.0.0/).

- **G-M3**: two clean container builds (no cache, the same pinned builder
  image) give the same binary, inputs and archive checksums. They ran before
  STAR Suite's commit was published, with it as a local source; after the
  `v1.11.0` tag, a `--release` build that fetches every component from its
  repository reproduces the binary and input digest exactly.
- **G-M1**: the five fixtures pass against the frozen references under the
  committed policy lists, with no new entry; every exit status equals the
  reference's (the five-arm fixture and the PBMC3k smoke exit 1 in the
  reference too: no CellTag ambient pool at 100k reads, and the smoke's own
  peak-name check).
- **G-A1**: analysis parity, 10 of 10 cases equal to a standalone
  `multiomics-analyze` built from the same commit, apart from documented
  build-identity fields.
- **G-M2**: lane-1 run time and peak RSS against the v0.10.0 release
  artifact, three alternating pairs, as a sanity check on a shared host (load
  22–42 from other work during every run); not a timing claim. Every run
  exited 0 with a clean permit state.

Thread check: outside `analyze`, the executable starts no threads at
`--version`, `--components`, `atac-peak-mex --help` and `count --help`;
`analyze version` starts the OpenBLAS pool (31 threads on 32 cores), as in
0.10.0.

## Validation on the feature branch

Development gates (details and numbers in
`docs/handoffs/HANDOFF_SINGLE_RUN_20260929.md`; drivers in `validation/single_run/`).

- **G-M1** after the permit and summary changes: the five fixtures pass with only
  the approved expected-missing entries for `chromap_summary.csv`. On the
  Chromap Suite 1.2.0 build the five fixtures pass, with one accepted entry:
  CAT-ATAC's verifier records one more ATAC permit (400 → 401), the permit
  Chromap's serial low-memory merge now holds.
- **G-S0 render identity**: `count --dry-run` renders each fixture's processing
  command line and STAR library table as its current runner does.
- **G-S1 processing identity**: `processing/` equals the separate run on all
  five fixtures under the existing policy lists.
- **G-S2 packaging identity**: the native `.h5mu` equals the Python packager's
  on every fixture that packages (0 differences apart from the encoder
  attributes and the builder name) and is byte-identical run to run.
- **G-S3 analysis identity**: count's analysis equals the same `analyze`
  commands run by hand, on the native and on the Python `.h5mu`. The
  per-group thread counts that peak calling records are run records, like the
  step durations, and are not compared.
- **G-S4 run record and resume**: stop-and-resume and SIGTERM-and-resume give
  the outputs of an uninterrupted run; processing is not touched by resume;
  the four refusals work.
- **G-S5 no Python**: in the runtime container with the Python interpreter
  removed, every fixture has the same outcome and outputs as with Python.
  STAR Suite still runs `/bin/sh` with `ls`, `mkdir` and `rm` during
  processing.
