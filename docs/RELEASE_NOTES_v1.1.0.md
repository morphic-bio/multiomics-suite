# Multiomics Suite 1.1.0 candidate notes

Unreleased. These notes describe the selected candidate scope. The canonical
candidate build, remaining full-read units and final reproducibility review
are still required. Development results are linked from the
[current findings record](handoffs/FINDINGS_AND_REMAINING_20261016.md).

## Analysis paths

- Native Seurat/Signac and scanpy/SnapATAC2 compatibility choices are available
  through `analyze` and the experiment file's analysis settings. The private
  recipe templates run either path, or both from one processing run, including
  guide and protein variants. Package versions and each option's meaning are
  documented in [analysis Methods](../analysis/METHODS.md).
- DoubletFinder compatibility preserves explicit initial cell and gene order:
  `--doublet-cell-order input|barcodes|FILE` and
  `--doublet-gene-order input|FILE`. These orders determine parent draws and
  ties. Filtering retains relative order; output rows retain object order.
- RNA compatibility preserves Seurat's variable-gene ranking and scaling
  arithmetic. The Python path keeps unscaled RNA PCA by default; scaling
  remains an explicit option. These compatibility choices do not change the
  suite's own peak-calling or LSI defaults.
- The R-compatible regulatory path uses the seeded serial Signac link test.
  Python compatibility includes its doublet, marker-region, differential and
  motif-enrichment steps. Empty marker-region results are recorded explicitly.

## Report and coverage tracks

- `count` ends with a `report` stage (`[analysis] report,yes|no`, default `yes`):
  interactive pages drawn from the tables, records and objects of the finished
  stages, linked as `outs/report`. The dataset page holds read and cell QC, the
  embeddings of every modality with one colour selector, markers, protein and tag
  counts, regulatory results, coverage tracks, and perturbation QC and results;
  each tested perturbation target has a page of its own. The pages open offline,
  are drawn with one pinned copy of plotly.js 3.7.0 (MIT) written next to them,
  and save every figure as PNG. `analyze report` builds the same pages from an
  existing analysis directory.
- The run stage writes bigWig coverage tracks (`run/tracks/`), one per cluster
  of at least 20 cells and one for all cells, and lists them in
  `tables/coverage_tracks.tsv`; `[analysis] run.coverage-min-cells,N` sets the
  smallest cluster that gets a track (0: every cluster) and
  `[analysis] run.coverage-tracks,no` leaves the tracks out. The bigWig writer is the
  suite's own, written from the published description of the format.
- No other output of a stage changes. Options, defaults and what the report
  recomputes for display are in
  [analysis Methods](../analysis/METHODS.md#the-report).

## Packaging

- The `protein` packager keeps sample-hashtag rows (feature type Multiplexing Capture) that
  the count output holds without a library row, as a `hash` modality with no
  feature reference, as DOGMA-plex captures already do. The HIV DOGMA capture packaged
  without its six hashtags before. The other modalities and the analysis results are
  unchanged; a capture without such rows packages to the same file as before.

## Association and numerical routines

`analyze association --atac-positive-controls promoter` adds a separate
accessibility positive-control family. The default remains `none`. Every
target/peak overlap with a gene-record TSS window from 2,000 bases upstream
through 500 bases downstream qualifies, with strand-aware inclusive endpoints
and chromosome clipping. Fixed budgets follow the RNA positive family;
failed-QC pairs and missing overlap remain separately reported. See the
[precise window and family definitions](../analysis/METHODS.md#accessibility-promoter-positive-controls).

`--association-compat sceptre` runs the association test at SCEPTRE's documented
defaults without its first-stage return: one set of resamples per target, its
skew-normal acceptance, no confirmation draws and no early exits. In an object
pooled from several captures, the capture is the batch term of its default
formula. The default remains `none`. See the
[settings and their sources](../analysis/METHODS.md#differential-tests-phase-4).

Eigen, irlba and the temporary generic analysis implementations are removed.
The suite's routines use BLAS/LAPACK; SIMD remains enabled. Ordered output
blocks and scoped one-worker exact PCA preserve arithmetic across worker
budgets and restore the caller's budget afterward. XGBoost and header-only
Boost remain. Licences and retained notices are in the
[dependency inventory](handoffs/DEPENDENCY_INVENTORY_20261014.md) and
[licence record](../analysis/THIRD_PARTY_LICENSES.md).

The backend change has accepted numerical differences from the former Eigen
build. They are documented in the
[numerical review](handoffs/CANDIDATE_NUMERICAL_REVIEW_20261015.md).
Compatibility partition agreement is not a claim that every stored value is
byte-identical to an external package.

## Selected components

| Component | Selected source |
|---|---|
| STAR Suite | Published v1.13.5, `ca9d331b` |
| Chromap Suite | Development commit `0cdd390a` based on v1.2.1 |
| RapidMACS | Published v1.3.1, `2ff92b6c`, embedded in Chromap Suite |
| RapidGLM | Published main branch after v1.7.0, `437a25b4` (no release tag) |
| XGBoost | Retained CPU implementation v1.7.6, `36eb41c9` |

For a local build, supply the pinned Chromap checkout in the
`chromap_suite` field of the JSON file passed to `--local-sources`.
The builder checks its commit, tree and RapidMACS gitlink.

STAR Suite v1.13.3 corrected one-substitution UMI matching in the feature
counter. Version 1.13.4 corrected barcode rescue at nonzero offsets. Version
1.13.5 corrects packed barcode handling and feature count output. For
affected guide, antibody and sample-tag libraries, regenerate feature
matrices from reads and rerun downstream calls before comparing results.
The measurements below apply to the earlier versions named in each case.

STAR Suite v1.12.1 keys each OrdMag bootstrap generator by seed and resample
index. Worker counts control scheduling; averaging follows resample order.
Its comprehensive-QC worker-length fix is included. The stream change can
change boundary cell calls once relative to v1.12.0; ranking and its tie rules
remain unchanged. The manifest and existing STAR assertions move together in
`81b46e1`, subject to the remaining integration gates.
[Patch checks and one-time call changes](handoffs/STAR_1_12_1_BOOTSTRAP_PROGRESS_20261016.md).

STAR Suite v1.13.1 changes the shared GEX multimapper rescue: the lookup of the
transcript whose own exon covers an alignment is corrected. Gene counts change
in assays that use `--soloCrMultimapRescue yes`, and all four suite count
profiles (multiome, catatac, protein, dogmaplex) set it. Measured from reads at
full depth on six public captures (3k PBMC, HIV YW8 and the four CAT-ATAC
captures), against a build pinned to v1.12.2: 0.26–0.28% of RNA matrix entries
change, net UMIs move by −0.12% to +0.18%, and called cells move by 0 to 27.
ATAC fragments and protein, guide and state counts are unchanged on shared
cells. Results produced with earlier STAR Suite pins are not claimed to be
unchanged under this pin. The release also adds experimental PIPseq and
split-pool modes, which no profile uses. Validation on the release candidate is
pending.

## Thread scheduling

All four count profiles use one shared pool of `--threads` permits for RNA,
feature and ATAC mapping, granted in arrival order
(`--dynamicThreadInterface 1 --dynamicThreadConstMapPermits {threads}
--dynamicThreadFifoWaiters 1`). These settings change scheduling, not the
counting method. Use `[processing-options]` to change them.

## Scope and remaining gates

The candidate contains the two paths and validated features. The full
analyst-table audit (M3), dose trends (M4), native offline report (M5) and
prescribed real-data pooling gate (M6) remain deferred. Own mode retains
per-RNA-cluster peaks and 50 LSI components; its measured seed sensitivity
remains documented in the [W4 review](handoffs/W4_SEED_AND_CELL_REVIEW_20261016.md).

The full-read findings review, independent worker-table acceptance and
canonical candidate checks remain open. Final timing requires a separate
machine, command and cost plan and the author's launch decision. No timing
claim or Multiomics release is established by these draft notes.
