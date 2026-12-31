# Analysis layer release notes

### Multiomics 1.2.2

`--fragments` with a text file and `--cells` accept barcodes that differ from the cell names by a `-1`
suffix, as the binary fragment file always did. See the [release notes](../docs/RELEASE_NOTES_v1.2.2.md).

### Multiomics 1.2.1

The RapidGLM pin moves from 1.9.3 to 1.9.4. The options and the results of the
CPU build do not change. See the [release notes](../docs/RELEASE_NOTES_v1.2.1.md).

### Multiomics 1.2.0 development

The component pins are RapidGLM 1.9.3, with counted adaptive calibration,
and STAR Suite 1.15.0, with fitted guide matrices, corroborated votes,
faster UMI correction of large feature libraries and a new estimate of the
number of cells. Bulk transcript quantification is not built in.
Adaptive calibration is opt-in. See [methods](METHODS.md#high-moi-association-options).

For read-based guide libraries, these optional rows in
`[processing-options]` enable the per-library fit and the separate
integer tie policy. Either can be used alone.

```csv
--crAssignSoftGuideMatrix,1
--crAssignGuideFitSeed,1
--crAssignGuideFitIterations,50
--crAssignUmiDedup,corroborated
```

Check each `filtered/soft/soft_summary.tsv` for the fit status. The
fit needs 2,000 called cells. Its fractional exposure is a separate
output. Adaptive CRT continues to use binary guide calls.


`count` accepts an optional minimum-UMI guide caller and independent RNA,
targeted site and nearby peak tests. The association stage can read genes
by ID, use `log1p` covariates and count unique fragments around target
positions. High-multiplicity reports describe complement controls, show
the family results and flag held-out discoveries. The default guide caller
remains ambient FDR. See the [Zhao example](../docs/examples/zhao/experiment.csv).


RapidGLM supplies optional non-targeting tail calibration and a CUDA
build for high-MOI CRTs, including adaptive empirical confirmation.
The association stage accepts explicit numeric and factor covariates for
SCEPTRE and can pass through empirical resampling settings. CPU execution
with calibration off remains the default. See [the method and options](METHODS.md).

### Optional Normalisr RNA association method in development

`association --method normalisr` and `differential --method normalisr` add
high-MOI RNA tests with Normalisr 1.0.0 normalization and the native RapidOLS
solver. The internal C++ interface supports shared fits on sparse predictors
with dense covariates and a separate coefficient-only LSQR routine. SCEPTRE
remains the association default. See [the method and
validation notes](NORMALISR.md) for model choices and coefficient units.

### Component update for development

The analysis and count stages share Chromap’s RapidMACS v1.3.1 archive.
FRAG calls explicitly use the MACS3 3.0.3 summit rule with a minimum length of
200 and a maximum gap of 30. Shifted-tag calls with `--peak-call-summits yes`
select the corresponding subpeak rule (`macs2_subpeaks` in the library). From
v1.3.0 the library computes that rule's smoothed slope exactly. For the
reference's cells and clusters, the per-cluster calls of the SnapATAC2 settings
(`--peak-compat snapatac2`) are now SnapATAC2's own, row for row, on the five
PBMC reference runs (542,939 to 560,025 calls each) and on CAT-ATAC (535,965
calls); with v1.2.6, 59 calls of PBMC seed 1 were not. Runs with shifted-tag sub-peak summits therefore differ
from earlier builds in a few summits per cluster, and in what follows from the
merged peaks. Runs without them are unchanged: on 20M-read PBMC and DMSO1
inputs, every table and array of the runs with the suite's defaults and with
the Seurat and Signac settings equals that of the build with v1.2.6.

RapidGLM is pinned at an untagged revision of its main branch after v1.7.0
(`437a25b`); run records give its tag as `untagged`. This layer states every
SCEPTRE option whose library default changed there, so its association settings
are unchanged. P-values below 1e-6 can differ from v1.7.0's beyond the seventh
significant digit (4 to 7 pairs per discovery table on the full-depth DMSO1
unit; RapidGLM's notes list a change to extreme fitted skew-normal p-values);
every other column is equal. A release build needs a RapidGLM release that
contains this revision.
See the [component table](../docs/RELEASE_NOTES_v1.1.0.md#selected-components)
for the STAR feature-counting changes.

### Seurat objects as input

A Seurat object saved with `saveRDS()` is read directly, without R.

- `run --input-rds X.rds` analyses the raw counts of its assays (`RNA`, `ATAC` and `ADT` become the
  modalities `rna`, `atac` and `protein`; `--rds-assays` and `--rds-modality-names` choose and
  rename). The object's cell metadata is carried as with `--input-h5mu`.
- `convert --input X.rds --out Y.h5mu` writes the object as MuData (counts, normalised values,
  metadata, embeddings); `--out Y.h5ad --modality M` writes one assay as AnnData.
- `inspect X.rds` prints what would be read; `inspect X.rds --tree` lists every value of any
  `.rds` file.

Version 5 and version 3 assays, ChromatinAssay objects and split layers are read; files written
with gzip, bzip2, xz or uncompressed. On-disk matrices (BPCells) are refused by name. Normalised
values that a version 5 assay holds for only some of its cells are left out with a note; counts
of that kind are refused. The reader
was written from the MIT-licensed `rdata` package, R's documentation and files written by R, not
from R's source. See METHODS.md, Seurat objects, and `src/rds.PROVENANCE.md`.

### The report

`report` (in a count experiment the last stage, `[analysis] report,yes|no`, default yes) draws
interactive pages from what the stages wrote: tables, records and the analysis objects. Nothing
is computed again from reads. Two reports of the same outputs are the same bytes, and two runs
with equal results give the same pages: a page holds no clock, duration, file size or checksum.

- `index.html`: summary tables, read and cell QC with the thresholds the run applied, the UMAPs
  of every modality with one selector that recolours all of them (clusters, QC metrics, marker
  genes and proteins, motif deviations, guide targets, tags, captures), markers, protein and
  tag counts, regulatory results, coverage tracks around each cluster's top marker peak,
  perturbation QC, association results and the perturbation stage's differential tests.
- `targets/<target>.html`: one page per tested perturbation target, opened from the target
  table: guide support, the target's own expression, its tests with the responding features
  (the association stage's and the perturbation stage's own, whichever ran), cluster
  composition and the Mixscape score.
- `figures/<id>.json` (each figure of the dataset page as a Plotly figure), `metrics.json`,
  `inventory.tsv` (every source file of a figure with its size and SHA-256; the page lists the
  files by name) and `run_record.json`.

The pages open offline. They are drawn by one pinned copy of plotly.js 3.7.0 (MIT), compiled
into the executable and written under `assets/`; every figure has a button that saves it as
PNG. See METHODS.md, The report.

### Coverage tracks

`run` writes bigWig coverage tracks under `tracks/` when it reads fragments
(`--coverage-tracks yes|no`, default yes): one per group of cells and one for all cells. The
groups are this run's joint clusters, else its ATAC clusters, else its RNA clusters
(`--coverage-groups`). A group with fewer than `--coverage-min-cells` cells (default 20) gets
no track; its cells are in the all-cells track, and the run record names such groups. A bin
(`--coverage-bin`, default 10 bases) holds its number of Tn5
insertions, both ends of every fragment, each fragment once; `--coverage-normalize cpm`
(default) divides by the track's insertions outside the mitochondrial chromosome, in millions.
`tables/coverage_tracks.tsv` lists the tracks with cells, fragments, scale, size and SHA-256.
The fragment store is now kept until the tracks are written. No other output of the stage
changes. The writer follows the published description of the format; no code of another
implementation is included. See METHODS.md, Coverage tracks.

### Legacy SCEPTRE setting

`association --association-compat sceptre` (and `differential --method sceptre`; in a count
experiment `[analysis] perturbation.association-compat,sceptre`) runs the association test at
SCEPTRE's documented defaults, except that its first-stage return is off. It sets the SCEPTRE
null, one set of resamples per target (RapidGLM `reuse_draws`, at low and high MOI), the
skew-normal acceptance `ks`, no confirmation draws, no screen or early stop, and SCEPTRE's
default count covariates, with the obs column `capture` as the batch factor when it has several
values. Each can be overridden by its single option. CRT with non-targeting
controls cannot share draws and is refused. The default, `none`, is unchanged. See METHODS.md,
Differential tests.

### Count tables keep the type of their values

A packager that copies count tables can now write them back in their own type.
With `H5ReadOptions::keep_stored_types`, each sparse matrix (csr or csc) is read
with the type of its values in the file, and the writer writes it in that type:
int64 Velocyto layers stay int64 and a float64 layer stays float64. A packager
can also set the type of a matrix it builds (`CsrMatrix::stored`). Row and
column selection, transposition and stacking keep the type.

Values are still held in single precision, so a type is kept only when single
precision holds every value exactly: whole numbers up to 2^24 for the integer
types. With the option on, a value it cannot hold is an error; the writer
refuses a value that does not belong to the matrix's type. Dense matrices are
float32 as before.

The option is off by default. The analysis reads every matrix as float32 and
writes float32, as before.

The option also keeps the type of float32 and int32 obs and var columns, which
were read as float64 and int64. A column of a type that `Column` cannot hold
(another integer width, or a nullable column) is an error with the option on.

### Categorical codes as pandas writes them; optional encoder attributes

Categorical codes are written in the width pandas gives them: int8 below 127
categories, int16 below 32767 and int32 above. Columns with 127 to 32766
categories were written as int32 and are now int16, as in files that anndata
writes; values and categories are unchanged.

An empty `H5WriteOptions::encoder` writes no `encoder` and `encoder-version`
attributes, as anndata does. The default still writes them.

### Protein inputs without empty droplets

`--protein-compat dsb` now sets `--dsb-input-background yes`. With the preset's
`--dsb-empty-droplets not-kept`, an input with no raw non-cell barcodes supplies
background from its non-kept input barcodes, using finite log10 protein totals
in `[1.5,3]`, as the reference chain does. Selection uses final kept-cell
membership and original protein-matrix order. Explicit `no` restores the earlier
CLR fallback. Inputs with raw non-cell barcodes and the suite's default mode
retain their earlier behavior.

`--protein-features FILE` accepts an ordered list of exact protein names or
stable IDs. It selects the same rows for cells and background before computing
totals, and rejects missing, ambiguous or repeated features. Omitting it retains
selection by feature type, including antibody-labelled hashtags.
For packaged captures, selection precedes the check that packaged and raw counts
agree. Two capture replays check identical selected-panel DSB values through the
pooled and direct-input paths.

A constructed deposited-style fixture has 80 retained cells, 40 selected proteins
and 148 background barcodes identical to the reference chain. DSB values differ
by at most 1.89e-6 after the output's single-precision rounding. The fixture also
checks explicit overrides, feature-list errors, embedded counts and unchanged
results when raw empty droplets exist. DSB arithmetic and protein PCA are unchanged.

### Per-capture QC and doublets in the R compatibility chain

Pooled inputs with an `obs['capture']` column now select that column in the R
compatibility presets. The two existing options gain an `auto-capture` value:

| Option | Suite default | R compatibility value |
|---|---|---|
| `--qc-sample-key` | `auto` | `auto-capture`, set by `--qc-compat signac` |
| `--doublet-sample-key` | `auto` | `auto-capture`, set by `--doublet-compat doubletfinder` |

`auto-capture` uses `obs['capture']` when it contains multiple captures, otherwise
the previous `auto` selection. Explicit values override either preset independently.
The existing per-capture DoubletFinder grouping and deterministic seeds are reused;
scores and calls return to original cell order. Mitochondrial limits use each
capture's pre-QC median plus three scaled MADs; other thresholds stay global.
The mitochondrial grouping is a reference-chain convention, not a Signac default.
Single-capture calculations, the suite's own defaults and mitochondrial gene
identification are unchanged. The regression test compares a two-capture fixture
and its downsample with R-written calls, retained cells and limits, and checks
explicit overrides, single-capture fallback and missing labels.

### RapidGLM 1.4 candidate with strict tail checking

The analysis pin moves to public `v1.4.0-dev.2`, the upstream 1.4 prerelease,
with exact commit and tree in the manifest. Build and run records derive the
tag from that manifest. Association explicitly selects `--fit-check strict`
and records automatic confirmation of fitted tails beyond the final sampling
budget (199,999 total draws for the default 19,999 final budget).
Positive controls retain fixed budgets without approximation. These strict
settings were already the defaults in the previous pin; no QC, family,
significance threshold, control group or seed changes. The independent R
SCEPTRE comparator remains available for validation. Existing 1.3.0 evidence
is not relabelled. See the [contract](../docs/contracts/RAPIDGLM_CONTRACT_20260927.md)
and the upgrade review for qualification and source-selection status.

### Accessibility promoter positive controls

`association --atac-positive-controls promoter` requests a separate ATAC
positive-control family; the default remains `none`. GTF gene-record TSS
windows extend 2,000 bases upstream through 500 bases downstream, including
both endpoints, with strand-aware coordinates and chromosome clipping.
Every overlapping target/peak pair is requested in that family. Passing pairs
use fixed budgets as for the RNA positive family; requested promoter pairs
leave the ATAC discovery family. Failed-QC pairs and missing annotation/overlap
remain explicit; negative-control groups and requests are unchanged. Count/screen forwards
`[analysis] association.atac-positive-controls,promoter` with annotation from
the reference manifest. [Methods](METHODS.md#accessibility-promoter-positive-controls)
defines coordinates, family membership and recovery reporting.

### Exact RNA PCA across worker budgets

Exact RNA PCA uses the accepted one-worker BLAS/LAPACK arithmetic for its Gram
matrix, eigensolver and refinement, with the caller's setting restored after
each call. This covers scaled and unscaled inputs; no scaling default, input
order or random draw changes. SIMD and other pipeline stages retain their
existing parallel execution. The previous one/four-worker Python controls had
2–7 changed stored embedding entries, at most3.73e-9, with unchanged cells,
clusters and plain output tables. Clean-export and full scientific gates remain
required for this correction.

### SnapATAC2 enrichment with no marker regions

`regulatory --enrichment-compat snapatac2` now accepts a valid region-table
header with zero rows. SnapATAC2 2.8.0 returns an empty dictionary for
`regions = {}`; the command records zero regions/groups and `no_regions`,
writes no group enrichment tables, and completes. Missing files, malformed
headers and invalid region rows still fail. Non-empty calculations and marker
thresholds are unchanged.

### RNA compatibility: preserve Seurat's variable-gene ranking

`--rna-compat seurat5` now sets `--rna-loess-arithmetic seurat5`, using the
Seurat-order fit already validated for DoubletFinder. The independent option
accepts `native|seurat5`; `native` retains the earlier fit arithmetic. The new
Seurat arithmetic needs interpolated VST. It preserves initial input gene order
for exact score ties and the ranked gene-to-draw assignment used by PCA.

The PBMC diagnostic traced two changed joint labels to 289 reordered HVGs after
sub-picounit score differences. The same 2,000 genes and random draws were used,
but their assignment to the PCA start vector changed. Seurat-order arithmetic
reproduced R's complete ordered list on both numerical implementations; its
start-vector diagnostic gave joint ARI 1 against R. Full pipeline and final-tip
gates are required before acceptance. See the two-cell attribution handoff.

### Unreleased numerical backend integration

The Eigen-free analysis implementation uses the existing OpenBLAS/LAPACK backend
for dense products, reductions, matrix-vector operators and iterative basis
updates. It resolves CBLAS headers from the pinned numerical installation and
records the selected backend kernel and worker limit. Worker scopes respect
explicit environment limits and restore the caller's setting. Initial ordering,
tie priority, analysis settings and random draws are unchanged. This private
candidate still requires the recorded scientific replay and release gates.

### DoubletFinder compatibility: explicit initial order and sparse scaling

`run --doublet-cell-order input|barcodes|FILE` now applies to DoubletFinder,
and `--doublet-gene-order input|FILE` preserves the original gene order before
variable-feature ranking. Order files list every initial input identifier once.
Filtering preserves their relative order. Scoring-order tables and SHA-256
hashes make the parent-draw and tie-breaking order reviewable; output rows retain
the loaded object order. PCA continues to use the original ranked variable genes.

`--doublet-scale-arithmetic dense|seurat` exposes the arithmetic of scaling.
The compatibility value selects Seurat 5.3.0's nonzero sums and analytic zero
contribution; the released caller's dense arithmetic and own defaults remain.
This corrects a scaling arithmetic difference.
`--doublet-loess-arithmetic native|seurat5` adds the corresponding fit-operation
choice: initial gene order, distance partitioning, column equilibration,
classical QR/small SVD and Hermite interpolation. The compatibility value
selects `seurat5`; own/caller defaults and other fits stay unchanged. The narrow
permissive numerical objects add a build-time Fortran compiler requirement and
no additional Fortran runtime dependency. Existing OpenBLAS transitive
runtime libraries remain. They join the required temporary-library
inventory/removal before the release candidate. Call-only checks match all 15
DoubletFinder call sets, adjusted counts, feature ranks and final neighbor
fractions for PBMC, HIV and CAT-ATAC seeds 1–5 (Seurat 5.3.0, DoubletFinder
2.0.6, R 4.5.0; one thread, Haswell). Downstream agreement tables remain due;
PCA coordinates themselves are not claimed binary identical.

The compatible small SVD now retains R 4.5.0's observed rounded
negligible-element test and fixed relative stop, established with black-box
boundary and random-matrix checks. The previous numerical primitive performs
extra terminal rotations, changing the last bits of fitted values and tied
feature ranks. Output comparison criteria remain unchanged.


The analysis layer (`libmsanalysis`, `multiomics-analyze`) is developed on
`feat/analysis-layer` and is not linked into Multiomics Suite 0.9.0. These notes are
carried into the first Multiomics release that links it.

## Unreleased

- The full `regulatory --motif-compat chromvar` workflow now removes peaks with
  zero total counts in the selected layer before motif scanning and background
  sampling, following the reference wrapper. The run record lists excluded peaks.
  Supplied matches are subsetted in the same order; supplied backgrounds index
  that retained order. Link analysis and the saved ATAC assay retain the original
  peak set. Native mode and scan-only behavior are unchanged.

### STAR Suite v1.13.1

- The STAR Suite pin moves from `v1.12.1` (`8dddd3be`) to `v1.13.1` (`f019ecc5`). The release
  changes the shared GEX multimapper rescue, so gene counts change in assays that use
  `--soloCrMultimapRescue yes`; all four suite count profiles set it.
- Measured from reads at full depth on six public captures (3k PBMC, HIV YW8 and the four
  CAT-ATAC captures), against a build pinned to v1.12.2, whose release changes only spatial
  barcode decoding speed: 0.26–0.28% of RNA matrix entries change, net UMIs move by −0.12% to
  +0.18%, and called cells move by 0 to 27. ATAC fragments and protein, guide and state counts
  are unchanged on shared cells.
- Downstream RNA, joint, marker and perturbation results from earlier pins are not claimed to
  be unchanged. On the pooled CAT-ATAC captures, cluster agreement between the two count sets
  at one seed lies within the agreement between seeds on either count set. Validation on the
  release candidate is pending.

### RapidGLM 1.7.0

- The analysis pin moves from `v1.6.1` (`c9a061e`) to `v1.7.0` (`bcc4f3a`). The release
  extends `reuse_draws` to low-MOI permutation resampling. The option is off by default and
  this layer does not enable it, so the association settings are unchanged. Replays of the
  PBMC default stages, four compatibility cases, the four DMSO1 association pairs and the 35
  analysis test suites give numerically identical tables and arrays to the build at v1.6.1;
  only recorded versions, clocks, paths and hashes of inputs that record them differ.
- RapidGLM's attribution ledger and licence text are identical in v1.6.1 and v1.7.0.

### RapidGLM 1.6.1

- The analysis pin moves from `v1.6.0` (`9c22070`) to `v1.6.1` (`c9a061e`). The upstream
  changelog states that the numerical code and results are those of 1.6.0; the release adds
  cis-QTL mapping to the C interface and bindings and a benchmark of the CRT null-draw steps,
  none of which this layer compiles or enables. The only header this layer includes that
  differs is the version string. Replays of the PBMC default stages, four compatibility cases
  and the DMSO1 association pairs give numerically identical tables and arrays to the v1.6.0
  build; only recorded versions, clocks, paths and input hashes differ. Validation on the
  release candidate is pending.
- RapidGLM's attribution ledger and licence text are identical in v1.6.0 and v1.6.1.

### RapidGLM 1.6.0

- The analysis pin moves from the 1.4 prerelease `v1.4.0-dev.2` (`7518356`) to the release
  `v1.6.0` (`9c22070`). The association policy is unchanged: strict fitted-tail checks,
  automatic confirmation at 199,999 draws for the default budgets, independent per-test
  draws, the same screen, sequential screen and early stop.
- RapidGLM's own `log`, `log1p`, `exp`, `digamma` and `trigamma` kernels and its `slow`
  division policy can change fitted values in their last bits against 1.4.0-dev.2: GLM-based
  tables (association, `da-lr`, `regression`, `pseudobulk-nb`, LR accessibility markers and
  effects) can differ there. The record of `differential` states the resolved `division`.
- `--null-start refine|cold` (default `refine`, RapidGLM's) selects how NT-control pair nulls
  start under `--null-model sceptre`; the suite's default `direct` null is outside it. The
  record states `null_start`, `null_start_used` and `batch_scoring_used`.
- RapidGLM's attribution ledger (`licenses/RapidGLM-DEPENDENCIES.md`) is that of v1.6.0, which
  adds its Boost.Math-derived polygamma kernels (BSL-1.0).

### Chromap Suite v1.2.1 and RapidMACS v1.0.2

- The Chromap Suite pin moves from v1.2.0 (`843f3dd`) to v1.2.1 (`1ea8d30`), and with it the
  peak caller from RapidMACS `34df448` (v1.0.1 and one documentation commit) to v1.0.2
  (`1021e0e`), which this layer links through Chromap Suite's `third_party/rapidmacs` as
  before. Chromap Suite v1.2.1 differs from v1.2.0 in that submodule, its version and its
  documents; its release checks found Chromap's own peak calls byte-identical to v1.2.0's.
- RapidMACS v1.0.2 fixes three differences from MACS3 3.0.3. Two reach this layer only through
  `--peak-compat signac` (the single-end tag path with one tag per position):
  - The tag total that scales the genome-wide background now leaves out the tag of a
    chromosome strand that holds a single tag, as MACS3 does (8 to 21 tags per group in the
    check that follows). With the cells, groups and thresholds of a Signac 1.15.0 run,
    every per-group narrowPeak and summits file is now byte-identical to MACS3 3.0.3's (PBMC, 12
    groups, 224,791 rows; HIV, 11 groups, 197,786 rows); with the previous pin 995 and 935
    narrowPeak rows differed in the last printed digit of the fold enrichment, -log10 P or
    -log10 q. No interval, summit position, name or integer score changes, so the merged
    intervals and the peak matrix do not change; scores in `peaks/merged_peaks.bed` and
    `tables/peaks.tsv` can change in the last printed digit. The recorded
    `n_tags_after_duplicate_rule` is now MACS3's "tags after filtering in treatment".
  - The fifth column of the summits file is -log10 P under a P threshold, where it was -log10 q.
  - The third fix (RapidMACS's count cap now also applies to the fragment ends that place
    summits) does not reach this layer, which sets the count itself and does not use the cap.
- The default (whole-fragment pile-up, no cap) and `--peak-compat snapatac2` (all duplicates
  kept) are outside all three fixes.

### New values: `run --doublet-compat snapatac2` and `--atac-marker-compat snapatac2`, `regulatory --enrichment-compat snapatac2`, `differential --method snapatac2-lr`: the SnapATAC2 steps after the ATAC chain, reached from the commands

- A run without the new options is not changed, nor are the existing values: replays of the
  archived PBMC 3k run stage (seed 1, one thread) with this build and with the build before it give
  39 of 39 tables and peak files byte for byte and 1,635 equal datasets of the output object
  without a compatibility value, 17 of 17 files and 1,850 datasets with every Seurat-side value at
  the packages' defaults, 37 of 37 files and 1,660 datasets with the three scanpy values, and the
  Python path with the reference chain's doublet calls supplied gives 59 of 59 files and 1,030
  datasets (the datasets that differ are the build's revision and paths of the run). In a fresh
  build directory of an archive of the commit every ctest suite passes (34 of 34).
- `run --doublet-compat snapatac2`: SnapATAC2 2.8.0's `pp.scrublet` and `pp.filter_doublets` at
  their defaults, through the caller `--doublets snapatac2` and its options (`--doublet-modality
  atac --doublet-stage post-qc --doublet-sim-ratio 2 --doublet-n-comps 15 --doublet-neighbors auto
  --doublet-rate 0.1 --doublet-threshold bayesian-mixture --doublet-probability 0.5
  --doublet-cell-order input --doublet-batch-mode pooled --doublet-action remove`). New: the
  caller, the threshold value `bayesian-mixture` (scikit-learn 1.9.1's `BayesianGaussianMixture` on
  the simulated scores; a number instead is `filter_doublets`' `score_threshold`),
  `--doublet-probability` and `--doublet-cell-order input|barcodes`. The step reads the tiles that
  `select_features` chose (`--atac-features snapatac2`, set by `--atac-compat snapatac2`) on the
  cells that passed the filters of both modalities; everything after it runs on the cells it keeps.
  The pairs of the simulated doublets are drawn by position with the run's seed, so the order of
  the cells matters: the value takes the order of the input (the RNA count matrix), which is the
  reference chain's; `barcodes` is the order of an object of `import_fragments`. New tables:
  `tables/doublets_snapatac2.tsv`, `tables/doublets_snapatac2_simulated.tsv`.
- `run --atac-marker-compat snapatac2`: `tl.marker_regions(pvalue = 0.01)` for the joint clusters
  and the ATAC clusters, through `--atac-markers rpkm-zscore` (new value) and the new
  `--atac-marker-pvalue` and `--atac-marker-groups`; tables
  `tables/marker_regions_by_GROUPING.tsv`. It is a value of the peak-marker step of its own,
  applied after `--marker-compat`, so one run holds scanpy's rules for the RNA and gene-matrix
  tables and SnapATAC2's for the regions.
- `run --gene-activity-min-cells N`, `--gene-activity-norm suite|scanpy`,
  `--gene-activity-target-sum N|median` (new single options; no value sets them): the gene matrix
  as scanpy's `filter_genes`, `normalize_total` and `log1p` leave it, the preparation the reference
  chain takes from SnapATAC2's tutorial before its marker table (`5`, `scanpy`, `median`).
- `regulatory --enrichment-compat snapatac2`: `tl.motif_enrichment` with SnapATAC2's own scanner,
  every group of regions against the union of the groups' regions, through `--enrichment snapatac2`
  (new), `--motif-pvalue 0.00001` and `--enrichment-probabilities six-decimals` (new: the reference
  chain's MEME conversion of the count matrices). The groups are `--enrichment-regions` or, by
  default, the run stage's marker regions of the joint clusters beside `--input`. A path of its own
  (`src/regulatory_snapatac2.cpp`): it writes tables and a record, no analysis object, and count
  does not forward it.
- `differential --method snapatac2-lr`: `tl.diff_test` at its defaults (`--da-min-log-fc 0.25
  --da-min-pct 0.05 --da-direction both`, new) between the cells of `--treatment` and of
  `--control`; `--features-file` (new) for long feature lists; needs no RapidGLM
  (`src/differential_snapatac2.cpp`).
- Count: `[analysis] atac_markers` accepts `rpkm-zscore`; without it a forwarded
  `run.atac-marker-compat` or the specification's `atac-marker-compat` sets the peak-marker
  step. An explicit `atac_markers` experiment value overrides either route.
- The whole Python path from the input cells, nothing supplied, against the Python reference chain
  (SnapATAC2 2.8.0, scikit-learn 1.9.1, igraph 1.0.0, MACS3 3.0.4, scanpy 1.11.5, leidenalg
  0.12.0), the same seed, one thread; PBMC 3k seeds 1 to 5, CAT-ATAC and HIV seeds 1 and 2, and two
  runs kept for the end (every other PBMC cell with seed 11, HIV with seed 9): **the doublet step
  calls and keeps the reference's cells in 11 of 11 runs** (probabilities to 4e-15 where no
  simulated doublet pairs a cell with itself at a neighbour cut, to 1.4e-3 elsewhere, where 1 to 3
  scores differ by one neighbour); **the ATAC and the joint clusters identical cell by cell in 11
  of 11**; the marker regions of both groupings identical row for row in 11 of the 12 tables (in
  the other one row names a merged peak one base apart, the sub-peak summits of before); the RNA
  marker tables and the gene-matrix marker tables equal to the chain's nine digits in every run
  that has them; the motif-enrichment tables of the five PBMC seeds with every fold change of the
  chain and the P values equal at nine digits but for small ones that differ by at most 6e-16. On
  HIV seed 9 the order of the cells gives the measured figures: 560 calls in the input's order (the
  chain's), 463 in the barcodes' order, 419 in both.
- `diff_test` through `differential` on joint clusters 0 and 1 of PBMC seeds 1 and 2, on the
  chain's peak matrix: the tested features (26,961 and 27,006) and their order SnapATAC2's, the
  fold changes bit for bit, the P values to 3e-14 (median, relative) and 9e-8 at most, the same
  13,409 and 12,305 adjusted P values below 0.01.
- The run stage against itself in this mode (PBMC seed 1): a repeat and the two `OPENBLAS_CORETYPE`
  settings give every table, peak file and dataset of the object again (63 of 63 files, 1,130 of
  1,130 datasets); four threads give the 63 files and 1,122 datasets, the others being the singular
  values of the RNA decomposition in the record (to 6e-14) and the reader's account of its input.
- Not reproduced: which of two rows at the same position is the nearer one (a cell and its own
  simulated doublet), the last digits of the mixture's probabilities and of `diff_test`'s P values
  (both are fixed by sums SnapATAC2's libraries take from the BLAS), the merged peaks one base
  apart of the previous section and the marker rows that name them, a doublet step per capture.
- Tests: `snapatac2_later_steps` (ctest: the two run-stage values on a made-up fragment file with
  ten real doublets, the enrichment on a MEME file and on count matrices, the two-group test,
  against files written by SnapATAC2 2.8.0 and scanpy 1.11.5), the unit cases of the run stage's
  and the regulatory command's validation, the count driver's test and coverage rows.

### New values: `run --qc-compat snapatac2`, `--atac-compat snapatac2`, `--peak-compat snapatac2`, `--joint-compat snapatac2`: the ATAC chain as SnapATAC2 runs it, reached from the run stage

- A run without the new options is not changed, nor are the Seurat-side and the scanpy values:
  replays of the archived PBMC 3k run stage (seed 1, one thread) with this build and with the
  build before it give 39 of 39 tables and peak files byte for byte and 1,635 equal datasets of
  the output object without a compatibility value, 17 of 17 files and 1,850 datasets with every
  Seurat-side value at the packages' defaults, and 37 of 37 files and 1,660 datasets with the
  three scanpy values (the 5 datasets that differ are the build's revision and paths of the run).
  In a fresh build every ctest suite passes (32 of 32).
- The four values set the defaults of SnapATAC2 2.8.0's functions through single options
  (METHODS.md, "The values and the single options of `run`", lists them all). `--qc-compat
  snapatac2`: the sequence table (`--atac-sequences primary --atac-sequence-order bytes`),
  `import_fragments`' minimum (`--atac-import-min-fragments 200`), `metrics.tsse` (`--qc-tsse
  snapatac2`), `filter_cells`' thresholds and no nucleosome criterion (`--max-nucleosome-signal
  none`). `--atac-compat snapatac2`: the reduction on the tile matrix before the peaks
  (`--atac-reduction-input tiles`), `select_features` on the cells before the doublet step
  (`--atac-features snapatac2`), `tl.spectral`'s components (`--atac-reduction spectral-arpack`,
  30), and the ATAC modality's own neighbours and Leiden call: `pp.knn`'s 50 neighbours by exact
  search and `tl.leiden` as SnapATAC2 calls igraph (`--atac-knn-k 50 --atac-knn-method snapatac2
  --atac-graph distances --atac-leiden-engine igraph --atac-cluster-weights unit
  --atac-leiden-generator python --atac-leiden-numbering size --atac-leiden-min-cluster-size 5`).
  `--peak-compat snapatac2`: peaks per ATAC cluster (`--peak-groups atac-leiden`) with both
  fragment ends as tags, duplicates kept, sub-peak summits and a fold floor of 1
  (`--peak-tag-ends both --peak-keep-dup all --peak-call-summits yes --peak-min-fold 1`), the
  genome size of the sequence table (`--peak-gsize table`), `merge_peaks` and the peak matrix in
  its row order (`--peak-merge snapatac2 --peak-matrix-order merge`), and `make_gene_matrix`
  (`--gene-activity snapatac2`). `--joint-compat snapatac2`: `multi_spectral` of the RNA matrix
  of the package's tutorial and the selected tiles (`--joint multi-spectral`, `--joint-n-comps`,
  `--joint-rna-n-hvg`, `--joint-rna-target-sum`), with the joint embedding's own neighbours and
  Leiden call (the same options with `--joint-`), written as `joint_leiden`. Each option can be
  overridden.
- The neighbour and Leiden options can now be given for the ATAC modality and for the joint
  embedding of `--joint multi-spectral` separately (`--atac-...`, `--joint-...`); each defaults
  to the run-wide option, so a run that gives none is unchanged. The Python path of the reference
  chain is `--qc-compat snapatac2 --rna-compat scanpy --cluster-compat scanpy --marker-compat
  scanpy --atac-compat snapatac2 --peak-compat snapatac2 --joint-compat snapatac2`: scanpy's
  neighbours and Leiden call for RNA, SnapATAC2's for ATAC and the joint step.
- With `--atac-reduction-input tiles` the order of the steps is SnapATAC2's: the feature
  selection before the doublet step, the ATAC embedding and clusters before the peaks. The
  doublet step is this command's (`--doublets`); SnapATAC2's own is not part of the values.
- New tables hold the values at full precision (`tables/atac_qc_snapatac2.tsv`,
  `tables/atac_spectral.tsv`, `tables/atac_neighbors.tsv`, `tables/atac_tile_features.tsv`,
  `tables/joint_spectral.tsv`, `tables/joint_neighbors.tsv`, `tables/joint_rna_genes.tsv`,
  `peaks/calls/<group>.tsv`, `peaks/merged_peaks_groups.tsv`); the object gains `X_joint`,
  `joint_distances` and the column `atac_imported`. The record names, for each value, the calls
  it stands for with the library version and what is not reproduced.
- Measured through the run stage against the Python reference chain (SnapATAC2 2.8.0, igraph
  1.0.0, MACS3 3.0.4, scanpy 1.11.5), the same seed, one thread, from the chain's cells passing
  QC with its doublet step supplied. PBMC 3k, five seeds: QC metrics identical for 2,809 of 2,809
  cells; the same 500,000 tiles; the spectral embedding to 3.2e-15 to 4.8e-15 with signs aligned;
  the same 50 neighbours for every cell; **the ATAC clusters identical cell by cell in 5 of 5
  seeds** (2,706 to 2,718 cells, 12 clusters); of 542,939 to 560,025 peak calls per seed all but
  48 to 60 are SnapATAC2's rows (interval, summit, score); the merged peaks, SnapATAC2's number
  in every seed (120,937 to 123,862), are SnapATAC2's intervals at its rows for all but 6 to 14;
  the peak matrix identical in the columns of the peaks both sides have; the gene matrix
  identical (36,591 genes); the joint embedding to 1.3e-15 to 7.4e-15, its neighbours the same
  for every cell, and **the joint clusters identical cell by cell in 5 of 5 seeds** (11
  clusters). CAT-ATAC (10,169 and 10,164 cells) and HIV (6,093 and 6,058 cells), two seeds each,
  whose reference runs end after the joint step: QC metrics, selected tiles and both neighbour
  lists identical, the ATAC embedding to 1.4e-13 and the joint one to 1.7e-14, and **the ATAC and
  the joint clusters identical cell by cell in 2 of 2 seeds of each**. From the input cells, with
  the filter of the value: the imported cells (2,943 of 3,011 on PBMC, 12,161 of 12,223 on
  CAT-ATAC, 7,577 of 8,123 on HIV), the library-level TSS values and the cells that pass (2,809,
  11,758, 6,571) are the reference's, and every later stage is as above.
- For comparison, SnapATAC2 against itself in those reference runs: a repeat is byte-identical;
  between two seeds the ARI of its ATAC and joint clusters is 0.916 and 0.969 on PBMC, 0.784 and
  0.716 on CAT-ATAC, 0.811 and 0.683 on HIV.
- Not reproduced: the sign of an embedding's component (SnapATAC2's follows its seed) and its
  last digits; sub-peak summits where the smoothed slope is zero, which the caller linked here
  reports one base later than MACS3 (about one call in ten thousand, and the merged peaks that
  follow from them); the group `tl.macs3` would call on cells SnapATAC2 labels `-1` (none in
  these runs); SnapATAC2's doublet step, `marker_regions`, `diff_test` and motif enrichment,
  which are not part of the values.
- The run stage against itself with these values (PBMC, seed 1): a repeat and the two
  `OPENBLAS_CORETYPE` settings (Sandybridge, Haswell) give every table, peak file and dataset of
  the object again (59 of 59 files, 1,001 of 1,001 datasets); four threads give the 59 files and
  993 datasets, the others being the singular values of the RNA decomposition in the record (to
  6e-14) and the reader's account of its input.
- The RNA side in the same runs is as before (METHODS.md): without `scale` the RNA clusters are
  the chain's in 3 of 5 PBMC seeds, 1 of 2 HIV seeds and neither CAT-ATAC seed (ARI 0.698 to
  0.9986 in the others); with `--rna-pca-scale yes` against the chain's first version the RNA
  clusters are identical in 5 of 5 PBMC seeds.
- Changed text: the message for an unknown value of `--qc-compat`, `--atac-compat`,
  `--peak-compat` and `--joint-compat` names the value `snapatac2`.
- Tests: `snapatac2_run` (ctest: the four values through the run stage on a made-up fragment file
  and made-up RNA counts against files written by SnapATAC2 and scanpy), the option-validation
  unit case, the count driver's test and coverage rows.

### New option values: `run --leiden-engine leidenalg|igraph`, the Leiden calls of scanpy and SnapATAC2 for the same seed; `--cluster-compat scanpy` now sets the clustering

- A run without the new options is not changed, and the Seurat-side values are not: replays of
  the archived PBMC 3k run stage (seed 1, one thread) with this build and with the build before
  it give 39 of 39 tables and peak files byte for byte and 1,635 equal datasets of the output
  object without a compatibility value, and 17 of 17 files and 1,850 datasets with every
  Seurat-side value at the packages' defaults (the 5 datasets that differ are the build's
  revision and paths). The engines that existed return the label tables of the build before
  byte for byte (15 of 15 tables on three graphs, five seeds each). In a fresh build every
  ctest suite passes (30 of 30).
- **Changed meaning of a value.** `--cluster-compat scanpy` set scanpy's `neighbors()` only and
  left the clusters to this command's own Leiden. It now also sets `leiden()` at its function
  defaults (resolution 1, the graph's weights, `n_iterations = -1`, the leidenalg backend,
  `random_state` = `--seed`): `--cluster leiden --resolution 1 --leiden-engine leidenalg
  --leiden-iterations until-stable --cluster-weights graph --cluster-self-loops no
  --cluster-singletons keep`. A run with this value therefore writes other clusters, and other
  cluster numbers, than a build before this change; `--leiden-engine gve` beside the value gives
  the clusters of before. Each option can be overridden as for every value.
- `--leiden-engine leidenalg`: the labels and cluster numbers of scanpy 1.11.5's `sc.tl.leiden()`
  (leidenalg 0.12.0) for the same seed on the same graph. `--leiden-engine igraph`: those of
  igraph 1.0.0's `community_leiden` as `sc.tl.leiden(flavor = "igraph")` and SnapATAC2 2.8.0's
  `snap.tl.leiden()` call it. Both read the graph the run stores: an arc each way per stored
  pair for leidenalg, one undirected edge per stored entry for igraph. The seed is `--seed`
  itself (leidenalg reads 0 as 4357, and so does the engine); one thread; no self-edges
  (`--cluster-self-loops yes` is refused). They apply to every Leiden clustering of the run.
- New single options, read by these two engines only: `--leiden-iterations until-stable|N` (the
  library's `n_iterations`; `2` is the tutorial's), and for `igraph` `--leiden-generator
  numpy|python` (scanpy's generator object, or SnapATAC2's), `--leiden-numbering library|size`
  and `--leiden-min-cluster-size N` (SnapATAC2's `min_cluster_size`; cells of smaller clusters
  get no label and are in no marker group and no peak group). `--cluster-weights unit` is
  `use_weights = False` (scanpy) and `weighted = False` (SnapATAC2). The tutorial's call
  `leiden(flavor = "igraph", n_iterations = 2)` is `--leiden-engine igraph --leiden-iterations 2`.
- Labels: with these engines the run writes the library's cluster numbers (scanpy's labels), and
  the marker groups and peak groups carry them; they are not renumbered by size. The record
  names the call that is reproduced and the library version (`leiden_call`, and `call` in each
  clustering's record), and `--cluster-compat scanpy` no longer lists the clustering as not
  reproduced.
- Measured through the run stage against the Python reference chain, the same seed (leidenalg
  0.12.0 and igraph 1.0.0 through scanpy 1.11.5; the chain's kept cells and genes). PBMC 3k,
  `--rna-pca-scale yes`, five seeds: every label equal to the chain's, cluster numbers included,
  in 5 of 5 (11 to 14 clusters, 2,706 to 2,718 cells), and the marker table on the run's own
  clusters has the chain's rows in its order with identical scores and fold changes in 5 of 5
  (253,704 to 322,896 rows; 3 to 6 P values per seed differ, where scipy returns 0). The
  tutorial's call against scanpy's on the graph the chain exported: every label equal in 5 of 5.
  CAT-ATAC RNA (12,223 cells, the approximate search), `--rna-pca-scale yes`, two seeds: every
  label equal to scanpy's on its own graph, for both calls.
- Without `scale` (the values as they are) the run's graph is not scanpy's (METHODS.md), and for
  the same seed the labels are the chain's in 3 of 5 PBMC seeds; 4 and 288 cells are in another
  cluster in the other two (ARI 0.9986 and 0.869). The tutorial's call: 2 of 5; 4, 412 and 42
  cells in the others. scanpy with two seeds on one of these graphs never returns the same
  partition (50 pairs per call; ARI 0.70 to 0.94 and 0.59 to 0.97; 97 to 633 and 39 to 812
  cells). The first quantity that differs upstream is the embedding (to 3.7e-4 to 1.4e-3); then
  at most one cell has another 14th neighbour, at most one stored pair of the graph differs
  each way, and about 56,000 of 60,000 weights differ by up to 2e-4 to 6e-4 (0.04 and 0.07 for
  the pair of a cell and the neighbour that differs). On CAT-ATAC without
  `scale` 1,934 and 2,717 of 12,223 cells are in another cluster (scanpy's own two seeds:
  5,575). In all 28 runs, with and without `scale`, the run's labels are those scanpy's call
  returns on the run's own graph for the seed.
- Beside these, scanpy against itself without `scale`, from the Python reference chain's own
  runs (not measured here): the same seed under another BLAS kernel setting
  (`OPENBLAS_CORETYPE=Sandybridge`) gives the same RNA partition in 1 of 5 PBMC seeds (ARI 0.856
  to 1; the embedding differs by up to 1.4e-3), and two seeds are at ARI 0.784 (0.711 to
  0.855); on CAT-ATAC the other kernel setting changes 5,200 of 10,169 neighbour lists
  (clusters at ARI 0.614). With `scale` its clusterings are the same in 5 of 5.
- The run stage against itself, the same seed, without `scale` (PBMC, five seeds): under three
  BLAS kernel settings and at one and four threads every table, the embedding, the graph and
  the labels are the same in 20 of 20 comparisons (the value's decomposition takes no seed and
  does not go through BLAS). With `--rna-pca-scale yes` (two seeds): the same under the kernel
  settings; at four threads one embedding value of one seed differs in the last place, the
  labels and tables do not.
- Not reproduced, or not covered: the clusters of a seed where the graph differs (above);
  exactly tied gains with real-valued weights (none occurred); other versions of the two
  libraries; other arguments of `leiden()`. SnapATAC2's clustering is not reached yet: its call
  reads the neighbour matrix of `snap.pp.knn`, which this command does not build; METHODS.md
  (the Leiden section) says what the step that adds it has to hand over. The joint clusters and
  the tile clusters take the same engine on this command's own graphs.
- The count driver forwards the new values and options through `[analysis] run.FLAG,value`
  unchanged; its test and `validation/single_run/count_analysis_options.py` list them
  (syntax-checked, not run here; the driver validates them through the entry point the unit
  case below calls).
- Tests: the unit case `package_default_options_pass_the_run_stage_validation` covers the new
  values and options; new suite `scanpy_leiden_run` (`tests/python/test_scanpy_leiden_run.py`)
  runs 18 calls and seeds through the run stage on constructed counts against labels written by
  scanpy and SnapATAC2 (`tests/python/scanpy_compat/leiden_run_labels.tsv`, from
  `validation/scanpy_compat/make_reference_leiden_run.py`) and against the library interface on
  the run's own graph; `scanpy_run_compat` reads the new record of the value.

### New values: the RNA chain as scanpy 1.11.5 runs it (`run --rna-compat scanpy`, `--cluster-compat scanpy`, `--marker-compat scanpy`)

- A run without the new options is not changed. Replays of the archived PBMC 3k run stage (seed
  1) with this build and the build before it: without a compatibility value 39 of 39 tables and
  peak files byte for byte and every data array of the output object equal; with every
  Seurat-side value at the packages' defaults 17 of 17 files and every data array. The new
  record entries are written only when one of the new options is given.
- The rule: which steps exist follows scanpy's current tutorial (Preprocessing and clustering);
  the arguments of each step are the function's own defaults; the tutorial's explicit arguments
  are single options; `--seed` is the seed of every seeded step.
  `--rna-compat scanpy`: `filter_genes(min_cells = 3)` (the tutorial's value; the function has
  none), `normalize_total()`, `log1p()`, `highly_variable_genes()` and `pca()` on the
  log-normalized values of the variable genes; no `scale`. `--cluster-compat scanpy`:
  `neighbors()`, the lists and the graph. `--marker-compat scanpy`: `rank_genes_groups()` on
  RNA, gene activity and protein. METHODS.md (last section) has what each sets.
- Not part of the values: `highly_variable_genes(batch_key)`, UMAP, the peak table, the cell
  filter and the doublet step. The clustering was not part of them when they were added (the
  clusters were those of `--leiden-engine`); the entry above adds it to the cluster value.
- New single options: `--rna-gene-min-cells`, `--rna-norm-arith suite|scanpy`,
  `--rna-hvg-min-mean`, `--rna-hvg-max-mean`, `--rna-hvg-min-disp`, `--rna-sum-stripes`,
  `--rna-pca-scale yes|no`, `--rna-pca-solver irlba|exact`,
  `--rna-embedding-precision double|single`, `--pynndescent-trees`, `--pynndescent-iters`,
  `--pynndescent-threads`, `--graph-fuzzy-arith umappp|umap-learn`,
  `--marker-tie-correct yes|no`, `--marker-order z|numpy`. New values of existing options:
  `--rna-target-sum median`, `--rna-hvg seurat|seurat-v3`, `--rna-n-hvg 0` (with `seurat`: the
  cut-offs decide), `--knn-method scanpy`, `--markers t-test`, `--marker-fold-change scanpy`.
  The tutorial's and the legacy tutorial's arguments are `--rna-n-hvg 2000`,
  `--rna-hvg seurat-v3`, `--markers wilcoxon`, `--rna-pca-scale yes` and
  `--rna-pca-scale yes --rna-pca-clip 10`.
- With `--rna-pca-scale yes`, against five finished runs of the Python reference chain on PBMC
  3k (its kept cells and genes, the same seed): the log-normalized matrix, the variable genes
  and their statistics, the mean and deviation and the scaled matrix are the chain's in 5 of 5;
  8 to 11 of about 135,600 embedding values differ, by at most 2.4e-7; every cell has the
  chain's neighbour list in 5 of 5; distances and graph weights are identical in four seeds (2
  distances and 4 weights differ in the last place in one); the marker table by the chain's RNA
  clusters has the chain's rows in its order with identical scores and fold changes in 5 of 5.
  On CAT-ATAC (12,223 cells, the approximate search) every list is scanpy's for the same seed
  and for four threads of the package's descent.
- With the values as they are (no scale), against five finished runs of the reference chain
  without `scale` (PBMC 3k, the same seed): the log-normalized matrix and the variable genes are
  the chain's in 5 of 5, and so are the marker rows, scores and fold changes by the chain's RNA
  clusters. scanpy's own embedding moves with the seed there, and the value's, which takes no
  seed, lies inside that range: 3.7e-4 to 1.4e-3 from the chain's for the seed, where scanpy's
  embeddings of two seeds are 6.5e-4 to 1.5e-3 apart; 2,696 to 2,714 of 2,706 to 2,718 cells
  have the chain's neighbour list (scanpy's own two seeds: 2,711 to 2,714 of 2,718). With the
  approximate search (CAT-ATAC, scanpy run for this purpose) the same seed does not give
  scanpy's lists: 6,652 and 6,354 of 12,223 cells, as scanpy's own search with one seed on its
  own embeddings of two seeds (6,785).
- Clusters, this command's Leiden (`--leiden-engine gve`, what the cluster value left in place
  then) on those graphs against the chain's (leidenalg): with scale
  ARI 0.580 to 0.929 (mean 0.792; the chain's own two seeds 0.747); without scale 0.728 to
  0.888 (mean 0.808; scanpy's own two seeds on the same cells 0.854).
- Not reproduced: the items above; P values below the smallest normal double, where scipy
  returns 0 and the library a subnormal number (2 to 6 rows per PBMC run); the gene filter on
  another chain's kept cells (it counts the cells that passed this command's own cell filter;
  on the reference chain's QC-passing cells it keeps the chain's 23,064 genes in 5 of 5).
- The count driver forwards the new choices through `[analysis] run.FLAG,value` unchanged; its
  test and `validation/single_run/count_analysis_options.py` list them (syntax-checked, not run
  here).
- Tests: the unit case `package_default_options_pass_the_run_stage_validation` covers the new
  options; new suite `scanpy_run_compat` (`tests/python/test_scanpy_run.py`) runs the values on
  the constructed counts of the library test against files written by scanpy
  (`tests/python/scanpy_compat/`, with `pca_noscale.tsv`, `pca_clip.tsv`,
  `neighbors_noscale.tsv`, `neighbors_clip.tsv`, `run_reference.tsv` from
  `validation/scanpy_compat/make_reference_run.py`).

### New in the library: Leiden engines that return the labels of leidenalg 0.12.0 and igraph 1.0.0 for the same seed (scanpy's and SnapATAC2's calls)

- No option of a command is changed and no default: `--leiden-engine` still takes `gve`,
  `reference` and `seurat5`, and the existing engines return the labels of the previous build
  byte for byte (see the checks). The new engines are reached through the library:
  `leiden_reference()` with `LeidenScheme::Leidenalg`, and the new function `leiden_igraph()`
  (`include/msa/graph.hpp`); the probe `msa_graph_compat_probe` takes `engine=leidenalg` and
  `mode=entries`. Making them values of `--leiden-engine` was left to the run stage; the entry
  at the top of these notes does it.
- `LeidenScheme::Leidenalg` returns what scanpy 1.11.5's `sc.tl.leiden()` returns at its defaults
  (leidenalg 0.12.0 on a directed graph with the stored weights, until no improvement; a seed of 0
  as the library reads it). `iterations` <= 0 runs until no vertex moves; self-edges are refused.
- `leiden_igraph(entries, resolution, seed, options)` returns what igraph 1.0.0's
  `community_leiden` (objective "modularity") returns as the packages call it: every stored entry
  of the matrix is one edge. `LeidenIgraphOptions`: `iterations` (-1: until stable), `beta`
  (0.01), `unit_weights` (true), `generator` (`PythonRandom` or `ScanpyRandomState`),
  `number_by_size` (true), `min_cluster_size` (0; 5 gives SnapATAC2's label `-1`). The defaults
  are `snap.tl.leiden()` of SnapATAC2 2.8.0 short of the label `-1`; `sc.tl.leiden(flavor="igraph",
  n_iterations=2)` is `iterations = 2`, `unit_weights = false`, `ScanpyRandomState`,
  `number_by_size = false`.
- Both are the translated networkanalysis parts with rules found from the libraries' documentation
  and by running them through public interfaces; no source of leidenalg, libleidenalg, igraph or
  python-igraph was read and none is linked. `src/leiden_python.PROVENANCE.md` has each rule with
  the experiment that established it; `METHODS.md` has the rules.
- Checked against label tables written by the packages, same seed and graph, every label equal:
  `leidenalg` 1,000 of 1,000 on scanpy's own graphs of five reference runs (100 seeds each), 1,000 of 1,000
  on ten neighbour graphs with SNN weights and 200 of 200 with unit weights, 2,560 of 2,560 on
  constructed graphs of 2 to 500 vertices; `igraph` 1,000 of 1,000 on SnapATAC2's own neighbour
  matrices, 2,000 of 2,000 as scanpy calls it on twenty graphs, 3,840 of 3,840 on the constructed
  graphs; other resolutions and numbers of iterations 840 of 840; graphs changed in one entry 300
  of 300; the cluster files of five reference runs 20 of 20.
- Unchanged behaviour, in a fresh build: every ctest suite passes (28 of 28). The default run of an
  archived PBMC sample gives the 39 result files of the build before byte for byte; in the output
  object, the run record and the timing table only timings, memory, thread allotments, paths and
  the revision differ (the 181 datasets of cells, features and graphs are equal). The engines
  `gve`, `reference` and `seurat5` return the label tables of the build before byte for byte on
  ten neighbour graphs (50 of 50 tables: five settings, five seeds each).
- Known not to match, or not covered: exactly tied gains on graphs with real-valued weights
  (leidenalg; none occurred); other objectives, partition types and settings of the two
  libraries; other versions.
- Tests: unit tests `leiden_leidenalg_returns_scanpys_labels`,
  `leiden_igraph_returns_scanpys_and_snapatac2s_labels` and `leiden_python_engine_options` (six
  small graphs, 176 runs written by the packages). `validation/leiden_python/` has the scripts
  that wrote the partitions and the experiment scripts of the study.

### Compatibility values of the run stage set the packages' own defaults

- A run without a compatibility value is not changed: tables, peak files and the output
  object are those of the previous build (checked on a PBMC 3k and a CAT-ATAC run, see below).
- What a compatibility value means has changed. Until now a value set the rules of a package
  (how a quantity is computed) and left the numbers (how many genes, components, neighbours,
  which threshold) at this command's defaults. From this build each value sets every option to
  what the named package does when its functions are called without arguments: the function
  defaults of Seurat 5.3.0, Signac 1.15.0, dsb 2.0.1 and DoubletFinder 2.0.6. Where a function
  has no default the value is that of Signac's joint RNA and ATAC vignette (the LSI components
  2 to n). Two choices are kept: clustering is Leiden (`algorithm = 4`; Seurat's default is
  Louvain), and the run's one seed is used wherever a package takes a seed.
- An option given explicitly still overrides a value, so the results of earlier builds stay
  reachable: give the earlier numbers beside the values (listed below).
- The run record (`params.resolved`) holds, for each value, the options it resolved to, the
  package call it stands for (`*_reference`) and what is not reproduced
  (`*_not_reproduced`), including a line for each explicit option that departs from the
  package's default.

What each value sets now (bold: new in this build):

| value | sets |
|---|---|
| `--qc-compat signac` | `--qc-fragment-count all --qc-tsse signac --qc-nucleosome-signal signac` **`--qc-nucleosome-lines cells:5000`** |
| `--doublet-compat doubletfinder` | the DoubletFinder caller, **`--doublet-loess-cut after --doublet-pca-extra-work 7 --doublet-cluster-knn annoy --doublet-scale-arithmetic seurat --doublet-loess-arithmetic seurat5 --doublet-cell-order input --doublet-gene-order input`** |
| `--rna-compat seurat5` | **`--rna-norm shifted-log --rna-target-sum 10000 --rna-hvg vst --rna-n-hvg 2000 --rna-pca-clip 10 --rna-reduction pca --rna-n-pcs 50`** `--rna-hvg-fit interpolated --rna-pca-center no --rna-pca-start r --rna-pca-extra-work 7` **`--rna-pca-precision double`** |
| `--peak-compat signac` | **`--peak-calling all-fragments --peak-gsize 2700000000 --peak-qvalue 0.05`** `--peak-pileup shifted-tag --peak-merge union --peak-mito-fragments include --peak-min-length 0 --peak-max-gap 0 --peak-counting fragment` **`--gene-activity gene-body-promoter --gene-activity-upstream 2000 --gene-activity-max-width 500000 --gene-activity-counting fragment --gene-types protein_coding`** |
| `--atac-compat signac` | **`--atac-norm log-tfidf --atac-scale-factor 10000 --atac-features count-percentile --atac-feature-value 0.05 --atac-reduction lsi --atac-n-comps 50 --atac-lsi-drop-first 1`** `--atac-lsi-start r --atac-lsi-precision double`, `--atac-lsi-extra-work` twice `--atac-n-comps` |
| `--cluster-compat seurat5` | **`--knn-k 19 --neighbor-dims 10 --resolution 0.8`** `--graph snn --cluster leiden --cluster-weights unit --cluster-self-loops yes --cluster-singletons merge --cluster-singleton-ties r --knn-method annoy --annoy-trees 50 --annoy-search-k 0 --leiden-engine seurat5` |
| `--joint-compat seurat5` | **`--wnn-k 20 --wnn-k-range 200`** `--wnn-bandwidth snn-far --wnn-scores pairwise --wnn-k-counts-self yes --wnn-graph snn --knn-method annoy --annoy-trees 50 --annoy-search-k 0` |
| `--protein-compat dsb` | `--dsb-technical-scale yes --dsb-background mclust --dsb-empty-droplets not-kept` **`--protein-pca-scale yes --protein-pca-clip 10 --protein-n-pcs 50`** `--protein-pca-start r --protein-pca-extra-work 7` |
| `--marker-compat seurat5` | `--markers wilcoxon` **`--atac-markers wilcoxon`** `--marker-continuity yes` **`--marker-min-pct 0.01 --atac-marker-min-pct 0.01 --marker-logfc-threshold 0.1 --marker-min-cells-group 3 --marker-max-pval 0.01 --marker-fold-change seurat5 --marker-precision rank-single --marker-ties below-largest --marker-pct-round 3 --marker-top 0`** `--atac-marker-pct-round 3 --atac-marker-depth log1p` |

New single options (each default is what earlier builds did):

| option | default | meaning |
|---|---|---|
| `--qc-nucleosome-lines all\|N\|cells:M` | `all` | the lines of the fragment input that `--qc-nucleosome-signal signac` reads: every line, the first N, or the first M times the number of cells before the filter. `NucleosomeSignal`'s default is `n = ncol(object) * 5000`. One fragment input only |
| `--doublet-cluster-knn exact\|annoy` | `exact` | neighbour search of the DoubletFinder caller's annotation clusters; `annoy` is the search of `FindNeighbors` at its defaults |
| `--rna-pca-precision single\|double` | `single` | precision of the shifted-log values in the scaling and the decomposition |
| `--peak-calling ...\|all-fragments` | unchanged | one MACS call on the fragment input, every line whatever its barcode (`CallPeaks` without `group.by`); needs `--peak-pileup shifted-tag`, `--peak-mito-fragments include` and one fragment input |
| `--gene-activity-max-width none\|N` | `none` | genes of N bases or more have no gene-activity column (`GeneActivity(max.width = 500000)`) |
| `--gene-activity-counting paired-insertion\|insertion\|fragment` | `paired-insertion` | what a fragment adds to the gene-activity matrix; `fragment` is `FeatureMatrix` |
| `--atac-features count-percentile` | `count-quantile` | the rule of `FindTopFeatures(min.cutoff = "q5")`: a peak is kept when the share of peaks with a count at or below its own is above the value |
| `--neighbor-dims all\|N` | `all` | the leading components the RNA and protein neighbours read (`FindNeighbors(dims = 1:10)`); the joint step reads every component |
| `--protein-pca-scale no\|yes`, `--protein-pca-clip X` | `no`, 0 | each protein divided by its standard deviation and values above the clip set to it before the decomposition (`ScaleData`: yes and 10) |
| `--marker-min-pct`, `--marker-logfc-threshold`, `--marker-min-cells-group`, `--marker-max-pval none\|P` | 0, 0, 0, `none` | which rows the marker tables list (`FindAllMarkers`: 0.01, 0.1, 3, 0.01) |
| `--marker-pct-round none\|3` | `none` | detection fractions rounded to three decimals before the comparison, as in `FindMarkers` |
| `--marker-fold-change suite\|seurat5` | `suite` | the `logfc` column; `seurat5` is the `avg_log2FC` of the modality (for peaks Signac's `log2(mean(x) + 1/10000)` of the TF-IDF values) |
| `--marker-precision single\|double\|rank-single` | `single` | precision of the values the Wilcoxon tests rank and the fold change sums; `rank-single` computes them in double precision and ranks them rounded to single precision |
| `--marker-ties all\|below-largest` | `all` | the runs of equal values in the tie term of the Wilcoxon tests; `below-largest` leaves out the cells that share the largest value when it is above zero |

The earlier numbers as explicit options (with these beside the values a run gives the results
of the previous build with the values): `--rna-n-hvg`, `--rna-n-pcs` and `--atac-n-comps` as
before, and `--knn-k 14 --resolution 1 --neighbor-dims all --peak-calling cluster --peak-pvalue
1e-5 --peak-gsize hs --atac-lsi-drop-first rule --atac-features count-quantile
--qc-nucleosome-lines all --gene-activity-max-width none --gene-activity-counting
paired-insertion --atac-markers lr --atac-marker-min-pct 0.05 --marker-min-pct 0
--marker-logfc-threshold 0 --marker-min-cells-group 0 --marker-max-pval none
--marker-fold-change suite --marker-pct-round none --marker-precision single --marker-ties
all --rna-pca-precision single --doublet-cluster-knn exact`, and for protein `--protein-n-pcs
30 --protein-pca-scale no`.

How the packages' behaviour was established where a default is not a number:

- `NucleosomeSignal` reads the first `n` data lines of the fragment file whatever their
  barcode; comment lines are not counted; a fragment of 147 or 294 bases is in neither class;
  a cell without a line among them has 0/0. Established on constructed files
  (`validation/package_defaults/nucleosome_lines_probe.R` and its output). On PBMC 3k the
  limit is 15,055,000 of 53,969,811 lines.
- `CallPeaks` without `group.by` runs MACS once on the fragment file itself, so fragments of
  barcodes that are not cells are part of the pile-up, and the rows of the peak matrix are in
  the order of MACS's output file.
- `FoldChange` for a peak assay is Signac's `log2(mean(x) + 1/10000)`
  (`validation/package_defaults/fold_change_methods.R`).
- The Wilcoxon function Seurat calls ranks the values as single-precision numbers, and its
  variance has no tie term for the cells that share a feature's largest value
  (`validation/package_defaults/wilcoxon_precision_probe.R`). `--marker-precision rank-single`
  does the first and `--marker-ties below-largest` the second (when that value is above zero);
  with `--marker-ties all` the P value is that of R's `wilcox.test(exact = FALSE, correct =
  TRUE)`.

Results, PBMC 3k (10x public data set), against the R chain at the packages' defaults for the
same seed, seeds 1 to 5, one thread:

- The peak call (74,861 rows; intervals, summits, scores and every printed statistic), the
  peak matrix and gene activity (19,081 genes) equal the chain's in 5 of 5 seeds, from the
  chain's kept cells and from the cells before QC.
- On the chain's kept cells: the variable-gene set, the RNA neighbours, graph and clusters,
  the peaks kept for the LSI, TF-IDF, the LSI and the ATAC neighbours, graph and clusters are
  equal in 5 of 5 seeds. The joint clusters have ARI 0.994 to 0.999 with the chain's: the
  order of near-tied variable genes differs (223 to 310 of 2,000 positions), the RNA
  components from the 45th on then differ by 2e-3 to 7e-2, and the joint step reads all 50.
- From the cells before QC: pK equal in 5 of 5; the nucleosome signal of every cell equal in 5
  of 5; doublet calls and kept cells equal in 4 of 5 (one cell on each side in seed 4). Seeds
  1, 2, 3 and 5 then equal the runs on the chain's cells; seed 4 has RNA ARI 0.835, ATAC 0.923
  and joint 0.988.
- For comparison: two seeds of the chain have ARI 0.892 (RNA), 0.886 (ATAC) and 0.985 (joint)
  with each other, and the chain run with the same seed on another BLAS kernel has identical
  single-modality stages in seeds 1, 2, 3 and 5, two other doublet calls in seed 4 (RNA 0.895,
  ATAC 0.923, joint 0.988), and joint clusters with ARI 0.988 to 0.998.
- With the chain's joint clusters as groups, the marker tables list the chain's rows in 5 of
  5 seeds (RNA 44,127 to 44,462 rows, gene activity 54,851 to 56,349, peaks 193,593 to
  196,140). P and the fold change equal the chain's to the printed digits of the RNA and
  gene-activity tables (2.2e-6 in log10 P, 5e-6 relative) and to 4.8e-13 and 4.3e-14 in the
  peak table.
- CAT-ATAC (seeds 1 and 2): the peak call (165,790 rows), the peak matrix, the ATAC stages and
  gene activity equal the chain's on its kept cells in both seeds; the RNA stages in seed 1,
  while in seed 2 four of 2,000 variable genes at the cut-off differ (RNA clusters ARI 0.707).
  Joint clusters ARI 0.893 and 0.891. From the cells before QC, pK and the nucleosome signal
  are equal, 7 and 5 cells are called doublets by one tool only, and the clusters have ARI
  0.62 to 0.73 (RNA), 0.66 to 0.70 (ATAC) and 0.80 to 0.83 (joint); two seeds of the chain
  have 0.598, 0.637 and 0.732.
- HIV (seeds 1 and 2): on the chain's kept cells every single-modality stage equals the
  chain's in both seeds, the protein stages among them (dsb values, the scaled decomposition
  of 50 components, neighbours and clusters); joint clusters ARI 0.778 and 0.821. From the
  cells before QC seed 2 is the same and seed 1 has one other doublet call (RNA ARI 0.881,
  protein 0.925, ATAC 0.519, joint 0.858); two seeds of the chain have 0.702 (RNA), 0.437
  (ATAC) and 0.787 (joint).
- Markers on CAT-ATAC and HIV seed 1 with the chain's clusters as groups: the chain's rows in
  every table (RNA, gene activity, peaks, and protein on HIV), P to the printed digits
  (peaks 1.1e-12 and 2.4e-12), fold changes to the printed digits (peaks 6e-14).
- Defaults: runs of PBMC 3k and CAT-ATAC without a compatibility value were compared with a
  build of the commit before this change: 39 of 39 and 41 of 41 tables and peak files are
  equal byte for byte and the 1,635 and 1,682 datasets of the output objects value for value
  (the entries that differ are the source revision and paths).
- Earlier settings: with the explicit options above beside the values, PBMC seed 3 from the
  cells before QC and CAT-ATAC seed 1 on the chain's kept cells give the files of the build
  before this change byte for byte (39 of 39 and 31 of 31) and its data arrays value for
  value.
- Per-seed tables of every stage: `validation/package_defaults/ladder_pbmc.md`,
  `ladder_catatac.md` and `ladder_hiv.md`.

Not reproduced:

- The order of variable genes whose standardized variances are nearly tied (220 to 310 of
  2,000 positions on PBMC; the gene set is equal). The trailing RNA components then differ
  (2e-3 to 7e-2 in components 45 to 50), and with them the modality weights and the joint
  graph, which reads all 50. The chain shows the same between two BLAS kernels. Where such
  genes stand at the cut-off the set differs too (4 genes in CAT-ATAC seed 2).
- DoubletFinder from the cells before QC: the artificial-doublet step follows the gene order,
  so scores differ (23 to 33 cells on PBMC, 1,880 and 4,657 on CAT-ATAC, none on HIV) and the
  annotation clusters are not always the chain's; the calls were equal in four of five PBMC
  seeds and in HIV seed 2, and differ in 1 to 7 cells elsewhere.
- The Wilcoxon P value of a feature whose largest value is zero or below, where the tie rule
  is not applied.
- UMAP layouts (`n.neighbors` 30, `min.dist` 0.3) are not set by a value.
- `p_val_adj` (Bonferroni): `padj` is Benjamini-Hochberg within a group.
- `--peak-calling all-fragments` and `--qc-nucleosome-lines` need one fragment input; with a
  samplesheet of several inputs the run stops with a message.

Tests. Suites that compare with files written by R keep their reference files; where a value
now sets something else, the test gives the earlier numbers as explicit options, and a new
part checks the value alone against new files written by R or MACS3: `rna_compat`,
`atac_compat`, `peak_compat_signac` (a whole-file MACS3 3.0.3 call), `protein_compat`
(`ScaleData` and `RunPCA` at their defaults), `graph_cluster_compat`, `doubletfinder_compat`
(annotation clusters with Annoy), `marker_compat` (`FindAllMarkers` at its defaults for RNA and
a `ChromatinAssay`) and `qc_compat` (the line limit). New unit cases are in
`tests/unit/test_package_defaults.cpp`.

### DoubletFinder caller: annotation clusters and variable genes among the outputs; two of its rules as options (`run --doublet-loess-cut`, `--doublet-pca-extra-work`)

- Defaults are not changed, and the results of the DoubletFinder caller are not changed: scores,
  calls and existing tables are those of the previous build. A run with the caller has two more
  tables: `tables/doublet_clusters.tsv`, the annotation clusters behind the homotypic share,
  and `tables/doublet_features.tsv`, the variable genes of the step in their order.
- `--doublet-loess-cut before|after` (default `before`). `after` uses the cut rule of R's
  loess in the caller's variable-gene fit, which the run stage uses already.
- `--doublet-pca-extra-work auto|N` (default `auto`). `7` is the working dimension of R's irlba
  in the caller's PCA.
- No compatibility value sets the two options: `--doublet-compat doubletfinder` keeps the
  caller as released. In full runs from the cells before QC the gene order differs from the
  chain's at tied genes, and the options then change the step without making it the chain's:
  the cells called by one tool only go from 5 and 7 to 4 and 5 on CAT-ATAC and from 0 to 4 on
  HIV seed 1 (where the released caller has the chain's clusters); HIV seed 2 and PBMC seeds 1
  to 5 are unchanged.
- Why: on CAT-ATAC from the cells before QC the caller's homotypic share differs from the
  reference chain's (0.10716 against 0.10790, 0.10683 against 0.10092), and the first quantity
  that differs was traced. It is the expected variance of the variable-gene fit (5.4e-6 for
  6,877 genes between two cuts of the tree), which `--doublet-loess-cut after` brings to
  1.3e-13 of R's. What remains is the order of variable genes with tied standardized variances
  (379 positions of 2,000 and one gene at the cut-off), which is not reproduced. Given the same
  gene list, Seurat's own steps return the caller's PCA (to 2.4e-12), annotation clusters and
  share exactly with `--doublet-pca-extra-work 7`, and other clusters (ARI 0.83 and 0.86)
  without it.
- Tests: `doubletfinder_compat` (ctest; the chain's annotation step on constructed counts in
  Seurat 5.3.0, written by `validation/doubletfinder_compat/export_annotation_reference.R`:
  genes, clusters and share equal with the two options) and the unit case
  `doubletfinder_fit_and_pca_rules_are_options`.

### New option: TF-IDF values in double precision for the LSI decomposition (`run --atac-lsi-precision double`, set by `--atac-compat signac`)

- Defaults are not changed: without the options the outputs of a run are those of the previous
  build byte for byte, and the run record has no new entry.
- `--atac-lsi-precision single|double` (default `single`). `double` gives the decomposition the
  TF-IDF values of the kept peaks before they are rounded to single precision, as Signac
  decomposes doubles. The object still holds the values, and the embedding, in single precision.
  Memory: 8 bytes per stored entry of the kept peaks while the decomposition runs.
- `--atac-compat signac` now sets it besides the working dimension and the start vector; a
  given `--atac-lsi-precision single` overrides it and gives the results of the previous build
  under that value.
- Checked against the reference chain on PBMC at the vignette settings (50 components, 49
  retained), the chain's cells and clusters as inputs, seeds 1 to 5: the LSI is within 1.9e-6
  of Signac's in every retained component (1.6e-5 to 1.3e-4 with `single`), and no cell has
  another ATAC neighbour list (one cell in seed 3 before). At the chain's own settings (10
  components) the runs that were equal stay equal.
- Tests: `atac_compat` (ctest) and the unit case
  `lsi_reads_double_precision_values_when_given`.

### New option: LSI components kept by position (`run --atac-lsi-drop-first N`)

- Defaults are not changed: without the option the outputs of a run are those of the previous
  build byte for byte, and the run record has no new entry.
- `--atac-lsi-drop-first rule|N` (default `rule`). `rule` leaves out the components whose
  correlation with log depth reaches `--lsi-depth-cor-max`, as before. `N` keeps every component
  after the first N whatever its correlation: `1` is the `dims = 2:n` of the Signac vignette,
  `0` keeps all. `--lsi-depth-cor-max` cannot be given with a number. No compatibility value
  sets the option.
- Checked on PBMC at the vignette settings (50 components), seed 1, the reference chain's cells
  and clusters as inputs: with `--atac-lsi-drop-first 1` the 29 tables and peak files are those
  of the run under the rule byte for byte and every dataset of the output object is equal apart
  from the record of the options (both keep components 2 to 50; the first has r = 0.95 with
  depth, the others at most 0.24).
- Tests: `atac_compat` (ctest) and the unit case `lsi_components_by_position`.

### Changed meaning: `perturbation --mixscape-compat seurat5` and `--effect-compat seurat5|seurat4` set Seurat's own defaults; new single options

- Defaults are not changed: without a compatibility value the five tables of the stage on
  the CAT-ATAC replay are those of the previous build byte for byte, the signature object
  is the same dataset for dataset and the run record has no new entry.
- **`--mixscape-compat seurat5` sets more than before.** It now holds what Seurat 5.3.0
  does at its own defaults: `CalcPerturbSig(reduction = "pca", ndims = 15, features = NULL)`
  with the Mixscape vignette's 20 neighbours (the function has no default), `RunMixscape`'s
  numbers, and `PrepLDA(npcs = 10)` with `RunLDA`. Besides the fit and LDA options it set
  before, it sets `--embedding X_pca` (the RNA PCA of the run; the stage stops when the
  object has none or fewer components than `--pcs`), `--pcs 15`, `--signature-features
  variable` and `--mixscape-de-test seurat5`. A command that gave the value and no
  embedding computed the stage's own PCA of 40 components before; it now reads the run's.
- **`--effect-compat seurat5` and `seurat4` now hold the accessibility options and the tie
  term.** `FindMarkers` with only the identities and the assay, for every modality: for
  peaks the Wilcoxon test on the log-TF-IDF values of every cell of the input, the set's
  minimum fraction (0.01; 0.1) and fold-change threshold (0.1; 0.25), no floor on detecting
  cells, and the fold change Signac supplies for its `ChromatinAssay`,
  `log2(mean(x) + 1e-4)`. A command or an experiment file (`[analysis] effect_compat`) that
  names one of them gets another accessibility table than before (the LR test with a depth
  covariate was kept under every set), and another P for the features whose largest value
  is shared by several cells.
- New single options, each set by a value and overriding it when given:
  - `--signature-features de|variable|all` (default `de`): what the signature object
    holds. `variable`: the variable genes of the RNA modality, then the Mixscape genes
    outside them, as Seurat's signature assay after `RunMixscape`. `all`: every RNA
    feature. The classes do not depend on it.
  - `--mixscape-de-test suite|seurat5` (default `suite`): the test that selects the genes
    of a target and of an LDA class. `seurat5`: continuity correction, the tie term below,
    detection fractions rounded to three decimals before the minimum of 0.1.
  - `--embedding KEY|computed`: `computed` spells out the stage's own PCA (the default
    without the value).
  - `--effect-ties all|below-largest` (default `all`): the tie groups in the tie correction
    of the Wilcoxon tests. `below-largest` leaves out the group of the largest value. The P
    values `FindMarkers` returns through presto 1.0.0 have this form: they are those of R's
    `wilcox.test` except where several of the compared cells share the largest value
    (established from returned values on constructed data; that package's source was not
    read).
  - `--effect-atac-logfc F` (default 0, not applied): fold-change threshold of
    accessibility.
  - `--effect-atac-fold-change` gains `signac`: `log2(mean(x) + 1e-4)` of the log-TF-IDF
    values, the fold change of a peak assay held as Signac's `ChromatinAssay`. `seurat5`
    stays Seurat's own fold change, which applies to the same values in a plain assay.
- The earlier reference chain's calls stay reachable as single options over the values:
  `--pcs 10 --signature-features all`, and `--effect-atac-test lr --effect-atac-min-pct
  0.05 --effect-atac-logfc 0 --effect-atac-depth log1p --effect-atac-fold-change seurat5`.
  The tables of the builds before the detection rules now also need `--effect-ties all
  --effect-atac-fold-change mean-diff` (the usage text has the full line).
- Checked against the R reference at the package defaults, CAT-ATAC seeds 1 and 2, same
  seed, on the chain's cells, peak set, RNA embedding and variable genes, with the two
  values and no other option of theirs:
  - every cell has the chain's 20 control neighbours and its Mixscape class (5,865 of
    5,865; 5,881 of 5,881), posterior probabilities within 1.5e-7; the signature holds the
    chain's features (2,101; 2,100) with values within 3.8e-7; every target has the chain's
    Mixscape genes;
  - LDA: every class has the chain's gene set (10 of 10; 12 of 12). In seed 1 the ten
    components of each of the 6 classes and the 10 axes are the chain's (coordinates within
    2e-4). In seed 2, 4 of 5 classes and 10 of 12 axes are;
  - effect tables: the chain's rows (RNA 216,546 and 215,572; accessibility 1,494,133 and
    1,463,320, every row in both tables), log10 P within 1.9e-13, fold changes within
    2.9e-7, the same detection fractions and the same Bonferroni calls (545 and 565; 774
    and 776).
- Not reproduced: in seed 2 the last two components of one LDA class with 11 genes, where
  R's decomposition (10 of 11 singular vectors) returns with a warning that it did not
  converge; the protein fold change (no protein reference was run); the order of the rows
  and the columns Seurat does not have. `MixscapeLDA` called with its own default `assay =
  NULL` would select the genes of a class on the signature assay; the value follows
  `PrepLDA`'s own default and the vignette (`de.assay = "RNA"`), as the reference chain
  does. `METHODS.md` has the lists.
- The earlier reference chain is still reproduced with its calls as single options:
  5,869 of 5,869 and 5,881 of 5,881 classes; RNA 216,504 and 215,572 rows and accessibility
  433,536 and 434,736 rows, every row in both tables, with the same Bonferroni calls (549
  and 565; 94 and 95). Its RNA P values now agree to 1.3e-13 in log10 (1.2e-7 before the
  tie term was followed).
- Tests: `effect_compat` (ctest; two new reference tables for peaks at the `FindMarkers`
  defaults, in a `ChromatinAssay` and in a plain assay, written by
  `validation/effect_compat/`), `mixscape_compat` (the value alone on an object with
  `X_pca` and marked variable genes), `regulatory_perturbation`, and the unit cases
  `mixscape_signature_features_and_seurat_gene_test`,
  `wilcoxon_tie_term_without_the_largest_group_and_log_mean_fold_change`,
  `effect_compat_sets_resolve` and `new_options_pass_the_stage_validation_entry_points`.
  Changed tests: where a test compared with the earlier chain's accessibility call, with
  scipy's tie term or with the mean difference under a Seurat set, it now gives those as
  single options.

### New option: LDA gene sets recomputed from the classified cells, as Seurat's `PrepLDA` does (`perturbation --mixscape-lda-genes class`, set by `--mixscape-compat seurat5`)

- Defaults are not changed: without the options the outputs of the stage are those of the
  previous build byte for byte, and the run record has no new entry.
- `--mixscape-lda-genes target|class` (default `target`). `class` takes the genes of each class
  as the differential genes of its classified cells against the controls, recomputed with the
  test of the Mixscape step, in place of the Mixscape genes of the target (all its cells).
  `--mixscape-compat seurat5` now sets it besides the two options of the fit.
- With `class` the stage also writes `tables/mixscape_lda_genes.tsv` and the components of
  every class (`obsm/X_mixscape_lda_components` of the signature object).
- Checked against the reference chain's `PrepLDA` and `RunLDA` on CAT-ATAC seeds 1 and 2,
  with `--mixscape-compat seurat5`: the gene set of every class is the chain's (10 of 10 and
  12 of 12). In seed 2 the ten components of each of the 5 classes and the 12 LDA axes are
  the chain's (coordinates within 4e-4; canonical correlations within 6e-9 of 1; before 0.98
  to 0.52). In seed 1, 5 of 6 classes and 8 of 10 axes are.
- Not reproduced: in seed 1 the tenth component of one class with 12 genes. R's decomposition
  of that class (10 of 12 singular vectors) returns with a warning that it did not converge,
  and its tenth vector is not the tenth singular vector; the suite's components are those of
  a full decomposition.
- Tests: unit case `mixscape_lda_class_genes_as_preplda`; `regulatory_perturbation` (ctest);
  `mixscape_compat` (ctest; Seurat's Mixscape classes, probabilities, LDA gene sets and LDA axes
  for constructed data, written by `validation/mixscape_compat/export_seurat_reference.R`: every
  cell has Seurat's class, the probabilities agree to 3.2e-7 and the axes to 1e-9).

### New options: the Mixscape mixture fit as Seurat's `RunMixscape` gets it (`perturbation --mixscape-compat seurat5`)

- Defaults are not changed: without the options the outputs of the stage are those of the
  previous build byte for byte, and the run record has no new entry.
- `--mixscape-compat none|seurat5` (default `none`) sets two single options; each can be given
  by itself and overrides the value:
  - `--mixscape-em-start three|r` (default `three`). `r` starts the two-component fit of a
    target from the one start `RunMixscape` has in effect, mixing proportions 0.41640
    (control) and 0.58360 (perturbed), and iterates as mixtools' `normalmixEM` does for that
    call.
  - `--mixscape-em-at-cap unclassified|classify` (default `unclassified`). `classify`
    classifies the cells of a target from a fit that reached 5,000 iterations without meeting
    its tolerance, as `RunMixscape` does; the status then ends in `_em_at_cap` and the model
    table has the column `em_fits_at_cap`.
- Correction to `METHODS.md`: R's start of the fit was described as stochastic. It is a
  constant in effect, because the cell lookup before each fit calls `set.seed(1)`.
- Checked against the reference chain on CAT-ATAC seeds 1 and 2, the chain's cells and
  embedding as inputs: every cell has the chain's class (5,869 of 5,869 and 5,881 of 5,881;
  5,650 and 5,656 before, the cells of ZBED6 being `Unclassified`), and the posterior
  probabilities agree to 1.4e-7 (8.5e-5 before). The chain's classes of the targets whose fit
  stops at the cap (ZBED6 in both seeds, SLTM in one iteration) are reproduced cell for cell.
- Not reproduced: restarts of the fit from random values, the selection test of a target's
  differential genes (the suite's), and two edge rules of `RunMixscape`. `METHODS.md` has the
  list.
- Tests: unit cases `mixscape_mixture_is_the_fit_runmixscape_gets` (values of mixtools 2.0.0
  on constructed data, written by `validation/mixscape_compat/`) and
  `mixscape_em_options_follow_runmixscape`; `regulatory_perturbation` (ctest).

### Changed meaning: `perturbation --effect-compat seurat5` and `seurat4` are Seurat's own parameters; the default set is now named `none`

- The default tables are not changed. The default set of the effect tables (Seurat 5's
  detection fraction, fold-change threshold and fold change, with a floor of ten detecting
  cells) was named `seurat5`; it is now `--effect-compat none`, the default. Without the
  option the five tables of the stage are those of the previous build byte for byte; the
  run record differs in one entry, `params.effect_compat`, which reads `none`.
- **`--effect-compat seurat5` changed meaning.** It now holds what Seurat 5.3.0's
  `FindMarkers` does with its defaults and nothing of the suite's: no floor on detecting
  cells (Seurat's `min.cells.feature` is read by its Poisson and negative binomial tests
  only), detection fractions rounded to three decimals before the comparison with the
  minimum, the continuity correction of its Wilcoxon test, and three cells per arm
  (`min.cells.group`). A command or an experiment file (`[analysis] effect_compat`) that
  names `seurat5` gets other tables than before: more rows, other P values.
- **`--effect-compat seurat4` changed meaning** likewise: the documented defaults of Seurat
  4's `FindMarkers` (0.1, 0.25, the pseudocount on the mean) without the earlier floor of
  three cells, with the rounding and the continuity correction. Seurat 4 was not run; the
  last two are those established for 5.3.0.
- New single options, each set by the value and overriding it when given:
  `--effect-pct-round none|3`, `--effect-continuity no|yes`, `--effect-min-group-cells N`.
- New single options for accessibility, which no set changes: `--effect-atac-depth
  log|log1p` (the depth covariate of the LR test) and `--effect-atac-fold-change
  mean-diff|seurat5|seurat4` (what `effect` holds; `seurat5` is Seurat's `avg_log2FC` for a
  peak assay, computed on the TF-IDF values of every cell of the input). The accessibility
  test, its detection floors and these two keep their defaults under every set.
- The count driver accepts `[analysis] effect_compat` values `none`, `seurat5` and
  `seurat4`; its default is `none`.
- Checked against the Seurat effect step of the reference chain, CAT-ATAC seeds 1 and 2,
  identical inputs, `--effect-compat seurat5` with the chain's accessibility call given as
  single options: the same rows (RNA 216,504 and 215,572; accessibility 433,536 and
  434,736), log10 P within 1.2e-7 (RNA) and 1.4e-6 (accessibility; 8e-10 on converged
  fits), fold changes within 6.4e-7, the same detection fractions and the same Bonferroni
  calls (549 and 565; 94 and 95). Under the default the RNA table has 202,580 of Seurat's
  216,504 rows and 335 of its 549 calls in seed 1, as before.
- Not reproduced: the row order and the columns Seurat does not have, the protein fold
  change, and a comparison with fewer than the minimum of cells in an arm (left out and
  counted; Seurat stops). `METHODS.md` has the list.
- Tests: `effect_compat` (ctest; Seurat's tables for constructed counts, written by
  `validation/effect_compat/`), `regulatory_perturbation`, and the unit cases
  `effect_compat_sets_resolve` and `effect_tests_sparse_target_only_features_under_each_set`.

### New option: the ATAC LSI from the start vector R draws (`run --atac-lsi-start r`, set by `--atac-compat signac`)

- Defaults are not changed: without the options the outputs of a run are those of the previous
  build byte for byte, and the run record has no new entry.
- `--atac-lsi-start suite|r` (default `suite`). `r` starts the LSI decomposition from the vector
  R draws in Signac's `RunSVD` right after `set.seed(--seed)`: one normal per kept peak from
  R's generator, each peak getting the draw of its place in Signac's order of the kept peaks
  (decreasing count; equal counts in the order of the rows of the peak matrix that `CallPeaks`
  returns for groups). `--seed` must be below 2^31.
- `--atac-compat signac` now sets `--atac-lsi-start r` besides `--atac-lsi-extra-work`; a given
  `--atac-lsi-start suite` overrides it and gives the results of the previous build under that
  value.
- Why: on CAT-ATAC seed 1, with everything upstream equal to the reference chain, the two
  starts gave embeddings 1.2e-6 apart and the approximate neighbour search returned other
  lists for 1,132 of 11,083 cells.
- Checked against the reference chain (Signac 1.15.0), same seed, the chain's cells and
  clusters as inputs: CAT-ATAC seeds 1 and 2, the LSI within 5.0e-7 and the ATAC neighbour
  lists, graph and clusters the chain's in 2 of 2 (1 of 2 before); HIV seeds 1 and 2 and PBMC
  seeds 1 and 2 unchanged (equal). With only the chain's kept cells given, PBMC seeds 3 and 5
  and HIV seed 2 remain the chain's at every stage through the marker tables.
- Not reproduced: the order of peaks with equal counts when the peaks are not called by groups
  in the run (a supplied peak set or matrix: the order of the matrix given is used), and for
  sequence names of forms other than those listed in `METHODS.md`.
- Record: `params.resolved.atac_lsi_start`; `results.atac.reduction.start_vector`,
  `start_vector_order`, and the first five peaks of the order with their draws.
- Tests: `atac_compat` (ctest; R's start vector for the constructed counts and, in R's default
  working dimension, R's unconverged last component reproduced to 1.9e-6) and the unit cases
  `sequence_names_rank_as_r_ranks_them`, `signac_sequence_positions_follow_the_groups` and
  `lsi_start_vector_is_an_option`, with reference files written by `validation/atac_compat/`.
### Regulatory motif backgrounds and serial Signac links with the run's R seed

- `regulatory --motif-compat chromvar` selects chromVAR's background procedure
  and package defaults with a shared R-compatible stream. Single options
  select background sampling, sequence base frequencies and GC denominator.
  The motif scanner keeps its discrete threshold arithmetic.
- `regulatory --link-compat signac` selects the serial `LinkPeaks` procedure:
  overlap windows, strict detection cutoff, per-pair weighted background draws,
  one-sided unadjusted P, supplied RNA data unchanged, and annotation order.
  Explicit single options override each rule and the existing numerical options
  override package defaults. There is no worker split.
- The default procedures and records are unchanged. Opt-in records list the
  resolved settings and remaining differences, including input precision,
  annotation requirements and output table ordering. `METHODS.md` describes
  all options and the package calls they implement.
- Regression fixtures were exported through public R interfaces. Weighted
  sampling, chromVAR alias traversal, complete small motif calculations, and
  serial Signac background sets and statistics are checked without R at test
  time. The density convolution stores numerical output of a public R call;
  no R implementation source is incorporated.

### New options: protein values as the dsb package gives them and the protein PCA as Seurat starts it (`run --protein-compat dsb`)

- Defaults are not changed: without the options the outputs of a run are those of the previous
  build byte for byte, and the run record has no new entry.
- `--protein-compat none|dsb` (default `none`) sets five single options to what dsb 2.0.1's
  `DSBNormalizeProtein` and Seurat 5.3.0's `RunPCA` do in the reference chain; each can be given
  by itself and overrides the value:
  - `--dsb-technical-scale no|yes` (default `no`). `yes` divides the centred columns (isotype
    controls and background mean) by their standard deviations before the first principal
    component is taken, as dsb does.
  - `--dsb-background suite|mclust` (default `suite`). `mclust` takes the per-cell background
    mean as dsb takes it from mclust's `Mclust(x, G = 2)`. The rules of that fit (start,
    stopping rule, the last M-step, model choice by BIC) were established on mclust's
    documented calls, not from its source, and reproduce its mean to 2e-15 on 40 constructed
    cells and on the 600 HIV cells examined.
  - `--dsb-empty-droplets not-called|not-kept` (default `not-called`). `not-kept` adds to the
    empty droplets the input cells that the cell filter or the doublet step removes, when their
    protein library size is in the range of `--dsb-empty-log10`: the reference chain's
    background (every barcode in the range that is not a cell after QC).
  - `--protein-pca-start suite|r` (default `suite`) and `--protein-pca-extra-work auto|N`
    (default `auto`): the start vector R draws in `RunPCA(seed.use = --seed)` and the working
    dimension of R's irlba (7 beyond the components), as for RNA.
- Why: unscaled, the technical component hardly reads the background mean (loading 0.01 against
  0.53 in dsb), and the normalized values of the HIV sample had a per-protein correlation with
  dsb's as low as 0.90.
- Checked against the reference chain on the HIV sample, the chain's kept cells as input, seeds
  1 and 2: the normalized values are dsb's to single precision (largest difference 3.2e-6;
  16.7 and 17.4 before), and the protein embedding (to 1.9e-6), the protein neighbour lists,
  graph and clusters are the chain's in 2 of 2 seeds (ARI 0.69 and 0.62 before). The joint graph
  and joint clusters are then the chain's in both seeds when its RNA clusters are given as peak
  groups, and in seed 2 from the kept cells alone. From the cells before QC, with
  `--qc-compat signac` and the other values, seed 2 is the chain's at every stage through the
  joint clusters and the marker tables, and seed 1 everywhere but downstream of its RNA
  neighbour lists (606 cells differ on an equal embedding).
- Not reproduced: the iterations of R's irlba beyond the start and the working dimension, and
  the chain's background with a samplesheet of captures. `METHODS.md` has the list.
- Tests: `protein_compat` (ctest; dsb's and Seurat's values for a constructed raw matrix,
  written by `validation/protein_compat/`) and the unit case `mixture2_first_mean_is_mclusts`.

### New options: marker P values and tested peaks as Seurat's `FindMarkers` gives them (`run --marker-compat seurat5`)

- Defaults are not changed: without the options the outputs of a run are those of the previous
  build byte for byte, and the run record has no new entry.
- `--marker-compat none|seurat5` (default `none`) sets three single options to what Seurat
  5.3.0's `FindMarkers` does as the reference chain calls it; each can be given by itself and
  overrides the value:
  - `--marker-continuity no|yes` (default `no`). `yes` applies the continuity correction to the
    Wilcoxon tests (RNA, protein, gene activity, and `--atac-markers wilcoxon`).
  - `--atac-marker-depth log|log1p` (default `log`). `log1p` uses `log(1 + depth)` as the depth
    covariate of the LR test, the chain's latent variable.
  - `--atac-marker-pct-round none|3` (default `none`). `3` rounds the detection fractions to
    three decimals as R's `round` does before the comparison with `--atac-marker-min-pct`
    (`FindMarkers` does this, so 4.95% passes a minimum of 0.05) and writes the rounded values.
- Checked against the chain's tables with its cells and its joint clusters as groups, PBMC seeds
  1 to 5 and HIV seeds 1 and 2: every table has the chain's rows (the peak tables had 455 to
  2,372 rows fewer before), the Wilcoxon P values agree to the six printed digits (they
  differed by up to 0.027 in log10), and the LR P values to 3.2e-6 in log10 with a median of
  1e-15 (up to 0.112 before).
- Not reproduced: fold changes, means and adjusted P values (this command's columns), the
  statistic of peaks with counts in one group only, and the row order. `METHODS.md` has the
  list.
- Tests: `marker_compat` (ctest; Seurat's tables for constructed counts, written by
  `validation/marker_compat/`) and the unit case `r_round3_is_rs_round` (R's `round` on 4,200
  fractions that are halves in the third decimal).

### New option: ties of one-cell clusters drawn as Seurat draws them (`run --cluster-singleton-ties r`)

- Defaults are not changed: without `--cluster-compat seurat5` and without the new option the
  outputs of a run are those of the previous build byte for byte, `--cluster-singletons merge`
  by itself included (a tie still goes to the largest cluster).
- `--cluster-singleton-ties largest|r` (default `largest`; needs `--cluster-singletons merge`).
  `r` settles a tie between clusters as Seurat's `GroupSingletons` does: `set.seed(1)`, then R's
  `sample` of the tied clusters in the order in which the clusters first appear among the
  cells. The seed is the constant 1 and is set before every draw, so the result is the first
  tied cluster for up to eight ties and the ninth for nine to sixteen.
- `--cluster-compat seurat5` now sets `--cluster-singleton-ties r`; the option overrides it.
  Runs with the value can place a one-cell cluster elsewhere than before (a cell without edges
  went to the largest cluster).
- The draw uses the R-compatible generator that the DoubletFinder caller brought
  (`doubletfinder_rng`); no new generator.
- Checked against Seurat 5.3.0: on the reference chain's CAT-ATAC joint graph (one cell without
  edges), seeds 1 to 5, the partition is `FindClusters`'s in 5 of 5 seeds (0 of 5 with
  `largest`); on the chain's HIV embeddings, seeds 1 and 2, the RNA, ATAC, protein and joint
  clusters are the chain's (seed 2 has one cell without joint edges; with `largest` its joint
  clusters had an ARI of 0.9996).
- Not reproduced: clusters whose mean weights are equal in double precision without being zero
  can fail to tie in the suite's single-precision sums, and the reverse.
- Tests: unit case `group_singletons_draws_as_r` (Seurat's results for constructed graphs,
  written by `validation/graph_cluster_compat/export_group_singletons_reference.R`) and the
  run-level cases of `graph_cluster_compat`.

### New options: the ATAC QC metrics as Signac computes them (`run --qc-compat signac`)

- Defaults are not changed: without the options the outputs of a run are those of the previous
  build byte for byte, and the run record has no new entry.
- `--qc-compat none|signac` (default `none`) sets three single options to Signac 1.15.0's
  definitions of the metrics the cell filter reads; each can be given by itself and overrides
  the value. The thresholds keep their values.
  - `--qc-fragment-count nuclear|all` (default `nuclear`). `all` counts a cell's mitochondrial
    fragments too (`CountFragments`).
  - `--qc-tsse suite|signac` (default `suite`). `signac` is `TSSEnrichment(fast = TRUE)`:
    fragment ends in 1,001 bp around the TSS of each protein-coding gene over fragment ends in
    two 100-bp windows 901 to 1,000 bp away, with the offsets of Signac's cut-site code, no
    pseudocount, and the mean flank for a cell without flank counts.
  - `--qc-nucleosome-signal suite|signac` (default `suite`). `signac` is `NucleosomeSignal`:
    lengths above 147 and below 294 bp over lengths below 147 bp, every chromosome; a cell
    without shorter fragments has no finite value and fails the threshold.
- With an option given the cell table and the output object hold the chosen metric in
  `atac_n_fragment`, `atac_tsse`, `atac_nucleosome_signal` and the two TSS counts, and
  `results.atac_qc.definitions` describes them.
- Found while matching `NucleosomeSignal`: fragments of exactly 147 and 294 bp are in neither of
  its two counts. The default metric counts both lengths as mononucleosomal.
- Checked against the reference chain (Signac 1.15.0) from the cells before QC: fragment count
  equal for every cell, TSS enrichment and nucleosome signal equal to the eight printed digits,
  and no cell decided otherwise by any of the three thresholds, in 5 of 5 PBMC seeds (3,011
  cells) and 2 of 2 HIV seeds (8,123 cells); before, 3, 13 and 4 PBMC cells were decided
  otherwise. The kept cells are the chain's in 4 of 5 PBMC seeds and 2 of 2 HIV seeds; in PBMC
  seed 4 three cells differ by their doublet call.
- Tests: `qc_compat` (ctest; Signac's values for constructed fragments, written by
  `validation/qc_compat/`).

### New options: the ATAC LSI as Signac's `RunSVD` runs it (`run --atac-compat signac`)

- Defaults are not changed: without the options the tables and peak files of a run are those of
  the previous build byte for byte, every matrix, graph and label in the output object is equal,
  and the run record has no new entry (PBMC, the archived run's own options).
- `--atac-lsi-extra-work auto|N` (default `auto`): the dimensions of the working subspace of the
  LSI decomposition beyond `--atac-n-comps`. `auto` is the larger of 7 and the number of
  components, as before.
- `--atac-compat none|signac` (default `none`). `signac` sets `--atac-lsi-extra-work` to twice
  `--atac-n-comps`, the working dimension of Signac's `RunSVD` (`irlba.work = n * 3`); a given
  `--atac-lsi-extra-work` overrides it. The resolved values, the reference and what is not
  reproduced are written to the run record when one of the two options is given.
- Why: both libraries stop at a tolerance of 1e-5. In 20 dimensions for 10 components the last
  component was 3e-3 to 1e-2 of a standardized coordinate from Signac's on PBMC, enough to
  change 57 to 68 neighbour lists and the ATAC clusters; in Signac's 30 dimensions the suite's
  own library returns Signac's embedding to 4e-6.
- Checked against Signac 1.15.0 in the run stage, same seed, with the reference chain's cells
  and RNA clusters as inputs and `--peak-compat signac --atac-compat signac`: the LSI embedding
  (to 1e-5; largest difference 3.5e-6), the ATAC neighbour lists, the ATAC graph and the ATAC
  clusters are Signac's in 5 of 5 PBMC seeds and 2 of 2 HIV seeds (before: clusters in 1 of 5
  and 0 of 2). With only the chain's kept cells given, PBMC seeds 3 and 5 equal the chain from
  the cells through the joint clusters, and HIV seed 2 through the ATAC clusters; the other
  seeds differ from the RNA embedding or the RNA neighbour lists on.
- Not reproduced: R's start vector (it did not change a result in the working dimension of
  `RunSVD`), double precision of the TF-IDF values, the sign of a component. `METHODS.md` has
  the table and the list.
- Tests: `atac_compat` (ctest; Signac's values for constructed counts, written by
  `validation/atac_compat/`) and the unit case `lsi_working_dimension_is_an_option`.

### Changed value: `run --peak-compat signac` also sets the peak matrix of Signac's `FeatureMatrix`

- Defaults are not changed: without `--peak-compat signac` the outputs of a run are those of the
  previous build byte for byte.
- `--peak-compat signac` now sets a sixth single option, `--peak-counting fragment`: a fragment
  adds 1 to every peak it overlaps, also a peak that lies between its two ends, which is what
  Signac's `FeatureMatrix` counts. `--peak-counting` was an option before and overrides the
  value (`--peak-compat signac --peak-counting paired-insertion` is the matrix of the previous
  build's `--peak-compat signac`). Runs that gave `--peak-compat signac` get another peak
  matrix than before, and what follows from it (kept peaks, TF-IDF, LSI, ATAC clusters, peak
  markers).
- With `--peak-compat signac` the run record now also has `peak_compat_reference` and
  `peak_compat_not_reproduced`, and `results.peak_matrix.counting_definition`.
- Checked against Signac 1.15.0 in the suite, same seed, with the reference chain's cells and
  RNA clusters as inputs: the peak matrix has Signac's value in every entry in 5 of 5
  PBMC runs (seeds 1 to 5) and 2 of 2 HIV runs (seeds 1 and 2), and the kept peaks and
  the TF-IDF values (in single precision) are then Signac's too. Before, 31,653 to 32,669
  entries differed on PBMC.
- Tests: `peak_compat_signac` (ctest) now also counts constructed fragments that span whole
  peaks or end at a peak's first or last base and compares the matrix with the one
  `FeatureMatrix` returns for them (`validation/peak_compat_signac/` has the export script).

### New options: RNA variable genes and PCA as Seurat 5 runs them (`run --rna-compat seurat5`)

- Defaults are not changed: without the options the tables and peak files of a run are those of
  the previous build byte for byte, every matrix, graph and label in the output object is equal,
  and the run record has no new entry.
- `--rna-compat none|seurat5` sets four single options to what Seurat 5.3.0 does in
  `FindVariableFeatures(selection.method = "vst")`, `ScaleData(scale.max = 10)` and `RunPCA`.
  Each can be given by itself and overrides the value. The resolved values, the reference and
  what is not reproduced are written to the run record when one of the options is given.
  - `--rna-hvg-fit direct|interpolated` (default `direct`). `interpolated` evaluates the
    expected variance as R's `loess` does by default (at the cuts of a tree over the means, with
    interpolation between them) and sums as Seurat sums. With `direct` the expected variance of
    genes above one count per cell differs from Seurat's by up to 9%, and 8 and 12 of the top
    500 genes differ on the PBMC and CAT-ATAC cells of the reference chain.
  - `--rna-pca-center yes|no` (default `yes`). `no` decomposes the clipped z-scores without
    centring them again, as Seurat's `RunPCA` does.
  - `--rna-pca-start suite|r` (default `suite`). `r` starts the decomposition from the vector R
    draws in `RunPCA(seed.use = --seed)`.
  - `--rna-pca-extra-work auto|N` (default `auto`). The working subspace of the decomposition
    beyond `--rna-n-pcs`; R's irlba uses 7.
- One implementation of the interpolated fit (`loess_fit_interpolated`, `hvg_vst_seurat` in
  `normalize.cpp`) now serves the run stage and the DoubletFinder caller, which had its own
  copy. The caller's results are unchanged (its tests; on the PBMC cells before QC, seeds 0 to
  4, the scoring tables are byte-identical to the earlier build's).
- Found by running R's `loess` on constructed inputs (no loess source was read): when the median
  of a cell of the interpolation tree lies in a run of equal means whose two ends are equally
  far, R cuts after the run. The run stage follows R. The DoubletFinder caller keeps the cut
  before the run that it was released with, so its calls do not change; switching it is one
  argument and moves its variable-gene fit to R's on CAT-ATAC, HIV and the CRISPRa data (the
  PBMC tree is the same under both rules). With R's rule the expected variance agrees with
  Seurat's to 8e-14 (relative) on the three datasets checked; with the other rule it was off by
  up to 4.0e-5 and 5.5e-5 for 1,686 and 3,369 genes on PBMC and CAT-ATAC.
- Checked against Seurat 5.3.0 on the cells the reference chain kept (PBMC 2,811, CAT-ATAC
  10,705, HIV 6,614): the 500 variable genes are Seurat's on all three (500 of 500); of 2,000,
  2,000, 1,999 and 2,000 are, the one exception being one of two genes with equal counts in
  different cells at the cut-off. Positions differ only among such genes. The RNA embedding
  agrees with `RunPCA(seed.use = 0)` to 2e-6 in components 1 to 9 and to 2.6e-5 (PBMC) and
  4.9e-6 (CAT-ATAC) in the last, and no cell has another set of 14 nearest neighbours (as run:
  2,719 of 2,811 and 10,658 of 10,705 cells). With `--cluster-compat seurat5` the RNA neighbour
  graph and the RNA clusters are Seurat's for the same seed in 4 of 10 seeds on PBMC (and for
  seed 0 on PBMC and CAT-ATAC); over the ten seeds the same-seed ARI is 0.919 (0.729 as run),
  and Seurat against itself between two seeds is 0.829.
- Not reproduced: the iterations of R's irlba beyond the start vector and the working
  dimension. Both tools stop at a tolerance of 1e-5, and the last component differs by 3e-5 to
  6e-4 of a coordinate between them, which Seurat's approximate neighbour search (annoy) can
  turn into a different graph. `METHODS.md` has the measurements and the full list.
- Corrected: the comments in `reduce.cpp` said Seurat centres the clipped matrix again before
  PCA. It does not; scanpy does.
- Tests: `rna_compat` (ctest; Seurat's values for constructed counts, written by
  `validation/rna_compat/`), and the unit cases `loess_interpolated_equals_r_on_constructed_points`,
  `hvg_vst_seurat_selection_rules` and `pca_clip_without_recentring_matches_dense_reference`.

### New option value: `run --leiden-engine seurat5`, which returns the partition of Seurat 5's Leiden call for the same seed; `--cluster-compat seurat5` selects it

- The default is not changed (`--leiden-engine gve`): without the option the tables and peak files
  of a run are those of the previous build byte for byte, every matrix, graph and label in the
  output object is equal, and the run record has no new entry.
- `--leiden-engine gve|reference|seurat5`. `seurat5` is made of the translated networkanalysis
  parts of `reference` (network, clustering, fast local moving, aggregation) and six rules found
  from the documentation of the Leiden library Seurat calls and by running that library through
  its public interfaces: its generator and shuffle, the place of the empty cluster in local
  moving, its refinement (one order over all vertices, largest gain, no draw, no
  well-connectedness test), its numbering and neighbour order of aggregate vertices, and where
  an iteration ends. No source of leidenbase, leidenalg or igraph was read; none is linked. The
  record of what established each rule is `src/leiden_seurat5.PROVENANCE.md`; `METHODS.md` has
  the rules.
- `--cluster-compat seurat5` sets `--leiden-engine seurat5` (it set `reference`). `--leiden-engine
  reference` and `gve` remain.
- Checked against leidenbase 0.1.35 on the call Seurat makes, same seed, same partition: 1,000 of
  1,000 on ten neighbour graphs with exact neighbours (100 seeds each), 200 of 200 on Seurat's own
  graphs of the same ten, 160 of 160 at resolutions 0.3, 0.5, 2 and 4, and 1,294 of 1,300 on
  constructed graphs of 2 to 500 vertices.
- On the embeddings of the chain's runs, where with Annoy neighbours the graphs are the chain's
  (ten seeds a side): the ten pairs with the same seed are the same partition in nine of ten
  rows (90 of 90 runs); in the tenth one cell without edges differs, which Seurat joins to a
  cluster drawn at random. Against all of the chain's seeds: PBMC RNA 0.92, ATAC 0.90, joint 1.00;
  CAT-ATAC 0.73, 0.84, 0.92; HIV 0.78, 0.76, protein 0.80, joint 0.87 (the chain's own pairs 0.91,
  0.89, 1.00; 0.71, 0.83, 0.91; 0.75, 0.73, 0.78, 0.86).
- End to end on PBMC with matched seeds (five a side): RNA 0.69, ATAC 0.86, joint 0.85 against
  the chain's runs (the chain's own pairs 0.79, 0.87, 0.86), and the same for pairs with the same
  seed: there the graphs are not the chain's, because the embeddings are the suite's.
- Known not to match, or not covered: exactly tied gains on small graphs (the 6 of 1,300);
  weighted graphs (Seurat hands over none; not checked); the order of two clusters of the same
  size (the library's own; Seurat's labels also start at 1, the suite's at 0); other versions of
  the library (the Python packages leidenalg 0.10.2 and 0.12.0 return another partition than
  leidenbase 0.1.35 in 9 and 182 of 200 cases).
- Record: per clustering `engine` = `seurat5`, `generator`, `seed`, `iterations`; the
  `cluster_compat_not_reproduced` list says what can differ.
- Tests: unit tests `leiden_seurat5_returns_the_librarys_partitions` and
  `leiden_seurat5_engine_options`; in `tests/python/test_graph_cluster_compat.py`, Seurat's labels
  on the 150-cell reference graph and the library's labels for ten seeds on a 400-cell neighbour
  graph. `validation/leiden_seurat5/` has the scripts that wrote the partitions.

### New option: a second Leiden engine (`run --leiden-engine reference`), set by `--cluster-compat seurat5`

- The default is not changed: `--leiden-engine gve` is the engine of the previous build, and
  without the new option the tables and peak files of a run are those of the previous build
  byte for byte, every matrix, graph and label in the output object is equal, and the run
  record has no new entry.
- `--leiden-engine gve|reference` (default `gve`). `reference` is the Leiden algorithm of the
  networkanalysis package of the algorithm's authors (CWTS, Leiden University; Java, MIT,
  release 1.3.0), translated to C++: fast local moving from a queue in random order, randomised
  refinement inside each cluster, aggregation on the refinement, 10 iterations that each start
  from the previous result, randomness 0.01. It maximizes the objective the cluster options
  select, as the first engine does. It applies to every Leiden clustering of the run: the
  modalities, the joint graph and the tile clusters used for peak calling without RNA.
- Seed and threads. The engine's generator is MT19937 seeded with `--seed` itself (0 is read as
  1, as Seurat does with `random.seed`), the same for every clustering of the run. It runs on
  one thread and returns one result per seed whatever `--threads` is. `--cluster-parallel yes`
  is refused with it, and `--leiden-rounds` is not read by it.
- `--cluster-compat seurat5` sets `--leiden-engine reference` beside its other options (among
  them `--knn-method annoy`, see the next entry).
  `--cluster-compat seurat5 --leiden-engine gve` gives the clusters of the previous build for
  that value.
- Translation checked against the Java program (release jar, `java.util.Random` on both sides):
  the cluster of every vertex is the same after each of ten iterations on 191 small graphs
  (unit weights and weights, with and without self-edges, 10 or 20 seeds) and on the ten
  neighbour graphs of the reference chain's runs (2,822 to 10,687 cells, 100 seeds).
- Agreement with Seurat's Leiden library on the same graph and objective (R with exact
  neighbours, 100 seeds a side, ten graphs): the engine against the library agrees as two seeds
  of the library do (mean ARI 0.71 to 0.99 against 0.70 to 0.99 for the library's own pairs, each
  graph within 0.01), its modularity has the library's distribution (0 to 2 of 100 runs below
  the library's lowest, where the first engine has 0 to 15), and for the same seed it returns
  the library's partition in 23, 14 and 80 of 100 seeds on the three PBMC graphs and in 0 to 2
  of 100 on the others. The first local-moving pass is the library's for a seed; the refinement,
  the numbering of aggregate vertices and the end of an iteration are the package's and differ
  from the library's (found from the library's documentation and by running it; its source was
  not read).
- Against the chain's own calls on the same embeddings and, with Annoy neighbours, the same graphs,
  ten seeds a side (the chain's own seed pairs in brackets; the first engine after the semicolon):
  PBMC RNA 0.92 (0.91; 0.85), ATAC 0.89 (0.89; 0.90), joint 1.00 (1.00; 0.97); CAT-ATAC 0.73
  (0.71; 0.71), 0.85 (0.83; 0.83), 0.92 (0.91; 0.90); HIV 0.75 (0.75; 0.73), 0.75 (0.73; 0.73),
  protein 0.81 (0.78; 0.78), joint 0.87 (0.86; 0.80). The end-to-end figures of the entries below
  were measured with the first engine.
- Stored edges of weight zero are not handed to the engine (they do not enter the objective).
- Record: `params.resolved.leiden_engine` when a cluster option is given; per clustering
  `engine`, `generator`, `seed`, `iterations`, `randomness`. The `cluster_compat_not_reproduced`
  list says what differs from the library with the engine in use.
- Third-party code: the translated algorithm is in `third_party/cwts_networkanalysis/` with the
  package's MIT licence and a record of the repository, release, commit and what was
  translated; `THIRD_PARTY_LICENSES.md` and `licenses/CWTS-networkanalysis-MIT.txt` carry the
  notice.
- Tests: unit tests `leiden_reference_generator_is_java_util_random`,
  `leiden_reference_returns_the_java_programs_partitions` and
  `leiden_reference_engine_record_and_edges`; `tests/python/test_graph_cluster_compat.py` for
  the option. `validation/leiden_reference/` has the driver of the Java program and the script
  that wrote the test partitions. `msa_graph_compat_probe engine=reference` runs the engine on
  supplied embeddings or a supplied graph.
### New neighbour method: Annoy as Seurat calls it (`run --knn-method annoy`); the two Seurat compatibility values use it

- The default is not changed: without `--knn-method annoy`, `--cluster-compat seurat5` or
  `--joint-compat seurat5` the tables and peak files of a run are those of the previous build
  byte for byte, every matrix, graph and label in the output object is equal, and the run
  record has no new entry apart from `annoy` in the list of vendored components.
- **Changed: `--cluster-compat seurat5` and `--joint-compat seurat5` now also set `--knn-method
  annoy --annoy-trees 50 --annoy-search-k 0`**, so their neighbour lists are the ones Seurat
  computes. Runs with either value give other graphs and clusters than the previous build;
  `--knn-method exact` beside the value gives the previous build's results. `--knn-method` is
  one option for the whole run, so either value sets it for the neighbours of every modality
  and for the joint analysis.
- `--knn-method annoy`: Annoy's approximate search (Spotify, Apache-2.0; release v1.17.3
  vendored in `third_party/annoy`, the release RcppAnnoy 0.0.22 bundles) used as Seurat 5.3.0
  uses it: Euclidean metric, single-precision rows added in cell order, Annoy's default seed,
  queries by vector. `--annoy-trees` (default 50) is the number of trees, `--annoy-search-k`
  (default 0) the number of items a query collects before ranking; 0 is Annoy's default, items
  asked for x trees. Both need `--knn-method annoy`.
- The lists do not depend on `--threads` or `--seed`: the index is built on one thread from
  Annoy's fixed default seed, and queries, which run in parallel, only read it. The file that
  includes Annoy is compiled without fused multiply-add and with Annoy's AVX paths off, so that
  the lists are the same whatever `-march` a build uses.
- `--knn-k` keeps its meaning (other cells only): the search asks for `--knn-k` + 1 items and
  takes the cell out. In the joint analysis with a Seurat option, each modality is searched
  twice as Seurat does (20 and 200 items at the compatibility values; the first item of each
  list is left out), and the distance to the first neighbour is the single-precision distance
  Annoy returns.
- Checked against Seurat as it runs, on the embeddings of the R reference chain's runs (PBMC,
  CAT-ATAC, an HIV sample with three modalities): every neighbour list is Seurat's, cell for
  cell and in order (21 searches: 15, 20 and 200 items for seven embeddings); the SNN graphs
  and `wsnn` have the edges of the graphs the chain stored; modality weights agree to 5e-15 and
  the weighted neighbours are the same cells in the same order in every row.
- Cluster agreement (ARI) with the chain's own calls on the same embeddings, ten seeds a side,
  beside the chain's own seed pairs and, after the semicolon, the previous build with exact
  neighbours: PBMC RNA 0.85 (0.91; 0.86), ATAC 0.90 (0.89; 0.90), joint 0.97 (1.00; 0.97);
  CAT-ATAC 0.71 (0.71; 0.70), 0.83 (0.83; 0.82), 0.90 (0.91; 0.90); HIV 0.73 (0.75; 0.75), 0.73
  (0.73; 0.71), protein 0.78 (0.78; 0.71), joint 0.80 (0.86; 0.76). The graphs are now the
  chain's, so the rest is the Leiden step: PBMC RNA, the PBMC joint clusters and the HIV joint
  clusters stay below the chain's own seed pairs.
- End to end on PBMC with the chain's cells and `--peak-compat signac`, five seeds a side,
  against the chain's runs: RNA 0.67, ATAC 0.87, joint 0.83 (the chain's own seed pairs 0.79,
  0.87, 0.86; with exact neighbours 0.66, 0.85, 0.84). The suite's embeddings are not the
  chain's, so end to end the neighbour method moves the figures by less than a seed does; RNA
  stays below the chain's own pairs for a reason upstream of the neighbours.
- Unchanged behaviour, checked on PBMC (seed 0, `--umap no`) against the previous build: with
  the defaults 39 of 42 output files are byte-identical and the other three (the output object,
  the run record, the stage timings) differ only in timings, paths, the source revision and the
  new `annoy` entry; no matrix, graph, label or embedding differs. The same holds for both
  compatibility values with `--knn-method exact` against the previous build's two values.
- Not reproduced: cells with an identical cell before them (Annoy lists equal distances in
  cell order; see `METHODS.md`), and everything listed for the two values below except the
  neighbour search.
- Record: `params.resolved.annoy_trees`, `annoy_search_k`, `annoy_search_k_rule` and
  `annoy_seed` when the method is annoy; `results.*.neighbors.knn_method` names the search;
  `results.wnn.predicting_search`, `candidate_search` and `nearest_distance` under annoy;
  `build.dependencies.annoy`.
- Tests: unit tests `annoy_lists_hold_the_cell_and_do_not_depend_on_threads`,
  `annoy_identical_rows_come_in_cell_order` and `wnn_annoy_makes_two_searches`; ctest
  `graph_cluster_compat` now also compares with neighbour lists, weights and weighted
  neighbours written by Seurat 5.3.0 with its own annoy search on constructed embeddings
  (600 cells, and a lattice with equal distances and identical cells).
  `msa_graph_compat_probe` has `knn=annoy`, `trees=`, `search_k=` and `mode=lists`.
- Licence: `THIRD_PARTY_LICENSES.md` has the entry, the copyright notice and the text of the
  Apache License 2.0; `third_party/annoy/VENDORED.txt` the tag and commit.

### New options: neighbours, clustering and the joint graph as Seurat 5 runs them (`run --cluster-compat seurat5`, `run --joint-compat seurat5`)

- The default is not changed: without the new options the tables and peak files of a run are
  those of the previous build byte for byte, every matrix, graph and label in the output object
  is equal, and the run record has no new entry.
- `--cluster-compat none|seurat5` (default `none`). `seurat5` sets the single options below to
  what Seurat 5.3.0 does in `FindNeighbors(k.param = 15)` and `FindClusters(algorithm = 4)`;
  each can also be given by itself and overrides the compatibility value:
  - `--knn-k 14`. Seurat's `k.param` counts the cell itself; `--knn-k` counts the other cells.
  - `--graph snn` (existing): shared-neighbour graph, Jaccard index, edges under 1/15 removed.
  - `--cluster-weights graph|unit` (default `graph`). `unit`: Leiden and Louvain count every
    edge 1. Seurat calls its Leiden library without edge weights.
  - `--cluster-self-loops no|yes` (default `no`). `yes`: each cell has an edge of weight 1 to
    itself in the clustering objective, as the diagonal of Seurat's SNN matrix; it adds 1 to
    every degree of the null model.
  - `--cluster-singletons keep|merge` (default `keep`). `merge`: a cluster of one cell joins
    the cluster with the highest mean graph weight to that cell (Seurat's `group.singletons`);
    a tie goes to the largest cluster, where Seurat draws one at random.
  - `--knn-method annoy --annoy-trees 50 --annoy-search-k 0` (added afterwards; see the section
    above).
- `--joint-compat none|seurat5` (default `none`). `seurat5` sets four single options to what
  `FindMultiModalNeighbors(k.nn = 20, knn.range = 200)` does:
  - `--wnn-bandwidth knn-mean|snn-far` (default `knn-mean`). `snn-far`: the kernel bandwidth
    is the mean distance to the `--wnn-k` cells with the lowest non-zero Jaccard index of
    neighbour sets.
  - `--wnn-scores mean-cross|pairwise` (default `mean-cross`). `pairwise`: one score per other
    modality, limited to 200; a modality's weight is the sum of exp(score) over its scores
    divided by the sum over all. The two rules differ with three or more modalities, and by
    the limit with two.
  - `--wnn-k-counts-self no|yes` (default `no`). `yes`: the cell is one of the `--wnn-k`
    neighbours and of the `--wnn-k-range` candidates, so 19 other cells predict and 199 are
    candidates per modality at the default values.
  - `--wnn-graph fuzzy|snn` (default `fuzzy`). `snn`: shared-neighbour graph of the weighted
    neighbour lists (Jaccard index, edges under 1/15 removed, a cell not in its own list),
    Seurat's `wsnn`.
  - `--knn-method annoy --annoy-trees 50 --annoy-search-k 0` (added afterwards; see the section
    above).
- `--resolution` and `--leiden-rounds` are not set by either value. The cluster options apply to
  the joint clustering as well, so the reference chain's joint clusters need both values.
- Checked on the embeddings of the R reference chain's runs (PBMC, CAT-ATAC, an HIV sample with
  three modalities), with exact neighbours on both sides (`--knn-method exact`): the SNN graphs, the modality weights, the
  weighted neighbours and the joint graph are Seurat's (same edges, same neighbour lists, weights
  to 4e-15), and the modularity the Leiden library reports for its partitions equals the
  objective the options select, to 4e-13 on 185 partitions.
- Cluster agreement (ARI) with the chain's own calls on the same embeddings, with exact
  neighbours in the suite (the figures with annoy are in the section above), ten seeds a side,
  beside the chain's own seed pairs: PBMC RNA 0.86 (0.91), ATAC 0.90 (0.89), joint 0.97
  (1.00); CAT-ATAC 0.70 (0.71), 0.82 (0.83), 0.90 (0.91); HIV 0.75 (0.75), 0.71 (0.73),
  protein 0.71 (0.78), joint 0.76 (0.86). End to end on PBMC with the chain's cells and
  `--peak-compat signac`, five seeds a side: ATAC clusters 0.85 and joint clusters 0.84 against
  the chain's runs (0.67 and 0.68 without the two values; the chain's own seed pairs 0.87 and
  0.86), RNA clusters 0.66 with or without them (the chain's own 0.79).
- Not reproduced, and listed in the run record: the Leiden library's own moves and R's random
  stream, the random draw among tied clusters for a one-cell cluster, and the distance Seurat
  stores with a weighted neighbour. Seurat 4 is not covered. See `METHODS.md`. (Seurat's
  approximate neighbour search was on this list; the section above adds it.)
- Record: `params.resolved.cluster_compat`, `cluster_weights`, `cluster_self_loops`,
  `cluster_singletons`, `joint_compat`, `wnn_bandwidth`, `wnn_scores`, `wnn_k_counts_self`,
  `wnn_graph` and the two `*_not_reproduced` lists, when one of the options is given; per
  clustering `edge_weights`, `self_loops`, `singletons`; `results.wnn` the rules used.
- Tests: unit tests `snn_graph_with_and_without_self_matches_bruteforce`,
  `clustering_graph_options`, `group_singletons_joins_one_cell_clusters` and
  `wnn_options_against_the_default_path`; `tests/python/test_graph_cluster_compat.py` (ctest
  `graph_cluster_compat`) with reference files written by Seurat 5.3.0 on constructed
  embeddings. `msa_graph_compat_probe` runs these steps on supplied embeddings or a supplied
  graph for comparisons with another tool.

### Fixed: the UMAP steps stalled when they had fewer CPUs than threads (`run --umap yes`)

- What was wrong: in umappp's layout optimization every thread that waits for work keeps its
  CPU in an empty loop. When the step had fewer CPUs than `--threads` (a CPU set smaller than
  the thread count, or one other busy process on one of its CPUs), a thread with work got a CPU
  only at the end of another thread's time slice. `rna_umap`, `atac_umap` and `wnn_umap` then
  took minutes instead of seconds. On PBMC (2,857 cells, 1.8 s per step): 163 s with 8 threads
  on 8 CPUs of which one also ran a busy single-threaded process, and about 9 minutes
  (projected from the first 80 s) with 12 threads on 7 CPUs.
- No result was affected. The layout does not depend on when a thread runs; a stalled step
  ends with the layout of an undisturbed one.
- The change: a waiting thread yields its CPU after 4,096 checks. This is a local change to the
  vendored umappp (`third_party/umappp/MODIFICATIONS.md`, `umappp_local.patch`); the run record
  now names umappp as modified. The two cases above take 2.1 s and 2.4 s.
- UMAP coordinates are unchanged byte for byte for the same seed and thread count: RNA, ATAC and
  joint layouts on PBMC with 8 threads (seed 0, with and without the doublet step) and 12
  threads (seeds 0 and 1). Every array of the analysis objects is identical. The objects
  differ only in what they record about the run: times, memory figures, paths, host load, the
  number of threads the peak caller gave a group, the source revision and the umappp entry.
- Test: `umap_finishes_with_fewer_cpus_than_threads` (unit): eight threads on two CPUs; 19 s
  and a failure before, 0.05 s after.
- With an earlier build: give the `run` stage at least as many CPUs as `--threads` and keep
  other busy processes off them, or pass `--umap no`. No environment variable changes the
  waiting (it is not an OpenMP loop). A stalled step shows in `stage_timings.tsv` as a UMAP row
  of minutes whose CPU time divided by its wall time is one or more below `--threads`.

### DoubletFinder RNA compatibility

- `--doublets doubletfinder` and `--doublet-compat doubletfinder` add native
  DoubletFinder scoring, parameter sweeps, homotypic adjustment and ranked calls.
  Single options override the preset; resolved values are recorded.
- Uses the CC0 DoubletFinder 2.0.6 procedure and Seurat's MIT Louvain implementation
  for homotypic annotations. R-compatible random initialization, parent/subset
  sampling, PCA starting vectors and singleton draws replace the initial native
  stream. The inverse-normal and PCA iteration paths still differ numerically.
- Adds a selectable DoubletFinder step to the R reference chain. The existing
  five-run scDblFinder step remains available without aggregation changes.
- The suite default remains iterative-xgb with five runs. Existing caller paths
  are unchanged. See `METHODS.md` and `validation/doubletfinder_compat/` for scope
  and measured agreement; selecting compatibility does not assert identical calls.
- The initial exact-feature and five-seed cross-tool acceptance checks do not
  fully pass. See the [validation report](../validation/doubletfinder_compat/RESULTS.md)
  for numerical cutoff differences and pairs outside the reference range.
- Subsequent [same-seed checks](../validation/doubletfinder_compat/RNG_MATCH.md)
  isolate the remaining numerical differences after matching random draws.
- Reuses DoubletFinder scratch storage, reserves artificial-count capacity, and
  replaces heap-based neighbor-prefix sorting with exact partitioning followed
  by sorting. The [optimization report](../validation/doubletfinder_compat/OPTIMIZATION.md)
  records profiling, timings and checks against the preceding native version.

### Scrublet 0.2.3 RNA compatibility

- `--doublet-compat scrublet` selects package defaults in native C++, with
  overridable `--doublet-*` options and resolved values in the run record.
- Adds normalized-count gene filtering, V-score selection, population variance
  scaling, package rounding, score errors and the package minimum threshold.
  Failed automatic thresholds produce unclassified cells with retained scores.
- Random draws, exact neighbors and the PCA solver remain native; differences
  are recorded. Scanpy's different preprocessing is documented, without a preset.
- The default iterative caller, its five repeats, and the old Scrublet path
  without new options are unchanged. See `METHODS.md` for the options and scope.


### New option: peak calling as Signac's `CallPeaks` does it (`run --peak-compat signac`)

- The default is not changed: without the new options the per-group peak files, the merged
  peaks and everything computed on them are those of the previous build, byte for byte.
- `--peak-compat none|signac` (default `none`). `signac` sets five single options to what
  Signac's `CallPeaks` does with groups of cells; each can also be given by itself and
  overrides the compatibility value:
  - `--peak-pileup fragment|shifted-tag` (default `fragment`). `shifted-tag` is MACS3's
    single-end reading of the group's fragments as a BED file (`-f BED --nomodel --shift -100
    --extsize 200`): one tag per fragment at its start coordinate, covering start-100 to
    start+100.
  - `--peak-merge fixed-width|union` (default `fixed-width`). `union` joins called intervals
    of any groups that overlap or touch (GenomicRanges `reduce`).
  - `--peak-mito-fragments exclude|include` (default `exclude`).
  - `--peak-min-length 0` and `--peak-max-gap 0`: with `shifted-tag`, 0 selects MACS's own
    default (the extension size, 200, and the tag size MACS detects from the first ten rows).
- What the Signac command does differently from the default pile-up: it uses one end of each
  fragment (the start coordinate; the end coordinate and the bases between the ends are not
  piled up), and tags at one position are counted once, whether the fragments come from one
  cell or from different cells (MACS's default `--keep-dup 1`; the duplicate count is not
  read). The groups' peaks are joined, not ranked and trimmed to one width, and mitochondrial
  fragments and peaks are kept.
- The threshold and the genome size are not set by the compatibility value: they stay
  `--peak-pvalue`/`--peak-qvalue` and `--peak-gsize`. `CallPeaks` without further arguments
  uses MACS's q < 0.05 and 2.7e9. The options can be set in a compatibility spec (`native`:
  `peak-compat`).
- The caller is RapidMACS's single-end BED path, in the pinned revision (v1.0.2); the library
  is not changed. With the cells and groups of a Signac 1.15.0 run (MACS3 3.0.3, `--pvalue
  1e-5`, `-g 2913022398`) on an HIV sample and on PBMC, every per-group narrowPeak file and
  summits file (197,786 and 224,791 rows) is byte-identical to MACS3's, and the merged peaks
  are the same intervals as Signac's (30,568 and 53,607). See `METHODS.md`.
- Record: `params.resolved.peak_compat`, `peak_pileup`, `peak_merge`, `peak_mito_fragments`;
  `results.peaks.compat`, `pileup`, `merge_method` and, with `shifted-tag`, the tag settings
  and per group `n_tags`, `n_tags_after_duplicate_rule`, `tag_size`, `min_length`, `max_gap`.
- Tests: unit tests `merge_union_joins_overlapping_and_touching_intervals` and
  `peak_pileup_shifted_tag`; `tests/python/test_peak_compat_signac.py` (ctest
  `peak_compat_signac`): on a constructed fragment file the per-group narrowPeak files equal
  those of the original MACS3 3.0.3 with Signac's command byte for byte, the merged peaks are
  the union of the groups' intervals, the default is unchanged, single options override the
  compatibility value, and other fragment ends, other duplicate counts and copies of every
  fragment in another cell give the same peaks.

### Changed default: peak calling counts each fragment once (`run --peak-fragment-weight`)

- Peak calling handed every fragment to the caller with its duplicate count (the number of
  read pairs with that fragment, column 5 of a fragment file), which is how MACS3 reads FRAG
  input. A fragment sequenced n times weighed as n fragments, so a library with many
  duplicates piled up more signal from the same fragments and gave more peaks.
- `--peak-fragment-weight once|duplicate-count` (default `once`) selects the weight.
  `once` hands every fragment over with a count of 1, the equivalent of `macs3 callpeak -f
  FRAG --max-count 1`. `duplicate-count` is the earlier behaviour and gives the earlier
  per-group peak files, merged peaks and everything after them byte for byte. The option can
  be set in a compatibility spec (`native`: `peak-fragment-weight`).
- With `once` the peak set changes, and with it everything computed on peaks: the peak
  matrix and `tables/peaks.tsv`, the fraction of fragments in peaks, peak markers, the ATAC
  embedding and clusters, the joint graph and clusters, and in the later stages motif
  activity, peak-gene links and the accessibility tests. The size of the change follows the
  duplicate level of the library.
- Not changed: RNA, protein and gene-activity results up to the cluster labels, fragment QC and
  TSS enrichment. The matrices of this layer count a fragment once under either value, as
  before. The peaks and the peak matrix that `multiomics count` makes before this layer runs
  are not touched by the option.
- The count is set where the fragments are streamed to the caller. RapidMACS's own cap is not
  used; from RapidMACS v1.0.2 it gives the same peaks and summits (see `METHODS.md`).
- Record: `params.resolved.peak_fragment_weight`; `results.peaks.fragment_weight` and
  `fragment_weight_definition`; per group `pileup_count_sum` and `duplicate_count_sum` beside
  `n_fragments`. The same fields are in `uns/peaks` of the ATAC modality.
- Tests: unit test `peak_fragment_weight` (on a constructed fragment set, `once` gives the
  narrowPeak file of the set with every count set to 1; `duplicate-count` gives the file of
  the set with each fragment repeated by its count, and the number of peaks and the intervals
  recorded from the parent commit) and `tests/python/test_peak_fragment_weight.py` (the option
  through `run`: default, record, per-group and merged peak files, the peak matrix, QC columns
  and an invalid value).

### Changed default: perturbation effect tables test detected features only (`perturbation --effect-compat`)

- The effect tables (`tables/<modality>_perturbation_effects.tsv`) tested every feature
  with the Wilcoxon test and BH over all features. Without a detection filter, a feature
  with a count in one target cell and in no control cell gets a normal-approximation P
  far below its exact probability, and such features were called for small target groups.
- A feature is now tested only when it is detected in a minimum fraction of the cells of
  either arm and in a minimum number of cells of either arm and, for RNA and protein,
  when its absolute log2 fold change reaches a threshold. `--effect-compat
  seurat5|seurat4` (default `seurat5`) sets the fraction (0.01 or 0.1), the threshold
  (0.1 or 0.25) and the fold change of the RNA `effect` (`log2((sum(expm1(x))+1)/n)` or
  `log2(mean(expm1(x))+1)` difference; it was the second) to the documented `FindMarkers`
  parameters of that Seurat release, and adds a floor of 10 or 3 detecting cells.
  `--effect-min-pct`, `--effect-min-feature-cells` and `--effect-logfc` override single
  values.
- The cell floor is the suite's, not Seurat's: Seurat applies its cell-count rule only to
  its Poisson and negative binomial tests. `--effect-min-feature-cells 0` gives Seurat's
  own behaviour, in which a feature seen in one or two cells of a small target group is
  tested.
- Accessibility is tested by default with the LR test of the peak markers
  (`--effect-atac-test lr`): target against control cells, log depth as covariate, raw
  peak count as predictor, detection in 5% of the cells and in three cells of either arm
  under both sets (`--effect-atac-min-pct`, `--effect-atac-min-feature-cells`), no
  fold-change threshold. `z` is the signed square root of the LR statistic.
  `--effect-atac-test wilcoxon` keeps the Wilcoxon test.
- Tables: features that are not tested are no longer listed. The twelve columns keep
  their names and order. `padj` is now BH over the features of the comparison that pass
  the detection rules; a feature dropped by the fold-change threshold only stays in that
  family with P = 1. New columns at the end: `pct_target`, `pct_control`,
  `padj_bonferroni` (P times the number of features of the modality, capped at 1) and,
  for accessibility, `coefficient`, `standard_error`, `statistic`, `test_valid`,
  `fit_status`.
- Record: `params.effect_*` (the set and every resolved value);
  `results.effects.<modality>` with the test, the rules and `per_comparison` (dropped by
  each rule, tested, `bh_family`, called at 0.05 by BH and by Bonferroni, called with no
  detection in one arm). `results.effects.<modality>.comparisons` is unchanged.
- `--effect-compat seurat4 --effect-min-pct 0 --effect-min-feature-cells 0 --effect-logfc 0
  --effect-atac-test wilcoxon` gives the earlier tables: the twelve columns equal those of
  the earlier default value for value.
- Mixscape (classes, its DE genes, signature, LDA) does not use these options and is
  unchanged. `multiomics count` runs the stage with the default set. The method and its
  differences from Seurat and Signac are in `METHODS.md`.

### Changed default: a vertex sweep ends the Leiden rounds (`run --leiden-rounds until-stable`)

- With `--leiden-rounds until-stable` (the default), every Leiden clustering now ends with one
  sweep that moves single cells to a neighbouring cluster while a move raises modularity,
  starting from the partition the rounds kept. The sweep's partition is kept only when its
  modularity is higher. The rounds could leave a few per cent of cells with such a move.
- Cluster labels change for most data sets, and with them everything computed from clusters
  (cluster-based peak calling and so the peak set and matrix, markers, WNN results and anything
  that reads the cluster columns). Modularity is never lower than without the sweep on the same
  graph and seed. The sweep adds no cluster.
- `--leiden-rounds 1` is unchanged: no sweep, the same labels and the same record.
- Labels stay deterministic for a given graph and seed and the same at any `--threads`.
  `--cluster-parallel yes` makes the sweep too, sequentially, and is still not deterministic.
- Record, for each clustering made with `until-stable`: `vertex_sweep` with `kept`,
  `cells_moved`, `modularity_before`, `modularity_after`, `n_clusters_before`,
  `n_clusters_after` and `iterations`. `modularity` and `n_clusters` are those of the kept
  partition; `passes` and `iterations` stay those of the kept library call. The earlier fields
  are unchanged. The method is in `METHODS.md`.

### Changed default: Leiden restarts until stable (`run --leiden-rounds`)

- Every Leiden clustering of `run` (RNA, ATAC, protein, WNN, and the tile clusters used for
  peak calling without RNA) now runs to convergence and restarts from its result until
  modularity stops improving, keeping the best partition (`--leiden-rounds until-stable`,
  the default). It was one call with the library's default settings. `multiomics count`
  runs the analysis stage with this default; there the option is set through an analysis
  spec (`native`: `leiden-rounds`).
- Cluster labels change, and with them everything computed from clusters: cluster-based
  peak calling (`--peak-calling cluster`, the default, takes its groups from the RNA
  clusters or the tile clusters) and so the peak set, the peak matrix and every ATAC and
  WNN result; markers and peak markers; anything downstream that reads the cluster
  columns. Modularity is higher, never lower, than with one call on the same graph and
  seed. Cluster numbers change by a few in either direction.
- `--leiden-rounds 1` gives the earlier labels: on the same input, the tables and the
  object's arrays equal those of the earlier default byte for byte.
- For a given graph and seed the labels are deterministic and the same at any `--threads`,
  as before. `--cluster-parallel yes` is still not deterministic.
- Record, for each clustering (`results.<modality>.clusters`, `results.wnn.clusters`,
  `results.tile_first_pass.clusters`): `rounds_mode`, `rounds`, `round_modularity` and
  `round_n_clusters` (one value per round; the last round is the one that brought no
  gain), `round_kept`, `settings`, `restart_cap` and `restart_cap_hit`, and
  `one_round_modularity`, `one_round_n_clusters` and `one_round_kept` for the one-call
  result the default is compared with. The earlier fields are unchanged; `passes` and
  `iterations` are those of the call whose partition was kept.
  `params.resolved.leiden_rounds` holds the option.
- Louvain and k-means are unchanged. The method and the comparison with leidenalg are in
  `METHODS.md`.

### Changed: peaks with counts in one arm only get a P value (`run --atac-markers lr`, `differential --method da-lr`)

- A peak with a count > 0 in one arm only (in no cell of the group, or in no cell outside it)
  had no P value: `test_valid` false, `fit_status` `separation` (`iteration_limit` when every
  cell with a count had a high one). It now has the LR statistic and P value of the limiting
  likelihood, with `fit_status` `separation_limit` and `test_valid` true. The coefficient is
  now missing, like the SE, because the estimate is infinite (it held the last iterate as a
  diagnostic); `z` takes its sign from the arm. In `differential`, `separation` and
  `coefficient_boundary` are set for these rows.
- These rows are now ranked by P value, can appear in `tables/markers_atac.tsv`, and count
  in the significant totals. The chi-square reference for an infinite estimate follows
  common practice in R's `glm`-based tests and is not asserted to be calibrated; filter on
  `fit_status` to leave the rows out.
- Every other row keeps its coefficient, SE, statistic and P value. Its `padj` is equal or
  smaller: the rows that had no P value were already in the BH denominator as P=1, and now
  rank with their own P values.
- Still without a P value: a constant or aliased peak (`rank_deficient`), and a peak of this
  kind whose zero-count cells do not give a regular fit (it keeps the status of the full
  fit, `separation` as a rule).
- Record: `separation_limit` and `invalid_by_status`, per group and in total
  (`results.markers.atac`); `n_separation_limit_tests` and `invalid_tests_by_status`
  (`differential`). `invalid` and `n_invalid_tests_retained` no longer include these rows.
- These rows skip the fit that diverged, so the peak-marker stage is faster where there are
  many. The method is in `METHODS.md`.

### Changed: the guide-target association test (`differential --method sceptre`, `association`)

RapidGLM is pinned at the release `v1.3.0`. Other methods of `differential` are unchanged.

- **P-values differ from earlier builds as two seeds differ.** A pair's random draws now
  depend on the seed, its feature name and its target only (`--stream-keys identity`, the
  default), not on its place in the list. A pair's row is therefore the same wherever it is
  listed, whatever else is requested and in any order of features or targets. As before, it
  does not depend on the thread count. Discoveries can change at the margin.
- **Adjusted p-values use the tested family.** They are computed within each family over the
  pairs that pass pair QC (`--adjustment-family tested`, the default). A pair that fails pair
  QC, or names a feature that is not in the object, has no adjusted p-value (`NA`); it had 1.
  With pairs that fail pair QC in a list, adjusted p-values are smaller than before and more
  pairs can be discoveries. The adapter no longer adjusts this method itself.
- `--stream-keys position --adjustment-family listed` gives the tables of earlier builds
  (RapidGLM 1.2.0) byte for byte.
- **Targets against every feature, without a list:** `differential --method sceptre --targets
  FILE` (`target`, `kind`) in place of `--pairs`. Every feature with a nonzero count in at
  least `--min-nonzero` cells is requested. The table holds the pairs that pass pair QC, with
  the rows a list of them gives; `tables/ID.tally.tsv` counts every requested pair by target
  and kind (`requested`, `passing`, `few_treatment`, `few_control`). `--leave-out FILE` names
  pairs that are not requested. It needs identity keys and takes no `--checkpoint-dir`.
- **The association stage requests its discovery and negative-control pairs this way.** It no
  longer writes `pairs/<modality>.tsv`, and each of these tests' tables now holds the tested
  pairs only: a pair that failed pair QC has no row and is counted in
  `association_<modality>/tables/association_<modality>.tally.tsv`; a pair that passed pair
  QC and whose test then failed keeps its row, with the reason in `fit_status`. The
  positive-control family and a supplied pairs file are still lists, with a row for every
  pair. A positive pair is still left out of the discovery family.
- Records. `differential`: `params.resolved.sceptre.stream_keys`, `adjustment_family` and
  `request`; `results.pairs_requested`, `pairs_passing_pair_qc` and `family_size` by kind,
  `null_fits`; with `--targets` also `features_requested`, `pairs_left_out` and
  `pairs_failed_pair_qc_by_reason`. `association`: `stream_keys` and `adjustment_family`;
  for each test `request`, `pairs_failed_pair_qc_by_reason` and
  `by_family.<kind>.family_size`; for a test without a list `pairs_left_out`, `leave_out`
  (the file of left-out pairs, when there are any), `tally` and `tally_sha256` in place of
  `pairs` and `pairs_sha256`. Pairs requested, tested and failed, discoveries and the targets
  without a tested pair are reported as before.

### Changed default: peak-gene links follow Signac's default rule (`regulatory --links yes`)

- `tables/peak_gene_links.tsv` now holds the links Signac's `LinkPeaks` returns by default,
  not every pair. A pair gets a background and a z-score only when its absolute correlation
  exceeds `--link-min-correlation` (default 0.05), and is returned when its one-sided normal
  p-value is below `--link-pvalue` (default 0.05). The table is much shorter, and so is
  `results.peak_gene_links` in the record.
- The every-pair table is `--link-min-correlation 0 --link-pvalue 1`: byte for byte the
  table of earlier builds. `count` with `[analysis] regulatory_links,yes` runs this step
  with the default cutoffs and has no setting for them; for the every-pair table, run
  `regulatory` with the two options.
- A returned pair's row is the same as in the every-pair table except for `padj`: the
  correlation, z, `pval` and background columns, and its `link` number, which is its place
  among the correlated pairs and so no longer runs 0, 1, 2, ... in the default table.
- `pval` is unchanged: the two-sided normal p-value. The rule compares its half, the
  one-sided value Signac reports, with `--link-pvalue`.
- `padj` is BH over every pair whose correlation was computed, a pair below the correlation
  cutoff counting as p = 1. It is no smaller than in the every-pair table. Signac applies
  no multiple-testing correction.
- A pair with an insufficient or constant background is returned only with
  `--link-pvalue 1`.
- Record: `params.link_min_correlation` and `link_pvalue`; `results.link_pairs_correlated`,
  `link_pairs_passing_min_correlation`, `link_pairs_returned`, `link_bh_family_size` and
  `link_rule`. `results.link_tested_pairs` is the number of pairs given a z-score; it equals
  the number of table rows only for the every-pair table.
- Differences from Signac that remain are in `METHODS.md`: the window is by peak midpoint,
  the minimum-cells comparison is `>=`, and the background draw is the suite's own.

### Changed default: the doublet caller of `run` and `count` is `iterative-xgb`

- `--doublets` now defaults to `iterative-xgb`, the native caller, with five averaged runs
  (`--doublet-runs 5`); it was `scrublet`. The results of `run`, and of `multiomics count`,
  which runs the analysis stage with these defaults, change wherever doublets are scored:
  the scores, the calls and the cells removed, and everything computed from the cells
  that remain.
- `--doublets scrublet` gives the earlier calls: on the same input, the tables and the
  object's arrays equal those of the earlier default. `supplied` and `none` are unchanged.
- With the default, scoring is before QC (`--doublet-stage pre-qc`) and per capture; the
  object has `doublet_score`, `doublet_class` and `predicted_doublet`, no
  `doublet_probability`, and `tables/cells_doublet_scoring.tsv` is written. The record
  shows the method and the runs for every run (`params.resolved.doublets`,
  `params.resolved.doublet_runs`).
- No fallback to another method. A build without the XGBoost option stops before reading
  any input and names `--doublets scrublet`. An input without an RNA modality stops after
  the inputs are loaded and names `--doublets scrublet` (ATAC scores, flags only) and
  `--doublets none`; the earlier default scored its ATAC counts and flagged cells.
  `--doublet-modality atac` and `--doublet-threshold gmm|minimum` now need
  `--doublets scrublet`. `--doublet-sim-ratio` defaults to 1 with `iterative-xgb` and to 2
  with `scrublet`, as before.
- A called cell with no RNA counts does not stop the run. `iterative-xgb` leaves it
  unscored: the cell is kept, with class `unscored` and a NaN score, and is not removed as
  a doublet. The other cells are scored without it, and get the scores and calls of the
  same input without that cell at the same expected doublet rate. A capture left with
  fewer than 100 cells that have counts is not scored. The record gives
  `n_unscored_zero_count_cells`, in total and for each capture, and the log has one line.
  Earlier, `--doublets iterative-xgb` stopped on such a cell (`iterative-xgb requires
  positive GEX depth per cell`). `op iterative-xgb` does the same as `run`: the cell's row
  has score `nan` and `False`. An input with no such cell gives the same tables and arrays
  as before this change.
- Captures with fewer than 100 cells are not scored, as before for `iterative-xgb`: their
  cells are kept with class `unscored` and a NaN score. The record now also gives
  `n_unscored_captures`, the capture's `n_cells` and a sentence under `unscored`, and the
  log has one line for them.
- Why: [METHODS](METHODS.md#doublets-predicted-doublets-removed-across-modalities).

### Changed default: run averaging in the native doublet caller (`iterative-xgb`)

- New option `--doublet-runs N` (1 to 25), in `run` and in `op iterative-xgb`. The caller
  runs N times per capture, averages each cell's score and applies the threshold rule once.
  Run 1 uses the capture's seed; later runs use seeds derived from it and the run number.
- The default is 5. `--doublets iterative-xgb` therefore gives different scores and calls
  than before, and runs the caller five times for each capture. `--doublet-runs 1` gives
  the earlier scores and calls, byte for byte.
- Why: a single run's calls depend on the seed. On the matched inputs of the September
  seed-stability study, five runs raise the overlap of the calls between seeds from 0.83 to
  0.92 (eight DOGMA-plex captures, pooled), 0.85 to 0.91 (HIV) and 0.88 to 0.94 (K562),
  and precision and recall against the hashtag-inferred labels do not fall. Three runs
  give 0.895, 0.89 and 0.92, just under 0.90 on two of the inputs. See
  [METHODS](METHODS.md#doublets-predicted-doublets-removed-across-modalities).
- Record: `params.resolved.doublet_runs` for every `iterative-xgb` run. With more than one
  run, each capture's record gains `runs` (the number of runs and, for each run, its seed,
  passes, threshold and call count); its `threshold` and `n_predicted_doublets` describe the
  averaged scores, and the per-run `passes`, `bootstrap` and `pca` entries move under
  `runs.per_run`. With one run the capture's record is unchanged.
- This entry left the default method at Scrublet; the entry above changes it.

### Changed default: motif collection (`regulatory`)

- `--motif-collection` now defaults to `jaspar2026-untrimmed`: the pinned 1,019-profile
  JASPAR 2026 CORE vertebrates non-redundant release in which 665 profiles are replaced by
  their immediate predecessor holding the same core counts plus the flank columns later
  trimmed (SHA-256 `cb31c69008215438ee3fe7cb0c784f310138c4671a25837a6a605fafe3507c27`).
  The other 354 profiles are unchanged. The unmodified release (previous default) remains
  available as `--motif-collection jaspar2026`.
- What the registered trimming study supports, and no more:
  - a definite coverage gain: strictly unscorable profiles fall from 222 to 45 of 1,019 on
    T1; for example HIC2, TCF7 and GATA1 regain scores at the strict threshold;
  - small or neutral specificity changes on scorable profiles: 7 of 9 lineage TFs
    improved, median AUROC change +0.008, below the pre-registered +0.02, and not always
    positive (PAX5 decreased on colon);
  - about 9% more scan time on T1.
- `--short-motif-policy strict` remains the default. `max-score` (legacy,
  motifmatchr-like), `summit`, `cluster` and `summit-or-cluster` remain explicit,
  experimental flags and are not validated.
- Results change for the 665 substituted profiles. Their feature IDs are the scanned
  predecessor IDs (for example HIC2 `MA0738.1`, PAX5 `MA0014.3`); the current JASPAR ID is
  kept in `jaspar_current_id`. Select profiles with `--motif-ids` by either ID. The 354
  unchanged profiles give byte-identical incidence in both collections.

### Added: provenance of the motif collection

- Motif feature metadata (`peak_motifs.h5ad`, `motif_scores.h5ad` and the `motif`
  modality): `jaspar_current_id`, `substituted`, `substituted_predecessor_id`,
  `flank_columns_added_left`, `flank_columns_added_right`, `flank_columns_added`, and
  `scorable`. Precomputed matches carry these columns forward.
- `run_record.json`: `results.motif_collection` (name, file, SHA-256 checked against the
  pin, source release SHA-256, swap-audit SHA-256, profile and substitution counts, and a
  table of every selected substitution) and `results.unscorable_motifs`.
- A bundled collection file that differs from its pinned SHA-256 is refused. The default
  collection requires its swap audit.

### Changed: unscorable profiles in enrichment

- Profiles that cannot reach the strict per-site tail were already unscored in chromVAR
  (missing scores) and excluded from motif Wilcoxon tests. `tables/motif_enrichment.tsv`
  now also reports them with `status` `unscorable` and missing fold and p-values, outside
  the BH family, instead of p = 1. The table gains a `status` column.

### New library code: the RNA chain as scanpy 1.11.5 runs it, for the same seed (the options of `run` are a later entry, above)

- Defaults and every existing option are unchanged: no existing source file is modified, and no
  stage calls the new routines. They are reached through the probe `msa_scanpy_compat_probe`; the
  options that will select them (`--rna-compat scanpy`, `--cluster-compat scanpy`,
  `--marker-compat scanpy` and their single options) are proposed at the end of `METHODS.md` and
  are the next step.
- New files: `include/msa/scanpy_rna.hpp` with `src/scanpy_rna.cpp`, `scanpy_pca.cpp`,
  `scanpy_neighbors.cpp`, `scanpy_markers.cpp` (normalize_total, log1p, highly_variable_genes in
  the flavours `seurat` and `seurat_v3`, scale, pca, the exact neighbour search, the graph scanpy
  stores, rank_genes_groups with Welch's t test and the Wilcoxon test, numpy's default argsort);
  `include/msa/numpy_random.hpp` with `src/numpy_random.cpp` (numpy's legacy `RandomState` and
  the three-word generator of umap-learn and pynndescent); `include/msa/pynndescent.hpp` with
  `src/pynndescent.cpp` (the approximate search scanpy uses from 8,192 cells). No library is
  vendored. Python is not needed at run time and no package output is read.
- Identical to scanpy, bit for bit, on identical inputs (PBMC 3k multiome RNA, 2,888 cells;
  CAT-ATAC RNA, 11,075 cells; 36,601 genes): normalize_total and log1p (4.8 and 24.9 million
  values); the default variable genes (means, dispersions, normalized dispersions, the selected
  genes); the `seurat_v3` means, variances and the 2,000 genes in their order; scale (12.6 and
  17.1 million scaled values); on scanpy's own embedding the neighbour lists and distances (exact
  search on PBMC, approximate search on CAT-ATAC for each of six seeds) and every graph weight;
  the rows, scores and fold changes of rank_genes_groups for both tests (439,212 rows per data
  set). numpy's generator: every value of every routine on 15 seeds x 9 sizes.
- To rounding: the embedding (7 of 144,400 and 25 of 553,750 single-precision values differ from
  scanpy's seed 0, where scanpy's own seeds 1 to 5 differ from its seed 0 in 6 to 10 and 21 to
  32); the standardized variance of `seurat_v3` (1e-12); P values (2e-13).
- End to end from the counts, with the library's own embedding in front of the search and the
  same seed, the lists, distances and graph weights were scanpy's in every run compared: PBMC
  (2,888 cells, seeds 0 to 5), CAT-ATAC (11,075 cells, approximate search, seeds 0 to 5), and the
  finished run of the Python reference chain on PBMC (seed 1; 2,718 cells and 23,064 genes after
  its filters),
  where the marker table of the chain's 11 RNA clusters (253,704 rows) is reproduced as well, in
  its order, with P equal to the nine digits it prints. The embedding values that differ did not
  change a single-precision distance in these runs; that is not guaranteed.
- Found by running the packages: scikit-learn's brute-force search returns single-precision
  distances for a single-precision embedding (the square root of the rounded squared distance);
  scanpy's stored self-distances are set to 0 before the graph is built; umap-learn's search for
  the kernel width runs in double precision whatever its source declares; scanpy's per-gene sums
  depend on the number of numba threads only when the sums are not exact (they are exact for
  single-precision values of a few thousand cells); pynndescent's lists depend on the seed and on
  `scanpy.settings.n_jobs` (3,524 of 9,000 cells get another list with 4 than with 1).
- Read from the packages' sources and not run on another machine: pynndescent's lists follow the
  rounding of two kernels in the order of the machine code numba generates for the processor (the
  order for AVX2 with FMA is reproduced; a processor with AVX-512 is expected to differ and is not
  covered), and numpy 1.26 sorts by another routine on processors with AVX-512, so the order of
  equal values (tied marker scores, tied variances) may differ there.
- Measured against scanpy's rules, the existing options are close but not the same values:
  `--rna-norm shifted-log` differs from `normalize_total(target_sum=1e4)` + `log1p` in 19% to 22%
  of the values, in the last place of single precision; `--graph fuzzy` has the edges scanpy
  stores and weights within 3e-6 (91% of them not bit-identical); `--knn-method exact --knn-k 14`
  returns scanpy's 14 cells in scanpy's order on PBMC (exact search in both), with 13% of the
  distances differing in the last place of single precision.
- Not reproduced: `batch_key` in `highly_variable_genes` (the tutorial's call), dense input of
  `normalize_total`, the single-precision ARPACK run of `pca` without `scale` (the library's
  embedding is inside scanpy's own seed-to-seed range there), Leiden as scanpy calls it, UMAP.
  `METHODS.md` has the tables and the full list.
- Tests: `scanpy_compat` (ctest; scanpy's values for constructed inputs, written by
  `validation/scanpy_compat/make_reference.py`) and the unit cases `numpy_random_*`, `scanpy_*`,
  `pynndescent_*`.

### New library code: the ATAC chain as SnapATAC2 2.8.0 runs it (no option of `run` yet)

- Defaults and every existing option are unchanged, and no stage calls the new routines. Two
  existing source files are touched, `include/msa/peaks.hpp` and `src/peaks.cpp`: the peak caller's
  tag path gets four fields whose defaults are the earlier call (`PeakCallOptions::tag_ends` =
  start, `tag_keep_duplicates` = false, `call_summits` = false, `min_fold` = 0), a parser for the
  first, and the fifth column of a peak file is kept (`NarrowPeak::score`). A replay of the PBMC
  run stage with a build of the previous commit and with this one gives the same results: at the
  suite's defaults 41 of 46 files are byte-identical and all 1,750 datasets of the output object
  are equal; with the Seurat-side compatibility values (the tag path of the peak caller among
  them; seed 1, from the cells before QC) 19 of 24 files and all 1,886 datasets. The files that
  differ are the log, the stage timings, the replay plan, and the record and the object in their
  entries for revision, paths and times. The routines are reached through the probe
  `msa_snapatac2_compat_probe`; the
  options that will select them (`--qc-compat snapatac2`, `--atac-compat snapatac2`,
  `--peak-compat snapatac2`, `--joint-compat snapatac2` and their single options) are proposed at
  the end of `METHODS.md` and are the next step.
- New files: `include/msa/snapatac2_atac.hpp` with `src/snapatac2_atac.cpp` (the sequence table
  in byte order, the transcript records, `import_fragments` with `n_fragment`, `frac_dup`,
  `frac_mito`, `tsse` and `filter_cells`, `select_features`, `knn` and the graph `leiden` reads,
  `merge_peaks`, `make_gene_matrix`, Rust's `StdRng` and its index sample) and
  `src/snapatac2_spectral.cpp` (`spectral` and `multi_spectral`: SnapATAC2's weighting and
  operator, and a thick-restart Lanczos iteration with full reorthogonalization written here that
  takes the eigenpairs of largest magnitude to machine precision). No library is vendored. Python
  is not needed at run time and no package output is read.
- Identical to SnapATAC2 on the PBMC 3k multiome (the five runs of the Python reference chain) and
  on CAT-ATAC (12,223 cells), from the fragment file: the imported cells and their order,
  `n_fragment`, `frac_dup`, `frac_mito` and `tsse` of every cell (2,943 and 12,161), the library's
  TSS profile, `filter_cells` (2,809 and 11,758 cells), the 500,000 selected tiles of 6,062,095,
  the 50 neighbours of every cell on the library's own embedding, the gene matrix in every entry
  (36,591 gene names; 18 and 63 million stored values). On SnapATAC2's own embedding the distances
  are bit-identical, and on SnapATAC2's own calls `merge_peaks` gives its 123,862 rows in its order.
  Against the second-version reference runs of CAT-ATAC and HIV (SnapATAC2's doublet step
  included; seeds 1 and 2; 10,169, 10,164, 6,093 and 6,058 kept cells) the metrics, the selected
  tiles and the 50 neighbours of every cell on the ATAC embedding and on the joint embedding are
  SnapATAC2's as well.
- To rounding: the spectral embedding (the same number of components as SnapATAC2, 16 or 17 on
  PBMC and 30 on CAT-ATAC; largest difference 3e-15 to 5e-15 on PBMC and 4e-14 on CAT-ATAC once
  signs are aligned) and the joint embedding of `multi_spectral` (1e-15 to 7e-15; 1e-14 on
  CAT-ATAC), with the 2,000 cells SnapATAC2 samples for its norms reproduced. SnapATAC2 against
  itself on the same matrix: bit-identical on a repeat and with four threads, 8e-15 under another
  BLAS kernel, 3e-15 to 8e-15 between seeds with 6 to 8 of 17 components changing sign and no
  neighbour changing.
- Peaks: with both ends of every fragment as tags, duplicates kept, sub-peak summits and the fold
  filter, RapidMACS gives SnapATAC2's per-cluster calls (543,000 to 560,000 per PBMC run) except
  48 to 60, whose summit is one base later (the number of rows differs by at most 2); the merged
  peaks then differ in 6 to 14 of about 122,000 windows, nearly all by one base, and the peak
  matrix is identical in the columns of the shared peaks. On CAT-ATAC with four groups of cells:
  53 of 535,965 calls and 10 of 153,442 merged windows. The cause is in the caller, not in this
  layer (`METHODS.md`): where the smoothed slope of the pile-up is zero, MACS3's numpy arithmetic
  and RapidMACS's sum leave rounding residues of different size, and the rounded sign differs.
- Found by running SnapATAC2: the norm of `multi_spectral` is the square root of the summed
  matrix square of the cells' similarities (minus the number of cells), since `numpy.power` of a
  scipy sparse matrix is the matrix power; `spectral` returns fewer components than `n_comps`
  because it takes the eigenvalues of largest magnitude and drops those not above 0 (13 or 14 of 30
  on PBMC, none on CAT-ATAC); its seed changes signs and last digits only; `merge_peaks` clusters
  windows that touch; the k-d tree's choice between cells at exactly equal distance is neither the
  lower nor the higher index; pandas' default number parser returns a neighbouring value for some
  17-digit numbers, so two identical exported embeddings can compare as different at 1e-16 (the
  comparison scripts read with `round_trip`).
- Not reproduced: the sign of a component and the last digits of the two embeddings; the summits
  above; ties at the 50th neighbour (none occurred); fragments longer than 65,535 bp (none
  occurred). SnapATAC2's doublet step, its Leiden call, `marker_regions`, `diff_test`, motif
  enrichment and the network functions are not part of this code. `METHODS.md` has the tables and
  the full list.
- Tests: `snapatac2_compat` (ctest; SnapATAC2's values for a made-up fragment file and annotation,
  written by `validation/snapatac2_compat/make_reference.py`) and the unit cases `snapatac2_*`.

### New library code: SnapATAC2's doublet step, marker regions, two-group test and motif enrichment (no option of `run` yet)

- Defaults and every existing option are unchanged, and no stage calls the new routines. No
  existing source file is touched: the code is in new files (`include/msa/snapatac2_doublets.hpp`,
  `snapatac2_markers.hpp`, `snapatac2_motifs.hpp`, `sklearn_mixture.hpp`, `sklearn_logistic.hpp`
  and their sources), reached through a new probe, `msa_snapatac2_steps_probe`.
  `analysis/CMakeLists.txt` compiles the new sources without fused multiply-add and adds the
  probe and one test. `METHODS.md` (last section) has what SnapATAC2 does at each step and what
  it draws, how it behaves against itself, every comparison, what is not reproduced, and the
  options that will select the routines (`--doublet-compat snapatac2`, `--marker-compat
  snapatac2`, a `snapatac2` method of `differential`, `regulatory --motif-compat snapatac2`).
- The doublet step (`pp.scrublet`, `pp.filter_doublets` at their defaults): the simulated pairs
  from numpy's legacy generator, the stacked matrix embedded by the existing `spectral`, the exact
  neighbour search, the scores, and scikit-learn's `BayesianGaussianMixture(n_components=2,
  n_init=10, max_iter=1000)` with the `KMeans` that starts it, written for one feature from
  scikit-learn's source: its draws (three per start from one generator for the ten starts), its
  k-means++ and Lloyd iterations, its priors, its updates, its lower bound, its stop and its
  choice of a start. On SnapATAC2's own inputs of each piece, in nine runs (PBMC seeds 1 to 5,
  CAT-ATAC and HIV seeds 1 and 2): pairs identical; neighbour counts and scores identical (one
  row of 19,713 in one run differs, at an exact tie); the k-means labels, the iterations of every
  start and the kept start are scikit-learn's, probabilities to 4e-14. From the fragment file,
  with the library's own upstream steps, the library keeps exactly the cells the reference chain
  kept in all nine runs (2,706 to 2,718 of 2,809 on PBMC; 10,169 and 10,164 of 11,758 on CAT-ATAC;
  6,093 and 6,058 of 6,571 on HIV).
- Found by running SnapATAC2: its doublet step is not the same under another BLAS kernel for the
  same seed. A simulated doublet that pairs a cell with itself (0 to 5 of the pairs of a run)
  has the cell's embedding up to 1e-16, and which of the two is the nearer neighbour of a third
  row changes with `OPENBLAS_CORETYPE`: up to 4 scores of a run move by one step and a
  probability by up to 0.07 (no kept cell changed). The library differs from SnapATAC2 in rows of
  the same kind, 0 to 3 per run, and nowhere else.
- `tl.marker_regions(pvalue=0.01)`: the summed and normalized counts and the z-scores are
  bit-identical to SnapATAC2's (every one of 0.5 to 1.5 million values per grouping) and the rows
  identical in order, in seven runs and both groupings (PBMC: 12,745 to 13,674 rows by joint
  cluster and 16,360 to 18,037 by ATAC cluster). Noted: a z-score over G groups is at most
  sqrt(G - 1), so the default threshold can be met from seven groups on.
- `tl.diff_test` at its defaults: the tested features and the fold changes are SnapATAC2's
  (bit-identical). Its P values come from two scikit-learn logistic fits per feature that stop
  at a tolerance, so they depend on the path of scipy's L-BFGS-B; the library follows that path
  (written from scipy's `__lbfgsb.c` for the case without bounds, the search direction by the
  two-loop recursion). P values: median relative difference 2e-14 to 1e-13, largest 2e-9 to 4e-7
  per run, no adjusted P value across 0.01 (PBMC seed 1: 26,548 features, 11,144 below 0.01 on
  both sides). SnapATAC2 against itself under another BLAS kernel: median 2e-14 to 3e-14, largest
  6e-10 and 5e-8.
- `tl.motif_enrichment` at its defaults with SnapATAC2's motif scanner (threshold from its binned
  score distribution at P = 1e-5, uniform background, both strands): on the sequences SnapATAC2
  scanned the library finds every motif in exactly the same sequences (0 of 13.9 million entries
  differ on PBMC seed 1, 0 of 9.0 million on CAT-ATAC, 0 of 4.5 million on HIV); fold changes
  bit-identical; P values to 2e-15. The count matrices of the suite's JASPAR collection, as
  six-decimal probabilities, equal the rows of the reference chain's MEME file (1,019 of 1,019
  motifs), so no MEME file is needed. The suite's existing scanner at its defaults is another
  scanner (2.5 times the sites, Jaccard 0.25 to 0.29 with SnapATAC2's on the same sequences).
- Measured without code: SnapATAC2's network functions for peak-to-gene links (`METHODS.md`),
  and the rules of scanpy's `sc.pp.scrublet` beside the suite's existing Scrublet options.
- Not reproduced: which of two rows at the same position is the nearer neighbour (above); the
  k-d tree's choice at exactly equal distances; the last digits of the mixture and of the P
  values of `diff_test` (both at the level SnapATAC2 differs from itself between BLAS kernels);
  scikit-learn's relocation of an empty k-means cluster (cannot occur with two clusters on one
  feature); `covariates`, a separate `background` and the binomial test. `METHODS.md` has the list.
- Tests: `snapatac2_steps` (ctest; the packages' values for made-up inputs, written by
  `validation/snapatac2_compat/make_reference_steps.py`) and the unit cases `snapatac2_steps_*`.
