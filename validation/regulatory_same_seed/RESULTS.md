# Same-seed regulatory checks — 13 October 2026

Implementation base: `927872a328b2836e5b67d0d7a5300b3741c48520`.
Branch: `feat/regulatory-same-seed-20261013`. Local work only; no push,
merge or tag. Component pins and the vendored/data trees are unchanged.
The procedure and licence boundary are in [R_BEHAVIOR.md](R_BEHAVIOR.md),
and reproducibility scripts are described in [README.md](README.md).

This is correctness evidence, not a timing benchmark. Identical background
indices mean identical **ordered draws**, including replacement multiplicity
for chromVAR; they do not mean that independent motif scans are identical.

## Public-interface numerical checks

| Check | Scope | Result |
|---|---:|---|
| R weighted sampling without replacement | 800 cases, 46,590 draws, 10 seeds | All draws and following uniforms match |
| chromVAR alias sampling | 240 cases, 340,830 draws, 10 seeds | All draws and following uniforms match |
| Small complete chromVAR calculation | 137 peaks, 19 cells, 5 motifs, 10 seeds | All 68,500 backgrounds match; maximum z error 1.51e-14 |
| R singleton density/approx holdout | 8,526 values | Bit-identical |
| Exact nearest-grid ties against nabor | 2,415 equidistant queries on four grids | 1,817 choices differ; remaining exception |
| Small serial Signac screens | 553 pairs per seed, 5 seeds, 553,000 background draws | Ordered pairs/backgrounds and returned/significant sets identical; maximum z error 1.29e-14 |
| Fresh analysis CTest | 26 suites, `MSA_TEST_MAX_THREADS=12` | Final fresh run: 26/26 passed |

The final binary passed all 26 suites in a fresh CTest directory on eight
assigned CPUs, with `MSA_TEST_MAX_THREADS=12`. An earlier four-CPU suite run
failed the existing UMAP oversubscription wall-time assertion; its coordinate
equality and every regulatory check passed. The unchanged focused unit repeat
and the subsequent full fresh run both passed. No code, expected value or
timing threshold was changed to obtain that result; the failed log is retained.

The final numerical probes link the rebuilt analysis library. R 4.5.0's
observed density FFT rounding is retained by nine numeric kernel states,
exported through public calls; no R implementation source is incorporated.

## Biological inputs, shared motif matches

All 1,019 motifs were checked. Each saved run retains its own final cells;
comparisons here use that run's exact matrix and cell order on both sides.

| Dataset | Seeds | Cells | Motif peaks | Background entries per seed | Different backgrounds | Maximum absolute z difference |
|---|---|---:|---:|---:|---:|---:|
| PBMC | 1–5 | 2,887–2,888 | 74,861 | 3,743,050 | 0 | 2.84e-11 |
| CAT-ATAC | 1–2 | 11,075–11,076 | 165,790 | 8,289,500 | 0 | 1.68e-12 |
| HIV | 1–2 | 6,849–6,864 | 59,513–59,516 | 2,975,650–2,975,800 | 0 | 2.13e-12 |

Finite, missing and infinite score patterns agree. Maximum deviation errors
are 1.49e-13, 2.49e-14 and 2.25e-14 respectively. HIV's R motif stage drops
zero-total ATAC peaks; the native probe receives precisely that positive-count
subset in the exported order. The full ATAC peak matrix is not silently
substituted for the motif-stage input.

## Biological serial links, traced subsets

PBMC uses 16 annotation-ordered detected genes. CAT-ATAC and HIV use 256.
CAT-ATAC's first 16-gene pilot had no pairs exceeding the default score cutoff;
it was expanded so the check actually exercises background sampling.
The P cutoff is 1 to retain every passing-score pair, then 0.05 for comparison
of the default returned sets. All other LinkPeaks settings are package defaults;
`gene.id=TRUE` is the reference's explicit data choice.

| Dataset | Seeds | Pairs per seed | Ordered pair/background equality | Maximum correlation difference | Maximum z difference | Significant sets |
|---|---|---|---|---:|---:|---|
| PBMC | 1–5 | 36, 39, 35, 36, 36 | Exact | 4.73e-9 | 2.87e-7 | Identical |
| CAT-ATAC | 1–2 | 37, 31 | Exact | 3.84e-9 | 3.94e-7 | Identical |
| HIV | 1–2 | 62, 62 | Exact | 3.47e-9 | 2.51e-7 | Identical |

Each pair has 200 traced background indices. R's normalized RNA doubles become
single precision in the native sparse matrix; this accounts for remaining
correlation rounding. The suite retains its own table schema and traversal
order rather than returning an R GRanges object.

## Full PBMC serial LinkPeaks checks

All five complete reference screens and the seed-1 repeat passed both completion
gates before their tables were read. Each matched seed uses identical cells,
peak counts, normalized RNA, peaks and collapsed annotation across tools.

| Seed | Tested pairs, each tool | Significant links, each tool | Maximum correlation error | Maximum z error | Maximum P error |
|---|---:|---:|---:|---:|---:|
| 1 | 51,597 | 33,420 | 1.05e-08 | 4.12e-07 | 5.31e-08 |
| 2 | 51,528 | 33,388 | 1.06e-08 | 6.21e-07 | 4.49e-08 |
| 3 | 51,695 | 33,460 | 1.19e-08 | 5.28e-07 | 5.02e-08 |
| 4 | 51,664 | 33,519 | 1.13e-08 | 4.83e-07 | 5.12e-08 |
| 5 | 51,422 | 33,345 | 9.19e-09 | 4.8e-07 | 3.5e-08 |

Every tested-pair set and significant-link set is identical. Finite-value
patterns agree. R's seed-1 repeat tables are byte-identical to its initial
seed-1 tables. The separate true-all-defaults call returns the same 33,420
links as the diagnostic P=1 call filtered at 0.05, with identical exported
scores, z-scores and P-values. Native returns that same significant set.
Full-screen background lists were not retained; direct ordered-draw equality
is established on the traced biological subsets and synthetic fixtures.

The five-seed link table has ten comparisons within each tool and 25 between
tools. Median z correlation is 0.990255 within R, 0.990255 within native and
0.990361 across all 25 between-tool pairs; matched-seed correlations round to
1.0. Within-tool z-correlation ranges are 0.989173–0.991291 on both sides.
The ten within-tool significant-link Jaccards are identical between tools
(range 0.856829–0.897256, median 0.879413). Each seed retains its saved run's
own cells/RNA, so cross-seed comparisons include upstream input variation;
they do not isolate background randomness on one fixed matrix.

## CLI and unchanged defaults

The complete PBMC CLI check uses 24 motif columns selected across the collection
and the 16-gene link subset. All 3,743,050 background entries match. Its 36 link
pairs and significant set match; maximum link z error is 2.71e-7. Stored motif
z-scores have maximum error 2.39e-7 after the output's single-precision conversion.

The baseline and candidate default runs use the same full PBMC input with
1,019 precomputed motif matches. Background and link TSV files are byte-identical.
Every HDF5 numeric payload, non-runtime attribute and string value is identical.
Whole HDF5 files and the JSON record are **not byte-identical**, because they
embed source revision and runtime/host measurements. Only those named fields
are excluded; the comparison script records the exact exclusion list. The
explicit `native` values also reproduce the default calculation in the CLI test.

An end-to-end check found that the legacy GC reader formats numeric values as
text before parsing them, which changes some near-tied Signac weights. The new
chromVAR path preserves numeric GC directly. Signac link GC is recomputed as
combined C+G divided by sequence length, as RegionStats does. Those are opt-in
changes; the default retains its old conversion.

## Independent scans and five seeds

The fixed-input five-seed motif tables are complete for PBMC, CAT-ATAC and HIV.
The local continuation first stopped after a 2,400-second timing-lock timeout.
After authorization to continue on shared supercomputer nodes, five missing R
seeds and two host-consistency controls completed successfully in the same
offline-exported container. The CAT-ATAC and HIV seed-1 controls reproduce
background indices, deviations and z scores bit for bit across hosts. The
historical timeout record is retained. These are correctness checks, not timings.
The old campaign did not pin OPENBLAS_CORETYPE; it is not the separate R-defaults
campaign with the Haswell pin.
At the unchanged precision of 1,000, PBMC's independent match Jaccard is
0.995338 (553/1,019 profiles identical); CAT-ATAC's is 0.996528
(520/1,019 profiles identical). Profile-level tables identify every difference. GC biases agree to 1.12e-16;
56,947/74,861 PBMC values and 126,357/165,790 CAT-ATAC values are bit-identical.
The R motif reference sums separate C and G frequencies, whereas native
scanning divides their combined count by peak length.
HIV's independent match Jaccard is 0.997729 (549/1,019 profiles identical);
45,384/59,513 GC values are bit-identical, with the same 1.12e-16 maximum error.
A diagnostic PBMC scan at precision 10,000 increases the number of identical
profiles to 663 but leaves match Jaccard at 0.995453. Increasing precision alone
therefore does not reproduce motifmatchr. No default or preset was changed by
that diagnostic.

The global match Jaccard hides larger differences in particular profiles.
For PBMC, FOXL1 and FOXO6 each have 9,008 R matches versus 4,379 native;
HSF5 has 2,459 versus 1,486. Those counts are unchanged in the precision-10,000
diagnostic. The separate exhaustive short-word experiment confirms default-P
threshold differences for HOXA5, ZBTB17 and HSF5 even with uniform background
and ambiguous flanks that avoid the exact-length scanning boundary. This is
a remaining scanner difference, not a background-stream discrepancy.

### PBMC fixed-input five-seed motif activity

All five independently generated background matrices match exactly. The
10 within-R and 10 within-native comparisons have median correlations
0.969831 and 0.969818. The 25 between-tool comparisons have median 0.969666;
restricting to the 20 different-seed pairs gives 0.969581. Matched-seed medians
across all motifs round to 1 because 553 profiles have identical scans.
For the 466 profiles with different scans, matched-seed medians are
0.999800–0.999806, but the lowest profile correlations are 0.805877–0.811070.

**Nineteen of 1,019 profiles are below their own observed within-R and
within-native correlation ranges in every matched seed** (numerical slack
1e-12): FOXL1, FOXO6, HSF5, TBX5, HOXA5, HOXD3, HOXD8, ZBTB17, BCL11A,
NR2C2, ZBTB8A, LEUTX, Neurod2, ZNF175, SMAD5, OLIG3, NR1I3, FOXS1 and ZNF18.
Their profiles are 7–10 bases long. Independent scanning therefore does not
meet per-profile agreement; a high global median is not an equivalence result.
The per-profile table retains all five correlations and each tool's observed
range. Missing-value masks also differ for independent scans; those counts
are retained in the pairwise table. Shared-match checks above have identical
finite/missing patterns.

### Completed secondary five-seed tables

| Dataset | Matching background entries, five seeds | Within R | Within native | Between, different seeds | Matched-seed median, differing scans | Lowest matched-seed profile correlation | Profiles below both within ranges in every seed |
|---|---:|---:|---:|---:|---|---|---:|
| PBMC | 18,715,250 | 0.969831 | 0.969818 | 0.969581 | 0.999800–0.999806 | 0.805877–0.811070 | 19 |
| CAT-ATAC | 41,447,500 | 0.968684 | 0.968691 | 0.968409 | 0.999763–0.999767 | 0.656372–0.659421 | 20 |
| HIV | 14,878,250 | 0.969018 | 0.969022 | 0.968707 | 0.999769–0.999775 | 0.790266–0.792339 | 17 |

Within-tool columns summarize ten seed pairs each; the between-tool column
uses the twenty different-seed pairs. Each dataset's pairwise and profile TSVs
retain the denominators, missing-value patterns and individual correlations.
The independent scanner discrepancy persists on all three datasets despite
exact background streams and bit-identical cross-host R controls.

## Not completed

- Full CAT-ATAC/HIV serial link screens. Their completed traced checks use 256
  genes and two seeds per dataset; only PBMC has the full five-seed screens.
- Exact independent motifmatchr scanning and universal background-grid tie
  equivalence. The counterexamples and affected profiles above remain limits.
- Literal whole-file default identity, portable composed-build certification,
  and equivalence outside the recorded reference versions/input constraints
  are not claimed.

## Execution and limits

- Both builds are standalone analysis builds, using the same existing
  dependencies. Source pins match the manifest. They use host HTSlib 1.13+ds
  and dynamic HDF5/OpenBLAS, rather than the portable composition's HTSlib 1.23
  and static linkage; this campaign does not certify a portable composed build.
- Multicore jobs use the shared timing lock and CPUs within the assigned set;
  single-core probes and reference exports run outside the lock. No performance
  inference is made from their wall times. No cloud call, fetch or installation
  occurred.
- The initial baseline XGBoost CMake build wrote two generated artifacts into
  its dependency source checkout outside the task worktree. Tracked source and
  the pinned revision remained clean. The candidate build was stopped and
  rebuilt with isolated XGBoost/dmlc-core worktrees. Artifact hashes and the
  exception are recorded in the external evidence directory; previous artifact
  hashes were unavailable, so an unverified restoration was not attempted.
- An initial PBMC fixed-input validation script was edited while R was still
  reading it. All five calculations finished, but its final recording step
  failed. Those files are retained as failed-run evidence; the final table uses
  a rerun from a frozen script. A serial CAT-ATAC five-seed attempt was stopped
  and restarted with parallel deterministic score calculation to fit the time
  box. Background drawing remains one R stream; all links remain serial. Once native
  repetitions finished, the idle five-worker R controller was replaced by a
  controller using six score workers, without interrupting an active R call.
  Its later seven-worker command timed out while waiting for the lock and did
  not start. That local controller was stopped. A subsequently authorized
  shared-node continuation stages the existing container and checksum-matched
  inputs, using scheduler allocations instead of the local timing lock.
- Exactly equidistant bias-grid points have a different nearest-neighbor tie
  order. The public nabor probe found 1,817 different choices among 2,415
  synthetic ties; none of the checked biological background matrices differs.
  This exception is included in the opt-in stage record.
- Independent motif threshold arithmetic and the observed short-sequence
  boundary behavior are not reproduced exactly. Annotation intervals/order and
  unique feature names must be supplied consistently. Unsupported floating-point
  density grids and constant correlation inputs fail explicitly. Degenerate
  background status/missing values retain the native representation.
