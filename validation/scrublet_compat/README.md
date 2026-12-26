# Scrublet compatibility validation

Base: `497cc545e3470eb016ef23a0e0393e306dc4a3a1`.
Branch: `feat/scrublet-faithful-20261012`. Local development, 2026-10-12.

`--doublet-compat scrublet` selects Scrublet 0.2.3 RNA defaults in C++.
The suite default remains iterative-xgb with five runs. The previous Scrublet
implementation is retained when no new options are supplied. The complete option
table, including the package defaults and suite extensions, is in
[METHODS.md](../../analysis/METHODS.md#scrublet-package-compatibility-rna).

This implements the package preprocessing and score calculation. It does **not**
meet the literal requirement that every independent-seed cross-tool pair lie
inside the range of the package's own pairs. Independent exact-neighbor searches
also differ for three simulated points at exact distance ties. These limitations
are measured below; they are not treated as full numerical equivalence.

## Reference and inputs

Python: Scrublet 0.2.3, NumPy 1.26.4, SciPy 1.17.1, scikit-learn 1.9.1,
scikit-image 0.26.0, Annoy 1.17.3. Scanpy's source comparison uses 1.11.5.
The native build uses the existing analysis build configuration and RapidGLM 1.3.0.

The input is each native processing package's called RNA counts, before QC or
doublet removal: PBMC 3,011 cells, CAT-ATAC 12,223 cells, HIV 8,123 cells.
No alignment, cell calling, ATAC processing or full analysis chain is rerun.
Every comparison aligns the same input cell identifiers exactly.

Reference runs use package defaults, including approximate neighbors, with seeds
0, 1, 2, 3, 4. Native runs use the compatibility preset with independent seeds
11, 23, 37, 41, 53. Two environment accommodations are recorded: a `.A` property
alias for the older package's sparse-matrix API on current SciPy, and a cap of
12 Annoy build workers. The ten trees and query defaults are unchanged. Neither
accommodation changes package source files.

All computational commands use CPUs 20-31. Builds, tests and assay runs acquire
the shared timing lock individually. A final resource audit found existing GLM,
ATAC-marker and differential test cases that requested 16 threads despite this
12-CPU affinity; the development unit run and two earlier full-suite invocations
included those requests.
The test harnesses now accept `MSA_TEST_MAX_THREADS=12`. Final validation uses
that cap plus `OMP_THREAD_LIMIT=12`; all builds and assay runs use at most 12
configured threads. Short
single-thread diagnostic calculations used the same affinity without the lock.
Source reads, metadata inspection, file edits and Git commands were not pinned
or locked. No cloud or AWS calls were made. These are correctness checks, not
performance benchmarks.

## Deterministic steps

For seed 0, the package's parent pairs are passed to the native validation hook.
Both neighbor searches are exact. Normalization uses all original library totals,
even after selecting genes; scaling is fitted only on observed cells.

| Check | PBMC | CAT-ATAC |
|---|---:|---:|
| Expression filter | exact | exact |
| Selected genes | exact, 2,363 | exact, 1,063 |
| Normalized observed and simulated values, max absolute error | 0 | 0 |
| Scaled observed values, max absolute error | 4.62e-14 | 3.22e-13 |
| Scaled simulated values, max absolute error | 3.55e-14 | 1.51e-13 |
| PCA minimum subspace cosine | 0.9999999999999994 | 0.9999999999999996 |
| Aligned observed PCA relative error | 1.87e-12 | 1.64e-12 |
| Observed-cell score max absolute error | 1.11e-16 | 1.11e-16 |
| Observed-cell error-estimate max absolute error | 9.72e-17 | 9.94e-17 |
| Simulated scores differing because of exact distance ties | 2 / 6,022 | 1 / 24,446 |
| All score/error values using common exact-neighbor indices | agree within 1.12e-16 | agree within 1.12e-16 |
| Threshold on a common simulated-score vector | exact | exact |

The common-vector thresholds are 0.3223122813880702 and 0.7403722519160953.
The independent exact searches choose different members of a tie between an
observed cell and its simulated self-pair copy at the last neighbor position.
The squared-distance difference is exactly zero in the exported package PCA
coordinates. Each discrepancy changes the simulated-neighbor count by one.
All observed-cell scores and errors agree. A second test feeds the native exact
neighbor indices into the package's unchanged scoring function; every observed
and simulated score/error then agrees to numerical precision. The strict result
files retain `passed: false` for the independent-neighbor simulated-score check.

The initial V-score check found a bin endpoint issue: NumPy's `linspace` writes
the final endpoint exactly, whereas recomputing it from a step can include the
maximum-mean gene in the final half-open bin. The implementation now reproduces
the endpoint rule. The package's fitted noise curve and gene selection agree.

## Independent-seed results

Each entry is mean [minimum, maximum]. There are 10 within-package pairs,
10 within-native pairs and 25 cross-tool pairs per dataset. Jaccard uses called
cell sets; two empty call sets have Jaccard 1. Spearman uses all pre-QC cells.

| Dataset | Comparison | Call Jaccard | Score Spearman |
|---|---|---|---|
| PBMC | package–package | 0.918810 [0.892473, 0.954545] | 0.947448 [0.941358, 0.953546] |
| PBMC | native–native | 0.935149 [0.892473, 0.967391] | 0.953399 [0.943473, 0.962606] |
| PBMC | package–native | 0.922624 [0.893617, 0.956044] | 0.947777 [0.939786, 0.954692] |
| CAT-ATAC | package–package | 0.088364 [0, 0.626045] | 0.969178 [0.967098, 0.970519] |
| CAT-ATAC | native–native | 0.800000 [0.5, 1] | 0.983326 [0.981463, 0.984412] |
| CAT-ATAC | package–native | 0.157031 [0, 0.5] | 0.967263 [0.965226, 0.969553] |

PBMC: no cross-tool Jaccard falls below the package range; one is above it.
Three cross-tool score correlations are below the package range and one is above.
CAT-ATAC: all cross-tool Jaccards fall inside the package range, but 11 of the
25 score correlations are below its lower bound. Thus the strict range target
is not fully met on either dataset. Native random parents differ from NumPy's,
and the package's approximate search differs from the required native exact search.

| Dataset | Tool / seed | Calls | Threshold |
|---|---|---:|---:|
| PBMC | package 0 | 91 | 0.3413929607 |
| PBMC | package 1 | 85 | 0.3265018410 |
| PBMC | package 2 | 88 | 0.3324236721 |
| PBMC | package 3 | 85 | 0.3391963274 |
| PBMC | package 4 | 87 | 0.3291676279 |
| PBMC | native 11 | 91 | 0.3350038565 |
| PBMC | native 23 | 90 | 0.3393231511 |
| PBMC | native 37 | 89 | 0.3338980741 |
| PBMC | native 41 | 89 | 0.3413230245 |
| PBMC | native 53 | 87 | 0.3307312863 |
| CAT-ATAC | package 0 | 1,117 | 0.3093169860 |
| CAT-ATAC | package 1 | 2 | 0.7370173481 |
| CAT-ATAC | package 2 | 3 | 0.7367852615 |
| CAT-ATAC | package 3 | 0 | 0.8034106900 |
| CAT-ATAC | package 4 | 1,605 | 0.2740369229 |
| CAT-ATAC | native 11 | 1 | 0.7337057361 |
| CAT-ATAC | native 23 | 1 | 0.7369226791 |
| CAT-ATAC | native 37 | 1 | 0.7375867863 |
| CAT-ATAC | native 41 | 1 | 0.7310093512 |
| CAT-ATAC | native 53 | 2 | 0.7335649752 |

The CAT-ATAC threshold difference is reproduced within Python by changing only
the neighbor backend. Parent pairs are verified identical in this control:

| Package seed | Approximate calls / threshold | Exact calls / threshold |
|---|---|---|
| 0 | 1,117 / 0.309317 | 1 / 0.740372 |
| 1 | 2 / 0.737017 | 1 / 0.733852 |
| 2 | 3 / 0.736785 | 1 / 0.739980 |
| 3 | 0 / 0.803411 | 1 / 0.734385 |
| 4 | 1,605 / 0.274037 | 0 / 0.803296 |

This establishes that approximate-neighbor differences can move the minimum
threshold to another valley on this dataset. The compatibility preset preserves
that threshold procedure; it does not add the older native rate guard or a new
fallback to force agreement.

## HIV hashtag comparison

All 8,123 pre-QC cells have an exact hashtag-label match: 470 tagged doublets and
7,653 tagged singlets. There are no excluded negative labels in this cell set.
This optional check finished within its half-hour limit. It uses one independent
seed per tool, not a repeatability study. The default native caller used five
internal runs, confirmed in its run record.

| Caller | Seed | Calls | TP | FP | Precision | Recall |
|---|---:|---:|---:|---:|---:|---:|
| Python package, default approximate neighbors | 0 | 2 | 1 | 1 | 0.500000 | 0.002128 |
| Native compatibility | 11 | 525 | 149 | 376 | 0.283810 | 0.317021 |
| Native default, five runs | 11 | 677 | 256 | 421 | 0.378139 | 0.544681 |

The package threshold is 0.7667198927; native compatibility uses 0.3301585748.
This single-seed result does not establish superiority of a method. Hashtags
detect cross-tag multiplets and can miss same-tag multiplets; they are a proxy
for doublet truth.

## Legacy behavior and automated checks

On the real PBMC input, `--doublets scrublet` with no new options produces
byte-identical `cells.tsv`, `cells_before_qc.tsv` and
`cells_before_doublet_removal.tsv` against the base build. Its doublet result
record is identical, and all 50 HDF5 datasets outside analysis provenance agree
exactly. Whole output archives are not byte-identical because source revision,
command paths, dates and timing records necessarily differ. Timing tables are
explicitly excluded from the biological-output byte comparison.

The unit and integration suites cover preset resolution, explicit overrides,
ATAC-only execution, disabled calling, integer bounds, small-group skips,
unavailable automatic thresholds, retained errors for unclassified cells, and
package deterministic parity on a synthetic fixture. All 18 analysis CTest suites
pass in a fresh build/test directory, including 74 unit cases. The final binary
also reproduces the development runs' real-data call tables byte for byte.
The final full suite is repeated with the explicit 12-thread test cap and
OpenMP limit; all 18 suites pass. Its retained run records are checked for
thread requests above 12. The resource-cap follow-up changes tests only;
production source files remain identical to the real-data validation build.

## Scope and reproducibility

The configured RNA path adds double-precision normalized intermediates,
normalized/raw expression filters, V-score/vst selection, population/sample
variance, rounding options, simulated UMI thinning, rate uncertainty, score
errors, threshold fallback control, and grouping/stage/action options.
Parent draws remain independent uniform draws with replacement, raw parents are
summed, full-library totals are retained, and the Bayesian score formula is
unchanged. The test hook is not a production CLI input.

Unreplicated behavior is recorded per run: NumPy's generator and random stream,
Annoy's approximate neighbors, backend-specific distance-tie ordering, and
ARPACK eigenvectors (native IRLBA reproduces their subspace). ATAC embedding and
post-peak flagging remain native. The suite is a count-matrix pipeline; its raw
sparse storage remains float32, so arbitrary float64 input values beyond that
representation are not promised bit-exact preservation.

Scanpy 1.11.5 uses expected rate 0.05, initial detected-gene/cell filters, median
library normalization and dispersion-based variable-gene selection on log1p
data. Its subsequent normalization uses selected genes, optional log1p occurs
before the final normalization, and neighbors use Scanpy's own backend selection.
It supports batches and supplied simulated data. This requires a separate
preprocessing and neighbor path, not another defaults-only preset; no Scanpy
preset was added. Its behavior is described in the methods document.

Validation scripts accept paths as arguments:

- `export_reference.py`: package defaults, five seeds, raw counts and intermediates.
- `analysis/tests/scrublet_probe.cpp`: fixed-parent C++ hook, matrices and exact neighbors.
- `compare_deterministic.py`: gene/matrix/subspace checks, tie audit, score errors, threshold.
- `summarize_seeds.py`: all 45 pairs and per-run thresholds/call counts.
- `diagnose_neighbors.py`: exact versus approximate Python searches with identical parents.
- `compare_truth.py`: identical-cell hashtag precision and recall.
- `compare_legacy.py`: byte-identical result tables and exact HDF5 data comparison.

Only Scrublet and Scanpy package source was inspected for this implementation;
the prohibited comparator sources were not inspected. The Scrublet MIT notice
is retained. No Python or R is called by the native implementation. No push,
merge or tag is part of this change.
