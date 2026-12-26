# DoubletFinder compatibility checks

The R reference uses DoubletFinder 2.0.6 at commit
`1b244d8f0d54b4b1cb4365639931bbb16f01e1cd`. Both the source archive and the
installed package declare `License: CC0`. The archive has no separate license
file. Its declaration is retained in the installation receipt. Seurat 5.3.0
and SeuratObject 5.2.0 declare MIT; their public preprocessing functions are used.
The supplementary library adds DoubletFinder and fields 17.3 (GPL >= 2).
fields is used only in the R control through its public distance function;
its source is not inspected or ported. The existing R image is unchanged.

## Reference procedure

| Parameter | Value | Source |
|---|---|---|
| Input | Same pre-QC RNA counts and cell order on both sides | Comparison protocol; no manual cluster exclusion |
| Normalization | LogNormalize, scale factor 10,000 | Seurat default |
| Variable features | vst, 2,000; loess span 0.3; clip sqrt(number of cells) | DoubletFinder README example and Seurat defaults |
| Scaling | Center, sample SD, upper clip 10, fitted on all merged cells | Seurat defaults and package implementation |
| PCs | 1–10, weighted by singular values | DoubletFinder README example |
| PCA tolerance | 1e-5 in both production presets; 1e-10 on both sides only in precision controls | R irlba default; recorded diagnostic override |
| Artificial cells | Arithmetic mean of two raw-count cells, drawn independently with replacement | Package implementation |
| pN | 0.25 of merged cells | Package default |
| Sweep pN | 0.05 through 0.30 in steps of 0.05 | `paramSweep` |
| Sweep pK | 0.0005, 0.001, 0.005, then 0.01 through 0.30 in steps of 0.01 | `paramSweep`; its small-neighborhood filter is retained |
| Sweep sample | All cells up to 10,000; random sample without replacement above that | `paramSweep` |
| Sweep statistic | Gaussian binned KDE of pANN; adjusted bimodality coefficient; mean / sample variance across pN | `summarizeSweep`, `find.pK` |
| Chosen pK | First finite maximum in grid order | Explicit automated-chain choice; package recommends reviewing maxima |
| Loading rate | 0.008 per 1,000 pre-QC cells | Existing chain rule retained |
| Expected calls | Round(rate × cells), then round(expected × (1 − homotypic)) | Documented workflow; R half-even rounding |
| Homotypic annotations | Seurat Louvain, resolution 0.8; k=20 exact Euclidean SNN, prune 1/15 | Seurat defaults for clustering and k; exact search is an explicit chain choice |
| Homotypic fraction | Sum of squared annotation frequencies | `modelHomotypic` |
| Classification | Highest pANN values up to adjusted expected count; input-order ties | `doubletFinder` |
| Repetitions | One run per result; five independent results for validation | README reuses pANN for count adjustment; it does not average runs |
| Seeds | Chain `seed` for parent draws, subset selection, every PCA and clustering | Explicit adapter; internal package PCA otherwise uses 42 |

The package functions are cloned into a local environment. Their bodies are
unchanged; the environment forwards the chain seed to their `RunPCA` calls.
The installed namespace is not modified. Validation-only interceptors export
parent draws and intermediate matrices. A zero adjusted expected count is
handled explicitly as zero calls: the package's `1:nExp` indexing otherwise
selects one cell when nExp is zero.

Internal PCA resets the package's global random stream. Public-API checks on
PBMC, CAT-ATAC and HIV reproduce the next sweep's exported parents exactly by
resetting to the chain seed, drawing one normal per retained PCA gene, then
sampling parents. CAT-ATAC retains 1,999 genes after a rare gene disappears from
the 10,000-cell subset; the other two retain 2,000. Native now uses an
R-compatible Mersenne-Twister / Inversion / Rejection stream, preserving these
reset points and the resulting shared prefixes, and resetting before final
simulation. Parent and subset draws are checked for exact equality; Boost.Math
normal quantiles agree to numerical precision. Tests cover this dependence as
well as comparisons using matching seeds.

Set `doublet_method: "doubletfinder"` in either reference-chain configuration.
Optional settings go under `doubletfinder`. Existing configurations retain
the original five-run scDblFinder step and its original aggregation unchanged.
The new method is RNA only; the default native caller remains iterative-xgb
with five runs.

## Validation sequence

First use a fixed small PBMC subset and R's exported parents, with identical
inputs, to check features, scaled values, PCA subspaces, pANN, sweep statistics,
pK and calls. Expand to PBMC and CAT-ATAC exact checks and five independent seeds
per tool on PBMC, CAT-ATAC and HIV. Report all 10 within-tool and 25 between-tool
pairs. Resolve correctness failures before beginning performance optimization;
retain these checks throughout that later work.

`run_reference.R` runs only the R doublet step on a CSR h5ad. The native
`msa_doubletfinder_probe` exports intermediates and optionally imports fixed
parents and annotations. `compare_exact.py` retains explicit pass/fail fields
for every deterministic stage; numerical failure is not replaced by rank
agreement.

The native default sweep grid preserves the floating-point values generated by
R's `seq`, rather than rounded decimal literals. At 4,015 merged cells, the
nominal pK=0.1 grid entry gives 401 neighbors in R. A literal 0.1 would instead
give 402 under half-even rounding. A regression test covers this boundary.

`DF_PCA_TOLERANCE=1e-10` selects the probe's precision control.
`DF_USE_REFERENCE_FEATURES=1` imports the reference scaling-feature list to isolate
the effect of a near-tied HVG cutoff. It retains the independently selected list
in diagnostics, so the overall exact check still fails when that list differs.
`DF_CHECK_FAST_PATH=1` verifies exact score/call/pK/homotypic equality between
the production path and the path exporting all intermediate matrices.
These environment variables apply only to the test probe.

See [RNG_MATCH.md](RNG_MATCH.md) for the current same-seed checks, and
[RESULTS.md](RESULTS.md) for the original checks and explicit acceptance
failures. The compatibility value selects the reference procedure and parameters;
it does not assert that every cross-tool acceptance check has passed.

## Running the checks

Install the supplementary library with `install_doubletfinder.sh OUTPUT CPU_LIST`
and make its `library` directory available through `R_LIBS_USER` when running the
complete R chain. Set `doublet_method` to `doubletfinder` in the chain configuration.
For the isolated validation step, `run_reference.R` takes the library directory,
caller script, input CSR h5ad, new output directory and seed; an optional sixth
argument overrides PCA tolerance. Its seed-zero run exports the exact-check inputs.

Run the native CLI with
`--doublet-compat doubletfinder --doublet-action flag --umap no`
on the same counts, disabling unrelated RNA transformations and downstream stages.
`summarize_seeds.py` consumes five R seeds and five native seeds (0–4 on both
sides by default). It saves every pair, each run's pK/call count and the literal
observed-range checks. `compare_context.py` adds the saved scDblFinder and HIV
hashtag comparisons. `compare_legacy.py` checks biological tables byte-for-byte
and HDF5 datasets exactly, excluding provenance and explicitly named elapsed times.

`audit_hvg_ties.R MANIFEST.json NEW_OUTPUT` checks feature ranking separately from
score generation, using the existing trace exports. The manifest is a JSON array
with `name`, `input` (h5ad), `native` (trace directory), `ref` (reference trace
directory), and optional `phases` (default `["initial"]`). The small-fixture check
uses `initial`, `sweep1` through `sweep6`, and `final1`. It runs Seurat's variable
feature calculation and public standardized-variance function, without PCA,
doublet calling, UMAP, or a random seed. Run it with one BLAS/OMP thread and the
required CPU affinity. See [TIE_AUDIT.md](TIE_AUDIT.md) for the measured results.

For the original, different-stream cohort, pass
`--native-seeds 11 23 37 41 53` to `summarize_seeds.py`.
For matching seeds, `matched_seeds.tsv` records the same-seed pairs separately
from all 25 cross-tool pairs. `export_rng_reference.R NEW_OUTPUT` exports public R
draws and state without inspecting its implementation. `check_rng.py PROBE
REFERENCE NEW_OUTPUT` checks the native stream, including integer-population
boundaries, sampling without replacement and sampling after PCA normal draws.

## Native profiling and optimization checks

`profile_native.py SOURCE_ROOT RELEASE_BUILD NEW_OUTPUT` builds an instrumented
copy of `doubletfinder.cpp`, using the flags and other objects from a matching
Unix Makefiles release build. Run its `multiomics-analyze` binary with one thread
and the usual isolated DoubletFinder options. Its stderr records `DF_PROFILE`
wall times for preprocessing, PCA, augmentation, distance evaluation, sorting
and other steps. Production files are not modified. The script checks its source
anchors and fails if the implementation has changed incompatibly.

`benchmark_native.py --baseline OLD_BINARY --candidate NEW_BINARY
--dataset NAME=counts.h5ad --out NEW_OUTPUT` alternates fresh processes for three
paired repeats by default. Repeat `--dataset` for additional inputs. Optional
`--threads`, `--seed` and `--repeats` apply equally to both binaries. Run it under
the host's CPU affinity and timing-lock policy; BLAS stays at one thread. It
records binary hashes, commands, stage elapsed time and process peak RSS, and
requires exact biological tables, HDF5 datasets and DoubletFinder records for
every pair. See [OPTIMIZATION.md](OPTIMIZATION.md) for the measured campaign.

## Annotation clusters on constructed counts

`analysis/tests/python/test_doubletfinder.py` also compares the caller's annotation step with
Seurat's on constructed counts. The reference files in
`analysis/tests/python/doubletfinder_annotation/` are written here:

1. `make_annotation_counts.py DIR` writes `counts.tsv` (cell, gene, count; 0-based): 600 cells
   in six overlapping groups of unequal size, 500 genes. The test builds the same matrix with
   the same generator.
2. `export_annotation_reference.R DIR 3` (Seurat 5.3.0, irlba 2.3.5.1, R 4.5.0) runs the
   reference chain's steps up to the homotypic share with seed 3, 200 variable genes and 15
   components, and writes `annotation_features.txt` (the variable genes in order),
   `annotation_clusters.tsv` and `annotation_record.txt` (the share, the number of clusters,
   versions).

With `--doublet-loess-cut after --doublet-pca-extra-work 7` the caller gives the same genes in
the same order, the same clusters and the same share; as released it gives the same genes and
another partition (its PCA works in a wider subspace).
