# DoubletFinder: matching R seeds and resource observations — 13 October 2026

The subsequent [optimization report](OPTIMIZATION.md) records profiling and
paired native timings after allocation and neighbor-sort changes. Those changes
preserve all 20 native dataset/seed results in this report exactly.

The native caller now reproduces R's parent and subset draws for the same seed.
All **20 same-seed pK selections match** across PBMC, CAT-ATAC, HIV and Zhao.
HIV's called cells match exactly in all five runs. Other datasets retain small
call differences; this is not a claim of bit-identical end-to-end output or a
passed original, two-sided observed-range gate.

Implementation: `f5bc3f0`, branch `feat/doubletfinder-compat-20261012`.
Changes are local only; no push, merge or tag. The native default remains
iterative-xgb with five runs. This follow-up supersedes the original different-RNG
comparison in [RESULTS.md](RESULTS.md) for the updated DoubletFinder caller.

## Runtime and peak memory

These are **DoubletFinder steps from saved RNA counts**, including the pN/pK
parameter sweep, not raw-read processing or a complete downstream assay chain.
Both tools use one computational thread. UMAP is disabled in native runs and
absent from the isolated R step. No performance optimization campaign has begun.

Times below are means over matching seeds **1–4**. Seed 0 is excluded on both
sides because the R seed-zero run exports diagnostic matrices. Native time comes
from `doublets_doubletfinder_rna`; R time comes from the isolated function's
elapsed timer. Input-file loading is outside both step timers. Peak memory is
process-lifetime RSS on seed 1, including each program's input/runtime footprint.

| Dataset | Cells before QC | Native time | R time | Observed time ratio | Native peak RAM | R peak RAM |
| --- | --- | --- | --- | --- | --- | --- |
| PBMC | 3,011 | 5.7 s | 32.8 s | 5.8× | 0.28 GiB | 1.87 GiB |
| CAT-ATAC | 12,223 | 43.9 s | 125.9 s | 2.9× | 1.40 GiB | 8.37 GiB |
| HIV | 8,123 | 35.8 s | 84.1 s | 2.3× | 0.82 GiB | 5.49 GiB |
| Zhao CRISPRa | 6,800 | 29.2 s | 72.8 s | 2.5× | 1.06 GiB | 6.84 GiB |

Native peaks are recorded by the program's RSS collector. R peaks were measured
in fresh, no-trace seed-1 runs using Linux `/proc/self/status` `VmHWM`; every such
run reproduces its saved reference scores and calls byte-for-byte. No memory
values are inferred from input size or container limits. Native uses about six
to seven times less peak RSS in these observations.

The R memory-measurement runs also observed the following isolated-step times:

| Dataset | Fresh R seed-1 step |
| --- | --- |
| PBMC | 25.38 s |
| CAT-ATAC | 111.85 s |
| HIV | 88.44 s |
| Zhao CRISPRa | 90.59 s |

The variation from the cohort means matters: jobs ran on a shared server at
different times, with other work present. These are execution/resource
observations, not a controlled performance benchmark or multicore scaling result.
Native evaluates distances a row at a time for pANN; the R package constructs
full distance matrices. Native also skips the unused merged-HVG recalculation,
whose score/call equivalence was checked separately in the original report.

## What changed

- DoubletFinder now uses Mersenne-Twister with R-compatible seed initialization,
  Inversion normal-draw consumption and Rejection integer sampling. It matches
  sampling with replacement and sampling without replacement, including the
  large-population hash path.
- PCA gets an R-compatible initial normal vector. The caller preserves R's
  reset points after each sweep PCA and before final simulation. Singleton
  reassignment uses the same sampler and reference reset policy. Seurat's MIT
  Louvain optimizer retains its existing Java random stream.
- The zero-count raw-variance term uses Seurat's arithmetic order, as tested in
  [TIE_AUDIT.md](TIE_AUDIT.md). No score rounding or new tie rule is introduced.
- `--seed` accepts 0 through 2147483647 for this caller. Multiple-capture derived
  seeds use the low 31 bits, recorded per capture. Other callers' RNGs and seed
  handling remain unchanged.
- Seed comparisons default to 0–4 on both tools and export matched pairs
  separately from all 25 cross-tool pairs.

The generator uses the standard-library MT19937 implementation and an independently
implemented initialization/sampling adapter checked through public R APIs. Normal
quantiles use the existing Boost.Math dependency under BSL 1.0. No R RNG, qnorm,
loess or IRLBA source was inspected or copied, and native runs do not load R.
R's documented generator choices and sampling API are described in the
[R RNG manual](https://stat.ethz.ch/R-manual/R-devel/library/base/html/Random.html)
and [sampling manual](https://stat.ethz.ch/R-manual/R-devel/library/base/html/sample.html);
all numerical fixtures here come from the pinned R **4.5.0** image.

## Random-stream and small-fixture checks

Public-API reference exports cover ten seeds: 0, 1, 2, 3, 4, 11, 17, 42, 12345 and
2147483647. Native matches exactly:

- 40,960 uniform draws;
- 133,120 integer draws across 13 population sizes, including power-of-two edges;
- 203,870 without-replacement outputs, including the large-population hash path;
- 10,240 integer draws after 1,999 normal draws, verifying stream consumption.

All 40,960 normal values agree within **1.3323e-15**. Their final bits can differ
because Boost.Math evaluates the inverse CDF independently of R's qnorm.
A public-state edge check also verifies the zero-word uniform endpoint behavior.

On the **384-cell PBMC fixture**, seed 0 generates exactly the same parent arrays
as R in all six sweeps and final simulation, without importing any R parents.
pK is 0.04 on both sides, calls are identical, and final score differences are
at most 1.11e-16. On full PBMC and CAT-ATAC, all seven exported parent arrays also
match R exactly, including CAT-ATAC's sampled 10,000-cell subset's stream.

## Five matching seeds per tool

Each row summarizes the five diagonal pairs, R seed 0 versus native seed 0,
through seed 4 versus seed 4. Values are minimum–maximum. Calls and scores are
on shared pre-QC cells, before doublet removal.

| Dataset | Call Jaccard | Score Spearman | Matching pK | Largest call-count difference |
| --- | --- | --- | --- | --- |
| PBMC | 0.955224–1.000000 | 0.997548–0.999522 | 5/5 | 1 |
| CAT-ATAC | 0.988029–0.995323 | 0.999993–0.999998 | 5/5 | 13 |
| HIV | 1.000000–1.000000 | 1.000000–1.000000 | 5/5 | 0 |
| Zhao CRISPRa | 0.982249–0.994100 | 0.999975–0.999997 | 5/5 | 6 |

The complete sequences are:

| Dataset | Tool | Calls, seeds 0–4 | pK, seeds 0–4 |
| --- | --- | --- | --- |
| PBMC | R | 65, 66, 65, 65, 65 | 0.005, 0.005, 0.005, 0.01, 0.005 |
| PBMC | native | 66, 66, 65, 65, 66 | 0.005, 0.005, 0.005, 0.01, 0.005 |
| CAT-ATAC | R | 1063, 1066, 1074, 1077, 1073 | 0.3, 0.3, 0.06, 0.07, 0.06 |
| CAT-ATAC | native | 1074, 1067, 1067, 1073, 1086 | 0.3, 0.3, 0.06, 0.07, 0.06 |
| HIV | R | 474, 476, 475, 481, 478 | 0.27, 0.27, 0.26, 0.27, 0.26 |
| HIV | native | 474, 476, 475, 481, 478 | 0.27, 0.27, 0.26, 0.27, 0.26 |
| Zhao CRISPRa | R | 337, 339, 334, 338, 334 | 0.02, 0.3, 0.3, 0.25, 0.3 |
| Zhao CRISPRa | native | 333, 333, 338, 338, 339 | 0.02, 0.3, 0.3, 0.25, 0.3 |

All pairwise comparisons remain available. Entries below are mean [minimum,
maximum]; there are 10 within-tool pairs and 25 between-tool pairs per dataset.
The cross-tool group now includes five matched-seed pairs, so its mean is not an
independent-seed comparison directly equivalent to the original cohort's mean.

| Dataset | Pair type | Pairs | Call Jaccard | Score Spearman |
| --- | --- | --- | --- | --- |
| PBMC | R-R | 10 | 0.7969 [0.7333, 0.8714] | 0.6734 [0.6498, 0.7053] |
| PBMC | R-native | 25 | 0.8385 [0.7333, 1.0000] | 0.7382 [0.6486, 0.9995] |
| PBMC | native-native | 10 | 0.8053 [0.7333, 0.8592] | 0.6729 [0.6482, 0.7044] |
| CAT-ATAC | R-R | 10 | 0.7026 [0.5587, 0.9180] | 0.9635 [0.9378, 0.9993] |
| CAT-ATAC | R-native | 25 | 0.7607 [0.5582, 0.9953] | 0.9708 [0.9378, 1.0000] |
| CAT-ATAC | native-native | 10 | 0.7031 [0.5582, 0.9202] | 0.9635 [0.9378, 0.9993] |
| HIV | R-R | 10 | 0.8543 [0.8145, 0.9155] | 0.9936 [0.9895, 0.9972] |
| HIV | R-native | 25 | 0.8834 [0.8145, 1.0000] | 0.9949 [0.9895, 1.0000] |
| HIV | native-native | 10 | 0.8543 [0.8145, 0.9155] | 0.9936 [0.9895, 0.9972] |
| Zhao CRISPRa | R-R | 10 | 0.7011 [0.5157, 0.8667] | 0.9786 [0.9485, 0.9982] |
| Zhao CRISPRa | R-native | 25 | 0.7585 [0.5157, 0.9941] | 0.9829 [0.9485, 1.0000] |
| Zhao CRISPRa | native-native | 10 | 0.7030 [0.5204, 0.8726] | 0.9786 [0.9485, 0.9982] |

## Acceptance limits

Matching the RNG removes the artificial difference in simulated data, but does
not remove deterministic numerical differences. The known variable-feature cutoff
ties and the independent loess/PCA iteration paths remain relevant; small graph
changes can change homotypic adjustment and the requested number of calls. The
matched-seed results demonstrate improved concordance, not bitwise equivalence.
R IRLBA's exceptional random restart path is not reproduced.

The original gate requires every cross-tool pair to lie inside the observed R–R
minimum and maximum. It still reports false for all four datasets. This definition
also marks same-seed agreement closer to 1 than any different-seed R pair as an
above-range failure. Below-range deviations remain explicitly recorded too; the
rule has not been silently widened or replaced.

Numbers below are **below / above** the R–R range, out of 25 cross-tool pairs:

| Dataset | Jaccard | Spearman | Absolute pK difference | Absolute call-count difference |
| --- | --- | --- | --- | --- |
| PBMC | 0 / 5 | 3 / 6 | 0 / 0 | 0 / 0 |
| CAT-ATAC | 1 / 7 | 2 / 5 | 0 / 0 | 2 / 2 |
| HIV | 0 / 5 | 1 / 7 | 0 / 0 | 5 / 0 |
| Zhao CRISPRa | 0 / 6 | 2 / 6 | 0 / 0 | 0 / 2 |

Exact independent feature identity and bit-identical PCA/caller output have not
been established. Old fixed-parent precision controls remain diagnostic evidence,
not a replacement for these current production-default results.

## Regression checks and reproducibility

All **19 analysis suites pass**, including **80 unit cases**, in a fresh CTest
output tree. CTest takes 121.52 seconds under the shared timing lock, on CPUs
0–7,24–27, with `MSA_TEST_MAX_THREADS=12`, `OMP_NUM_THREADS=12`,
`OMP_THREAD_LIMIT=12` and one BLAS thread. No cohort jobs overlap that test run.
The lock is held only during testing.

On the real PBMC regression input, default iterative-xgb (five runs) and legacy
Scrublet still have byte-identical biological TSVs and identical values in all
50 checked HDF5 datasets versus `14bfce5`. Only provenance and the previously
listed elapsed-time fields are excluded. The R reference caller is unchanged;
its saved seeds 0–4 are reused.

Builds and all correctness/resource jobs use allowed CPUs with one computational
thread per process; independent cohort jobs occupy separate CPUs. The memory
observations use one R process at a time. Administrative editing, inspection and
git commands are not all affinitized. No cloud resources are used. All native
doublet runs pass `--umap no`; probes do not include UMAP.

External evidence: `native-rng/`, `summary-rng-*/` (including `matched_seeds.tsv`,
all pair tables and literal gate JSON), `rng-match/native-draws/summary.json`,
`rng-match/pbmc384-seed0/`, `rng-match/pbmc-seed0/`, `rng-match/catatac-seed0/`,
`resource-observation/`, `legacy-*-rng-comparison.json`, `rng-source-hashes.json`,
`logs/ctest-rng.log`, and per-run command/status receipts. Production source hashes
match commit `f5bc3f0`. The binary was built before that commit and embeds its
preceding revision with a dirty marker; the recorded source/binary hashes identify
the tested content independently of that string.
