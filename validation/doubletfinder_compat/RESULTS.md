# DoubletFinder compatibility validation — 12 October 2026

This is the original report for implementation `8518ea9`, before aligning the
native random stream with R. See [RNG_MATCH.md](RNG_MATCH.md) for the subsequent
same-seed results and current runtime/memory observations.

The implementation and R integration are complete, but **the strict cross-tool
acceptance target is not met**. Full-input feature selection differs at a numerical
tie, and some independent-seed comparisons lie outside the original five R runs'
range. This remains an opt-in caller; the native default is unchanged. Further
performance optimization is deferred.

The [13 October tie-policy audit](TIE_AUDIT.md) confirms that the native and R
ranking rules agree on identical scores. It isolates generation of the unequal
last-place bits upstream of sorting; the acceptance status below is unchanged.

Branch: `feat/doubletfinder-compat-20261012`, based on `14bfce5`.
Implementation commit: `8518ea9`. Changes are committed locally only; no push,
merge or tag. The parameter table, value sources and invocation instructions are
in [README.md](README.md); native options are in
[analysis/METHODS.md](../../analysis/METHODS.md#doubletfinder-package-compatibility-rna).

## License and reference procedure

DoubletFinder 2.0.6, commit `1b244d8f0d54b4b1cb4365639931bbb16f01e1cd`, declares
`License: CC0` in both the downloaded source DESCRIPTION and installed metadata.
The source archive has no separate license file. Its declaration and the standard
CC0 1.0 legal text are retained in `analysis/licenses/DoubletFinder-CC0.txt`.
The supplementary library installs DoubletFinder and fields 17.3 (GPL >= 2).
fields is used only through its public R API; its source is not inspected or ported.
The existing image remains unchanged. Every installed package's version and license
is recorded in `rlib_v2/installed.tsv`.

The reference image digest is
`sha256:4b3eed2736194576a7f0001f5cc50498bb42185afbbc6ff5947b7f65c771df8a`.
It uses R 4.5.0, Seurat 5.3.0 and SeuratObject 5.2.0. The Seurat MIT modularity
optimizer is retained unchanged from tag commit
`9938d61b484bfc7203cda1bde0e0a8d3540d038b`, with its MIT notice.
KernSmooth 2.23-26 declares Unlimited; the normal-kernel density procedure was
checked through that package. R stats loess, R irlba, RANN, scDblFinder and other
GPL implementations remain black boxes.

The native setting is `--doublet-compat doubletfinder` (also available as
`--doublets doubletfinder`). It uses LogNormalize/10,000, 2,000 VST genes, centered
sample-SD scaling with upper clip 10, ten PCs, pN=0.25, the package's pN/pK sweep,
first finite BCmetric maximum, and the existing 0.008-per-1,000-cell loading rule.
Seurat Louvain annotations at resolution 0.8 adjust the expected count for
homotypic doublets. Both presets use PCA tolerance 1e-5. Every native setting and
the selected pK, expected counts and unreplicated behavior are recorded.

There is **one DoubletFinder run per result**, not five-run averaging. Five seeds
per tool are independent validation results. The R selector is
`doublet_method: "doubletfinder"`; absent that key, the existing five-run
scDblFinder function and its aggregation remain unchanged. Every seeded R step
uses the chain seed, including internal PCA and singleton reassignment. The
comparison uses the same pre-QC cells without manual QC-cluster removal; this
is an explicit comparison protocol, whereas the package's best-practice discussion
recommends prior removal of low-quality clusters. Native doublet runs pass
`--umap no`; the R step and native probe do not run UMAP.

## Exact checks

Iteration began with fixed 384-cell and 768-cell PBMC subsets. In the 384-cell
precision control, all actual scaling features, scaled values, PCA subspaces,
sweep pANN values, final pANN values, pK and calls agree. One unused recomputed
merged-HVG list still exchanges a tied gene. The strict overall feature-list
check remains failed; this is not hidden by the scoring check.

The production-default full-input checks import R's parents and annotations,
but retain native feature selection. Scaled errors below are measured on aligned
**shared genes**, not across the differing feature lists.

| Input | Gene replacements at initial cutoff | Max scaled error, shared genes | Min PCA subspace cosine | Final scores differing | Cell calls differing | Call Jaccard | pK, same on both |
| --- | --- | --- | --- | --- | --- | --- | --- |
| PBMC | 1 | 9.13e-13 | 0.999936655 | 18 | 0 | 1.000000 | 0.005 |
| CAT-ATAC | 1 | 2.90e-12 | 0.999943124 | 4640 | 6 | 0.994371 | 0.3 |

Both overall exact checks fail. PBMC replaces `ENSG00000123892` with
`ENSG00000172014`; both genes have the same count distribution, and R's standardized
variances differ by about 4e-16. CAT-ATAC replaces `ENSG00000153283` with
`ENSG00000285844`; their count distributions are also identical. Small differences
in the independently computed loess fit alter summation rounding at the cutoff.
Tightening PCA alone does not repair those feature differences.

A separate diagnostic imports the reference scaling features as well as its
parents, and sets PCA tolerance to 1e-10 **on both sides**. It isolates the
remaining scoring implementation; it does not pass or replace the native
feature-selection gate.

| Input | Final pANN differences | Sweep pANN differences | Max BC error | Calls identical | pK identical |
| --- | --- | --- | --- | --- | --- |
| PBMC | 0 | 0 | 9.88e-15 | True | True |
| CAT-ATAC | 0 | 0 | 2.09e-14 | True | True |

PCA subspaces and scaled values pass their numerical limits in these controls.
Without importing annotations, the same-feature, tight-PCA controls give
homotypic-cluster ARI=1.0 for both PBMC and CAT-ATAC; their adjusted expected counts
also match (65 and 1,067 respectively). The CAT-ATAC tight-PCA reference count
is a diagnostic result, distinct from its production-default seed-zero count.

The regression checks cover R's floating-point `seq` grid, including the
4,015-cell/pK=0.1 boundary (401 neighbors for the generated grid, 402 for a literal
0.1); exclusion of constant scaled genes from PCA; and the parent-stream reset
pattern around internal PCA and final simulation. Public R calls reproduce the
exported next-step parents exactly after 2,000 initial normal draws for PBMC/HIV
and 1,999 for CAT-ATAC's sweep subset. The native caller preserves this dependence
using its own random numbers.

The only retained computational shortcut skips merged HVG recomputation that
the package does not use for scaling/PCA. Production versus diagnostic paths
are checked for exact equality of every score, call, selected pK and homotypic
adjustment on both full-input controls. No performance acceptance claim is made.

## Independent-seed comparisons

R seeds are 0–4; native seeds are 11, 23, 37, 41 and 53. Each input has 10 R–R
pairs, 10 native–native pairs and 25 R–native pairs. All calls and scores are
**before QC/doublet removal**. Entries are mean [minimum, maximum]. Absolute
pK and call-count differences are reported for every pair in the archived TSVs.

| Input | Pair type | Pairs | Call Jaccard | Score Spearman | Absolute pK difference | Absolute call-count difference |
| --- | --- | --- | --- | --- | --- | --- |
| PBMC | R-R | 10 | 0.7969 [0.7333, 0.8714] | 0.6734 [0.6498, 0.7053] | 0.0020 [0.0000, 0.0050] | 0.4000 [0.0000, 1.0000] |
| PBMC | native-native | 10 | 0.5516 [0.2150, 0.8333] | 0.5661 [0.2457, 0.8078] | 0.0890 [0.0000, 0.2150] | 0.6000 [0.0000, 1.0000] |
| PBMC | R-native | 25 | 0.6608 [0.1927, 0.8714] | 0.6107 [0.2708, 0.7925] | 0.0468 [0.0000, 0.2150] | 0.5600 [0.0000, 1.0000] |
| CAT-ATAC | R-R | 10 | 0.7026 [0.5587, 0.9180] | 0.9635 [0.9378, 0.9993] | 0.1440 [0.0000, 0.2400] | 7.2000 [1.0000, 14.0000] |
| CAT-ATAC | native-native | 10 | 0.7403 [0.5903, 0.9228] | 0.9759 [0.9453, 0.9991] | 0.1280 [0.0000, 0.2300] | 4.6000 [1.0000, 10.0000] |
| CAT-ATAC | R-native | 25 | 0.7331 [0.5703, 0.9177] | 0.9704 [0.9353, 0.9992] | 0.1256 [0.0000, 0.2400] | 5.3600 [0.0000, 15.0000] |
| HIV | R-R | 10 | 0.8543 [0.8145, 0.9155] | 0.9936 [0.9895, 0.9972] | 0.0060 [0.0000, 0.0100] | 3.4000 [1.0000, 7.0000] |
| HIV | native-native | 10 | 0.8496 [0.8106, 0.8893] | 0.9909 [0.9860, 0.9967] | 0.0160 [0.0000, 0.0300] | 4.8000 [0.0000, 10.0000] |
| HIV | R-native | 25 | 0.8608 [0.7985, 0.9082] | 0.9929 [0.9844, 0.9964] | 0.0108 [0.0000, 0.0200] | 3.6000 [0.0000, 11.0000] |
| Zhao CRISPRa | R-R | 10 | 0.7011 [0.5157, 0.8667] | 0.9786 [0.9485, 0.9982] | 0.1220 [0.0000, 0.2800] | 2.8000 [0.0000, 5.0000] |
| Zhao CRISPRa | native-native | 10 | 0.8440 [0.8162, 0.8571] | 0.9979 [0.9973, 0.9983] | 0.0040 [0.0000, 0.0100] | 2.4000 [0.0000, 4.0000] |
| Zhao CRISPRa | R-native | 25 | 0.7680 [0.5215, 0.8711] | 0.9874 [0.9412, 0.9983] | 0.0664 [0.0000, 0.2800] | 2.2400 [0.0000, 5.0000] |

The literal requested gate counts every cross-tool pair below or above the
original R–R range. The following cells are **below / above**, out of 25 pairs.
An above-range agreement is recorded separately from a below-range agreement;
an absolute difference of zero can be below R's observed nonzero minimum.

| Input | Jaccard | Spearman | Absolute pK difference | Absolute call-count difference |
| --- | --- | --- | --- | --- |
| PBMC | 10 / 0 | 10 / 6 | 0 / 10 | 0 / 0 |
| CAT-ATAC | 0 / 0 | 1 / 0 | 0 / 0 | 1 / 1 |
| HIV | 2 / 0 | 3 / 0 | 0 / 7 | 2 / 2 |
| Zhao CRISPRa | 0 / 1 | 3 / 3 | 0 / 0 | 0 / 0 |

No dataset passes every range check. The observed pK and count sequences are:

| Input | Tool | Cells | Seeds, in order | Calls, in order | pK, in order |
| --- | --- | --- | --- | --- | --- |
| PBMC | R | 3011 | 0, 1, 2, 3, 4 | 65, 66, 65, 65, 65 | 0.005, 0.005, 0.005, 0.01, 0.005 |
| PBMC | native | 3011 | 11, 23, 37, 41, 53 | 65, 66, 66, 65, 66 | 0.22, 0.005, 0.02, 0.005, 0.01 |
| CAT-ATAC | R | 12223 | 0, 1, 2, 3, 4 | 1063, 1066, 1074, 1077, 1073 | 0.3, 0.3, 0.06, 0.07, 0.06 |
| CAT-ATAC | native | 12223 | 11, 23, 37, 41, 53 | 1071, 1068, 1078, 1072, 1074 | 0.07, 0.3, 0.12, 0.3, 0.3 |
| HIV | R | 8123 | 0, 1, 2, 3, 4 | 474, 476, 475, 481, 478 | 0.27, 0.27, 0.26, 0.27, 0.26 |
| HIV | native | 8123 | 11, 23, 37, 41, 53 | 476, 470, 480, 476, 480 | 0.28, 0.28, 0.25, 0.27, 0.26 |
| Zhao CRISPRa | R | 6800 | 0, 1, 2, 3, 4 | 337, 339, 334, 338, 334 | 0.02, 0.3, 0.3, 0.25, 0.3 |
| Zhao CRISPRa | native | 6800 | 11, 23, 37, 41, 53 | 338, 334, 338, 334, 334 | 0.3, 0.29, 0.3, 0.3, 0.3 |

The PBMC native seed-11 pK=0.22 result persists when only the reference feature
list is substituted, with the same native parent pairs and annotations. It is
therefore not explained by the one-gene cutoff difference. A separate diagnostic
ran R seeds 5–14: pK values were `0.005, 0.21, 0.005, 0.01, 0.005, 0.005, 0.01, 0.005, 0.01, 0.005`. R seed 6
selects pK=0.21, showing that a large-pK optimum also occurs in R. Its Jaccard
against the original five R runs spans
0.2596–0.3232.
These extra seeds are **not included in, or used to widen, the primary acceptance
range**. They demonstrate sensitivity of automatic pK selection to simulation;
they do not establish that the cross-tool gate passes.

## Context comparisons

R DoubletFinder versus the saved, five-run scDblFinder calls on the same pre-QC
cells (mean [range] over the five DoubletFinder seeds):

| Input | Call Jaccard | Score Spearman | Saved scDblFinder calls |
| --- | --- | --- | --- |
| PBMC | 0.4459 [0.4345, 0.4615] | 0.4113 [0.3962, 0.4176] | 143 |
| CAT-ATAC | 0.3710 [0.3209, 0.4054] | 0.5873 [0.5454, 0.6187] | 1444 |
| HIV | 0.2360 [0.2270, 0.2505] | 0.3878 [0.3791, 0.4000] | 688 |

HIV hashtag context includes all 8,123 input cells: 470 hashtag multiplets and
7,653 singlets; zero negative/other labels are excluded. Native/hashtag barcode
matching is exact; the saved R-chain scDblFinder tables require a checked,
one-to-one removal of the standard `-1` suffix.

| Caller | Independent results | Calls | Precision, mean [range] | Recall, mean [range] |
| --- | --- | --- | --- | --- |
| R-DoubletFinder | 5 | 474–481 | 0.2387 [0.2269, 0.2589] | 0.2421 [0.2298, 0.2617] |
| native-DoubletFinder | 5 | 470–480 | 0.2372 [0.2229, 0.2500] | 0.2404 [0.2277, 0.2532] |
| native-default-five-internal-runs | 1 | 677–677 | 0.3781 [0.3781, 0.3781] | 0.5447 [0.5447, 0.5447] |

The native default row reuses the prior validated seed-11 output with five
internal iterative-xgb runs. Current real-input checks confirm that this caller's
behavior is unchanged. Hashtags identify cross-tag multiplets and can miss
same-tag doublets. These values provide context; they are not acceptance criteria
or a ranking of callers.

## R step durations and resources

The isolated R DoubletFinder step, including its parameter sweep, used one
computational thread per run. These are observations on a shared server, not a
benchmark or speedup comparison. Seed-zero runs also export intermediate data.

| Input | Mean seconds | Range seconds | Median seconds |
| --- | --- | --- | --- |
| PBMC | 31.71 | 27.27–34.83 | 32.66 |
| CAT-ATAC | 131.83 | 112.76–155.70 | 118.97 |
| HIV | 83.70 | 78.76–89.18 | 82.20 |
| Zhao CRISPRa | 73.46 | 71.99–75.97 | 72.89 |

All work was local. Installations, builds, runs and numerical comparisons were
pinned to allowed CPUs. Most used one thread outside the shared timing lock;
independent single-thread correctness jobs sometimes ran concurrently, with at
most eight computational CPUs used by this task. No result here measures a
multi-core speedup. The full CTest invocation used CPUs 0–7,24–27, the timing lock,
`MSA_TEST_MAX_THREADS=12`, `OMP_THREAD_LIMIT=12`, `OMP_NUM_THREADS=12`, and one
BLAS thread. It held the lock only while testing. CPUs 8–11 were not used.
Earlier queued multi-core commands were cancelled before executing, while
another task held the lock. Administrative file inspection, editing and git
commands were not all affinitized. No cloud resources were created or accessed.

## Checks, limits and evidence

- All **19 analysis suites passed** in a fresh CTest output tree, including all
  76 unit cases, thread repeatability and parent-stream reset tests. CTest took
  121.04 seconds under the lock.
- On real PBMC input, iterative-xgb with its default five runs and legacy
  Scrublet have byte-identical biological TSVs and exactly equal values in all
  50 checked HDF5 datasets versus the `14bfce5` binary. Differences excluded from
  this comparison are run provenance, stage timing, and 15 explicitly named
  iterative per-run elapsed-time fields. Whole provenance-bearing files are not
  claimed byte-identical.
- R reference dispatch, the unchanged five-run scDblFinder requirement, and
  parsing of both complete-chain scripts pass. The scDblFinder script itself is
  unchanged. The complete downstream R chains are not rerun: the requested
  isolated doublet steps are run on shared processing outputs.
- R's random numbers, R IRLBA iteration path and loess floating-point path are
  not reproduced. Shared-feature precision controls pass downstream scoring,
  but native feature identity and the primary statistical gates remain failed.
  Matching them is outstanding before treating this as an accepted compatibility
  replacement or beginning a performance optimization campaign.

Evidence is in the task output directory, separate from the repository:
`reference-default/`, `native-protocol/`, `summary-protocol-*/` (all 180 pair
comparisons plus run/target tables), `exact-protocol-*.json`,
`homotypic-controls.json`, `feature-sensitivity.json`, `pk-diagnostic.json`,
`context-protocol/`, `legacy-*-protocol-comparison.json`, `protocol-source-hashes.json`,
`rlib_v2/installed.tsv`, and `logs/ctest-final.log`. Per-run command/status receipts
record seeds, CPU affinity, thread count and exit status. The tested production
source content matches implementation commit `8518ea9`; the pre-commit binary's
embedded revision is the base revision with a dirty-worktree marker, so source
hashes identify the tested content independently of that string.
