# DoubletFinder allocation and neighbor-sort optimization — 13 October 2026

The optimized caller preserves the preceding native results exactly across five
seeds on PBMC, CAT-ATAC, HIV and Zhao CRISPRa. The existing numerical differences
from R described in [RNG_MATCH.md](RNG_MATCH.md) are unchanged.

Three paired, alternating-order measurements on one CPU give:

| Dataset | Previous native mean [range] | Optimized mean [range] | Speedup | Peak RAM, previous / optimized |
| --- | ---: | ---: | ---: | ---: |
| PBMC | 4.411 [4.405–4.421] s | 2.931 [2.920–2.936] s | **1.50×** | 0.283 / 0.283 GiB |
| CAT-ATAC | 48.198 [48.117–48.268] s | 23.332 [23.251–23.381] s | **2.07×** | 1.397 / 1.397 GiB |

These are complete DoubletFinder-stage times, including the parameter sweep.
All six paired comparisons have exact biological outputs. Peak RAM is the mean
of the three process high-water marks; no material change was observed. This is
a native-before/native-after comparison; R was not re-timed in this campaign.

Implementation commits on `feat/doubletfinder-compat-20261012`:

- `3fa4c51`: reuse scratch buffers and reserve artificial-count storage.
- `6d396f2`: select the exact neighbor prefix, then sort it.

The comparison baseline is the implementation from `f5bc3f0`, documented in
`c1544c4`. Work is local only; nothing is pushed, merged or tagged.

## What the profile showed

Wall-time instrumentation of the one-thread production path, seed 1:

| Input | Cells | DoubletFinder total | Neighbor sorting | PCA | Distance evaluation | Neighbor-buffer allocation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Small PBMC fixture | 384 | 0.238 s | 11.0% | 47.1% | 1.1% | 0.1% |
| PBMC | 3,011 | 4.234 s | 53.2% | 24.1% | 3.8% | 0.5% |
| CAT-ATAC | 12,223 | 48.371 s | 76.8% | 8.7% | 4.3% | 0.5% |

The small fixture is useful for rapid correctness checks but does not expose the
same performance balance as larger inputs. Exact distance evaluation was much
cheaper than maintaining the sorted neighbor prefix with `std::partial_sort`.
The default sweep requests neighbors out to 30% of merged cells.

`perf` was unavailable under the host's permission settings. Valgrind failed
before program startup with its `vgPlain_safe_fd` assertion. No host settings
were changed. Instead, `profile_native.py` compiled a separate, instrumented
copy with the original release flags and library objects. Its PBMC and CAT-ATAC
outputs match the baseline exactly. Per-row timers add overhead; the performance
comparison below uses uninstrumented binaries.

A follow-up CAT-ATAC profile preserves the same outputs and measures neighbor
sorting at 13.625 seconds, down from 37.133 seconds. Neighbor-buffer allocation
drops from 0.241 seconds to less than 0.001 seconds. Sorting still accounts for
about 58% of the optimized profile, with PCA about 16%; more complex changes
such as selecting only the requested rank boundaries remain future work.

## Changes, in order

1. Allocate distance and cumulative-count buffers once per OpenMP worker per
   neighborhood pass, then overwrite them for each cell. On one-thread CAT-ATAC,
   this reduces these two buffers from 144,446 allocations to 14.
2. Reserve the sparse artificial-count arrays before copying observed counts,
   using the parent row sizes as a capacity bound. Reuse the sweep score buffer,
   reserve its small statistics vectors, and move final scores when no diagnostic
   trace needs to retain them.
3. Replace heap-based partial sorting with `std::nth_element`, followed by
   `std::sort` on the selected prefix. The comparator remains the complete
   `(squared distance, cell index)` ordering. Include the first point before
   omitting it, preserving the reference's behavior for duplicate zero distances.

The allocation-only pilot preserved all checked outputs. Its first paired PBMC
run changed from 4.263 to 4.227 seconds; CAT-ATAC changed from 47.962 to 47.221
seconds. These exploratory runs overlapped compilation on other allowed CPUs,
and later repeats varied. They establish a small effect, not a precise allocation
speedup. Peak RSS was essentially unchanged; these scratch-buffer changes do not
remove the larger expression matrices. Sorting produced the larger improvement.

No approximate neighbors, reduced sweep grid, changed arithmetic, PCA tolerance,
feature ranking, or random-stream changes are part of this optimization.

## Correctness checks

- Small fixture, seeds 0 and 4: all **62 diagnostic files per seed are
  byte-identical**, including parent arrays, feature lists, scaled matrices,
  PCA coordinates, all sweep scores/statistics, selected pK and final calls.
  The production path also equals the diagnostic path in each run.
- PBMC, CAT-ATAC, HIV and Zhao CRISPRa, seeds 0–4: **20/20 exact comparisons**
  against saved outputs from the preceding native binary. Every biological TSV,
  all 50 biological HDF5 datasets per run, and the complete DoubletFinder result
  record match. Exclusions are provenance and explicitly recorded elapsed times.
- The optimized DoubletFinder object used for those 20 checks is byte-identical
  to the object in the fresh final build: SHA-256
  `6bf25b2f1a0575a8fe6e879d98c1e6a24150ceeb4d3a0aacc8c6a020bfbc0306`.
- Direct neighbor tests cover equal distances, duplicate zero distances,
  index-order ties and selecting the entire input. The integration check also
  compares all sweep statistics and scores with one versus four threads.
- Fresh full test run: **19/19 analysis suites and 81/81 unit cases pass**.
- Both existing callers, iterative-xgb with five internal runs and legacy
  Scrublet, reproduce the original `14bfce5` PBMC baseline: biological TSVs are
  byte-identical, all 50 biological HDF5 datasets match, and result records match
  after excluding the explicitly listed timing fields.
- Full PBMC and CAT-ATAC, seed 1, with four and twelve threads: all biological
  TSVs and all 50 HDF5 datasets match the one-thread output exactly. The full
  DoubletFinder result record differs only in its recorded thread count.

## Thread-count observations

The optimized caller was also run once per dataset at four and twelve threads,
under the timing lock. One hardware thread per physical core was selected.
The four-thread run uses four performance cores; the twelve-thread run adds
eight efficiency cores. These are observations on this hybrid CPU, not a claim
about scaling to twelve identical cores. BLAS remains single-threaded.

| Dataset | One thread, three-run mean | Four threads, one run | Twelve threads, one run |
| --- | ---: | ---: | ---: |
| PBMC | 2.931 s | 1.925 s | 1.920 s |
| CAT-ATAC | 23.332 s | 11.381 s | 9.327 s |

## Measurement protocol and receipts

The final paired measurement uses the complete isolated DoubletFinder stage,
including its parameter sweep, from saved RNA counts. It excludes input loading
and output writing. Both binaries use one computational thread, BLAS uses one
thread, UMAP is disabled, and seed 1 is fixed. Three fresh-process pairs alternate
baseline/candidate order. Each pair must have exact biological outputs.

The host is an Intel Core i9-13900KF; one-thread measurements use CPU 0. The paired
runs hold the shared timing lock, after this task's compilation and correctness
runs finish. Other server activity can still affect observations. Peak RAM is
process-lifetime RSS, including input data and runtime overhead.

All computational commands use the permitted CPU set and at most 12 threads.
The full test suite and multicore checks hold the shared timing lock. Builds,
diagnostic exports, profiling and the 20 seeded correctness checks use one CPU
outside the lock; the final paired timing campaign also holds the lock despite
using only one CPU. The short targeted unit check used four permitted CPUs.

All raw receipts are in the task output's `optimization-20261013/` directory:
`profile-summary.json`, `allocation-small-checks.json`,
`allocation-measurements.json`, `sort-small-checks.json`,
`sort-correctness.json`, individual `*-check.json` files,
`source-binary-hashes.json`, `ctest.log`, and `paired-timing/`.
The completed `summary.json` and `scaling.json` collect the measurements and
thread-count checks; `legacy-*-check.json` records the unchanged existing callers.
The profile builder saves the instrumented source and compile/link commands.
`benchmark_native.py` saves binary hashes, full commands, timings, peak RSS and
exact-output comparisons for each pair. See [README.md](README.md) for usage.
