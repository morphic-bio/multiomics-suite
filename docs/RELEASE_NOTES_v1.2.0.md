# Multiomics Suite 1.2.0

Built from STAR Suite 1.15.0, Chromap Suite commit `0cdd390` (1.2.1 with RapidMACS 1.3.1),
RapidMACS 1.3.1 and RapidGLM 1.9.3. `compatibility_manifest.json` has the exact commits.

## New

- **Guides with other feature libraries.** One `count` run takes RNA, ATAC and CRISPR
  guides together with an antibody library, a hashtag library, a custom tag library, or
  several of these. See [Guide-to-target design](guide-target-design.md).
- **High-multiplicity screens.** `count` accepts a guide caller with a minimum UMI count
  and separate tests of RNA pairs, targeted sites and nearby peaks, each with its own
  pairs, covariates, calibration and adjustment. P values can be calibrated on the
  non-targeting guides. See [High-multiplicity tests](../analysis/METHODS.md#high-multiplicity-tests-from-a-guide-design).
- **Optional CUDA build** for the association tests. The default build is CPU-only.
- **Input files in the run record.** `multiomics_run.json` has a `libraries` list with
  every input file of each library, its size, and the number of read pairs or table rows
  read from the library.
  `--resume` stops when the files of a library that was already counted have changed.

## Changed

- **STAR indexes without splice junctions are refused.** STAR Suite 1.14.2 and earlier
  left the annotated junctions out of an index when they downloaded its reference
  (`--autoIndex Yes` without `--sjdbGTFfile`). Some reads of ribosomal protein genes were
  then counted for other genes. `count` and `reference init` now stop on such an index.
  Build it again with STAR Suite 1.15.0, make a new reference manifest, and count the data
  again. See the [STAR Suite release
  notes](https://github.com/morphic-bio/STAR-suite/blob/v1.15.0/docs/RELEASE_NOTES_v1.15.0.md).
- The number of cells expected in cell calling is estimated with new code. Cell lists stay
  the same or change slightly.
- Analyses run with one OpenBLAS thread and one OpenMP default thread, and with one
  OpenBLAS kernel (Haswell) on x86-64 processors that have AVX2 and FMA, unless the
  environment sets these values. Before, `count` gave OpenBLAS as many threads as
  `--threads`, and results could differ in their last digits between thread counts.
  Set `OPENBLAS_NUM_THREADS` and `OPENBLAS_CORETYPE` to choose other values.
- libquadmath is no longer linked. No linked code uses 128-bit reals.

## Documentation

- The number of UMAP epochs is described as the program computes it.
- The [list of third-party software](../analysis/THIRD_PARTY_LICENSES.md) is written for
  the released executable.
