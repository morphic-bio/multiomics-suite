# Multiomics Suite 0.10.0

Released locally on 29 September 2026 (tag `v0.10.0`). Every gate passed; see
[Validation](#validation).

Multiomics Suite 0.10.0 links the analysis layer into the `multiomics`
executable, so one executable both processes and analyses. `multiomics
analyze` runs the analysis layer with the same options and outputs as the
standalone `multiomics-analyze`. Processing is unchanged from 0.9.0. A new
feature, so a minor release.

## What is new

- **`multiomics analyze`.** The analysis layer (`libmsanalysis`, C++17) is part
  of the executable. `multiomics analyze run|regulatory|perturbation|
  differential|resolve-spec|normalize|harmony|op|inspect|synth|version` takes
  the standalone CLI's arguments and writes the same outputs. The layer's
  methods, defaults and validation are unchanged (`analysis/METHODS.md`,
  `validation/analysis_layer/STATUS.md`); its default motif collection is
  still `jaspar2026-untrimmed` with the `strict` short-motif policy.
- **Analysis pins in manifest v3 and the input digest** (input format 3):
  - RapidGLM `56a1561` (tree `ab55c21`) and XGBoost v1.7.6 `36eb41c` (tree
    `a94cbc6`, dmlc-core `81db539`), fetched and verified like the processing
    components;
  - the analysis layer's vendored headers (tree `661fff78…`) and reference
    data (tree `18b826ec…`, each file's SHA-256, the two JASPAR 2026
    collections);
  - HDF5 1.10.7, OpenBLAS 0.3.20 (pthread), LAPACKE 3.10.0 and the GCC 12
    Fortran runtime, by tarball or package SHA-256;
  - the Boost header version, and the language standard of each component
    (integration C++11, analysis C++17; STAR Suite, XGBoost and dmlc-core keep
    their own).
- **Reference data compiled in.** The JASPAR collections, gene sets and
  dialect mappings (1.6 MB) are part of the executable, read from memory as
  `embedded:analysis/data/...` and checked against their SHA-256 at first use.
  No data directory ships beside the executable, and none is compiled in as a
  host path. `--motif-data-dir` still points a run at a directory.
- **Still one executable.** HDF5, OpenBLAS, LAPACKE and the Fortran runtime are
  linked statically. The dynamic libraries are those of 0.9.0 (libc, libm,
  libstdc++, libgcc_s, libgomp, zlib, bzip2, xz, libdeflate, libcrypto); the
  builder refuses any other. The executable grows from 15.5 MB to about 59 MB.
- **`--components`** lists the analysis components, the analysis pins and the
  native library versions. `multiomics analyze version` names the host
  executable, its version and input digest, and every analysis run record
  carries them.

## Compatibility

- **Processing** is unchanged: the same STAR Suite v1.10.0, Chromap Suite
  v1.1.0 and RapidMACS `34df448`, the same 58 ATAC options and the same
  recipes. G-M1 compares every fixture with the frozen references.
- **OpenBLAS threads.** Statically linked OpenBLAS starts a thread pool of one
  thread per CPU before `main`. `multiomics` starts it with one thread for
  every command except `analyze` (it sets `OPENBLAS_NUM_THREADS=1` before
  OpenBLAS initialises, unless the caller set it, and removes it again in
  `main`), so processing starts no idle BLAS threads. `analyze` keeps the
  standalone behaviour.
- **Analysis outputs.** `multiomics analyze` writes what the standalone CLI
  writes. The analysis layer's build record (`build` in run records and in
  `.uns['analysis']`) differs in documented fields only:
  `source_resolution` (`sources-lock-v1`), `dependencies.htslib` (1.23 static),
  `dependencies.rapidmacs_linkage`, and the new `data` (embedded, digest) and
  `host` (executable, version, input digest) entries. Paths of bundled data in
  run records read `embedded:analysis/data/...`.
- **Standalone builds** of `multiomics-analyze` still work from the
  repository: with a v3 manifest, pass `-DRAPIDMACS_DIR`, `-DRAPIDGLM_DIR` and
  `-DXGBOOST_DIR` (the merge had made the layer refuse a v3 manifest without a
  sources lock).
- **RapidGLM is a private repository without tags.** Builds fetch it by commit
  with credentials (SSH on a host; a token passed as a BuildKit secret in the
  container build). A public build of 1.0.0 needs RapidGLM published or
  vendored.

## One invocation: what holds and what does not

"Analysis in the same run" does not hold as one process. Processing and
analysis are two commands of one executable. A single-run command
(`multiomics count`) is planned for 1.0.0. What holds now:

- **Same executable, two commands.** Processing (`multiomics …`) writes STAR
  Solo matrices and the AEV1 ATAC sidecar; `multiomics analyze run` reads them
  directly (`--rna-mex`, `--fragments` with the sidecar, `--barcode-translate`,
  `--protein-raw-mex`) with no Python step. `multiomics analyze run` was run
  on the STAR Solo matrices and sidecar of the DOGMA-plex lane-1 fixture
  (2M reads).
- **Not one process.** Running analysis inside the processing invocation would
  need a new orchestration mode: STAR Suite's `runMain` may be entered once
  per process, several of its modes end the process themselves, and carrying
  analysis options on the processing command line would add host parameters
  to the 58-option contract. It is not implemented.
- **MuData packaging is still Python.** The DOGMA-plex lane object (HTO,
  CellTag conditions, guide calls, final cells) is built by
  `scripts/build_dogmaplex_lane_mudata.py`; `perturbation` analysis reads it.
  RNA/ATAC/protein analysis does not need it.

## Validation

All gates ran on one binary, the release artifact. It was built from commit
`c371450` (build-source commit `6db0115`) against STAR Suite v1.10.0
(`67211a2`), Chromap Suite v1.1.0 (`a47f077`), RapidMACS `34df448`, RapidGLM
`56a1561` (untagged) and XGBoost v1.7.6 (`36eb41c`). The STAR Suite, Chromap
Suite and XGBoost tags were verified in their published repositories, and no
local source overrides were used.

**Binary.**

| Role | Input digest | SHA-256 | Build |
|---|---|---|---|
| Release artifact | `eec410cbd65e2a2d786b7eaa9a91a0f1eb8cfcdff667c41ff1b2839e46f3764b` | `f1a0894caff7022ca98fef3e8f6a5158f2a27d6233d7e02b5c76d6c8d02aa302` | Clean `--release` container build, builder image `sha256:602e42f1…`; 59,295,904 bytes |

**Gates.**

| Gate | Result |
|---|---|
| G-M3 | Passed. Two clean container builds (no cache, fresh clones, components fetched from their repositories) gave the same SHA-256, `f1a0894c…`, the same input document and the same 13 archive checksums. RapidGLM was fetched with a token passed as a BuildKit secret; the token appears in no build log, receipt, build context, image history or runtime-image file |
| G-M1 | Passed, 5 of 5 fixtures: DOGMA-plex lane 1 (2M reads), DOGMA-plex five-arm, PBMC 3k, HIV DOGMA four-arm and CAT-ATAC (100k reads each). Every exit code matches the reference, and no file differs outside the policy. The accepted entries used are the lane-1 ADT row order and the CAT-ATAC BAM recompression |
| G-A1 | Passed, 10 of 10 cases: analysis parity with a standalone `multiomics-analyze` built from the same commit (details below) |
| G-M2 | Passed as a sanity check under the author's direction (29 September): within limits; host contention accepted. Lane 1 at 20M reads per arm, 32 threads, sidecar output, three alternating pairs against the 0.9.0 release artifact `62f4c6d2…`. Median wall time 218.86 s (0.9.0) against 221.97 s, +1.42% (limit 3%). Median peak RSS 51,035,368 against 51,240,712 KiB, +0.40% (limit 2%) |

**G-M1.** The frozen references were produced from the 0.9.0 worktree, and
the comparator's rule for absolute paths assumed one checkout. The first
comparison therefore differed in lane 1 and five-arm only in absolute paths to
this repository's manifests. The comparator now takes the reference's
repository root (`--reference-repo-root`, `9d01c67`); with it all five fixtures
pass. No policy list changed.

**G-A1 (analysis parity).** Each case was run once with `multiomics analyze`
on the release artifact and once with a standalone `multiomics-analyze`
(`c3d10eac…`) built from `c371450` with manifest pins, system HDF5 1.10.7 and
HTSlib, shared OpenBLAS and the data on disk. The two output directories were
compared file by file:

- tables and other text are byte-identical;
- JSON and HDF5 files are equal in every value, after run timing and host
  fields are removed and each run's output and data directories are
  normalised;
- the build record differs only in `source_resolution`, `dependencies.htslib`,
  `dependencies.rapidmacs_linkage`, `data` and `host`.

HDF5 files are never byte-identical run to run, because HDF5 records each
object's modification time. The ten cases:

- Step 5c `regulatory` on T1, with the default collection at seeds 42, 1 and 2
  and with `jaspar2026` at seed 42;
- Step 5c `regulatory` on T4 (HIC2 knockdown), with the same four settings;
- Phase 3 T1: `run` on the 9,631 labelled cells;
- Phase 4 T1: logistic-regression DA on 512 peaks, monocyte against B
  (RapidGLM).

The first run failed one case, `phase3_t1_ours`. The only differences were 20
step-duration fields named `seconds` in `run_record.json` and in three HDF5
files. The author approved (29 September) treating step `seconds` as volatile,
like the other run timing fields (comparator commit `f90e8d6`). A
re-comparison of the original outputs passed, and so did a fresh rerun of the
case. The other nine cases passed on the first run.

`analysis.h5mu` differs in size by about 4 KB between the standalone and
in-binary runs. The in-binary file has 8 more build-identity objects (32
against 24; 246 bytes of content), and the standalone file's own size varies
run to run by about 128 bytes.

**G-M2.** One of six runs (`new_2`, 0.10.0) was flagged contaminated by the
host monitor: other processes accounted for 21% of the device I/O (limit 5%).
The G-M2 report therefore has status `failed` on validity only; it is kept as
is in `releases/v0.10.0/G-M2.json`. The per-run wall times were 292.48,
217.51 and 218.86 s for 0.9.0 and 221.97, 220.20 and 225.07 s for 0.10.0. All
six runs exited 0 with 80,000 ATAC permit acquisitions and a clean permit
invariant at exit. An earlier series was stopped during its first run and is
kept as `*_killed_20260929*`; it was not used.

**OpenBLAS threads on the release artifact.** `strace` counts no thread
creations for `--version`, `--components` and `atac-peak-mex --help`, and 31
for `analyze version` (the standalone CLI's behaviour on this 32-CPU host).

Build receipt, gate records and evidence hashes are in
[`releases/v0.10.0/`](../releases/v0.10.0/): `build.json`, `gates.json`,
`binaries.json`, the per-gate reports (`G-M1.json`, `G-M2.json`, `G-M3.json`,
`G-A1.json`), the release manifest and the timing-driver hashes.

## Known limitations

- **One invocation.** Processing and analysis are two commands; see above. A
  single-run command (`multiomics count`) is planned for 1.0.0.
- **RapidGLM is private and untagged.** A build from published sources needs
  it published or vendored.
- **Analysis HDF5 outputs are not byte-reproducible** run to run (object
  modification times); they are compared by content.
- **Paper case studies** were not re-run on 0.10.0. G-A1 shows that the
  executable's analysis outputs equal the standalone layer's on the recorded
  inputs.
- **Build-directory dependence** (HTSlib's recorded compiler flags) is as in
  0.9.0: the pinned container build is reproducible (G-M3), and a host build
  elsewhere gives a different SHA-256.
