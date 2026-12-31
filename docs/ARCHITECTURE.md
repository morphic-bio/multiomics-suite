# Multiomics Suite architecture

Multiomics Suite 1.0.0 builds one executable, `multiomics`, that both
processes and analyses. It is built from three pinned processing components
and the analysis layer:

- **STAR Suite** aligns and counts RNA and feature-barcode reads and owns the
  thread-permit pool.
- **libchromap**, from Chromap Suite, aligns ATAC reads.
- **RapidMACS**, which Chromap Suite carries as a submodule, calls peaks.
- **The analysis layer** (`libmsanalysis`, C++17, in this repository under
  `analysis/`) runs secondary analysis as `multiomics analyze`. It links two
  pinned components, **RapidGLM** (the statistics engine, header-only) and
  **XGBoost** (the classifier of the iterative doublet method), and its
  reference data (JASPAR collections, gene sets, dialect mappings) are
  compiled into the executable.

The code that joins the components is part of Multiomics Suite:

- the ATAC contract, meaning the configuration passed to libchromap and the
  fragment file it returns;
- the host that runs ATAC mapping inside STAR Suite's run on the shared permits;
- the 58 ATAC parameters (59 since 1.0.0, below);
- the peak and matrix step;
- the ATAC evidence reader;
- the CBQ adapter and the experimental multiome cell-calling tools.

Engine code stays in the component repositories. STAR Suite has no knowledge
of ATAC. The analysis layer was developed on `feat/analysis-layer` and merged
for 0.10.0; its methods and validation are in `analysis/METHODS.md` and
`validation/analysis_layer/STATUS.md`.

The integration sources were moved from STAR Suite `6e83853` with minimal edits.
`native/source_provenance.json` records the original path and SHA-256 of each of
the 28 moved files in this repository, and edited files keep the STAR Suite MIT notice
(`native/STAR-SUITE-LICENSE`).

## Components and pins

`compatibility_manifest.json` (manifest version 3) names each component's
repository, commit, source tree and contract version, plus a tag label. The
commit and tree are the pins. The tag is a name that the builder checks but
that does not enter the build identity.

| Component | Role in the executable | 1.2.2 pin |
|---|---|---|
| STAR Suite | `libstar_suite.a`: the run, RNA and feature work, permit pool | `v1.15.0`, commit `c510d9745404ee24a4694a0ec3b99eebc5071316`, tree `ab46289fd3225a7cd87614b01caf8f38edcd5c6d` |
| Chromap Suite | `libchromap.a`: ATAC alignment, barcode correction, AEV1 writer | commit `0cdd390a5dd992c9e307d4caaa8b8dbd4a02afe0`, tree `14d9969520db8da7f8c555d150526b35e1f78396` (after 1.2.1) |
| RapidMACS | `librapidmacs.a`: peak calling | Chromap Suite's `third_party/rapidmacs` gitlink, `v1.3.1`, commit `2ff92b6cf3044925073179675167afe279e0c60e`, tree `5ba45446f5be47f90a72b87a4f7b0cbb04d316da` |
| HTSlib | BAM/BGZF I/O for all three and the analysis layer | 1.23, static, tarball SHA-256 `63927199ef9cea03096345b95d96cb600ae10385248b2ef670b0496c2ab7e4cd` |
| RapidGLM | statistics engine of the analysis layer (header-only; an optional CUDA backend) | `v1.9.4`, commit `6e31532c5c4de71dd946b78a22565bc4eac44ee9`, tree `02808e01ff6df161caad8b329428422a357f9dae` |
| XGBoost | classifier of the iterative doublet method (static) | `v1.7.6`, commit `36eb41c960483c8b52b44082663c99e6a0de440a`, tree `a94cbc69a74d3e8c26dac6b375b46d108a6e154d`; dmlc-core `81db539`, tree `5b40b93` |
| HDF5 | `.h5ad`/`.h5mu` I/O of the analysis layer | 1.10.7, static (thread-safe, v1.8 API mapping), tarball SHA-256 `7a1a0a54371275ce2dfc5cd093775bb025c365846512961e7e5ceaecb437ef15` |
| OpenBLAS, LAPACKE | BLAS/LAPACK for RapidGLM | static archives from Ubuntu 22.04 `libopenblas-pthread-dev_0.3.20+ds-1` (SHA-256 `47d50a58…`) and `liblapacke-dev_3.10.0-2ubuntu1` (`728598f9…`), the builds RapidGLM was validated with; GCC 12 Fortran runtime static |
| Analysis layer | `libmsanalysis`, `multiomics analyze` | this repository (`analysis/`), covered by the build-source commit; vendored headers tree `661fff78…`, data tree `18b826ec…` with each file's SHA-256 in the manifest |

`scripts/build_multiomics.py` enforces the pins:

1. **Tag.** `git ls-remote` must resolve the tag (peeled) to the manifest
   commit.
2. **Source.** Only the pinned commit is fetched, at depth one, into
   `build/sources/<component>/<commit>`. Its tree must equal the manifest tree,
   with no tracked modifications. The same checks run again after the build.
3. **RapidMACS.** Chromap Suite's gitlink for `third_party/rapidmacs` must equal
   the manifest's RapidMACS commit. That submodule is fetched and checked the
   same way. It is the only RapidMACS copy compiled into the executable.
4. **HTSlib.** The tarball must match its SHA-256. It is configured without
   network or plugin support and linked statically into every component, so
   STAR Suite, libchromap, RapidMACS and the analysis layer use one HTSlib.
5. **Analysis components.** RapidGLM and XGBoost are fetched by commit like
   the others; XGBoost's dmlc-core gitlink must equal its pin before that
   submodule is fetched. RapidGLM's repository is private: the builder fetches
   it over SSH on a host, or with a token the container driver passes as a
   BuildKit secret (never in a layer, log or receipt).
6. **Native libraries.** The HDF5 tarball and the OpenBLAS and LAPACKE
   packages must match their SHA-256s. HDF5 is built from a fresh extraction
   with the manifest's configure flags. `native/cmake/static/` replaces CMake's
   HDF5, BLAS, LAPACK and LAPACKE lookups with these archives, so nothing on
   the build host is searched. The executable may need only the 0.9.0 dynamic
   libraries (libc, libm, libstdc++, libgcc_s, libgomp, zlib, bzip2, xz,
   libdeflate, libcrypto); the builder refuses any other.
7. **Analysis sources and data.** The trees of `analysis/third_party` and
   `analysis/data` at the build-source commit, and every data file's SHA-256,
   must equal the manifest.
8. **Local overrides.** `local_sources.json` may point a component at a local
   checkout during development. The same commit, tree and clean checks apply,
   and the receipt records the override. Release builds refuse overrides and
   require a pinned builder-container digest.

`build/sources.lock.json` records the resolved local paths for other build
consumers, including the analysis layer (see the last section).

## Build identity

The executable embeds an **input digest**: the SHA-256 of a canonical JSON
document (`build/inputs.json`, input format version 3). Canonical form is UTF-8,
sorted keys, compact separators, no NaN or infinity, and one trailing newline.

**The document contains:**

- the Multiomics version;
- each component's repository, commit, tree and contract version, including
  RapidGLM and XGBoost (with dmlc-core);
- the analysis pins: the vendored-header and data trees, each data file's
  SHA-256 and the motif collections;
- the native libraries' versions, package or tarball checksums and linkage;
- the portable identities from the sources lock and the HTSlib version and
  tarball hash;
- the commit covering the native and build sources (`native/`, the build,
  provenance and container scripts, `containers/`, and the analysis layer's
  `CMakeLists.txt`, `cmake/`, `cli/`, `include/`, `src/`, `third_party/` and
  `data/`);
- the C and C++ compiler versions, the Boost header version and the
  builder-container digest;
- the build flags, including the language standard of each component
  (integration C++11, analysis C++17; STAR Suite, XGBoost and dmlc-core keep
  their own) and the HDF5 configure flags;
- the integration section (ATAC contract version 1, 59 parameters).

**It excludes:**

- local paths, host names and timestamps;
- tag labels, download URLs and notes;
- anything known only after the build, such as checksums.

A documentation-only or label-only commit therefore leaves the digest
unchanged. A change to native or build sources, or to any component commit or
tree, changes it.

**Builds are deterministic by construction:**

- `SOURCE_DATE_EPOCH` is fixed at zero.
- Compiler launchers apply `-Werror=date-time` and component-relative
  `-ffile-prefix-map` to every nested make, so `__DATE__`/`__TIME__` fail the
  build and compiled code carries no build paths.
- HTSlib records its configure-time compiler and flags (`HTS_CC`,
  `HTS_CFLAGS`) in the library. These strings name the build directories, so
  the executable's bytes depend on where it is built. Release builds run in the
  pinned builder container with fixed paths (`/src`, `/build`), and two clean
  container builds give the same SHA-256 (gate G-M3). A host build elsewhere
  gives a different SHA-256, with identical component archives.
- No component uses `-march=native`; Chromap and RapidMACS use `-msse4.1`.
- HDF5's embedded configure summary (which names the host and date) is
  disabled. The analysis layer records the build-source commit, not the
  checkout's `HEAD`, and its compiled-in data carry no build path.

**The build is recorded at three points:**

- **In the executable.** `multiomics --version` prints the version and input
  digest. `multiomics --components` prints the compiled-in component
  identities, the analysis pins and the native library versions. `Log.out`
  records the same. `multiomics analyze version` prints the analysis layer's
  build record, which names the host executable, its version and input
  digest; every analysis run record and `.uns['analysis']['build']` carry it.
- **After the build.** `build/receipt.json` records:
  - the input document and digest;
  - the executable's SHA-256 and each archive's SHA-256 (including
    `libmsanalysis`, XGBoost, dmlc-core, HDF5, OpenBLAS, LAPACKE and the
    Fortran runtime);
  - the commands and the build log's SHA-256;
  - `ldd` output, the tag labels, how each private component was fetched and
    the language standard observed for each component.
- **After the gates.** `releases/<version>/` holds `build.json`, `gates.json`
  and each gate's evidence. Every result is bound to both the input digest and
  the executable SHA-256.

`scripts/run_multiomics.py` runs the executable. Before it runs, the wrapper
checks the manifest, the completed receipt and the executable on disk: the
input digest and SHA-256 must match. Each run record carries both values.

## Implemented contracts

### STAR Suite host API, version 1

STAR Suite v1.10 builds `libstar_suite.a` alongside the standalone `STAR`
executable and exports `core/legacy/source/host/StarHost.h`. None of the API
mentions ATAC, Chromap, peaks or fragments.

- **Entry point.** `star::host::runMain(argc, argv, hooks)` runs one STAR run.
  With no hooks it is the standalone `STAR` run.
- **Parameter pass-through.** STAR's parser offers each name it does not know
  to `hooks->parameter`, with STAR's input level. An accepted name stays in
  STAR's recorded command line (`Log.out`, BAM `@CO`), and `--parametersFiles`
  can carry it. The input level lets the host tell defaults from user-set
  values.
- **Lifecycle callbacks.**
  - `preflight` and `start` run after the genome is loaded, just before
    mapping.
  - `finish` runs after all STAR work, before the permit exit check and the
    final logs.
  - Errors return as text, and STAR exits with its parameter or runtime exit
    code.
- **Permit plan.**
  - `extraPermitThreads` enlarges the pool beyond `runThreadN`.
  - `initialFloors` sets the three domains' starting floors.
  - `externalActive` lets STAR refuse incompatible routes (the fused Flex
    route).
  - `requiresFullPoolAtExit` tightens the exit invariant.
  - `externalLabel` names the third domain in STAR's logs.
- **Permit facade.** `permitsEnabled`, `permitAcquire`, `permitRelease`,
  `permitMarkComplete`, `permitSetFloors` and `permitSnapshot` operate over the
  domains `Map`, `Feature` and `External`. `logMain` writes to `Log.out` under
  STAR's log lock, and `timestamp` returns STAR's time format.

The allocator stays in STAR Suite, because standalone STAR uses it for mapping,
feature and BGZF work. Multiomics labels the external domain `atac`, so log
lines keep the names used before the move. The header declares
`kApiVersion = 1`, and the manifest records `host_api_version: 1`; a change to
the hook signatures fails at compile time.

### ATAC host and parameters

`native/src/atac_host.cpp` and `atac_hooks.cpp` implement the hooks. There are
59 ATAC parameters. 58 keep their names, types, defaults and validation
messages from STAR Suite `6e83853`:

- 43 `chromapAtac*`;
- 11 `multiomeAtac*`;
- four ATAC permit parameters: `dynamicThreadAtacFloor`,
  `dynamicThreadAtacController`, `dynamicThreadAtacWorkEstimate` and
  `dynamicThreadTelemetryIntervalSec`.

Multiomics added one: `chromapAtacLowMemFinalizeThreads` (default 0), passed to
Chromap Suite 1.2.0's `MappingParameters::low_mem_finalize_threads`. With
`--chromapAtacLowMem 1`, Chromap merges each reference's spill files in its
own task; 0 uses `--chromapAtacThreads` tasks and 1 keeps the serial merge.
Under the permit pool every merge task holds an External permit, so the pool
bounds the merge's concurrency. Chromap caps the number of tasks by the
open-file soft limit, and the library never changes it; so `multiomics`
raises its soft limit to the hard limit at start for `count`, the processing
command and `atac-contract-runner`, as the `chromap` command line does
(`native/src/open_files.cpp`). It never lowers a limit or goes past the hard
limit, logs the old and new values (stderr, and `Log.out` for processing), and
continues with a warning if the raise fails.

The table is `native/include/atac_parameters.def`. A compiled parity test
checks it against a fixture extracted from that source commit plus the list of
added parameters (`tests/reference/atac_parameters_added.json`): 59 names,
types and defaults; 59 assignments; 40 rejected and 9 accepted
configurations. The recipes' command lines are unchanged apart from the
executable.

During a run, the host:

1. validates the ATAC configuration at `preflight`;
2. starts libchromap on a worker thread at `start`, so ATAC mapping overlaps
   STAR's RNA and feature mapping in one pool;
3. runs the permit telemetry sampler and, if selected, one of two permit
   controllers (drain-time, or saturation-first);
4. at `finish`, joins the worker, checks that permits were acquired when
   telemetry is on, and runs the inline peak and matrix step.

ATAC permit acquisition waits until STAR has initialized the pool.

### ATAC mapper contract, version 1

`runChromapAtac(const ChromapAtacConfig&) -> ChromapAtacResult`
(`native/include/star_chromap_contract.h`) translates the configuration into
libchromap's `MappingParameters` and calls its ATAC entry point.

- **Inputs.** A read pair and a barcode read, as FASTQ or CBQ; a barcode
  whitelist and optional ATAC-to-GEX barcode translation; a reference and
  index; a read-format string; and the Tn5 shift mode.
- **Permits.** `ChromapPermitHooks` connect libchromap's acquire and release
  function pointers to the external domain. Each libchromap worker holds at
  most one permit, only during mapping work.
- **Outputs.** The AEV1 sidecar and its `.chroms.tsv`, and the summary CSV;
  optionally BAM or fragment text.

**AEV1 sidecar.** A 32-byte header (`AEV1`, version 1, record size 24, barcode
length, chromosome count, flags 0, record count) followed by 24-byte records
(chromosome id, start, end, count, 2-bit barcode key). Chromap Suite writes the
format and owns its specification. The Multiomics readers (peak step and
evidence reader) reject a sidecar whose magic, version, record size, flags,
record count or chromosome count disagree. A standalone AEV1 validator for
substitute mappers is not written yet.

### Peak and matrix step

`native/src/atac_peak_mex.cpp` reads the sidecar as a fragment stream, calls
RapidMACS, and writes narrowPeak and summits files. It then counts fragments
per peak and barcode into a Matrix Market directory (ATAC barcodes translated
to GEX) and writes per-barcode metrics. There are two RapidMACS calls:

- `RunMacs3FragPeakPipelineFromSortedIterator` for fragment mode;
- `RunMacs3BedCallPeak` for BED mode, with a named profile (default
  `signac-atac`).

Under STAR Suite's permit pool (`--dynamicThreadInterface 1`) the step runs on
External-domain permits: each parallel task (a sidecar range, a sort or merge
slice, a deflate block) holds one permit, and the calling thread holds one for
its sequential work, including the RapidMACS call, and gives it back while its
tasks run. The host starts the step as soon as ATAC mapping has finished and
marks the External domain complete after it. Without the pool the step uses
its own threads. `multiomics atac-peak-mex` runs the same step on an existing
sidecar, without permits.

### Subcommands

`multiomics` runs a STAR Suite run with the ATAC host by default. It also has
these subcommands, which replace the separate tools of the old layout:

- `analyze`: the analysis layer, with the standalone `multiomics-analyze`
  command line (`run`, `regulatory`, `perturbation`, `differential`,
  `resolve-spec`, `normalize`, `harmony`, `op`, `inspect`, `synth`,
  `version`); see the next section;
- `count`: one run from an experiment file to processing, packaging and
  analysis outputs, for one capture or for every capture of a screen
  (below), with `reference` (reference manifests), `package`
  (the native packager) and `atac-fragments` (a BGZF `fragments.tsv.gz` and
  its tabix index from the AEV1 sidecar) as its stage commands;
- `atac-peak-mex`, `atac-contract-runner`, `cbq-chromap-adapter`;
- the experimental cell-calling tools `scrna-arc-barcode-table`,
  `scrna-build-gex-evidence`, `scrna-build-atac-evidence`,
  `scrna-multiome-combine` and `scrna-compare-multiome-calls`.

Auxiliary programs that belong to the component suites are not in the
executable:

- STAR Suite's `cbq_ordered_encoder` and `scrna_simpleed`, and the Chromap CLI,
  are used only by tests and experimental helpers.
- `scripts/setup_aux_tools.py` builds them from the same pinned commits into
  `build/aux/`.

## Swappability of components

Each component sits behind a stated boundary. The table describes what that
boundary is in 1.0.0, not what it could become. No substitute for any
component has been built or tested.

| Slot | Boundary in 1.0.0 | Status | Why |
|---|---|---|---|
| RNA and feature engine | STAR Suite host API v1 | Not swappable in practice | The executable is built around STAR Suite's run lifecycle, permit pool and output layout. A substitute would have to implement the whole host API |
| Permit allocator | STAR Suite's allocator, exposed through the host API's permit facade | Not separately swappable | It stays in STAR Suite because standalone STAR needs it; extracting it would matter only for a second RNA engine or a non-STAR host |
| ATAC mapper | `runChromapAtac` and the AEV1 sidecar | Swappable by design, untested | One function and one output format separate it from the rest. The peak step, evidence reader and matrices need only the sidecar. The configuration uses Chromap vocabulary (read-format strings, Tn5 modes) that a substitute would have to interpret or reject. There is no second implementation and no standalone AEV1 validator |
| Peak caller | Two RapidMACS calls in the peak step | Narrow seam, not an interface | Wrapping the two calls in an interface is about a day of work. Chromap's optional in-mapper peaks and the analysis layer's peak calls use RapidMACS separately and are not covered |
| FASTQ intake | Each engine's own readers | No shared boundary | STAR Suite and libchromap read input separately; a common reader interface is planned, not built. The ATAC contract has no reader field |
| Statistics engine | `msa::glm` seam in the analysis layer | Seam, linked since 0.10.0 | One implementation (RapidGLM, contract approved 27 September); swapping it means another implementation of the seam and the analysis layer's comparator standard |

A substitute would be held to one of two bars. Where a change of component
should not change results, as with a STAR Suite version bump without declared
output changes, the bar is byte identity on the gate fixtures. Where the
substitute computes something differently, as with another ATAC mapper, the
bar is concordance. Concordance would cover fragment tuples, per-barcode
counts, FRiP and peak overlap, but its thresholds are not defined yet. Design
Section 7 (`docs/design/SINGLE_BINARY_OWNERSHIP_20260928.md`) gives the
worked examples and conformance tests.

## The analysis layer in the executable

`native/CMakeLists.txt` adds `analysis/` as a subdirectory and links its
`msa_cli` library, the standalone CLI source with `main` renamed
`multiomics_analyze_main`; `multiomics analyze ARGS` calls it with the
arguments after `analyze`. Options, defaults and outputs are those of the
standalone `multiomics-analyze` (only its usage text keeps that name). The
interface the layer offers the builder, and how the executable uses it, is in
[`docs/ANALYSIS_BUILD_INTERFACE.md`](ANALYSIS_BUILD_INTERFACE.md):

- the layer takes RapidMACS, HTSlib, RapidGLM and XGBoost from the builder's
  sources lock and links the one `Multiomics::RapidMACS` archive;
- the reference data are compiled in (`MSA_EMBED_DATA`) and read from memory
  as `embedded:analysis/data/...`; a file's SHA-256 is checked at first use,
  and `--motif-data-dir` still points a run at a directory;
- HDF5, OpenBLAS, LAPACKE and the Fortran runtime are the builder's static
  archives. libgfortran names one libquadmath function, for printing 128-bit
  reals; `native/src/quadmath_stub.c` takes its place, so libquadmath is not
  linked, and the builder refuses an executable that holds its code.

**Threads and numeric settings.** OpenBLAS reads its environment in a
constructor, before `main`: it starts one thread per CPU and picks a kernel for
the processor it finds. Only `analyze` uses BLAS, so for every other command
`multiomics` starts the pool with one thread (it sets `OPENBLAS_NUM_THREADS=1`
in an earlier constructor unless the caller set it, and removes it again in
`main`), and processing runs start no idle BLAS threads. Analyses run with
`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1` and, on x86-64 processors with
AVX2 and FMA, `OPENBLAS_CORETYPE=Haswell` (`native/include/numeric_environment.h`),
because the thread count and the kernel both change the last digits of a result.
`count` gives these to its stages; `multiomics analyze` run by hand restarts
itself once with the ones that are missing. A value the caller set is kept. The
suite's own parallel work follows `--threads`.

**Processing and analysis are also one command.** `multiomics analyze run`
reads processing outputs directly (`--rna-mex`, `--fragments` for the AEV1
sidecar with `--barcode-translate` or for `fragments.tsv.gz` without it,
`--protein-raw-mex`, `--input-h5mu`), and
`multiomics count` runs the whole chain; see the next section.

## The single-run command

`multiomics count --experiment EXPERIMENT.csv --out-dir DIR` takes an
experiment file and a reference manifest and writes, in one directory with one
run record, the processing outputs, the packaged MuData and the analysis
outputs. The design is `docs/runbooks/RUNBOOK_SINGLE_RUN_20260929.md`; the
code is in `native/run/` (C++17, target `multiomics_run`).

**Inputs.** The experiment file is a sectioned CSV. Its `[libraries]` section
is STAR Suite's `--pfMultiConfig` library table plus the ATAC row; `[run]`
holds the run settings, `[design]` the DOGMA-plex condition tables, `[analysis]`
the analysis spec and stage switches, and `[processing-options]` raw options
that replace, add or (`!--name`) remove processing options. The reference
manifest (`multiomics reference init|check`) names the STAR genome, the Chromap
FASTA and index, the whitelists, the ATAC-to-GEX table and, for analysis, the
chromosome sizes and GTF, with sizes, modification times and SHA-256s. The
FASTQs of a library are the FASTQ files in its row's directory, sorted by name
and assigned to reads by the first naming rule that matches (`_R1_`, `_R1.`,
`_1.`); several lanes become comma lists, and the resolved paths are in the
run record.

**Profiles.** The library types choose one of five compiled-in profiles
(`native/run/profiles/*.profile`):

| Libraries besides RNA and ATAC | Profile |
|---|---|
| none | `multiome` |
| antibodies | `protein` |
| CRISPR guides | `catatac` |
| hashtags, antibodies and a CellTag (custom) library, with the condition tables of `[design]` | `dogmaplex` |
| CRISPR guides with antibodies, hashtags or a custom library | `multifeature` |

`multiome`, `protein`, `catatac` and `dogmaplex` are each the argv template of the
runner they came from, in that runner's option order, plus packaging arms and
analysis defaults. `multifeature` has the options of `catatac` and takes one library
of each type; each feature library names its own feature table in
`star_feature_ref`. The profile's SHA-256 is in the run record.

**Stages.** Each stage is a child process of the same executable, started with
`fexecve` on the descriptor `count` opened and hashed at start, in its own
process group:

1. processing: STAR Suite with the ATAC host (and, for `multiome`, a separate
   `atac-peak-mex` call), with the runtime input step of
   `scripts/run_multiomics.py` applied, and `processing/multiomics_runtime.json`
   in that script's schema;
2. fragments: `atac-fragments` (on by default);
3. package: `multiomics package`, the native packager. It reproduces
   `scripts/build_multiome_mudata.py` and the steps of
   `scripts/build_dogmaplex_lane_mudata.py` (final cells, condition decode)
   without Python; the Python packager is its test oracle;
4. analysis: `analyze run` on the packaged `.h5mu`, then `regulatory` (when the
   reference has a FASTA and a GTF), then `perturbation` (when `[analysis]`
   names a target column and control), with the numeric settings above.

**Runtime requirements.** No Python. Processing needs `/bin/sh` and the
coreutils `mkdir`, `rm` and `ls`: STAR Suite runs them through `system()`
(read-file listings and feature-assignment directories). A later STAR Suite
release is to replace these calls with native code.

`DIR/multiomics_run.json` records the executable identity, the inputs'
SHA-256s, every command's argv, exit status or signal, times and peak RSS, and
each stage's own record; `DIR/outs/` holds relative links and `summary.json`.
Its `libraries` list has one entry per `[libraries]` row: the row's identifier,
library type, feature type, sample and source, every input file with its size,
and, once processing has finished, how many read pairs (or table rows) were read
from it. A FASTQ set that lacks a lane or a sequencing run shows as missing files
and a low count, which can be compared with a data repository's own totals.
`--stop-after` stops after a stage group; `--resume` continues with the same
executable, experiment, reference and analysis spec, keeping complete stages
whose records still match. `--dry-run` renders every command into
`DIR/rendered/` without running anything. Stages run as processes rather than
calls because STAR Suite's run may be entered once per process and ends the
process on fatal errors; a child's exit, signal or out-of-memory kill is
recorded and the stage can be rerun.

### Screens: several captures in one run

A **screen file** is an experiment file whose `[libraries]` has a `capture`
column; each row belongs to the capture it names. `[run]`, `[design]`,
`[analysis]` and `[processing-options]` are shared. An optional `[captures]`
table holds one row per capture with its own values of the `[design]` keys
`lane`, `condition_library`, `hash_sample_attributes` and
`feature_call_conditions`, and sets the order of the captures. A file without
the column is a single-capture file: its parse, plan, commands, layout and
record are unchanged. The design and its reasons are in
`docs/design/COUNT_CAPTURES_20261007.md`; the code is `native/run/src/screen.cpp`
and `analysis/src/pool.cpp`.

**Each capture is a single-capture run.** For each capture `count` derives a
single-capture experiment file (the shared sections, that capture's rows
without the `capture` column, its own design values, paths made absolute, and
`[analysis] run,no` unless `[analysis] per_capture,yes`). It plans and runs the
capture from that file with the single-capture planner and stage runner, in
`DIR/captures/<capture>/`. That directory has today's layout and its own
`multiomics_run.json` (schema `multiomics-run/1`, with the capture and the
screen file's SHA-256 added to `experiment`). Captures run one after another
in the `count` process; each stage is still a child process of the executable.

**Pooled stages.** After the captures, `count` writes
`DIR/rendered/samples.tsv` (one row per capture: its packaged `.h5mu`, its AEV1
sidecar, the reference's barcode translation and, for captures with an antibody
library, its raw matrix) and runs `analyze run --samples` on it,
then `regulatory` and `perturbation` as a single run schedules them, in
`DIR/analysis/`.

- RNA, protein, the per-cell labels and the other feature modalities come from
  each capture's packaged object; ATAC comes from each capture's fragments, so
  QC, tiles and peaks are computed once on the pooled cells.
- Barcodes are `<capture>_<barcode>`, a `capture` observation column names the
  capture, and the capture is the batch key and the unit of the per-sample
  steps.
- Each capture's own peak matrix is not pooled. An observation column or a
  modality that some capture lacks is left out and named in the analysis
  record (`results.pooled_captures`).
- With raw matrices, protein dsb is computed within each capture against that
  capture's own empty droplets.
- A cell's guides are never dropped or collapsed: the guide count modality and
  every `guide_*` observation column (the full guide list, the guide count,
  the single-target label, the assignment status) must be in every capture's
  object and are pooled whole, or the run stops. High-MOI screens depend on
  the full guide list; the single-target label is a low-MOI convenience.
- The record (`pooled.perturbation_tests`) and the summary state what the
  pooled perturbation stage tested: cells entering, cells left out for want
  of a single label, and comparisons against the control. A stage that tested
  nothing is marked `tested_nothing` with a statement that it is not a
  perturbation analysis of the screen.

**Records.** `DIR/multiomics_run.json` has schema `multiomics-screen-run/1`:
the run's identity as in a single run, `captures` (for each capture its
directory, status, fingerprint, its own record's path and SHA-256, its stages
as that record has them, and the pooled inputs it gives), `pooled` (the
samplesheet and the SHA-256 of all captures' pooled inputs) and `stages` (the
pooled stages, in the single-run stage form). `DIR/outs/summary.json` (schema
`multiomics-screen-summary/1`) holds each capture's status and own summary and
the pooled analysis's stage statuses and cell counts in total and by capture.

**The two ways to run a screen** give the same results:

1. *One command:* `multiomics count --experiment screen.csv --out-dir DIR`.
2. *Separate commands,* for groups that run their own cluster jobs. Each
   capture is run alone with `--capture ID` (or from a single-capture file with
   `--stop-after package`), for example as an array of jobs, and one pooled
   command follows:

   ```bash
   # array task: one capture through packaging
   multiomics count --experiment screen.csv --capture "$ID" --out-dir runs/captures/"$ID"
   # afterwards: the pooled stages over those run directories
   multiomics count --experiment screen.csv --out-dir runs/screen --captures-from runs/captures
   ```

   The pooled command processes nothing. It accepts a capture run when its
   processing, fragments and package stages are complete with intact records,
   it was made by the same executable with the same reference manifest and
   profile, and its **capture fingerprint** equals the one the screen file
   gives the capture. The fingerprint is the SHA-256 of a canonical text of the
   capture's description: identifier, profile, the `[run]` keys other than
   `threads`, `chromap_threads`, `reference` and `profile`, the library rows,
   `[design]` and `[processing-options]`, with paths made absolute. Thread
   counts and `[analysis]` are not part of it, so cluster jobs may use other
   core counts, and a screen can be re-analysed with new `[analysis]` settings
   from its finished captures. `DIR/captures/<capture>` is then a symbolic link
   to the capture's run directory, which the pooled command never writes to.

**Resume.** `count --resume` on a screen directory checks the screen's
identity as a single run's is checked. A capture whose stages are complete
with intact records is kept untouched; any other capture is resumed with the
single-run rules; a capture not yet started is started. The pooled stages are
kept only when every capture's pooled inputs (the packaged object's SHA-256,
the SHA-256s of its processing and packaging records, and the sidecar's size)
are the ones the recorded pooled stages read; otherwise every pooled stage runs
again. A failed capture stops the screen, and `--resume` continues from it.
`--stop-after processing` or `package` applies to every capture and leaves the
pooled stages for a later `--resume`.

## Interface for other build consumers

Use `build/sources.lock.json`, not manifest `path` fields. Its `components`
object has `star_suite`, `chromap_suite` and `rapidmacs` entries with the
resolved local `path` plus the same portable identity fields as the manifest.
`analysis_components` has `rapidglm` and `xgboost` (with its dmlc-core
submodule) the same way, and `native_dependencies` the HDF5 install prefix and
the OpenBLAS, LAPACKE and Fortran runtime archives. Its `htslib` entry has
`path`, version and tarball hash. `rapidmacs_target`
points to the generated CMake file. Include that file and link
`Multiomics::RapidMACS`:

```cmake
include("${MULTIOMICS_RAPIDMACS_TARGET}") # resolve from sources.lock.json
target_link_libraries(your_analysis_target PRIVATE Multiomics::RapidMACS)
```

The imported target references Chromap Suite's single verified RapidMACS static
archive and carries its include directories and static HTSlib dependencies. Do
not compile another RapidMACS copy. The lock is generated locally and not
version-controlled; its identity projection is part of the input digest.
