# Analysis layer build interface

Date: 2026-09-29. For the Multiomics builder (`scripts/build_multiomics.py` and
`native/CMakeLists.txt`) when it links the analysis layer (`libmsanalysis`) into the `multiomics`
executable.

**Status (0.10.0).** The link is made: Multiomics Suite 0.10.0 builds the layer into `multiomics`,
which runs it as `multiomics analyze`. The five open items below are resolved; each item says how
(section [Resolution in 0.10.0](#resolution-in-0100)). The linked build passed every 0.10.0
gate on the release artifact `f1a0894c…`: two identical clean container builds (G-M3), the five
processing fixtures (G-M1), analysis parity with a standalone build of the same commit in 10 of
10 cases (G-A1), and lane-1 timing against 0.9.0 (G-M2, as a sanity check); see
`docs/RELEASE_NOTES_v0.10.0.md` and `releases/v0.10.0/`. The rest of this document records the
interface as the layer defines it and the validation of 29 September. Design reference: `docs/design/SINGLE_BINARY_OWNERSHIP_20260928.md`,
Section 5.7 (branch `design/single-binary-ownership`).

## Summary

- Give the layer the builder's lock: `-DMSA_SOURCES_LOCK=<build>/sources.lock.json`.
- The layer then takes RapidMACS from the lock and links the builder's one RapidMACS archive
  through `Multiomics::RapidMACS`; it compiles no RapidMACS source.
- It takes HTSlib from the lock too (the static vendored `libhts.a`), so the link has one HTSlib.
- Identity always comes from the manifest pins (commit and tree); a path never establishes it.
- Standalone builds (no lock) keep working from manifest v2 paths or `-D<NAME>_DIR`.

## Configure-time variables

| Variable | When | Meaning |
|---|---|---|
| `MSA_SOURCES_LOCK` | composed build: **required** | Absolute path of the builder's `build/sources.lock.json`, `lock_version` 1. Empty (default) selects standalone manifest-path mode. |
| `MSA_MANIFEST` | optional | Manifest holding the pins. Default: this repository's `compatibility_manifest.json`. It must pin `components.rapidmacs` and `analysis_components.{rapidglm,xgboost}` by `commit` (legacy `revision`) and `tree`, plus `analysis_components.xgboost.dmlc_core_revision`. A v3 manifest without a lock is refused. |
| `RAPIDGLM_DIR`, `XGBOOST_DIR` | when the lock has no `analysis_components` entry | Clean checkouts at the pins. A lock entry wins over these. |
| `MSA_RAPIDMACS_TARGET` | optional | Name of a RapidMACS target the parent already created, if it is not `Multiomics::RapidMACS`. |
| `MSA_BUILD_TESTS` | composed build: set `OFF` | The layer's CTest suites run in its own build. |
| `MSA_DATA_DIR` | standalone builds | Default location of the bundled reference data (`analysis/data`: motif collections, gene sets, dialect mappings), compiled into the CLI. The default is the source tree, a host path. Composed builds embed the data instead (`MSA_EMBED_DATA`). |
| `MSA_EMBED_DATA` | composed build: `ON` | Compile every file under `analysis/data` into the library (`.incbin`, size and SHA-256 recorded and checked at first use); `MSA_DATA_DIR` becomes `embedded:analysis/data`, served from memory by the layer's file helpers. |
| `MSA_CLI_AS_LIBRARY` | composed build: `ON` | Build `cli/multiomics_analyze.cpp`, unchanged except that `main` is renamed `multiomics_analyze_main`, as library `msa_cli`; the standalone executable is not built. |
| `MSA_SOURCE_REVISION` | composed build: set it | Revision to record as `source_revision` instead of querying git (the builder passes its build-source commit, so documentation commits do not change the binary). |
| `MSA_HOST_IDENTITY` | composed build: set it | `executable;version;input_digest`, recorded as `host` in `build_info` (run records and `.uns['analysis']['build']`). |
| `MSA_WITH_RAPIDGLM`, `MSA_WITH_XGBOOST` | optional | Both default `ON`. |
| OpenBLAS/CBLAS/LAPACKE | analysis numerical routines; also RapidGLM | Dense products, reductions and decompositions use the pinned OpenBLAS/LAPACK backend, including builds without RapidGLM. CBLAS headers and OpenBLAS thread-control APIs are required. Set `CBLAS_INCLUDE_DIR` for a standalone installation if autodetection is insufficient. Composed builds resolve headers only beside the checked static archive. Production RapidGLM additionally requires thread-safe (pthread or OpenMP) OpenBLAS. |

Analyses run with one OpenBLAS thread, one OpenMP default thread and the Haswell kernel
unless the environment sets other values (`native/include/numeric_environment.h`).
Dense numerical calls scope their OpenBLAS worker budget to the requested thread
count, bounded by an explicit `OPENBLAS_NUM_THREADS` limit (`OMP_NUM_THREADS` for an
OpenMP OpenBLAS build). Each scope restores the previous setting, including on
failure; process-global setting changes are serialized. Build information in each run records the backend
configuration, selected kernel and maximum worker budget. Cell/feature order and
compatibility tie priority remain independent of this backend selection.

## Lock fields the layer reads (`lock_version` 1)

| Field | Use |
|---|---|
| `lock_version` | must be `1` |
| `components.rapidmacs.path` | **required**: the RapidMACS checkout (Chromap's `third_party/rapidmacs` submodule) |
| `components.rapidmacs.commit`, `.tree` | when present, must equal the manifest pin |
| `rapidmacs_target` | **required**: CMake file that defines `Multiomics::RapidMACS` (guarded with `if(NOT TARGET ...)`, so a parent that already defined it is reused) |
| `htslib.path`, `htslib.version` | **required**: directory with `htslib/hts.h` and a built static `libhts.a` |
| `analysis_components.rapidglm`, `.xgboost` (`path`, `commit`, `tree`) | optional today; the builder should add them when it links the layer |

Not read: `components.star_suite`, `components.chromap_suite`, `htslib.tarball_sha256` (the builder
verifies those).

## Checks the layer makes at configure time

All are fatal configure errors.
- The lock is `lock_version` 1; the lock's RapidMACS commit and tree equal the manifest pin.
- RapidMACS, RapidGLM and XGBoost checkouts are clean at their pinned commit and tree (git queries
  are read only; `status` runs with `--no-optional-locks`). XGBoost's `dmlc-core` is at its pin.
- `Multiomics::RapidMACS`'s `IMPORTED_LOCATION` is the locked checkout's `lib/librapidmacs.a`
  (compared by real path).
- The lock's HTSlib directory holds `htslib/hts.h` and `libhts.a`.

## What is linked

| Mode | RapidMACS | HTSlib | Source record |
|---|---|---|---|
| sources lock | `Multiomics::RapidMACS` (Chromap submodule archive; nothing compiled here) | lock's static `libhts.a` (1.23), with `z bz2 lzma deflate m pthread` | `source_resolution: sources-lock-v1`, `rapidmacs_linkage: Multiomics::RapidMACS from sources lock`, `htslib: 1.23` |
| standalone | Chromap's prebuilt `lib/librapidmacs.a` in the manifest (or `-DRAPIDMACS_DIR`) checkout, imported | system `libhts` | `source_resolution: manifest-paths`, `rapidmacs_linkage: Chromap librapidmacs.a from ...` |

`libmsanalysis` (target `msanalysis`, static) links PUBLIC: the RapidMACS target, `msa_htslib`,
OpenMP, HDF5 C (system, shared), zlib; PRIVATE: XGBoost (static, pinned) and RapidGLM
(header-only, pinned) with BLAS/LAPACKE. The standalone CLI `multiomics-analyze` links
`msanalysis`. `multiomics-analyze version` and every run record state the source mode, the
RapidMACS revision and linkage, and the HTSlib version.

## How the builder adds the layer (as done in 0.10.0)

```cmake
# native/CMakeLists.txt, after Multiomics::RapidMACS is defined
set(MSA_SOURCES_LOCK "${MULTIOMICS_SOURCES_LOCK}" CACHE FILEPATH "" FORCE)  # or -D on the command line
set(MSA_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(MSA_EMBED_DATA ON CACHE BOOL "" FORCE)
set(MSA_CLI_AS_LIBRARY ON CACHE BOOL "" FORCE)
set(MSA_SOURCE_REVISION "${MULTIOMICS_BUILD_SOURCE_COMMIT}" CACHE STRING "" FORCE)
set(MSA_HOST_IDENTITY "multiomics;${MULTIOMICS_VERSION};${MULTIOMICS_INPUT_DIGEST}" CACHE STRING "" FORCE)
add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/../analysis" "${CMAKE_BINARY_DIR}/analysis")
target_link_libraries(multiomics PRIVATE multiomics_integration msa_cli)
```

`native/cmake/static/` (prepended to `CMAKE_MODULE_PATH`) replaces CMake's `FindHDF5`,
`FindBLAS`, `FindLAPACK` and RapidGLM's `FindLAPACKE` with the builder's pinned static archives,
so a composed build searches nothing on the host.

## Open items for the linking step (as found on 29 September; resolved in 0.10.0)

1. **Language standard.** The layer is C++17; `native/` and the manifest's `build_flags`
   (`cxx_standard: c++11`, which the builder enforces) are C++11. Mixing standards across static
   libraries built by the same GCC 12 is supported by libstdc++, but the manifest flags and input
   digest must describe it.
2. **Pins in manifest v3 and the digest.** `analysis_components` (RapidGLM, XGBoost, dmlc-core)
   need v3 entries (repository, commit, tree), and the builder should resolve them into the lock
   and include them in the input digest.
3. **Host paths.** `MSA_DATA_DIR` defaults to the source tree; the composed build must set a
   relocatable location. The git revision string is embedded; there are no `__DATE__`/`__TIME__`
   macros in the layer.
4. **Other dynamic libraries.** HDF5 (with ROS3/libcurl in the distribution build) and OpenBLAS
   are shared today. A single static executable needs them rebuilt (STATUS.md decision 6); the
   OpenBLAS/LAPACKE used in development come from RapidGLM's local numerical-dependency tree.
5. **Target names** created by the layer: `msanalysis`, `msa_third_party`, `msa_htslib`,
   `multiomics-analyze`, and in standalone mode `msa_rapidmacs_archive`; `xgboost` and `rapidglm`
   are reused if a parent already created them.

## Resolution in 0.10.0

1. **Language standard.** `build_flags.cxx_standard` in manifest v3 is a map: `integration`
   `c++11`, `analysis` `c++17`, `chromap_suite` and `rapidmacs` `c++11` (passed by the builder),
   `star_suite`, `xgboost` and `dmlc_core` `component-defined`. The builder checks every
   CMake-built translation unit in `compile_commands.json` against it (integration all
   `-std=c++11`, analysis all `-std=c++17`) and records the observed standards in the receipt.
   Mixing the two standards in one GCC 12 link is supported by libstdc++; the symbol audit
   (`validation/analysis_in_binary/symbol_audit.py`) finds no strong symbol defined on both the
   processing and the analysis side.
2. **Pins.** Manifest v3 has `analysis_components` (RapidGLM and XGBoost with its dmlc-core
   submodule: repository, tag label, commit, tree), `analysis` (the trees of
   `analysis/third_party` and `analysis/data`, each data file's SHA-256, the two motif
   collections) and `native_dependencies` (HDF5, OpenBLAS, LAPACKE, Fortran runtime). The builder
   fetches RapidGLM and XGBoost by commit, verifies the trees and dmlc-core's gitlink, writes them
   into `sources.lock.json` (`analysis_components.<name>.path`), and input format 3 binds all the
   pins, the Boost header version and the analysis build sources.
3. **Host paths.** The data are compiled in (`MSA_EMBED_DATA`); run records name
   `embedded:analysis/data/...` and carry the files' checksums as before. The builder checks every
   data file and both trees against the manifest before building. `MSA_SOURCE_REVISION` replaces
   the git query, so no host state enters the binary.
4. **Other dynamic libraries.** HDF5 1.10.7 is built statically from its pinned tarball
   (thread-safe, v1.8 default API mapping, no embedded configure summary, no ROS3/szip/curl).
   OpenBLAS 0.3.20 (pthread) and LAPACKE 3.10.0 come as static archives from the pinned Ubuntu
   22.04 packages RapidGLM was validated with, and the GCC 12 Fortran runtime is linked
   statically, without libquadmath (`native/src/quadmath_stub.c`). The builder refuses any dynamic library outside the 0.9.0 set. OpenBLAS starts
   its thread pool in a constructor; `multiomics` starts it with one thread for every command
   except `analyze`.
5. **Target names.** No two targets share a name (CMake refuses that). Native targets are
   `multiomics*`; the layer's are `msa*`/`msanalysis`, with `msa_cli` for the composed entry
   point; `xgboost`, `objxgboost`, `dmlc` and `rapidglm` are created once and excluded from `all`.

## Validation (29 September 2026)

Three builds of commit `3745c6a` on the development machine (built under the host timing lock; not timed).
Evidence: [build_modes_20260929.json](../validation/analysis_layer/evidence/build_modes_20260929.json);
scripts: `validation/analysis_layer/build_adaptation/`.

| Build | Sources | RapidMACS | HTSlib | CTest |
|---|---|---|---|---|
| `adapt_standalone` | manifest paths | Chromap `librapidmacs.a`, imported | system 1.13, shared | 12/12 |
| `adapt_lock` | builder-schema test lock (`write_test_lock.py`), analysis paths in the lock | `Multiomics::RapidMACS` | static 1.23 built with the builder's configure flags | 12/12 |
| `adapt_lock_builder` | the builder's own `build/sources.lock.json` (29 September, read only), `-DRAPIDGLM_DIR`/`-DXGBOOST_DIR` | `Multiomics::RapidMACS` from the builder's Chromap v1.1.0 checkout | the builder's static 1.23 | 12/12 |

- **Identical outputs.** Every output of the ten output-producing suites was compared with the
  standalone build (`compare_build_outputs.py`, CTest run with `MSA_KEEP_TEST_OUTPUT=1`): all
  HDF5 dataset values and attributes, JSON documents, text and gzip text are identical. The only
  differences are the three build-identity keys (`source_resolution`,
  `dependencies.rapidmacs_linkage`, `dependencies.htslib`) and hashes or sizes of files that embed
  build paths or run records (23 and 21 listed entries: input `md5`/`bytes`, a chained input's
  size, the precomputed-matches file's SHA-256, chain-record binary and run-record hashes). Logs
  and `stage_timings.tsv` hold timings only and were not compared.
- **One RapidMACS.** `libmsanalysis.a` defines none of RapidMACS's symbols in every build; the
  executables take their RapidMACS code (68 strong symbols) from the one archive. The standalone
  checkout's archive and the builder's are byte-identical (SHA-256 `6dbda0cd…`).
- **One HTSlib.** The lock builds link no shared `libhts`; they use the lock's static 1.23 and
  its headers. The standalone build links the system `libhts.so` 1.13.
- Configure-time failure cases (missing or unsupported lock, lock identity differing from the pin,
  missing RapidMACS path, dirty or moved checkouts, v3 manifest without a lock) are covered by the
  `resolved_sources` CTest suite.

Not validated here: linking into `multiomics`, a container or release build, and anything in the
open items above. These were validated afterwards by the 0.10.0 gates (see the status note at the
top).
