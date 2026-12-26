# Single-binary ownership: moving the multiome binary and cross-suite integration from STAR Suite to Multiomics Suite

Design for review, 2026-09-28. Branch `design/single-binary-ownership`.
No code was changed in any repository. Two link probes ran in a scratch
worktree (Section 3.6). Items marked **(not verified)** are inferences.

Author decisions this design implements (2026-09-28): STAR is no longer the
binary. Multiomics Suite builds and owns the single multiome binary and all
cross-suite contracts and integration code, from pinned suite versions. STAR
Suite v1.10.0 removes every dependency on other suites and keeps its own
features. Release order: Chromap Suite v1.1.0, then STAR Suite v1.10.0, then
Multiomics Suite 0.9.0 (first version that owns the binary); 1.0.0 at paper
submission. A new feature is a minor release.

---

## Author decisions (28 September)

The design is approved. Answers to the open questions in Section 9.2:

| # | Question | Decision |
|---|---|---|
| 1 | Executable name | `multiomics` |
| 2 | Command line | Keep today's flag names in 0.9.0; rename later with aliases |
| 3 | Third permit domain | Rename `ATAC` to `EXTERNAL` in STAR, with a host label |
| 4 | Parameters | STAR parser pass-through |
| 5 | Byte-identity reference | Today's composition (`6e83853`, 1.9.5 base), with the conventional-dedup exception documented |
| 6 | RapidMACS pin | The `v1.0.1` tag (`c22ff43`) |
| 7 | HTSlib for 1.0.0 | Static vendored 1.23 everywhere (true single executable) |
| 8 | STAR `make core` | Bundled HTSlib by default, `HTSLIB=external` optional |
| 9 | CAT-ATAC guide layout | Stays in STAR as a feature-arm feature |
| 10 | libscrna multiome tools and `CbqChromapAdapter` | libscrna's multiome tools move to Multiomics. **Keep CBQ support:** `CbqChromapAdapter` and its harness and smoke test move to Multiomics instead of being deleted. Chromap's native CBQ input stays. CBQ is to be tested at a later date |
| 11 | AEV1 format owner | Spec in Chromap (the producer), validator in Multiomics |
| 12 | Licence | MIT for Multiomics Suite |
| 13 | Paper runs | Re-run the case studies on Multiomics 1.0.0; the benchmarks are being redone anyway |
| 14 | Analysis layer | Its agent adapts the CMake to manifest v3 and a single RapidMACS (Section 5.7). The note is in its runbook |
| 15 | Fallback | Separate processes are not the fallback; keep the in-process single binary |
| 16 | Chromap public headers | Later |

The design is also to be described in the Multiomics Suite paper, including
the extensibility of Section 7, stated with its current limits.

## Author amendments for M1–M5 (28 September)

These supersede conflicting draft text below. Use RapidMACS 34df448 from
Chromap v1.1.0's submodule and static vendored HTSlib 1.23 for 0.9.0.

The executable embeds an **input digest only**, not the full release manifest
hash. Manifest v3 contains inputs only, with no binary SHA. Canonical SHA-256
inputs are component repository/commit/tree/contract version, portable
sources-lock identities (local paths excluded), the build script's source
commit, compiler version, builder-container digest, build flags and HTSlib
tarball hash. No timestamps, host paths or host names. Use fixed
SOURCE_DATE_EPOCH and no __DATE__/__TIME__ macros. Version/components output and
all run records include the input digest; the wrapper additionally records the
executable SHA on disk. Post-build receipt and post-gate records contain the
input digest and binary SHA; release copies live in `releases/<version>/`.
Two clean container builds with identical binary SHA establish G-M3.

Author amendment (29 September): component tag names are labels in the manifest
and receipt, outside the digest and embedded component identities. Relabeling
rc2 to stable on the same commit/tree preserves the binary and its gate evidence;
no rebuild is needed. The exact authorized STAR rc2 identity is commit
`d885bce8df30fbbdd2d9e5353d28f96d5d9ba9d2`, tree
`fab0321b9a829b6be775d2ab95068e7a8a5d7bd0`. G-M1 (all five fixtures) and G-M2
must be reported before STAR stable tagging. G-M3 is desired, not a STAR blocker.

## Summary

**Recommendation.** Build STAR Suite 1.10 as a library as well as the
unchanged `STAR` executable, and give it a small host interface that has no
ATAC or Chromap vocabulary: a run entry point (`star::host::runMain`), a
parameter pass-through callback, callbacks at the two places where STAR calls
Chromap today (before mapping, after all STAR work) plus two in the permit
setup, a facade over the existing permit allocator whose third domain becomes a
neutral "external" slot, and a generic HTSlib selection knob. Everything else
moves, with minimal edits, into a new `native/` tree in Multiomics Suite: the 58
ATAC parameters, the libchromap contract, the orchestration with its telemetry
sampler and controllers, the sidecar evidence reader and the peak/matrix step.
Multiomics Suite fetches STAR Suite, Chromap Suite and RapidMACS by tag and
commit, verifies them, links one executable (working name `multiomics`) that
accepts today's command line unchanged, and records repository, tag, commit,
tree and binary checksum in manifest v3. The allocator stays in STAR:
standalone STAR needs it for its own mapping, feature and BGZF work, so only a
facade is exposed. Probes show STAR's objects already link under an outside
`main()` with byte-identical outputs.

**Findings that shape the design**

1. **The coupling is narrow at link level.** The orchestration object
   references seven STAR symbols (`g_threadChunks` and six `ThreadControl`
   permit methods) plus `timeMonthDayTime()`, and reads fields of `Parameters`
   (Section 3.2). STAR calls it at three points in `STAR.cpp`; `mapThreadsSpawn`
   reads ATAC parameters in three places.
2. **STAR already links under an outside `main()`.** Probe 1: STAR 1.9.5.a
   compiled with `main` renamed and linked to a seven-line host produced 152
   `Solo.out` files and a genome index byte-identical to the standalone binary.
   Probe 2 did the same with today's composed tree and libchromap. One
   wrinkle: eight entries in STAR's `OBJECTS` list are `.cpp` files compiled at
   link time, so a library target must compile them first.
3. **54 ATAC parameters, not about 81.** 43 `chromapAtac*` and 11
   `multiomeAtac*` are registered in `Parameters.cpp`; 53 are documented in
   `parametersDefault` (`chromapAtacBarcodeTranslateFromFirst` is not). Four
   `dynamicThread*` parameters are used only by the ATAC path. 58 move.
4. **Today's composed build sits on 1.9.5, not 1.9.5.a.** 1.9.5.a restored
   conventional Solo counts (`1MM_All` default and three other dedup modes).
   STAR 1.10 will include that fix, so the relocated binary will differ from
   today's for conventional dedup. All four gate fixtures use `1MM_CR` +
   `MultiGeneUMI_CR`, which the 1.9.5.a notes say is unchanged. Probe 1
   reproduced the difference on a synthetic default-dedup run.
5. **Today's composed binary is not byte-deterministic run to run.** On the
   lane-1 2M validation (28 Sep), 37 of 143 compared outputs differed in order
   only (feature-arm MEX, hashtag lists, EmptyDrops ties, cache-hit columns of
   `chromap_summary.csv`). Gates must reuse that comparison. Its code lives
   outside any repository
   (`/data/e2e_bench_20260926/lane01/validate_nobam.sh`).
6. **HTSlib is mixed today.** STAR compiles against system HTSlib 1.13
   headers; libchromap and RapidMACS compile against Chromap's vendored 1.23
   headers; everything links to the system `libhts.so.3` (1.13). Keep this for
   0.9.0 so bytes match; resolve it for 1.0.0.
7. **Published STAR artifacts already exclude Chromap.** The release tarball
   builds `core-static`, the Debian package `core-portable`, and the Docker
   image uses `STAR_WITH_CHROMAP=0`. Only the local default `make core` links
   Chromap.
8. **The STAR paper's results are unaffected.** Three descriptive sentences
   mention the Chromap link in 1.9.5 (Section 8.1).

**Effort:** about 14–19 focused days plus about 19 hours of compute; three
to four calendar weeks with gates serialized (Section 9.3). This excludes the
Chromap FASTQ reader, which another agent is building.

---

## 1. Current architecture

Source references are to STAR-suite `6e83853` (branch
`feat/atac-sidecar-without-bam`, on `feature/dogmaplex-gse309834` `dd14f5b`,
base `82ff2a3` = v1.9.5 plus docs) unless stated.

### 1.1 Build

| Piece | Where | Notes |
|---|---|---|
| Switch | `core/legacy/source/Makefile` L49–79 | `WITH_CHROMAP ?= 1` (default since `9352462`). `=1` compiles `star_chromap_orchestration.cpp`, adds `-DWITH_CHROMAP=1` and the contract include, and drops `-Ihtslib` so STAR compiles against system HTSlib headers. `=0` compiles the stub and STAR's bundled HTSlib. |
| Chromap location | Makefile L58 | `CHROMAP_SUITE_DIR ?= /data/Chromap-suite` (1.9.5.a: `../Chromap-suite`, HTSlib via `pkg-config`). No revision pin. |
| Link line | Makefile L68, L884–912 | `STAR`, `STARstatic`, `gdb` append `libstar_chromap_contract.a libchromap.a librapidmacs.a libscrna.a /lib/x86_64-linux-gnu/libhts.so -lbz2 -llzma -lcurl -ldeflate -lm`. `STARlong`, `POSIXSHARED` and Mac targets are refused with `WITH_CHROMAP=1` (L797–800). |
| Sub-builds | Makefile L870–880 | FORCE rules re-run `make` in `core/features/libchromap_contract` and in Chromap-suite (`libchromap.a`, `librapidmacs`). |
| Contract library | `core/features/libchromap_contract/Makefile` | Compiles `star_chromap_contract.cpp` and `multiome_atac_peak_mex.cpp` against Chromap `src/`, Chromap `third_party/htslib` (1.23) and RapidMACS `include/`; also builds `star_libchromap_contract_runner` and `star_multiome_atac_peak_mex`. |
| Chromap | Chromap-suite `Makefile` L18–20, L64–75 | `libchromap.a` from core objects and `libchromap.cc`, `-msse4.1`, headers from `third_party/htslib` (in-tree, 1.23). `librapidmacs` built in the `third_party/rapidmacs` submodule with the same HTSlib dir. |
| HTSlib macros | `IncludeDefine.h` L37, `BAMfunctions.cpp` L2, `bam_cat.h` L4, `bam_cat.c` L55, `bamRemoveDuplicates.cpp` L4, `signalFromBAM.h` L3, `STAR.cpp` L83 | `#if WITH_CHROMAP` selects `<htslib/…>` over `"htslib/htslib/…"`. This is an HTSlib choice, not Chromap code. |
| Receipt | multiomics-suite `scripts/build_star_composition.py` | Five `make` steps; writes `multiomics_build.json` into the STAR tree (untracked there) with component revisions and trees, `binary_sha256` and `peak_mex_sha256`. Current: `c392508f…` (binary) and `59cad7ec…` (peak-MEX tool). |

The resulting binary is 14.1 MB and links dynamically to `libhts.so.3`
(system 1.13), `libhtscodecs`, `libdeflate`, `libz`, `libcrypto`, `libgomp` and
`libstdc++`. It embeds its build time and build path
(`COMPILATION_TIME_PLACE`) and some absolute source paths, so its SHA-256 is
specific to one build.

### 1.2 Run flow

```
STAR main (STAR.cpp)
 L584-597  parse parameters; pf-multi preload and feature assignment Phase A start (async, FEATURE permits)
 L891-892  genome load; L933 two-pass pass 1; SLAM mask stages
 L1334     preflightStarChromapAtacIfEnabled   -> validateAndBuildConfig(P, batch, nullptr)   [orch L271-703]
 L1341     startStarChromapAtacIfEnabled       -> Impl                                        [orch L818-1522]
             worker thread: runChromapAtac(cfg)                                            [contract L459]
                 validate -> chromap::MappingParameters (+permit hooks) -> chromap::RunAtacMapping
                 optional evidence-from-peaks: libscrna::atac::RunAtacEvidenceFromBinary
               on OK: mapPermitMarkDomainComplete(ATAC)
             sampler thread (interface+telemetry, interval>0): "[ATAC permit telemetry]" rows;
               controller mode 1 (drain-time) or mode 2 (SaturationPermitController) moves floors
 L2193/2352/2371  mapThreadsSpawn: pool = runThreadN + chromapAtacThreads when ATAC is on
                  [mapThreadsSpawn.cpp L925-935]; floors map/feature/atac with mode-2 initial
                  decision [L936-982]; Flex fused route refuses ATAC [L261-262]
 L2464     Solo;  L2483 pf-multi finalization;  L2590 BAM sort;  L3570 wiggle
 L3580     runStarChromapAtacIfEnabled: join worker (or run now in postMapping mode, orch L1678-1720),
             stop sampler, ATAC telemetry summary, fail if telemetry on and acquireCalls==0 (orch L1631-1669),
             runInlinePeakMexIfEnabled -> RunMultiomeAtacPeakMex                            [orch L711-814]
 L3591-3625  stop BGZF hierarchy; permit exit invariant over MAP/FEATURE/ATAC; mode 2 requires full pool
 L3627-    Log.final.out, cleanup
```

The peak/matrix step (`multiome_atac_peak_mex.cpp`, 1,697 lines) iterates
the AEV1 sidecar (`SidecarFragmentIterator`, L529) into RapidMACS
`RunMacs3FragPeakPipelineFromSortedIterator` (frag mode) or
`RunMacs3BedCallPeak` (macs-bed mode, default profile `signac-atac`), writes
narrowPeak and summits, then counts fragments per peak and barcode (ATAC
barcodes translated to GEX) into a MEX, and writes per-barcode metrics.

Outputs in DOGMA-plex sidecar mode: `atac_fragments.bin` and
`.chroms.tsv`, `chromap_summary.csv`, `atac/atac_peaks.narrowPeak`,
`atac/atac_summits.bed`, `atac/peak_mex/{barcodes,features}.tsv.gz` and
`matrix.mtx.gz`, `atac/atac_metrics.tsv`, plus STAR's `Solo.out/`,
`cr_assign/`, `outs/feature_analysis/` and logs.

### 1.3 Permit allocator

- `ThreadControl` (`ThreadControl.h` 317 lines, `.cpp` 1,323 lines), global
  `g_threadChunks`. Domains `MAP=0`, `FEATURE=1`, `ATAC=2`
  (`ThreadControl.h` L21–25). Acquire/release with telemetry, borrowable
  floors, FIFO admission, CPU-aware retuning, BGZF decode reservations and a
  hierarchy thread for MAP/FEATURE (rejected when ATAC is on,
  `Parameters.cpp` L2072–2079).
- `SaturationPermitController.h` (579 lines, header-only, namespace
  `star::multiome`). Used by STAR's own hierarchy loop for MAP/FEATURE
  (`ThreadControl.cpp` L430), by `mapThreadsSpawn` for mode-2 initial floors,
  and by the ATAC sampler.
- Chromap side: generic function pointers in
  `MappingParameters` (`permit_acquire_hook`, `permit_release_hook`,
  `permit_hook_ctx`). Each worker holds at most one permit and renews it every
  256 read pairs (`chromap.h` L1326; the "~64" in STAR's orchestration comment
  is stale).

### 1.4 Multiomics Suite today

- `compatibility_manifest.json` v2: local `path`, `revision`, `tree`,
  capabilities per component, `composed_artifact.binary_sha256`.
- `scripts/run_star_composed.py`: refuses modified sources or a binary whose
  checksum, `--version` or `--source-revision` differ from the manifest;
  rewrites the BGZF input options; writes `multiomics_runtime.json`; execs
  `STAR`.
- `scripts/run_dogmaplex_lane.py`: renders the five-arm library table and a
  `STAR` argv with 28 ATAC options (22 `chromapAtac*`, 6 `multiomeAtac*`); `--atac-output sidecar` (branch
  `feat/atac-sidecar-without-bam`, `5791d78`).
- Recipes: `recipes/star_runtime.sh`; the HIV and CAT-ATAC smoke recipes call
  test scripts inside the STAR repo; the lane recipe uses
  `…/libchromap_contract/star_multiome_atac_peak_mex`.

---

## 2. Classification

### 2.1 Files and symbols

"Move" means into Multiomics `native/` (Section 3.4) with minimal edits.
Line counts at `6e83853`.

| STAR-suite item | What it is | Decision |
|---|---|---|
| `core/legacy/source/star_chromap_orchestration.cpp` (1,720) | Validates 54 params into `ChromapAtacConfig`; permit shims; async ATAC thread; telemetry sampler; mode-1 and mode-2 controllers; inline peak step call | **Move** (re-pointed to the host API) |
| `star_chromap_orchestration.h` (42) | API used by `STAR.cpp` | **Move** (Multiomics-internal) |
| `star_chromap_orchestration_stub.cpp` (58) | `WITH_CHROMAP=0` stub | **Delete** |
| `core/features/libchromap_contract/include/star_chromap_contract.h` (170), `src/star_chromap_contract.cpp` (537) | Contract types, config to `chromap::MappingParameters`, `runChromapAtac`, evidence call | **Move** |
| `include/multiome_atac_peak_mex.h` (60), `src/multiome_atac_peak_mex.cpp` (1,697) | Sidecar → RapidMACS → peak MEX + metrics | **Move** |
| `tools/star_libchromap_contract_runner.cpp` (304), `tools/star_multiome_atac_peak_mex.cpp` (245), `Makefile` (83) | Standalone runners | **Move** (become subcommands) |
| `core/features/libscrna/include/libscrna/AtacEvidenceFromPeaks.h`, `src/AtacEvidenceFromPeaks.cc` (454) | AEV1 reader for per-barcode evidence; only consumer is the contract | **Move** |
| `libscrna/tools/scrna_build_atac_evidence.cpp`, `scrna_multiome_combine.cpp`, `scrna_compare_multiome_calls.cpp`, `scrna_arc_barcode_table.cpp`, `scrna_build_gex_evidence.cpp` | Experimental multiome cell-calling CLIs, not linked into STAR | **Move** |
| `input/CbqChromapAdapter.{h,cpp}`, `input/cbq_chromap_adapter_harness.cpp`, Makefile `cbq-chromap-adapter-harness`, `tests/run_cbq_chromap_adapter_smoke.sh` | CBQ→FASTQ materializer for Chromap; not in `OBJECTS`; overlaps Chromap's native CBQ reader | **Move** to Multiomics (author, 28 Sep: keep CBQ support; test later) |
| `Parameters.h` L66–87 (4 fields), L819–892 (`chromapAtac`, `multiomeAtacPeakMex`); `Parameters.cpp` L167, L169, L171, L174, L795–848 (registration), L1021–1236 (default resets), L2034–2056, L2072–2079, L2227–2233 (validation) | Parameter storage and checks | **Move** (Section 2.2); checks become host preflight |
| `parametersDefault` L51, L70, L78, L102, L2412–2606; `parametersDefault.xxd` | Help text and defaults | **Move** to Multiomics help text |
| HTSlib macros (7 sites, Section 1.1) | Header choice | **Keep**, re-keyed to a generic `STAR_EXTERNAL_HTSLIB` |
| `STAR.cpp` L65, L1334–1346, L3580–3585 | Chromap call sites | **Replace** with generic host callbacks |
| `STAR.cpp` L3591–3625 | Permit exit invariant (names `atac`, mode-2 check) | **Keep** generic; label and full-pool rule from host |
| `mapThreadsSpawn.cpp` L261–262, L925–1007, L1072–1137 | Flex guard, pool size, mode-2 floors, logs | **Keep** generic via host callbacks and label |
| `ReadAlignChunk_processChunks.cpp` L1419–1426 | Comment only | Edit comment |
| `ThreadControl.{h,cpp}` `PermitDomain::ATAC`, `atacDomain` | STAR's pool | **Keep**; rename slot to `EXTERNAL`; add facade |
| `SaturationPermitController.h` | Shared policy | **Keep** as a public generic header (namespace `star::permits`, `EXTERNAL`) |
| `PfMultiConfig.{h,cpp}` `catatac_guide` layout, `starBarcodeOutputMap`; `PfMultiProcess.cpp` L2654, L2738 "ATAC" namespace | CAT-ATAC guide arm (feature engine; barcode read in the ATAC whitelist namespace) | **Keep** (STAR-own) |
| `process_features/feature_lists/catatac_crispri_guide_capture.csv`, `process_features/tests/test_catatac_split_read.c` | Guide-arm data and test | **Keep** |
| Makefile L49–99, `$(CHROMAP_ORCH_OBJ)`, `CHROMAP_LINK_LINE`, L870–880, `chromap-unsupported-target` | Build | **Remove**; add `HTSLIB=` knob and `libstar_suite` target |
| Top `Makefile` help, `DEV_RELEASE_CHECK_SCRIPTS`; `build/core.mk`; `build/tools.mk` `star-libchromap-contract`; `build/common.mk` L15 | Build | Update / remove |
| `tests/run_star_chromap_macs3_lowmem_smoke_100k.sh`, `run_star_libchromap_cbq_contract_smoke.sh`, `test_star_multiome_atac_peak_mex_signac_profile.sh`, `test_catatac_trimodal_downsample_smoke.sh` + `catatac_trimodal_downsample_verify.py`, `multi_feature/test_hiv_dogma_four_arm_table_smoke.sh`; two `multiome` rows in `production_module_regression_manifest.tsv` | Multiome tests | **Move** |
| `tests/test_thread_control_permit_instrumentation.cpp` | Tests the shared policy | **Keep**, rename domain |
| `scripts/` 12 multiome scripts (`run_star_multiome_lane_smoke.sh`, `build_multiome_mudata.py`, …) | Older copies of Multiomics recipes | **Delete** after checking the Multiomics copies are current |
| `mcp_server/workflows/morphic_multiome.yaml` | MCP workflow | **Move** to Multiomics MCP |
| `docs/LIBCHROMAP_CONTRACT.md`, `RUNBOOK_CHROMAP_ATAC_CBQ_IN_MEMORY.md`, `HANDOFF_STAR_LIBCHROMAP_MACS3_INTEGRATION_20260425.md`, `RUNBOOK_MULTIOME_MEX_MUDATA_20260516.md` | Integration docs | **Move** (history kept in STAR git) |
| `share/star-suite/SNAPSHOTS.json` recipe snapshot (6 multiome workflows, 8 multiome scripts) | Release snapshot | Re-pin (Section 6.4) |

No other STAR file references Chromap, `chromapAtac`, `multiomeAtac` or
`WITH_CHROMAP` (grep of `core/`, `tests/`, `scripts/`, `mcp_server/`,
`build/`; `nm -u` of the orchestration object).

### 2.2 Parameter split

| Group | Parameters | Destination |
|---|---|---|
| Chromap ATAC (43) | `chromapAtacEnable`, `ReferenceFasta`, `Index`, `InputFormat`, `Read1`, `Read2`, `Barcode`, `ReadPairCbq`, `BarcodeCbq`, `ReadFormat`, `BarcodeWhitelist`, `BarcodeSampleLimit`, `BarcodeTranslate`, `BarcodeTranslateFromFirst`, `OutputFragments`, `SecondaryFragments`, `OutputFormat`, `Summary`, `TempDir`, `Threads`, `HtsThreads`, `SortBam`, `WriteIndex`, `SortBamRam`, `EmitNoYBam`, `EmitYBam`, `NoYOutput`, `YOutput`, `LowMem`, `LowMemRam`, `CallMacs3FragPeaks`, `Macs3FragPeaksOutput`, `Macs3FragSummitsOutput`, `Macs3FragKeepIntermediates`, `Macs3FragPvalue`, `Macs3FragQvalue`, `Macs3FragMinLength`, `Macs3FragMaxGap`, `Macs3FragUint8Counts`, `Macs3FragLowMem`, `EvidenceFromPeaksOutput`, `Tn5ShiftMode`, `StartMode` (all prefixed `chromapAtac`) | Multiomics, names, types and defaults unchanged |
| Peak/matrix (11) | `multiomeAtacPeakMexInline`, `…BarcodeTranslate`, `…BarcodeTranslateFromFirst`, `…MetricsTsv`, `…MexOutDir`, `…NarrowPeak`, `…Summits`, `…CallMode`, `…MacsProfile`, `…Threads`, `…MaxBarcodes` | Multiomics, unchanged |
| ATAC-only permit (4) | `dynamicThreadAtacFloor`, `dynamicThreadAtacController`, `dynamicThreadAtacWorkEstimate`, `dynamicThreadTelemetryIntervalSec` (read only by the ATAC sampler) | Multiomics, unchanged |
| Generic permit (stay) | `dynamicThreadInterface`, `ConstMapPermits`, `Telemetry`, `MapFloor`, `FeatureFloor`, `MapWorkEstimate`, `FeatureWorkEstimate`, `BgzfHierarchy`, `Balance`, `FifoWaiters`, `PfController*` (9), `variableThreads*` (3) | STAR (exposed read-only to the host) |

Multiomics must also carry "explicitly set" tracking: today
`parameterInputLevel()` (orch L102–109) distinguishes defaults from
user-set values for `chromapAtacMacs3FragPvalue`, `…Qvalue`, `…MinLength`,
`…MaxGap` and `multiomeAtacPeakCallMode`. The pass-through callback
(Section 3.2) delivers STAR's input level with each value.

### 2.3 How the DOGMA-plex commits divide

`feature/dogmaplex-gse309834` and the sidecar branch add four commits (and one
merge) to `82ff2a3`:

| Commit | Content | Decision |
|---|---|---|
| `7d9d71d` | Paired hashtag demultiplexing and per-library ambient-FDR calling (`process_features`, `PfMulti*`, tests, docs) | STAR-own → STAR 1.10 |
| `52c1ec8` via merge `fcfae2e` | `chromapAtacBarcodeSampleLimit`: parameter, contract field, runner flag, doc | Integration → Multiomics (the behaviour itself is Chromap `7265546`) |
| `dd14f5b` | CellTag ambient-FDR test; one line in `process_features/src/main.c` | STAR-own → STAR 1.10 |
| `6e83853` | `--chromapAtacOutputFormat sidecar`: contract `SIDECAR`, runner, orchestration checks, help text | Integration → Multiomics (needs Chromap `09b3164`) |

STAR 1.10.0 = `master` (v1.9.5.a) + `7d9d71d` + `dd14f5b` + host surface −
integration. `dev-release-v1.9.6` (Flex byte-LUT) stays out.

### 2.4 Other repositories

- **Chromap Suite:** nothing moves. It has no dependency on STAR (only comments
  mention it). 1.1.0 needs `7265546` (bounded barcode learning) and `09b3164`
  (sidecar-only), neither on `master` yet, plus the FASTQ reader. The contract
  compiles against Chromap `src/` internals (`libchromap.h`,
  `mapping_parameters.h`, `barcode_translator.h`); a public header set would
  help later but is not required.
- **RapidMACS:** nothing moves. The composed pin `34df448` differs from tag
  `v1.0.1` (`c22ff43`) only in `README.md`, `docs/methodology.md` and
  `paper/`; Chromap `v1.0.1` itself pins `c22ff43`.
- **libscrna:** EmptyDrops, OrdMag, occupancy and the C API stay in STAR; only
  the ATAC evidence reader and multiome tools move.
- Assumption: RapidMACS counts as a library, not a suite, so Chromap's use of
  it stays in Chromap.

---

## 3. Target architecture

### 3.1 Picture

```
multiomics  (one executable, owned by Multiomics Suite)
 |- native/src/main.cpp          argv, subcommands, --version / --components
 |- native/src/atac_options.cpp  the 58 moved parameters (names, types, defaults unchanged)
 |- native/src/atac_host.cpp     host callbacks: preflight, start/join, sampler, controllers, inline peak step
 |- native/src/atac_contract.cpp ChromapAtacConfig -> chromap::MappingParameters; evidence reader
 |- native/src/atac_peak_mex.cpp sidecar -> RapidMACS -> peak MEX + metrics
 |
 |- libstar_suite.a   STAR Suite v1.10.0 (host API)          <- tag + commit + tree
 |- libchromap.a      Chromap Suite v1.1.0                   <- tag + commit + tree
 '- librapidmacs.a    RapidMACS (Chromap submodule pin)       <- commit + tree verified
```

### 3.2 What STAR 1.10 must expose

Seven items, all generic. None mentions ATAC, Chromap, peaks or fragments.

| # | Surface | Why it is unavoidable |
|---|---|---|
| S1 | **Library target** `make -C core/legacy/source libstar_suite HTSLIB=external` → `libstar_suite.a` (all `OBJECTS` except the new 3-line `STARmain.o`; the eight link-time `.cpp` entries compiled), a link file listing the dependent archives (`libflex`, `libtrim`, `libem`, `libprocess_features_integrated`, `libscrna`) and system libraries, and headers under `core/legacy/source/host/` | An outside `main` must link STAR |
| S2 | **Entry point** `int star::host::runMain(int argc, char **argv, const Hooks *hooks)`; `STAR`'s `main()` becomes `runMain(argc, argv, nullptr)` | STAR's run is one 3,100-line function that owns the process lifecycle |
| S3 | **Parameter pass-through**: STAR's parser calls `hooks->parameter(name, values, inputLevel)` for a name it does not know; if the host accepts it, STAR records it (command line, BAM `@CO`, `Log.out`) and continues. `--parametersFiles` works the same way | Keeps one command line and one parser; keeps the full command in outputs |
| S4 | **Lifecycle callbacks** `preflight` and `start` at today's L1334/L1341, `finish` at today's L3580. Errors returned as text; STAR exits with `EXIT_CODE_PARAMETER` / `EXIT_CODE_RUNTIME` as now | Concurrency needs STAR's genome loaded and mapping about to start; finalization must precede the permit invariant and final logs |
| S5 | **Permit plan callbacks** in `mapThreadsSpawn`: `extraPermitThreads()` (pool = `runThreadN` + extra), `initialFloors(configuredPermits, floors[3])`, `externalActive()` (Flex fused route refuses; batch mode is checked by the host), `requiresFullPoolAtExit()`; plus `externalLabel` for logs | The pool size and floors are fixed when mapping threads spawn |
| S6 | **Permit facade** `permitsEnabled`, `permitAcquire(Domain)`, `permitRelease(Domain, waitNs, units, bytes, workNs)`, `permitMarkComplete`, `permitSetFloors`, `permitSnapshot()`; `Domain { Map, Feature, External }`; `SaturationPermitController.h` exported; `logMain(text)` (takes STAR's log mutex) and `timestamp()` | The guest shares STAR's pool; the sampler writes to `Log.out` |
| S7 | **HTSlib knob** `HTSLIB=bundled` (default for `core`) or `external` (`pkg-config htslib`) replacing `WITH_CHROMAP` in the seven header sites | The composed binary needs STAR compiled against the same HTSlib as Chromap |

Sketch of the header (for review, not final):

```cpp
// core/legacy/source/host/StarHost.h — STAR Suite 1.10
namespace star { namespace host {
constexpr int kApiVersion = 1;
enum class Domain : uint8_t { Map = 0, Feature = 1, External = 2 };

struct RunView {                    // filled by STAR, read-only for the host
  int runThreadN; bool batchMode;
  std::string outFileNamePrefix, outFileTmp, commandLine;
  bool permitInterface, permitTelemetry, fifoWaiters, bgzfHierarchy;
  std::string pfControllerMode;
  int mapFloor, featureFloor;
  uint64_t mapWorkEstimate, featureWorkEstimate;
};

struct Hooks {
  void *ctx = nullptr;
  const char *externalLabel = "external";
  bool (*parameter)(void*, const std::string& name, const std::vector<std::string>& values,
                    int inputLevel, std::string* error) = nullptr;
  bool (*preflight)(void*, const RunView&, std::string* error) = nullptr;
  bool (*start)(void*, const RunView&, std::string* error) = nullptr;
  int  (*extraPermitThreads)(void*) = nullptr;
  bool (*initialFloors)(void*, int configuredPermits, int floors[3], std::string* error) = nullptr;
  bool (*externalActive)(void*) = nullptr;
  bool (*requiresFullPoolAtExit)(void*) = nullptr;
  bool (*finish)(void*, const RunView&, std::string* error) = nullptr;
};

int runMain(int argc, char** argv, const Hooks* hooks);

bool permitsEnabled();
uint64_t permitAcquire(Domain);
void permitRelease(Domain, uint64_t waitNs, uint64_t units, uint64_t bytes, uint64_t workNs);
void permitMarkComplete(Domain);
void permitSetFloors(const int floors[3]);
PermitSnapshot permitSnapshot();     // plain copy of today's MapPermitSnapshot
void logMain(const std::string& text);
std::string timestamp();
}}
```

The facade keeps `ThreadControl.h` private (it includes `ReadAlignChunk.h`
and so most of STAR's headers). What the moved orchestration uses today maps
one to one: `g_threadChunks.mapPermitAcquireForDomain` → `permitAcquire`,
`…ReleaseForDomain` → `permitRelease`, `…MarkDomainComplete` →
`permitMarkComplete`, `…ConfigureDomainFloors` → `permitSetFloors`,
`…Enabled` → `permitsEnabled`, `…Snapshot` → `permitSnapshot`,
`P.inOut->logMain` under `mutexLogMain` → `logMain`, `timeMonthDayTime()` →
`timestamp()`, `P.<field>` → `RunView` or the host's own options.

### 3.3 The standalone `STAR` stays behaviour-identical

With `hooks == nullptr` each site reduces to today's `WITH_CHROMAP=0` path:

| Site | Today, ATAC off | 1.10, no host |
|---|---|---|
| `STAR.cpp` L1334/L1341/L3580 | preflight/start/run return true | callbacks absent, skipped |
| `mapThreadsSpawn.cpp` L931 | pool = `runThreadN` | pool = `runThreadN` + 0 |
| L951 mode-2 floors | skipped (`chromapAtac.enabled == 0`) | skipped (`initialFloors` absent) |
| L261 Flex guard | passes | passes (`externalActive` absent) |
| L3608 full-pool check | false unless `dynamicThreadAtacController == 2` | false (`requiresFullPoolAtExit` absent) |
| Parser | rejects unknown names | rejects unknown names |

What does change for standalone users, all outside outputs:

1. The 58 moved parameters are unknown to `STAR` and are rejected like any
   unknown parameter.
2. `make core` no longer needs Chromap Suite and uses bundled HTSlib. Users who
   built locally with the old default and write BAM will see different
   compressed BAM bytes with identical records (Probe 1). Release tarballs,
   Debian packages and Docker images are already built this way.
3. Dynamic-thread log lines say `external` instead of `atac`.
4. `--help` is shorter.

Gate G-S1 (Section 6.3) checks the rest byte for byte against 1.9.5.a.

### 3.4 The Multiomics binary

```cpp
int main(int argc, char** argv) {
  if (argc > 1 && isSubcommand(argv[1]))        // atac-peak-mex, atac-contract-runner; later: analyze
    return runSubcommand(argc, argv);
  if (isVersionQuery(argc, argv))                // --version, --source-revision, --components
    return printVersion(argc, argv);
  multiomics::AtacHost host;                     // options, ATAC thread, sampler, controllers, peak step
  star::host::Hooks hooks = host.hooks();        // externalLabel = "atac"
  int rc = star::host::runMain(argc, argv, &hooks);
  host.joinIfRunning();                          // as ~StarChromapAtacAsyncRun does today on early return
  return rc;
}
```

- **Command line:** today's STAR command line works unchanged, including all
  58 moved names, so recipes change only the executable path. `--help` prints
  STAR's text followed by the ATAC section. Renaming flags (for example to
  `--atac*`) is a later minor release with aliases.
- **Parser:** `atac_options.cpp` holds a table of the 58 names with type,
  default and help text. A unit test compares it with `parametersDefault` and
  `Parameters.cpp` at `6e83853` (names, types, defaults, reset rules at
  L1021–1236).
- **Validation:** `preflight` runs today's `validateAndBuildConfig` plus the
  three moved `Parameters.cpp` checks (floors and controller, BGZF hierarchy vs
  ATAC, mode 2 vs an applying pf controller), reading STAR's values from
  `RunView`. The `start` and `finish` bodies are today's `start…`/`run…`
  functions. Messages stay the same.
- **Versions:** `multiomics --version` prints the Multiomics version;
  `--components` prints compiled-in JSON (manifest digest; STAR, Chromap and
  RapidMACS repository, tag and commit; HTSlib version at build); `Log.out`
  gets one line with the same. STAR's own version line is still printed.
- **Subcommands:** `multiomics atac-peak-mex` replaces
  `star_multiome_atac_peak_mex`; `multiomics atac-contract-runner` replaces
  the contract runner. One executable, as the paper claims.
- **Errors:** STAR code still exits the process on fatal errors, as today.
  One run per process (STAR keeps global state).
- **Source moves:** copy with minimal edits (namespaces kept at first so the
  diff reads as a move); record the STAR source commit in each file header and
  in the commit message. The files carry the STAR-suite MIT notice.

### 3.5 Permit allocator: keep, extract or move?

**Keep it in STAR, expose a facade, rename the third slot.** It cannot move:
standalone STAR uses it for MAP, FEATURE and BGZF decode work. Extracting it
into a separate library buys nothing yet, because Multiomics links STAR anyway
and Chromap takes plain function pointers. Extraction becomes worthwhile if a
second RNA engine or a non-STAR host needs the pool (Section 7). The permit
members of `ThreadControl` are separable, but the BGZF decode reservations are
STAR-specific, so extraction is about 2–3 days.

### 3.6 Feasibility probes (run 2026-09-28)

Scratch worktree of STAR-suite `master` (`4824548`, v1.9.5.a) in the session
scratchpad; `nice -n 19 ionice -c3 make -j4`; build 1 min 11 s. No file in any
repository changed. The composed worktree's status was unchanged afterwards.
The scratch worktree was removed after the probes.

| Probe | Method | Result |
|---|---|---|
| 1. STAR as a library | `make STAR WITH_CHROMAP=0`; recompiled `STAR.cpp` with `-Dmain=star_suite_main`; linked the Makefile's own link line with a seven-line host `main.cpp` | Linked first time. `tests/test_scrna_gex_counts.py` (synthetic genome, eight UMI modes) passed with both binaries; 152 `Solo.out` files byte-identical; genome index identical except the command line in `genomeParameters.txt`; `Log.final.out` differs only in timing lines |
| 2. Composed tree under an outside main | Same with `6e83853` `WITH_CHROMAP=1` objects, libchromap and RapidMACS (read in place, output in scratch) | Linked; `--version` 1.9.5, `--source-revision` 6e83853; synthetic run with permits on (`1MM_CR`) gave identical `Solo.out` (19 files), BAM records and `SJ.out.tab`; final permit invariant clean |
| 3. HTSlib bundled vs system | Probe-1 binary vs composed binary, same synthetic BAM run | BAM records and headers identical except `@PG`/`@CO`; compressed bytes differ (1,444 vs 1,391 bytes unsorted). Different source commits, so attribution to HTSlib is likely but not isolated |
| 4. 1.9.5 vs 1.9.5.a | Probe-1 binary vs composed binary, same synthetic run | Default dedup: 14 of 19 `Solo.out` files differ (the composed binary writes no filtered matrix), as the 1.9.5.a release note describes. `1MM_CR` + `MultiGeneUMI_CR` with permits on: all 19 `Solo.out` files and the BAM records identical |

Found by the probes: eight `OBJECTS` entries are `.cpp` compiled at link time
(`Transcriptome_alignExonOverlap.cpp`, `ReadAlign_calcCIGAR.cpp`,
`ChimericSegment.cpp`, `ChimericAlign.cpp`, `Parameters_openReadsFiles.cpp`,
`Parameters_closeReadsFiles.cpp`, `Parameters_batchReset.cpp`,
`GlobalVariables.cpp`); `OBJECTS_NO_MAIN` (Makefile L271 on master, L262 at `6e83853`) already exists for
unit-test links.

Not probed: the callbacks themselves, an ATAC run under an outside main, or
reproducible checksums.

---

## 4. Alternatives

| Option | STAR changes | Keeps shared permits | Keeps one binary | Maintenance | Verdict |
|---|---|---|---|---|---|
| **A. Minimal generic host surface (recommended)** | S1–S7 (Section 3.2) | Yes | Yes | Low; STAR API versioned | Recommended |
| A0. STAR on a thread, no lifecycle callbacks | S1, S2, S6, S7, pool size and a deferred exit invariant | Yes | Yes | Low | Fallback; changes timing |
| B. Separate processes | None | No | No | Lowest | Fallback if the author rejects any STAR surface |
| C. Vendor or fork STAR into Multiomics | None upstream | Yes | Yes | High | Not recommended |
| C′. Patch series on the pinned STAR tag | None upstream | Yes | Yes | Medium, grows per bump | Bridge only |

**A. What is still unavoidable if the integration comes out completely.** STAR's
run is a monolithic `main` that owns genome loading, mapping, the pool and
the final logs. An outside program can only run ATAC inside that run if STAR
(1) can be called, (2) tells the host when mapping is about to start and when
its own work is done, (3) sizes its pool and floors with the host's threads
counted, and (4) lets the host take and return permits. That is S2, S4, S5 and
S6. S1 and S7 are build knobs. S3 is a convenience that keeps one command line;
without it Multiomics splits argv itself (below). None of the seven needs to
know what the guest does.

**A0. Run STAR on a thread with no lifecycle callbacks.** Multiomics starts
`runMain` and the ATAC worker at the same time. Required from STAR: S1, S2, S6,
S7, a pool-size input, and an exit invariant that does not fail while the
external domain still holds permits. Lost: ATAC starts before STAR's genome
load instead of after it (different memory peak and timing), and peak calling
runs after STAR has written `Log.final.out` and removed its temp directory.
Outputs should not change (not verified). Saves about one day in STAR.

**Argv split instead of S3.** Multiomics removes its 58 names from argv before
calling STAR. Smaller STAR change, but STAR's recorded command line (Log,
BAM `@CO`) loses the ATAC options and `--parametersFiles` cannot carry them.
The gate normalizes `@CO` anyway because `argv[0]` differs.

**B. Separate processes.** A Multiomics driver runs `STAR` (RNA and features)
and `chromap` (ATAC) at once, then the peak step. Chromap's CLI and library
paths already have a parity test (`make test-libchromap-core-smoke`), so
outputs should match (not verified on the gate fixtures). What is lost:

- **Shared permits.** Each process gets a fixed thread budget. The
  saturation controller cannot move threads between arms, and the permit
  telemetry the paper describes disappears. A cross-process permit server over
  shared memory would restore it at the cost of new code in both suites.
- **In-process concurrency** as such is not lost; the arms still overlap.
  How much the shared pool gains over fixed budgets in the case-study
  configuration has not been measured: those runs used the shared pool without
  controllers. A two-process A/B on lane 1 would answer it (about half a day).
- **The single-binary claim.** The NM title and abstract ("a single binary",
  "a single open-source binary") would need rewording.
- One runtime record and one log per run.

Gained: no STAR surface at all, independent crash domains, and the released
`STAR` and `chromap` binaries used as they are.

**C. Vendor or fork STAR.** Copy STAR's core into Multiomics with the
integration patches. Every STAR fix must be merged twice, the "STAR as the
binary" design continues inside Multiomics, and provenance becomes "STAR fork
at commit X" rather than a released tag. **C′**, a small patch series applied
to the pinned STAR tag at build time, avoids upstream changes but has to be
rebased at every pin bump. Use it only if STAR 1.10 slips behind Multiomics
0.9.0.

---

## 5. Pinned-version build

### 5.1 Fetch and verify

`scripts/build_multiomics.py` (replaces `build_star_composition.py`):

1. `git ls-remote <repository> refs/tags/<tag> refs/tags/<tag>^{}`; the peeled
   commit must equal the manifest `commit`. Tags can move: `v1.9.5.a` was
   repointed on 27 Sep. The commit and tree are the pins; the tag is a name.
2. Fetch the commit into a content-addressed cache
   (`$XDG_CACHE_HOME/multiomics/sources/<name>/<commit>`), check it out
   detached, require `git rev-parse HEAD^{tree}` = manifest `tree` and a clean
   status.
3. Chromap: `git submodule update --init third_party/rapidmacs`; require
   `git ls-tree HEAD third_party/rapidmacs` = manifest `rapidmacs.commit` and
   the submodule tree = manifest `rapidmacs.tree`. RapidMACS comes from this
   submodule only, so the binary contains one copy.
4. Development overrides (`local_sources.json`, untracked) map a component to
   a local checkout. The same commit, tree and clean checks apply, and the
   receipt records the override. Release builds refuse overrides and tagless
   pins.

Tags are annotated but unsigned; commit and tree checks are the integrity
mechanism.

### 5.2 Build

```
make -C <chromap> -j<N> libchromap.a librapidmacs
make -C <star>/core/legacy/source -j<N> libstar_suite HTSLIB=external \
     STAR_SUITE_COMMIT_SHA=<commit> SOURCE_DATE_EPOCH=<commit time> BUILD_PLACE=multiomics \
     CXXFLAGSextra=-ffile-prefix-map=<star>=star-suite
cmake -S native -B build/native -DSTAR_SUITE_DIR=<star> -DCHROMAP_SUITE_DIR=<chromap> \
      -DMULTIOMICS_MANIFEST_DIGEST=<sha256 of manifest> && cmake --build build/native -j<N>
```

CMake matches the analysis layer, which already uses it. For 0.9.0 the link
reproduces today's: component archives static, system `libhts.so.3` (1.13)
dynamic, libchromap compiled against Chromap's 1.23 headers. That keeps output
bytes, including compressed BAM, equal to the reference.

### 5.3 Record

The receipt (`build/receipt.json`; committed under
`provenance/releases/<version>/` for releases, never written into a component
tree) holds: each component's repository, tag, commit, tree and submodule
commits; the commands; toolchain (`g++ --version`, glibc,
`pkg-config --modversion htslib`, container image digest); the SHA-256 of each
archive and of the binary; `ldd` of the binary; and the output of
`multiomics --components`. `scripts/run_multiomics.py` (replaces
`run_star_composed.py`) refuses a binary whose SHA-256 is not the manifest
artifact or whose `--components` disagrees with the manifest, and writes the
runtime record as today.

The binary embeds its build time and path today, so checksums differ between
builds. `SOURCE_DATE_EPOCH`, a fixed `BUILD_PLACE` and `-ffile-prefix-map`
should make container builds reproducible (not verified). STAR builds with
fixed SIMD flags (`-mavx2` for opal only), Chromap and RapidMACS with
`-msse4.1`, and no `-march=native`, so builds do not depend on the build host's
CPU.

### 5.4 Manifest v3

```json
{
  "manifest_version": "3",
  "multiomics_suite": {"version": "0.9.0"},
  "components": {
    "star_suite": {
      "repository": "https://github.com/morphic-bio/STAR-suite",
      "tag": "v1.10.0", "commit": "<40 hex>", "tree": "<40 hex>",
      "host_api_version": 1,
      "build": {"target": "libstar_suite", "HTSLIB": "external"},
      "capabilities": {"hash_demux_pair": {}, "feature_call_ambient_fdr_per_library": {}}
    },
    "chromap_suite": {
      "repository": "https://github.com/morphic-bio/Chromap-suite",
      "tag": "v1.1.0", "commit": "<40 hex>", "tree": "<40 hex>",
      "submodules": {"third_party/rapidmacs": "<40 hex>"},
      "capabilities": {"atac_sidecar_only_output": {}, "atac_barcode_sampling": {}}
    },
    "rapidmacs": {
      "repository": "https://github.com/morphic-bio/rapidmacs",
      "tag": "v1.0.1", "commit": "c22ff439cc66337e1b7fc9b87b547478eb5c0d3b",
      "tree": "859115c11b8d7e564cfb15e2a6f4041323f0cbb1",
      "provided_by": "chromap_suite:third_party/rapidmacs"
    }
  },
  "integration": {"atac_contract_version": 1, "atac_parameters": 58},
  "toolchain": {"image": "<registry>/multiomics-build@sha256:<digest>",
                "compiler": "g++ 12.3.0", "glibc": "2.35", "htslib": "system 1.13 (libhts.so.3)"},
  "artifacts": [{"name": "multiomics", "platform": "linux-amd64-glibc2.35",
                 "sha256": "<64 hex>", "receipt": "provenance/releases/0.9.0/build.json"}],
  "validation": {"gates": {"G-M1": {"status": "passed", "evidence": "provenance/releases/0.9.0/gates.json"}}}
}
```

Removed from v2: every `path`, `branch`, `historical_revision`,
`base_revision`, and `WITH_CHROMAP`. Kept: capabilities (they drive the lane
runner's checks), the permit and async-materialization composition sections
(updated owners), and validation records. The RapidMACS pin shown is `v1.0.1`;
the real value is whatever Chromap 1.1.0's submodule records (open question 6).

### 5.5 Container

`containers/multiomics.Dockerfile`: a builder stage `FROM ubuntu:22.04@sha256:…`
with pinned `g++-12` (12.3.0, as on the development machine), `libhts-dev`
(1.13+ds-2build1, as on the development machine), zlib, bz2, lzma, curl, ssl and deflate dev
packages, `xxd`, `cmake`, `python3`, `git`. It runs `build_multiomics.py`
against the manifest. A runtime stage (same base) copies the binary, receipt
and licences. The image digest goes into the manifest. Matching the host
compiler matters: a different compiler can change floating-point results and
break byte identity.

### 5.6 Bumping a pin

1. Edit tag, commit and tree (and submodule commit); run
   `build_multiomics.py --verify-only`.
2. Build. A host-API change fails at compile time; `kApiVersion` is checked
   with `static_assert`.
3. Unit and contract tests (parser table, contract validation, AEV1 reader,
   permit shims).
4. Gate suite against the previous pinned binary on the four fixtures
   (Section 6.3). Byte identity is expected unless the component's release notes
   declare output changes; each declared change is listed in the manifest
   (`changes`, with evidence).
5. Record the new artifact SHA-256. Bump Multiomics: minor if a user-visible
   feature arrives, patch otherwise.

### 5.7 Coordination with the analysis layer (read only, another agent active)

The analysis layer's CMake (`analysis/CMakeLists.txt` on
`feat/analysis-layer`) reads `components.rapidmacs.path` and
`analysis_components.rapidglm.{path,revision,tree}` from the manifest, and
compiles RapidMACS sources itself into `msa_rapidmacs`. Manifest v3 removes
`path`, and linking the analysis library into the same binary as
`librapidmacs.a` would put two copies of RapidMACS in one link. Proposal:
the builder writes `build/sources.lock.json` with resolved local paths for
CMake, and the analysis library links the single RapidMACS target from the
Chromap submodule. This needs the analysis-layer agent's agreement before v3
merges.

---

## 6. Migration plan

### 6.1 Order

| Step | Repo | Work | Gate | Effort (focused days) |
|---|---|---|---|---|
| 0 | Multiomics | Freeze the reference: binary `c392508f…` (STAR `6e83853`, Chromap `09b3164`, RapidMACS `34df448`). Commit the lane-1 comparator from `validate_nobam.sh` as `scripts/compare_composition_outputs.py`. Run each fixture twice with the reference to fix the order-only list | G0 | 0.5–1 (+2 h compute) |
| C1 | Chromap | Merge `7265546`, `09b3164` and the FASTQ reader to `master`; `v1.1.0-rc1` | Chromap tests | 0.5 (reader excluded) |
| C2 | Chromap | Release notes, tag `v1.1.0`, publish | G-C | 0.5 (+1 h) |
| S1 | STAR | `dev-release-v1.10.0` from `master` (v1.9.5.a); merge `7d9d71d`, `dd14f5b` only | builds, their tests | 0.5 |
| S2 | STAR | Host surface S1–S7; `EXTERNAL` rename; `tests/host_api/` | G-S2 | 2–3 |
| S3 | STAR | Remove integration (Section 2.1): code, 58 parameters, Makefile, tests, scripts, MCP workflow, docs, libscrna ATAC parts | clean build with no Chromap on any path | 1–1.5 |
| S4 | STAR | Regression and performance gates; tag `v1.10.0-rc1` | G-S1, G-S3 | 1 (+6 h) |
| M1 | Multiomics | `native/`: moved contract, peak step, evidence reader, orchestration on the host API; parser and parity test; `main`, subcommands, version output | unit tests | 3–4 |
| M2 | Multiomics | `build_multiomics.py`, manifest v3 and schema test, container, `run_multiomics.py` | build from rc tags; receipt | 2–3 |
| M3 | Multiomics | Move multiome tests; update recipes, lane runner, MCP, tests (Section 6.4) | dry-run tests | 1–1.5 |
| M4 | Multiomics | Gates against `v1.10.0-rc1` + `v1.1.0` | G-M1, G-M2, G-M3 | 1 (+8 h) |
| S5 | STAR | Tag `v1.10.0` on the rc commit (or fix → rc2 → repeat M4); release | release workflow | 0.5 |
| M5 | Multiomics | Pin `v1.10.0`, rebuild, confirm checksum and gates, docs, tag `v0.9.0` | G-M1 re-check | 0.5–1 |

Chromap 1.1.0 is released first, as decided. STAR 1.10.0 goes out as an rc
until Multiomics has exercised its host API, so an API problem costs an rc,
not a 1.10.1.

### 6.2 Fixtures and recipes that exist today

| Case | Entry point | Inputs | Size |
|---|---|---|---|
| DOGMA-plex lane 1, 2M reads per arm | `scripts/run_dogmaplex_lane.py --lane 1 --max-reads 2000000 --atac-output sidecar --threads 16` (branch `feat/atac-sidecar-without-bam`) | `/data/dogmaplex_gse309834/production_20260926/acquisition/fastq/lane_01` | about 48 s per run (sidecar) |
| PBMC 3k, 100k | STAR `tests/run_star_chromap_macs3_lowmem_smoke_100k.sh` | `/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k` (45 MB) | writes a GEX BAM; compares inline peaks with the peak-MEX tool |
| HIV DOGMA four-arm, 100k | Multiomics `recipes/run_hiv_dogma_four_arm_downsample_smoke.sh` → STAR `tests/multi_feature/test_hiv_dogma_four_arm_table_smoke.sh` | `/data/hiv_dogma_gse239916/star_four_arm_downsample_inputs_100k` (23 MB) | |
| CAT-ATAC trimodal, 100k | Multiomics `recipes/run_catatac_trimodal_downsample_smoke.sh` → STAR `tests/test_catatac_trimodal_downsample_smoke.sh` + `catatac_trimodal_downsample_verify.py` | `/data/catatac_gse288996` | |
| DOGMA-plex five-arm, 100k | `recipes/run_dogmaplex_five_arm_downsample_smoke.sh` | lane FASTQs | cheap extra check |

The lane-1 reference already exists:
`/data/e2e_bench_20260926/lane01/validation/nobam_20260928T134329Z/new_sidecar`
(accepted 14:14 UTC 28 Sep). All four gate fixtures use `1MM_CR` +
`MultiGeneUMI_CR`; lane 1, HIV and CAT-ATAC use `--outSAMtype None`.

**Corrections from Step 0 (G0, `ee92e73`; record `tests/reference/REFERENCE_20260928.md`).**
- **Lane 1.**
  - End to end takes 9–11 minutes, not about 48 s. STAR alone is short; the runner copies the first 2M reads of eleven FASTQs on one thread.
  - Of the files that vary between runs, 33 differ in order only, 3 vary in content, and one is `chromap_summary.csv`. The design said 37 order-only.
- **Content varies between runs** in three places; these are separate from the order-only lists:
  - the "Match Position" example read in `feature_sequences.txt`: lane 1 ADT 8 of 5,624 rows and HTO 2 of 717; CAT-ATAC guide 57 of 783;
  - the EmptyDrops `cell_index` for the lane-1 CellTag library;
  - the `chromap_summary.csv` cache-hit columns.
- **PBMC 3k smoke fails its own check** on the reference binary. The inline peaks are named `NA_peak_N`, while the peak-MEX tool names them `peak_N`. The files are otherwise identical, so the fixture still works for comparison. The entry point runs STAR directly: it writes no runtime record, and both binary paths must be set.
- **Five-arm 100k recipe exits 1.** At 100k reads the default CellTag caller makes no calls, after STAR has exited 0. Outputs are complete and identical between runs.
- **HIV** writes a timestamped `star_run_<date_time>` directory, and its STAR smoke won't start while any other STAR is running.
- **Logs not covered by `Log*.out`** also change on every run; they are listed in `tests/reference/not_compared.txt`.
- **Author, 28 Sep: the three content-varying items above are allowed in every gate.** Fixes are deferred so they
  don't break the byte-identity gates: a deterministic example read and EmptyDrops tie order (STAR 1.11) and
  `NA_peak_N` → `peak_N` (the Multiomics peak step, after G-M1). Each will be a documented output change, with the
  old behaviour kept behind a flag.
- **Files that record the binary or the runner** by design will differ for any new binary: `multiomics_runtime.json`, `run_record.json`, `rendered_star_command.txt`, and CAT-ATAC's `PREFLIGHT.txt` / `RUN_STAR_TRIMODAL_SMOKE.sh`. G-M1 needs a rule for them.

### 6.3 Gates

**Comparison rule (all Multiomics gates).** Bytes after gunzip, with run
directory and repository root replaced by placeholders, and timing and permit
telemetry lines dropped from `cr_assign/*/assignBarcodes.api_run.txt`. Files
the reference itself varies on (37 on lane 1: `cr_assign/` ADT, HTO and
CellTag MEX and lists, `outs/feature_analysis/celltag_*/…/matrix.mtx`, hashtag
assignment lists, EmptyDrops tie order, `feature_sequences.txt` examples) must
be equal after canonical sorting or parsing. `chromap_summary.csv` must be
equal except the `cachehit`, `fric` and `estfrip` columns. BAMs compare by
`samtools view -h` without `@PG`/`@CO` (the binary path differs). `Log*.out`
are not compared.

| Gate | Pass criterion |
|---|---|
| G0 | Reference run twice per fixture; order-only list fixed and committed |
| G-C | Chromap tests (`make test-smoke`, `test-atac-sidecar-only-smoke`, `test-libchromap-core-smoke`). Lane-1 2M through today's STAR with Chromap v1.1.0 swapped in: `atac_fragments.bin`, `.chroms.tsv`, peaks, summits, peak MEX and metrics byte-identical to the reference. The FASTQ reader must keep record content and order, because barcode learning stops after the first 20M whitelist observations |
| G-S1 | `make core-portable` of v1.9.5.a and `make core` of v1.10.0-rc, in the same container. The 24 non-multiome rows (of 26) in `tests/production_module_regression_manifest.tsv`, Tier A (`scripts/docker/run_smokes_tier_a.sh`, 13 tests), CI partial builds, release smokes: outputs byte-identical except logs, BAM `@PG`/`@CO` and the first line of `genomeParameters.txt`. New STAR-own tests pass (`tests/multi_feature/test_hash_pair_demux_pf_multi.sh`, `hash_pair_harness.c`, `tests/test_ambient_fdr_feature_type.sh`). `test_parameters_default_generation.py` passes without the 58 names |
| G-S2 | `tests/host_api/`: a host with no callbacks reproduces `STAR` on the synthetic scRNA fixture; a host with a dummy external domain taking and returning permits from two threads leaves outputs identical and the exit invariant clean; unknown names are rejected without a host and recorded with one |
| G-S3 | `tests/run_scrna_gex_100k_regression.sh`, one 10M-read scRNA run and the Flex 100k replay: median of three, wall clock within 3 %, peak RSS within 2 % of 1.9.5.a |
| G-M1 | The four fixtures (Section 6.2) with the new binary: strict identity on the deterministic outputs, canonical identity on the order-only list |
| G-M2 | Lane 1 at 20M reads per arm, 32 threads, sidecar mode: three alternating runs of each binary on the idle host (the lane runner already refuses to start if `STAR` is running). Median wall clock within 3 %, peak RSS within 2 %, `atacAcquire > 0`, final invariant clean. The 2M runs (about 50 s) are too short to time |
| G-M3 | Two clean container builds give the same binary SHA-256 (desired for 0.9.0; required for 1.0.0) |

### 6.4 Release-process and recipe changes

STAR Suite:

- `docs/RELEASE_NOTES_v1.10.0.md` (required by `release.yml`): new features
  (hash-pair demux, per-library ambient FDR, host API); a "Removed" list of the
  58 parameters with a pointer to Multiomics Suite; `make core` no longer links
  Chromap.
- `Makefile`: `DEV_RELEASE_CHECK_SCRIPTS` drops the Chromap smoke; help text;
  `build/core.mk`, `build/tools.mk`, `build/common.mk`.
- `.github/workflows/ci-partial-builds.yml`: add a `host-api` target (build
  `libstar_suite`, run `tests/host_api/`). `release.yml` otherwise unchanged;
  its artifacts are already Chromap-free. No library artifact is published;
  Multiomics builds from source.
- `share/star-suite/SNAPSHOTS.json`: re-pin the STAR-suite-recipes snapshot
  (now `1b12325`, 11 workflows; six are multiome: `multiome`,
  `multiome_mudata_builder`, `catatac_trimodal_e2e_smoke`,
  `dogma_hiv_four_arm_e2e_smoke`, `trimodal_qc_report` and
  `four_factor_qc_report`) to a revision where those point at Multiomics or
  are gone. `validate_official_snapshots.py` enforces the pin.
- `docs/compile_instructions.md`, `README.md` (L108–110, L214, L247–252),
  `docs/Star-binary-distribution.md`: remove the Chromap prerequisite.
- Check that `dev-release-v1.9.6` is not an ancestor of the release branch.

Multiomics Suite:

- `recipes/star_runtime.sh` → `MULTIOMICS_BIN` and `scripts/run_multiomics.py`.
- Recipes that use `${STAR_SUITE_DIR}/core/legacy/source/STAR` or
  `…/star_multiome_atac_peak_mex` → the built binary and its subcommand.
- The HIV and CAT-ATAC smoke tests and the PBMC smoke move into `tests/`.
- STAR helpers still used by recipes (`package_star_genefull_mex.py`,
  `prepare_velocyto_mex.py`, `run_scrna_downstream_gene_full_velocyto.sh`,
  `catatac_crispri_guide_capture.csv`) come from the pinned STAR source in the
  build cache, not from a `/data` checkout.
- `run_dogmaplex_lane.py` reads capabilities from manifest v3;
  `tests/test_star_runtime.py` and `tests/test_permit_component_contract.py`
  are rewritten for v3.
- Merge `feat/atac-sidecar-without-bam` (`5791d78`) first.

---

## 7. Extensibility: substituting components

Each component sits behind a stated boundary. The table says what that
boundary is today, not what it could become.

### 7.1 Contracts

| Slot | Implementation | Boundary | Inputs | Outputs | Threads and permits | Parameters | Manifest provenance |
|---|---|---|---|---|---|---|---|
| RNA and feature engine | STAR Suite | STAR host API (Section 3.2, new in 1.10) | STAR command line: FASTQ/CBQ, genome index, whitelist, pf-multi library table | `Solo.out/` MEX (Gene, GeneFull), `cr_assign/` and `outs/feature_analysis/` MEX and calls, optional BAM, logs | Owns the pool; MAP and FEATURE domains; lends the External domain | STAR's own, passed through unchanged | `star_suite` repository, tag, commit, tree, `host_api_version`; STAR version and source revision in `Log.out` |
| ATAC mapper | Chromap Suite (libchromap) | `runChromapAtac(const ChromapAtacConfig&) → ChromapAtacResult` (moved `star_chromap_contract.h`) | Paired reads and barcode read (FASTQ or CBQ), barcode whitelist, ATAC→GEX table, reference and index, read-format string, MAPQ, insert size, Tn5 mode | AEV1 sidecar: 32-byte header (`AEV1`, version 1, record size 24, barcode length, chromosome count, flags 0, record count) and 24-byte records (chrom id, start, end, count, 2-bit barcode key), `<path>.chroms.tsv`, summary CSV; optionally BAM/fragments | Guest in the External domain via acquire/release function pointers; at most one permit per worker; leases only during mapping work, released at batch, task, task-group and parallel-region boundaries (`docs/permit_controller_contract.md`); domain marked complete at the end | 43 `chromapAtac*` | `chromap_suite` repository, tag, commit, tree; `integration.atac_contract_version` |
| Peak caller | RapidMACS | Two calls in the peak step: `RunMacs3FragPeakPipelineFromSortedIterator(FragmentIterator&, …)` (frag) and `RunMacs3BedCallPeak(…, profile)` (macs-bed) | Coordinate-ordered fragment stream from the sidecar (the entry point's name says "sorted"; exact key not verified); p or q threshold, minimum length, maximum gap, profile | narrowPeak and summits in MACS3 formats. The step, not the caller, writes the peak MEX and metrics | Runs after the join on its own threads (`multiomeAtacPeakThreads`, 0 = `runThreadN`), outside the pool | 11 `multiomeAtac*` plus the `chromapAtacMacs3Frag*` thresholds | `rapidmacs` repository, tag, commit, tree; profile recorded in `Log.out` |
| FASTQ intake | Per engine: STAR `star::input::InputModule` (FASTX, CBQ, BINSEQ probe) and BGZF range readers; Chromap's own FASTQ and CBQ readers, plus a `PairedEndReadProvider` hook on `MappingParameters` with no implementation in Chromap Suite | No shared boundary | Files | Synchronized records | STAR's BGZF decoders take permits; Chromap's readers do not | `readFilesBgzfMode`, `crAssignBgzfMode`, `chromapAtacInputFormat` | Implicit in the engine commit |
| Statistics engine | RapidGLM, in the analysis layer (`feat/analysis-layer`, unmerged) | `msa::glm` seam (`glm_seam.hpp`): sparse responses (features × cells), dense design, offsets; contract `docs/contracts/RAPIDGLM_CONTRACT_20260927.md`, sign-off pending | Count matrices and covariates | Test statistics | Analysis threads, outside the pool | Analysis parameters | `analysis_components.rapidglm` path, revision, tree (to become repository, tag, commit, tree) |

### 7.2 What a substitute must pass, and how it is recorded

The bar depends on the slot. A component that should not change results is
held to byte identity; a component that computes something is held to
concordance.

| Slot | Conformance tests | Output bar |
|---|---|---|
| RNA engine | STAR's own suite; G-M1 | Byte identity for a STAR version bump without declared output changes |
| ATAC mapper | Contract validation tests; an AEV1 validator (header fields, size = 32 + 24·N, `.chroms.tsv` count, flags 0, order); permit tests (with telemetry on, `atacAcquire > 0`; no lease held at return; exit invariant clean) | Concordance with Chromap on the four fixtures: fragment tuples (`scripts/compare_fragment_tuples.sh`), per-barcode fragment counts, FRiP, and peak overlap after the same peak caller. Thresholds are not yet defined |
| Peak caller | narrowPeak and summits format; determinism across thread counts | Byte identity with MACS3 3.0.3 on RapidMACS's parity fixtures if the substitute claims MACS3 equivalence; otherwise peak Jaccard, summit distance, FRiP and peak-MEX correlation |
| FASTQ intake | Malformed and truncated input rejected; mate synchronization | Byte identity of the whole run on the four fixtures against the default reader. Record order must be preserved: the ATAC barcode budget counts the first 20M whitelist observations, so reordering changes learned frequencies |
| Statistics engine | Analysis-layer comparator scripts | Concordance with reference implementations, seeds recorded (the analysis layer's standard) |

Recording: each slot has a manifest entry with `implementation`,
`repository`, `tag`, `commit`, `tree`, contract version and a `conformance`
block (suite, result, date, evidence path). `multiomics --components` prints
what was compiled in, and the runtime record copies it, so every run says which
implementation ran.

### 7.3 What is swappable today

| Slot | Status | Why |
|---|---|---|
| ATAC mapper | **Swappable by design, untested** | One function and one output format separate it from the rest; the peak step, evidence reader and MEX need only the sidecar. No second implementation exists. The config uses Chromap vocabulary (read-format strings such as `bc:8:23:-`, Tn5 modes) that a substitute would have to interpret or reject |
| Peak caller | **Narrow seam, not an interface** | Two RapidMACS calls in one file. Wrapping them in a `PeakCaller` interface is about a day. RapidMACS is the only implementation. Chromap's optional in-mapper peaks and the analysis layer's cluster-aware peaks call RapidMACS separately and are not covered |
| Statistics engine | **Seam on an unmerged branch** | One implementation; contract sign-off pending |
| FASTQ intake | **Aspirational across engines** | Each engine has its own reader boundary; nothing is shared |
| RNA and feature engine | **Not swappable in practice** | The binary is built around STAR's run lifecycle, pool and output layout. A substitute would have to implement the whole host API |

### 7.4 Worked examples

**A different ATAC mapper behind the contract.** Write an adapter,
`native/src/atac_mapper_<x>.cpp`, that implements the contract function for
mapper X: translate `ChromapAtacConfig`, call X's library in batches, call the
acquire and release pointers around each batch, and write an AEV1 sidecar and
`.chroms.tsv`. Select it at build time (`-DMULTIOMICS_ATAC_MAPPER=x`). Add an
`atac_mapper` entry to the manifest with X's repository, tag, commit and tree.
Run the AEV1 validator, the permit tests and the concordance checks against
Chromap on the four fixtures; record results in the `conformance` block. The
peak step, evidence and MEX code do not change. If X exists only as a
command-line tool, it cannot take permits in process; it would run beside the
binary and hand over the sidecar as a file, losing permit sharing for ATAC.
Effort: 1–3 days for a library with a batch API, plus concordance runs.

**A different peak caller behind the peak/matrix step.** First turn the two
RapidMACS calls into an interface:
`callNarrowPeaks(FragmentIterator&, const PeakParams&, narrowPeakPath, summitsPath)`,
with RapidMACS as the first adapter (about a day; G-M1 must still pass byte
for byte). A second caller (another C++ implementation, or stock MACS3 run on
a BED written from the sidecar) is a second adapter chosen by
`multiomeAtacPeakCallMode` or a new `multiomeAtacPeakCaller` parameter (a new
feature, so a minor release). The manifest gains a `peak_caller` entry. The
substitute passes the format checks and either MACS3 byte identity or the
concordance checks. The peak MEX and metrics come from the same step for
every caller, so they stay comparable.

**A different FASTQ intake behind one reader interface** (the planned shared
libfastq, or a separately licensed faster intake). Today this needs two
adapters, because the engines read separately: one into STAR's input path and
one into Chromap through `PairedEndReadProvider`, which the contract would have
to expose as a new config field. The plan is one Multiomics-level interface
(`ReadSource`: synchronized batches of paired and barcode reads, lane
selection, a `preserves_source_order` flag) with those two adapters. The open
readers stay the default and the open binary stays complete without any
optional intake. An optional intake is enabled only at build time when present;
the manifest records it as its own component with its licence and version, and
the runtime record says which intake ran. The bar is byte identity of the whole
run against the default intake on the four fixtures, with source order
preserved. Status: aspirational. STAR's mapping path already reads FASTX and
CBQ through `InputModule` (`ReadAlignChunk_processChunks.cpp` L546, L972,
L1062) beside its classic stream and BGZF-pipe paths; whether an outside module
can be plugged in without STAR changes was not checked. The ATAC contract has
no reader field.

---

## 8. Docs and papers

Sections 8.1 and 8.2, which planned edits to two manuscripts, are not part of this copy.

### 8.3 Repository docs

- **STAR Suite:** `README.md` build section; `docs/compile_instructions.md`;
  `docs/Star-binary-distribution.md`; move `docs/LIBCHROMAP_CONTRACT.md` and
  the ATAC runbooks (Section 2.1); `AGENTS.md`/`CLAUDE.md` mentions of the
  libchromap integration; a new `docs/HOST_API.md`.
- **Multiomics Suite:** `AGENTS.md` says "Do not move … libchromap … code
  here" and "record, pin, and validate … instead of absorbing STAR-suite or
  Chromap-suite engine code". Engine code still stays out; integration code now
  lives here. Rewrite those lines. Also `README.md`,
  `docs/permit_controller_contract.md` ("STAR Suite owns admission and policy"
  → STAR owns admission; Multiomics owns the ATAC controller),
  `docs/architecture/LIBCHROMAP_CONTRACT.md` (older copy; replace with the
  moved doc), `docs/MIGRATION_MANIFEST.md` (record this move), and a `LICENSE`.
- **Chromap Suite:** comments that say "STAR-managed" hooks
  (`mapping_parameters.h` L229–230, `chromap.h` L1320–1322) can say "host" in
  1.1.0; no behaviour change.
- **STAR-suite-recipes and MCP:** multiome workflows point at the Multiomics
  binary.

---

## 9. Risks, open questions and effort

### 9.1 Risks

| # | Risk | Likelihood | Impact | Mitigation |
|---|---|---|---|---|
| 1 | Order-varying outputs hide a real difference, or fail a correct build | Medium | False gate result | Canonical comparison per file; reference run twice (G0) |
| 2 | 1.9.5 → 1.9.5.a base change alters multiome runs that use conventional dedup | Known | Those outputs change | Gate fixtures use `1MM_CR`; state the change in 0.9.0 notes; add one default-dedup multiome smoke to show it |
| 3 | HTSlib 1.23 headers with 1.13 runtime | Low–medium | Silent ABI misuse | Unchanged from today for 0.9.0; unify in 1.0.0 with a record-level BAM gate |
| 4 | Two RapidMACS copies once the analysis layer links in | High at that point | Duplicate symbols or two versions | One RapidMACS target from the Chromap submodule (Section 5.7) |
| 5 | Manifest v3 breaks the analysis-layer CMake | Certain on that branch | Build failure | `sources.lock.json`; agree with that agent before merging v3 |
| 6 | Existing race: an ATAC acquire before the pool is enabled is a no-op, and its later release adds a permit | Low (Chromap loads its index first; inferred from code, not observed) | Fatal exit-invariant failure | Keep for 0.9.0; later, the shim waits for `permitsEnabled()` |
| 7 | Chromap `src/` headers used as an API | Medium at pin bumps | Compile breaks | Loud failure; public header set in a later Chromap minor |
| 8 | Toolchain drift changes floating-point results | Medium without a container | Byte identity lost | Container with g++ 12.3.0; compiler in the receipt |
| 9 | STAR 1.10 host API needs a change after release | Medium | Extra STAR release | rc tags; final tag after G-M1 |
| 10 | Chromap FASTQ reader changes records or order | Unknown | ATAC outputs change | G-C |
| 11 | Something coupled was missed | Low | Build or behaviour break | S3 must build with no Chromap path anywhere |
| 12 | Log parsers expect `atac` in STAR log lines | Low | Script breakage | Host label keeps `atac` in the multiome binary |
| 13 | Moved MIT code without its notice; Multiomics has no licence | Certain until fixed | Compliance | Add `LICENSE`; keep STAR-suite notices on moved files |
| 14 | Papers describe the old architecture | Certain | Reviewer confusion | Section 8 edits |

### 9.2 Open questions for the author

1. **Name of the executable.** `multiomics`? Subcommands
   (`multiomics atac-peak-mex`, later `multiomics analyze`)?
2. **Command line.** Keep today's flag names in 0.9.0 (recommended) and
   rename later with aliases?
3. **Third permit domain.** Rename `ATAC` to `EXTERNAL` in STAR with a host
   label (recommended), or keep the `ATAC` name in STAR?
4. **Parameters.** STAR parser pass-through (S3, recommended) or argv split in
   Multiomics (smaller STAR change, loses ATAC options from STAR's recorded
   command line and from `--parametersFiles`)?
5. **Byte-identity reference.** Today's `6e83853` composition (1.9.5 base),
   with the conventional-dedup exception documented (recommended), or first
   rebuild a reference on 1.9.5.a?
6. **RapidMACS pin in Chromap 1.1.0.** `v1.0.1` (`c22ff43`) or `34df448`
   (docs-only difference)? Tag commit gives a cleaner citation.
7. **HTSlib for 1.0.0.** Static vendored 1.23 everywhere (true "one
   executable", BAM bytes change once) or system HTSlib everywhere?
8. **STAR `make core` default.** Bundled HTSlib (matches release artifacts)
   with `HTSLIB=external` optional. Agreed?
9. **CAT-ATAC guide layout** (`catatac_guide`, ATAC barcode namespace) stays
   in STAR as a feature-arm feature. Agreed?
10. **libscrna multiome tools** move to Multiomics and `CbqChromapAdapter` is
    deleted. Agreed?
11. **AEV1 format owner.** Spec in Chromap (the producer) with the validator in
    Multiomics (recommended)?
12. **Licence** for Multiomics Suite (MIT, to match the moved code?).
13. **Paper runs.** Re-run the case studies with Multiomics 1.0.0, or keep the
    `52c1ec8` composition's numbers and cite the gate equivalence?
14. **Analysis layer.** Who adapts its CMake to manifest v3 and to a single
    RapidMACS, and when?
15. **Fallback.** If the host surface is not acceptable, is Option B
    (separate processes) acceptable given the loss of shared permits and the
    single-binary wording? A half-day A/B on lane 1 would measure the cost.
16. **Chromap public headers** now (1.1.0) or later?

### 9.3 Effort

| Step | Focused days | Compute |
|---|---|---|
| 0 Reference and comparator | 0.5–1 | 2 h |
| C1–C2 Chromap 1.1.0 (FASTQ reader excluded) | 1 | 1 h |
| S1 STAR branch and STAR-own merges | 0.5 | — |
| S2 Host surface and host-API tests | 2–3 | — |
| S3 Removal | 1–1.5 | — |
| S4 STAR gates and rc | 1 | 6 h |
| M1 Multiomics native code | 3–4 | — |
| M2 Build, manifest v3, container | 2–3 | 1 h |
| M3 Tests, recipes, MCP | 1–1.5 | — |
| M4 Multiomics gates | 1 | 8 h |
| S5 STAR final release | 0.5 | — |
| M5 Pin final tags, docs, 0.9.0 | 0.5–1 | 1 h |
| **Total** | **14–19** | **about 19 h** |

Rough, at the pace of recent releases; three to four calendar weeks with
gates run one at a time. Paper edits are extra (about half a day).

---

## Appendix: what was not verified

- That the 1.9.5.a changes leave the four gate fixtures unchanged (release notes
  say the `1MM_CR` path is unchanged; not run).
- Reproducible checksums with `SOURCE_DATE_EPOCH`, `BUILD_PLACE` and
  `-ffile-prefix-map`.
- The benefit of the shared pool over fixed per-process budgets.
- The sort key the peak step expects in the AEV1 sidecar.
- Which build the STAR paper's benchmark binaries were.
- The content and effect of the Chromap 1.1.0 FASTQ reader.
- The analysis layer's behaviour under manifest v3 (read only).
- Whether the Genome Biology upload's manuscript text matches `paper.tex` line
  for line.
