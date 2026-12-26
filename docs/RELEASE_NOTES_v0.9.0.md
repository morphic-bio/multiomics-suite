# Multiomics Suite 0.9.0

Released locally on 29 September 2026 (tag `v0.9.0`). Every gate passed; see [Validation](#validation).

Multiomics Suite 0.9.0 is the first version that builds and owns the multiome
executable. `multiomics` is one program built from pinned releases of STAR
Suite, Chromap Suite and RapidMACS. Before this release, the joint RNA and
ATAC run was part of a locally built STAR Suite binary.

## What is new

- **One executable, `multiomics`,** built by `scripts/build_multiomics.py` from:
  - STAR Suite v1.10.0 (`libstar_suite.a`, host API version 1);
  - Chromap Suite v1.1.0 (`libchromap.a`, commit `a47f077`);
  - RapidMACS `34df448`, from Chromap Suite's submodule and compiled once.

  HTSlib 1.23 is linked statically into all three components.
- **Integration code moved from STAR Suite `6e83853`:**
  - the ATAC contract;
  - the orchestration, now a host on STAR's generic host API, with its
    telemetry sampler and both permit controllers;
  - the 58 ATAC parameters;
  - the peak and matrix step;
  - the ATAC evidence reader;
  - the CBQ-to-Chromap adapter;
  - the five experimental multiome cell-calling tools.

  `native/source_provenance.json` records each moved file's original path and
  SHA-256.
- **Subcommands replace separate tools.** `multiomics atac-peak-mex`,
  `atac-contract-runner`, `cbq-chromap-adapter` and five `scrna-*` subcommands
  replace `star_multiome_atac_peak_mex`, `star_libchromap_contract_runner`, the
  CBQ harness and the libscrna multiome tools.
- **Build identity:**
  - Manifest v3 pins components by commit and tree, with tags as labels.
  - The executable embeds an input digest: a SHA-256 over the component
    identities, sources lock, native/build source commit, compilers, container,
    flags and HTSlib tarball.
  - `build/receipt.json` records the executable and archive checksums.
  - `scripts/run_multiomics.py` refuses to run an executable whose digest or
    checksum does not match.
  - Builds use a fixed `SOURCE_DATE_EPOCH`, reject `__DATE__`/`__TIME__`, map
    build paths, and use no `-march=native`.
- **Test-only component tools.** `scripts/setup_aux_tools.py` builds STAR
  Suite's `cbq_ordered_encoder` and `scrna_simpleed` and the Chromap CLI from
  the same pinned commits, for the CBQ smokes and the experimental cell-calling
  helpers.
- **MIT licence** ([`LICENSE`](../LICENSE)). Moved STAR Suite files keep
  its MIT notice.

See [architecture and contracts](ARCHITECTURE.md) for the host API, the ATAC
contract, the AEV1 sidecar, the input digest and each component's
swappability status.

## Compatibility

- **Command line.** The command line is STAR Suite's, and the 58 ATAC options
  keep their names, types, defaults and validation. Recipes changed only the
  executable. Permit log lines still name the third domain `atac`.
- **58 here, 57 in STAR Suite's notes.** STAR Suite's v1.10.0 notes count
  the options removed from its 1.10 line: 42 `chromapAtac*`, 11
  `multiomeAtac*` and 4 ATAC permit options, 57 in total. Multiomics Suite
  copied the integration from STAR Suite `6e83853`, the line the DOGMA-plex
  reference uses, as STAR Suite's hand-over document directs. That line also
  has `--chromapAtacBarcodeSampleLimit` (bounded ATAC barcode learning,
  `52c1ec8`), which the 1.10 line never received, so Multiomics carries 58.
  The same line adds the `sidecar` value of the existing
  `--chromapAtacOutputFormat` option.
- **Standalone STAR.** STAR Suite 1.10's `STAR` no longer accepts the ATAC
  options and no longer links Chromap Suite. Multiome runs need `multiomics`.
- **Recipes.** Main recipes, the DOGMA-plex lane runner and the MCP workflow
  `morphic_multiome` use `multiomics` through `scripts/run_multiomics.py`.
  STAR-owned helper files (for example the CAT-ATAC guide feature list) come
  from the pinned STAR source.

## Output differences from the previous composition

The reference is the earlier composed build: STAR Suite `6e83853` (1.9.5 base),
Chromap Suite `09b3164`, RapidMACS `34df448`, binary `c392508f…`. The gate
fixtures were compared file by file against its outputs.

- **Compressed BAM bytes.** The static HTSlib 1.23 compresses BAMs differently
  from the reference's system HTSlib 1.13.
  - In the CAT-ATAC fixture, the ATAC BAM is 2,647,891 bytes against 2,648,549.
    Its entire decompressed content is byte-identical: header and all 145,114
    records.
  - `trimodal_verify.json` records the compressed size in `atac_bam_size`, so
    that field differs too.
  - The author accepted this on 29 September 2026. The gate compares the BAM
    by its whole decompressed byte stream and treats `atac_bam_size` as a
    representation field bound to that BAM.
- **Row order of two ADT tables.** In the DOGMA-plex lane-1 fixture,
  `adt/feature_per_cell.csv` and `adt/filtered/feature_per_cell.csv` have the
  same rows with the same multiplicities as the reference, in a different
  order. The author accepted this on 29 September 2026. The gate compares
  these files as the same lines in any order.
- **STAR Suite changes since 1.9.5.** Two STAR changes can alter multiome
  output. Neither affects the gate fixtures, which all use `1MM_CR` with
  `MultiGeneUMI_CR` and showed no count difference.
  - 1.9.5.a restored conventional Solo deduplication (the `1MM_All` default
    and three other modes).
  - 1.10.0 fixes the per-read CB/UMI storage for Velocyto with inline barcode
    correction and no BAM.
- **Unchanged reference behaviours.** These still occur and every gate allows
  them, as recorded at the frozen reference:
  - the example read in `feature_sequences.txt`;
  - the EmptyDrops `cell_index` order;
  - the cache-hit columns of `chromap_summary.csv`;
  - `NA_peak_N` names from the inline peak step.

  Fixing them is deferred so that each fix is a documented output change.

Both accepted differences are recorded in
`tests/reference/accepted_differences.tsv` and marked `accepted:<id>` in the
comparison lists.

## Validation

All gates ran against STAR Suite v1.10.0 (`67211a2`, tree `f84edd0`), Chromap
Suite v1.1.0 (`a47f077`) and RapidMACS `34df448`. Both tags were verified in
their published repositories, and no local source overrides were used. STAR
Suite v1.10.0 is its rc2 source plus one documentation-only commit.

**Binaries.**

| Role | Input digest | SHA-256 | Build |
|---|---|---|---|
| Release artifact | `9ae2edba46cdf5a8bd222239aaccc2f678ce9f56a42d8aa8176f3a891d903766` | `62f4c6d2ec6bcb97df32087c043f3776dcb374d5b7e6ef016ef82a3d8b7d6b40` | Clean `--release` container build, builder image `sha256:cba37b74…` |
| Gated host build | `0d00a2d759c32c1e9e559fdfe803efab8fd425faf33355ee0402e1508a45747d` | `baf1fef5a86f9d4634da36ab29d21aa02fded90b08f313f665edb6f04ec39c81` | Strict development build on the reference host |

The two builds differ for two reasons:

- the container identity is a build input, so the input digest embedded in each
  binary differs;
- HTSlib records its configure-time compiler and flags, which name the build
  directories.

The STAR Suite, Chromap Suite and RapidMACS archives are byte-identical between
the two builds. Both binaries passed G-M1 and G-M2 separately. The host
build's timings were not carried over to the release artifact.

**Gates for the release artifact.**

| Gate | Result |
|---|---|
| G-M1 | Passed, 5 of 5 fixtures: DOGMA-plex lane 1 (2M reads), DOGMA-plex five-arm, PBMC 3k, HIV DOGMA four-arm and CAT-ATAC (100k reads each). Every exit code matches the reference, and no file differs outside the policy. The CAT-ATAC BAM is equal by decompressed content under the accepted recompression entry |
| G-M2 | Passed. Lane 1 at 20M reads per arm, 32 threads, sidecar output, three alternating pairs. Median wall time 217.84 s (reference) against 218.68 s, +0.39% (limit 3%). Median peak RSS 51,032,036 against 51,040,960 KiB, +0.02% (limit 2%). All six runs had clean host verdicts, 80,000 ATAC permit acquisitions and a clean permit invariant at exit |
| G-M3 | Passed. Two clean container builds (no cache, fresh clones, published sources) gave the same SHA-256, `62f4c6d2…` |

**Gates for the gated host build.**
- G-M1 passed 5 of 5, with the same per-fixture results.
- G-M2 passed: median wall time 217.93 against 217.88 s (-0.02%), and
  median peak RSS +0.02%.
- Its host CLI checks also pass: all 58 options are kept, file and command-line
  precedence is honoured, and duplicate, unknown and invalid options are
  rejected.

Build receipts, gate records, per-binary roles and evidence hashes are in
[`releases/v0.9.0/`](../releases/v0.9.0/): `build.json` (release artifact),
`build-host.json`, `gates.json`, `binaries.json`, and the per-gate reports.
Records of the earlier v1.10.0-rc2 candidate are in `releases/v0.9.0/rc2-candidate/`.

## Known limitations

- **CBQ.** CBQ input is supported through libchromap's native reader and the
  moved adapter, and the two synthetic CBQ smokes pass. CBQ biological testing
  is deferred.
- **Swappability.** No substitute component has been built. The ATAC mapper is
  swappable by design but untested, and a standalone AEV1 validator is not
  written. The peak caller is a narrow seam, not an interface. The FASTQ
  intake has no shared boundary. The RNA engine is not swappable in practice.
- **Analysis layer.** It is not linked into 0.9.0. Its interface is
  `build/sources.lock.json` and the single `Multiomics::RapidMACS` target.
- **Build-directory dependence.** HTSlib records its configure-time
  compiler and flags, which name the build directories, so a build in another
  directory gives a different SHA-256 with identical component archives. The
  pinned container build uses fixed paths and is reproducible (G-M3).
- **Paper case studies.** They were not re-run on 0.9.0; they are to be re-run
  on 1.0.0.
- **Three MCP/launchpad tests fail.** They read live sibling checkouts outside
  this repository, and they fail the same way at this branch's starting commit.
  The rest of the Python test suite passes (146 tests).
  - `test_launchpad_route_contracts_are_present` and
    `test_star_and_chromap_imports_render_without_component_servers` are known
    and pre-existing.
  - `test_aggregated_registry_contains_native_recipes_and_component_imports`
    began failing when STAR Suite v1.10.0 was merged into the local STAR Suite
    checkout. That release removes the `morphic_multiome` MCP workflow from
    STAR Suite (it moved here), and the test still expects to import it from
    STAR Suite.
