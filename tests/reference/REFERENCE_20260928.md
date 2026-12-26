# G0 reference: today's composed binary, frozen 28 September 2026

Step 0 of `docs/design/SINGLE_BINARY_OWNERSHIP_20260928.md` (Sections 6.1–6.3).
Every later Multiomics gate compares a run of the new `multiomics` binary
against these runs, with `scripts/compare_composition_outputs.py` and the lists
in this directory. The machine-readable record, with commands, input checksums
and the sha256 of every file of every run1, is `REFERENCE_20260928.json`.

## Reference binary

| Item | Value |
|---|---|
| Binary | `/data/STAR-suite-atac-nobam-20260928/core/legacy/source/STAR` |
| sha256 | `c392508ff35eb6b0b30a31c13bfb15f33bc00525e8de76f4e7bf3dfa4c421a4c` (verified; equals `multiomics_build.json`) |
| `--version` / `--source-revision` | `1.9.5` / `6e8385375942d59b25b90b3aa9db0a87b9fefc7a` |
| STAR Suite | `6e83853` (tree `a442741`), `/data/STAR-suite-atac-nobam-20260928` |
| Chromap Suite | `09b3164` (tree `7d2a5cb`), `/data/Chromap-suite-atac-nobam-20260928` |
| RapidMACS | `34df448` (tree `2df0c24`), its `third_party/rapidmacs` |
| Peak-MEX helper | `core/features/libchromap_contract/star_multiome_atac_peak_mex`, sha256 `59cad7ec…f320` |
| Build record | `multiomics_build.json` in the STAR tree (untracked there) |

The runner was this repository at `03234cb` (branch `feat/single-binary`:
`design/single-binary-ownership` `ce88a46` with `feat/atac-sidecar-without-bam`
`5791d78` merged), with `MULTIOMICS_STAR_SUITE_DIR` and `MULTIOMICS_STAR_BIN`
set to the reference tree and binary. `scripts/run_star_composed.py
--runtime-check` and `--helper-check` passed. Every run that goes through
`run_star_composed.py` recorded `recipe_revision=03234cb`, not dirty.

## How the runs were made

Outputs are outside git, in
`/data/single_binary_reference_20260928/<fixture>/run{1,2}/`, with the
driver (`run_reference.sh`), its per-run command record (`runN.driver.json`)
and log (`runN.driver.log`), and the G0 comparison report
(`comparison_run1_vs_run2.json`). Each fixture run held the shared host lock
(`flock /data/e2e_bench_20260926/timed.lock`) and ran at normal
priority. Runs were serial, run1 then run2 for each fixture, 16:26–17:02 UTC.
Other agents were active on the host; these runs are not timings.

| Fixture | Command (from the repository root) | Threads |
|---|---|---|
| `dogmaplex_lane1_2m_sidecar` | `python3 scripts/run_dogmaplex_lane.py --lane 1 --fastq-root /data/dogmaplex_gse309834/production_20260926/acquisition/fastq --output-root <fixture> --run-id runN --threads 16 --max-reads 2000000 --atac-output sidecar` (+ `--skip-active-check` in run1) | 16 |
| `dogmaplex_five_arm_100k` | `bash recipes/run_dogmaplex_five_arm_downsample_smoke.sh --lane 1 --fastq-root <same> --output-root <fixture> --run-id runN` | 8 |
| `pbmc3k_100k` | `env OUT=<fixture>/runN STAR_BIN=<reference STAR> PEAK_MEX=<reference peak-MEX helper> bash /data/STAR-suite-atac-nobam-20260928/tests/run_star_chromap_macs3_lowmem_smoke_100k.sh` | 8 |
| `hiv_dogma_four_arm_100k` | `bash recipes/run_hiv_dogma_four_arm_downsample_smoke.sh --star-suite-dir /data/STAR-suite-atac-nobam-20260928 --output-root <fixture> --run-id runN` | 8 |
| `catatac_trimodal_100k` | `bash recipes/run_catatac_trimodal_downsample_smoke.sh --star-suite-dir /data/STAR-suite-atac-nobam-20260928 --output-root <fixture> --run-id runN` | 8 |

`--skip-active-check`: at the start of lane-1 run1, `pgrep -x STAR` found a
STAR process (not identified: another agent's run or a late-exiting child of
the previous fixture run), so the driver passed the flag. No other run needed
an override. The HIV STAR smoke has no override; the driver waits for other
STAR processes to exit before starting it, and none was running.

## Results

"Files" counts every file in run1; "compared" excludes the not-compared list.
Wall time is the whole command (lane runs include about eight minutes of
single-threaded FASTQ materialization by the runner).

| Fixture | Wall run1 / run2 (s) | Exit | Files | Compared | Identical | Order-only | Content-varying | Cache columns | BAMs |
|---|---|---|---|---|---|---|---|---|---|
| `dogmaplex_lane1_2m_sidecar` | 559 / 649 | 0 / 0 | 165 | 149 | 113 | 33 | 2 (+1 listed) | 1 | none (sidecar) |
| `dogmaplex_five_arm_100k` | 126 / 60 | 1 / 1 | 159 | 143 | 143 | 0 | 0 | 0 | `atac_possorted.bam` |
| `pbmc3k_100k` | 102 / 46 | 1 / 1 | 33 | 27 | 26 | 0 | 0 | 1 | `out/Aligned.sortedByCoord.out.bam`, `out/atac_possorted_bam.bam` |
| `hiv_dogma_four_arm_100k` | 114 / 102 | 0 / 0 | 109 | 103 | 103 | 0 | 0 | 0 | `star_run_<TS>/atac_possorted.bam` |
| `catatac_trimodal_100k` | 252 / 105 | 0 / 0 | 99 | 91 | 83 | 7 | 1 | 0 | `star_run/atac_possorted.bam` |

With the committed lists, every fixture passes G0 (run1 vs run2). All BAMs are
equal under `samtools view -h` without `@PG`/`@CO`; they are kept in run1 and
run2 for the BAM comparison. The lane-1 lists also reproduce the accepted
28 Sep validation: `validation/nobam_20260928T134329Z/new_bam` vs
`new_sidecar` differ only in the three files that record the ATAC mode, and
that validation's `new_sidecar` vs this run1 differ only in
`multiomics_runtime.json` (`recipe_revision` `5791d78` vs `03234cb`).

### Content non-determinism in the reference (findings)

These files differ between runs of the same binary in content, not only in
order. They are not in the order-only lists; they are in
`content_varying_<fixture>.txt`, which the comparator applies with the named
field removed and rows in any order. They need the author's acceptance.

1. **`feature_sequences.txt`, `Match Position` field.** For a sequence seen
   more than once, the file reports the match position of one example read,
   and which read depends on thread scheduling. Lane 1: 8 of 5,624 ADT rows and
   2 of 717 HTO rows (CellTag: none). CAT-ATAC guide library (free search
   mode): 57 of 783 rows. Rows with equal counts also change order. The design
   calls these "feature_sequences.txt examples"; they are content, not order.
2. **EmptyDrops `cell_index`** (`cr_assign/CellTag/.../EmptyDrops/emptydrops_results.tsv`,
   lane 1). An index into an internal barcode order; it did not vary in this
   run1 vs run2, but differed in 2 of 6 rows (and nothing else did) between two
   runs of the same binary in the accepted 28 Sep validation. Listed for lane 1
   on that evidence.
3. **`chromap_summary.csv` cache columns** (`cachehit`, `fric`, `estfrip`):
   varied on lane 1 and on PBMC; equal on HIV, CAT-ATAC and five-arm. Covered
   by the design's rule.

Every other compared file of every fixture was byte-identical run to run, after
gunzip and path placeholders, or equal after reordering only.

### Order-only files

Lane 1 (33): the ADT, HTO and CellTag `cr_assign` barcode lists, per-cell
tables, hashtag call lists and assignments (22, `lines`) and 11 MEX matrices
(`mex`, compared as (feature, barcode, value) through each run's own
`features`/`barcodes` file). They are the same 33 files that differed in the
accepted validation. CAT-ATAC (7): the guide library's barcode lists, per-cell
tables and two matrices. PBMC, HIV and five-arm: none.

Two runs give a lower bound. Files that happen to agree in both runs can still
vary (lane-1 EmptyDrops above). At 100k reads and 8 threads the five-arm
fixture showed no variation, although its lane-1 counterparts vary at 2M reads
and 16 threads.

### Not compared

Built in: `Log*.out` (design) and BAM indexes (`*.bai`, `*.csi`; they follow
the BAM's compressed layout, and the BAM itself is compared). Added in
`not_compared.txt`, because they vary run to run and are not results:
`star.log`, `time.log`, `star.stdout.log`, `star.stderr.log`, `logs/*.log`
(stdout captures with timestamps, phase timings, free-memory budgets and
`/usr/bin/time` output), `RUN_RECORD.txt` (date line) and `input_fastqs/*`
(the lane runner's copies of the inputs; their decompressed sha256 is in the
JSON record and matched between runs).

## Using the reference in a later gate

```
python3 scripts/compare_composition_outputs.py \
  /data/single_binary_reference_20260928/<fixture>/run1 <new run dir> \
  --not-compared tests/reference/not_compared.txt \
  --order-only tests/reference/order_only_<fixture>.txt \
  [--content-varying tests/reference/content_varying_<fixture>.txt] \
  --repo-root-a <runner repo of the reference> --repo-root-b <runner repo of the new run> \
  --report <report.json>
```

Pass `--repo-root /nonexistent` with the `-a`/`-b` pairs when the two runs come
from different checkouts (the default placeholder root is this repository).
Files that record the binary or the runner by design will differ for a new
binary and need a decision in the gate: `multiomics_runtime.json` (binary path,
sha256, component identities, runner revision), `run_record.json` and
`rendered_star_command.txt` (argv), and for CAT-ATAC `PREFLIGHT.txt` and
`RUN_STAR_TRIMODAL_SMOKE.sh`. CAT-ATAC also records the guide feature-reference
path inside the STAR tree (`pf_multi_config.csv`, `pf_library_provenance.tsv`,
`assignBarcodes.api_run.txt`); map that tree to its new location with a
`--repo-root-a`/`--repo-root-b` pair.

## Fixture and recipe problems found

1. **PBMC smoke fails its own check.** `run_star_chromap_macs3_lowmem_smoke_100k.sh`
   exits 1 on the reference: the inline Chromap MACS3 FRAG peaks and summits
   are named `NA_peak_N`, the sidecar peak-MEX reference names them `peak_N`.
   With the prefix removed the files are byte-identical (2,047 peaks). The
   31 May run of this smoke named inline peaks `peak_N`. STAR exits 0 and all
   outputs are written, so the fixture is usable for comparison.
2. **Five-arm 100k exits 1.** With the default ambient-FDR CellTag caller the
   lane runner reports "CellTag caller produced no calls" (no ambient pool at
   100k reads) after STAR exits 0. Outputs are complete and identical run to
   run.
3. **HIV output directory carries a timestamp** (`star_run_<YYYYmmdd_HHMMSS>`),
   and the paths inside the outputs carry it too. The comparator canonicalises
   timestamped directory names; a relocated smoke could drop the timestamp.
4. **HIV STAR smoke cannot run beside another STAR.** It refuses when
   `pgrep -x STAR` finds a process and has no override (the lane runner has
   `--skip-active-check`, the CAT-ATAC smoke `CATATAC_TRIMODAL_REQUIRE_NO_STAR=0`).
5. **The PBMC entry point is in the STAR tree and runs STAR directly**, not
   through `run_star_composed.py`, so it records no runtime identity. It
   defaults to `/data/STAR-suite` for `STAR_BIN` and `PEAK_MEX`; both
   must be set.
6. **Design Section 6.2 timing**: the lane-1 2M sidecar run is about 50 s of
   STAR but about 9–11 minutes end to end, because the lane runner materializes
   the first 2M records of eleven FASTQs in single-threaded Python.
7. **Design Section 6.3 count**: the design's 37 lane-1 files that "differed in
   order only" are 33 order-only files, 3 content-varying files (two
   `feature_sequences.txt`, EmptyDrops) and `chromap_summary.csv`.
