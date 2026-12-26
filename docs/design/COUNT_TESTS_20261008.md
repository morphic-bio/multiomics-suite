# Every perturbation test in `multiomics count`

8 October 2026. Branch `feat/count-all-tests-20261008`, from `6a7242c`.
Requirements: runbook section M2 (with its "High MOI" block and gate G-P3).
User documentation: `docs/guide-target-design.md`.

## What is built

1. **RapidGLM.** The pin was `v1.2.0` when this was built, `v1.3.0-dev.1`
   from 10 October, and is the release `v1.3.0`
   (`5a60a09f5af42ae0dacf4df564d7d59ce646c489`, tree
   `795b32bdb50b22fff7168e2bc6c0983029f2eadb`) from 11 October, with the same
   library sources; records name the tag through one function
   (`msa::rapidglm_tag`).
2. **Pooled CRISPR screens: the association test as a `count` stage.**
   - `[design] moi` (`low` or `high`) is required with a guide design. `count`
     stops without it, and refuses it without a design.
   - The stage `analysis_association` is planned once in `plan_analysis`,
     after the regulatory analysis, for one capture and for the pooled stages
     of a screen. It runs `multiomics analyze association`, one process that
     writes the pairs, runs `differential --method sceptre` for each modality
     and family group, and writes one record.
   - Low MOI: non-targeting cells as controls, permutations. High MOI:
     complement controls, conditional resampling, every cell's full guide set.
     Everything else is the test's default. The positive-control family runs
     as its own test with fixed budgets.
   - Mixscape is unchanged at low MOI. At high MOI it is skipped and the
     record gives the reason; `[analysis] perturbation,yes` runs it on the
     cells with a single target label.
   - A stage that tests no pair fails after writing its record as not
     evaluable. A Mixscape stage that compared nothing is marked
     `not_evaluable` with the reason in the record and the summary.
3. **Arrayed screens: not started** (see "What is left").

## Changed on 10 October: requests without a list (RapidGLM 1.3.0)

The sections below describe the stage as built on 8 October. Three things
differ now.

1. **The discovery and negative-control pairs are requested, not listed.** The
   stage used to write every target against every tested feature to
   `pairs/<modality>.tsv` and the test wrote a row for each, although on a
   real high-MOI screen few of them pass pair QC. The stage now gives
   `differential --method sceptre` the targets table (`--targets`). The test
   applies pair QC to every requested pair in one pass over each feature,
   tests the pairs that pass and counts the others by target, kind and reason
   in `<name>.tally.tsv`. **The per-test table holds the tested pairs only.**
   The record's counts (pairs requested, tested and failed, the reasons, the
   targets without a tested pair, the statement when nothing was tested) are
   filled from the tally and the table; `pairs_failed_pair_qc_by_reason` and
   each family's `family_size` are new.
2. **P-values differ from those of 8 October as two seeds differ.** A pair's
   draws are keyed by the seed, the feature's name and the target
   (`stream_keys: identity`), no longer by the pair's place in the list. A
   pair's row no longer depends on the order of the features or targets or on
   what else is tested. As before, it does not depend on the thread count.
3. **Adjusted p-values use the tested family:** Benjamini-Hochberg within
   each family over the pairs that pass pair QC (`adjustment_family: tested`).
   It was over every requested pair, the untested ones counting with p = 1.
   `differential` no longer adjusts this method itself; the library does.

What stays: the positive-control family is a list of each target against its
own gene, run as its own test with fixed budgets, and a supplied pairs file is
a list; a list's table keeps a row for every pair. A positive pair is still
left out of the discovery family. The library's request is a full rectangle of
targets and features and cannot omit one pair, and its family-size option only
enlarges a family, so the adapter makes the request in the library's two
steps: pair QC of the rectangle (`sceptre_pair_qc`), then the test of the
passing pairs without the left-out ones (`sceptre`). `--leave-out` names
them; the stage passes the positive pairs file. A left-out pair that fails
pair QC is taken out of the count for its reason, which the library's record
of that pair gives. Rows equal those of a list of the same pairs
(`test_association.py` checks this for every test).

`differential --method sceptre --stream-keys position --adjustment-family
listed` with a pairs list reproduces the tables of the 8 October build byte
for byte.

## Where each piece is

| Piece | Where |
|---|---|
| `[design] moi`; `[analysis] association`, `association_modalities`, `association_pairs` | `native/run/src/experiment.cpp` (keys; the derived capture file makes the pairs path absolute) |
| The MOI requirement and the test's tables from the design | `plan_guide_design` in `native/run/src/plan.cpp`, called by `make_plan` and `make_screen_plan`; `guide_test_tables` in `native/run/src/guide_design.cpp` |
| The stage, and Mixscape's rule | `plan_analysis` in `native/run/src/plan.cpp` |
| Rendered tables, the record's `perturbation_design`, resume checks, the summary, the notes printed at the end | `native/run/src/count.cpp` (`write_association_tables`, `perturbation_design_json`, `require_same_association`, `association_json`, `perturbation_statements`); `screen.cpp` calls the same functions for the pooled stages |
| The stage's command | `analysis/src/association.cpp` (`multiomics analyze association`, `--help-association`) |
| Additions to the association test | `analysis/src/differential.cpp`: `--guides` (a table of id, target, non_targeting), the guide-call column read from the global observations when the guide modality has none, `--write-object no` |
| Unit tests | `native/run/tests/mrun_tests.cpp` (parsing, tables, planning, refusals, a stand-in screen run); `analysis/tests/python/test_association.py` (pair writing, each test equal to `differential` by hand, the record, the refusals), run by `validation/analysis_in_binary/run_analysis_suites.sh` and ctest |
| Checks of a finished run | `validation/count_tests/check_association.py` |

## Decisions made while building

Each is the conservative choice where the requirement left room. Any of them
can be changed without touching the others.

1. **The pairs are written when the stage runs, not when the run is
   planned.** The tested features (genes with counts, called peaks) exist only
   after the analysis stage. `count` renders the design's part at plan time
   (`rendered/association_guides.tsv`, `rendered/association_targets.tsv`,
   SHA-256 values in the run record and checked on `--resume`); the stage
   writes `analysis/association/pairs/*.tsv` and records their SHA-256 values.
2. **One stage, one process, one test per modality and family group.** The
   stage's record holds each test's command line, so a test can be repeated
   by hand. Each test reads the object itself; nothing is shared in memory
   between tests.
3. **The stage writes no object.** `differential` copies the whole object for
   each test; in the stage that would be one copy per test. The tests run with
   `--write-object no`, and `outs/analysis.h5mu` stays the object of the last
   stage that writes one. The stages after the association test read the same
   object it read, so Mixscape's input is what it was.
4. **The guide table is a file, not columns of the packaged object.** The
   packaged object has `guide_call` in the global observations and no target
   column in the guide modality. Rather than change packaging and pooling,
   the test takes `--guides` and reads the call column from the global
   observations when the guide modality has none.
5. **A tested feature has a nonzero count in at least `--min-nonzero` cells
   (7).** A feature with fewer can never pass the test's own requirement, so
   nothing testable is left out. The runbook's other filters (peaks that pass
   the marker filter, antibodies except isotype controls) are not applied.
6. **Negative-control groups are the design's own.** Non-targeting guides are
   grouped by their `target` entry; a guide with an empty entry is its own
   group. A group label shared with a targeting target is an error.
7. **A positive-control pair is left out of the discovery family,** so each
   hypothesis is in one family. The requirement's wording is "every testable
   target against every tested feature"; this is the one departure from it.
8. **Positive controls are matched by name:** a target's label against the RNA
   feature names. Promoter peaks (the runbook's CRISPRi positive controls in
   ATAC) are not written.
9. **Ineligible guides keep a place in the guide table** under a label no pair
   may name (`ineligible:<id>`), so they stay in every cell's guide set and in
   the complement controls. The record counts them and the cells with them.
10. **A supplied pairs file applies to one modality,** named with
    `association_modalities`. Its positive pairs still run as their own
    fixed-budget test.
11. **Nothing tested stops the run.** With no tested pair in any test the
    stage fails. A single test, family or target without a tested pair does
    not stop the run: the record lists it (`tests_not_evaluable`,
    `evaluable: false` with the reason, `targets_without_a_tested_pair`) and
    `count` prints a note.
12. **At high MOI, `perturbation,yes` still runs Mixscape** (the runbook's
    "unless the design asks for it"); the default skips it.
13. **Checkpoints are not passed to the test.** A failed stage's directory is
    renamed when the stage reruns, so a checkpoint directory inside it would
    not survive; see "What is left".

## Tests (8 October, correctness only)

Evidence is under `/data/count_all_tests_20261008/` (W). The gate build
is `W/bin/gate` (built by `scripts/build_multiomics.py` at `206e8d0`; later
commits change documents and validation scripts only). The base of the
comparisons is `/data/count_captures_20261007/bin/m6_110b`. Runs were
pinned inside CPUs 16 to 31. The 100,000-read fixtures are shallow: read the
numbers below as mechanics, not as results.

| Test | Result | Evidence |
|---|---|---|
| Builder unit tests (ctest, with the new parsing, table, planning and refusal tests and a stand-in screen run) | 3 of 3 | `W/logs/build_gate.build.log` |
| Analysis suites through the gate executable, the new association suite among them | 12 of 12 | `W/logs/suites_in_binary.log` |
| A guide design without `moi` | refused before anything runs (exit 2, the message names both values) | `W/logs/run_nomoi.log` |
| CAT-ATAC fixture with its guide design, `moi,low` | the stage ran; every test's table equals `differential` by hand; the test kept the 1,305 cells with one guide; Mixscape ran as before | `W/checks/low/results.json` |
| The same, `moi,high` (mechanics on the same data) | the stage ran with complement controls and conditional resampling; tables equal by hand; the test kept all 11,728 cells, the 78 with several guides included; Mixscape skipped with the reason | `W/checks/high/results.json` |
| A repeat of the high-MOI run at the same thread count | pairs and tables identical | `same_as` in `W/checks/high/results.json` |
| Two-capture CAT-ATAC screen, `moi,high` | the pooled stage ran on 23,456 cells; tables equal by hand; Mixscape skipped | `W/checks/screen_high/results.json` |
| Runs without a guide design, five fixtures, against the base build | content unchanged; see the note on identity keys below | `W/unchanged/results.json`, `W/unchanged/results_as_the_gate_stood.json` |

**Not met on these fixtures: a tested pair for every eligible target.** Every
one of the 21 targets has requested pairs in every discovery table. At this
depth only some pass the test's own requirement on cells with nonzero counts:

| Run | Pairs requested | Pairs tested | Targets with a tested pair | Tests that tested no pair |
|---|---|---|---|---|
| `moi,low` | 49,072 | 88 | 14 of 21 | RNA positive controls (0 of 21), ATAC (0 of 189) |
| `moi,high` | 49,072 | 93 | 14 of 21 | RNA positive controls (0 of 21), ATAC (0 of 189) |
| screen, `moi,high` | 99,857 | 155 | 18 of 21 | RNA positive controls (0 of 21), ATAC (0 of 7,128) |

No family has a discovery. The records list the targets and tests without a
tested pair, and `count` prints them. The positive-control family therefore
ran with its fixed-budget settings and tested nothing on real data; the
synthetic suite covers a tested and recovered positive control. The equality
with `differential` by hand is strongest for the RNA discovery and negative
tables, which hold the tested pairs.

**Identity keys in the unchanged-behaviour gate.** The gate allows the two
builds' analysis records to differ in the source revision and the input
digest. With the RapidGLM pin moved they also differ in
`dependencies/rapidglm` and `dependencies/rapidglm_contract`, so the gate as
it stood reported FAIL for the three fixtures whose analysis records it
compares, with every content comparison equal and nothing unexplained
(`results_as_the_gate_stood.json`; the fourth fixture stops at packaging in
both builds, so only its processing is compared, and passed; the fifth had not
run). `gates.py unchanged` now takes
`--allow-build-key`, which names further identity keys expected to differ and
leaves every other condition in place. With the two RapidGLM keys named, all
five fixtures pass.

**One run was redone.** The last fixture asks for 16 threads. It first ran
pinned to 8 CPUs beside another 8-thread stream, which is over the 16-thread
budget, and its analysis stage did not finish. It was stopped, its partial
output deleted, and the fixture rerun alone on CPUs 16 to 31
(`W/logs/chain.log`).
The first three runs of the check script failed on a wrong record key in the
script itself; it was fixed and rerun (same log).

## What is left

- **Arrayed screens (not started).** The gate build and its checks used the
  time available, and the stage would have needed a second gate build. What
  it needs:
  - `[design]` keys for the condition column, the vehicle label, the replicate
    column and the dose column. The packaged object of the condition-map
    profiles already has `compound`, `target`, `condition_class`, `dose` and
    `donor` in the observations; today `[analysis] target_column` and
    `control` name the first two for Mixscape.
  - A stage after the regulatory analysis, planned in `plan_analysis`, running
    one process (as `analyze association` does) that loops over the conditions
    and modalities: `differential --method pseudobulk-nb --group-column
    <condition> --treatment <label> --control <vehicle> --replicate-column
    <replicate>`. That test needs at least two replicates in each arm; an arm
    with fewer must be recorded as not evaluable, and a stage with no
    evaluable condition must fail.
  - The calibration of the runbook: vehicle against vehicle, which needs a
    rule for splitting the vehicle replicates.
  - **A dose trend.** The analysis layer has no trend test. It needs one
    defined (for example the pseudobulk negative-binomial regression of a
    compound's units on log dose with the replicate as a factor), an option
    of `differential` for a numeric tested covariate on pseudobulk units, and
    its own validation (runbook M4).
  - The record and the summary, as for the association stage.
- **Scale.** Tiles and checkpoints (`--checkpoint-dir`) are not used, so
  `count --resume` reruns the whole association stage. A checkpoint directory
  outside the stage's directory, kept across reruns and tied to the request,
  is the change; `differential` takes a checkpoint directory with a pairs
  list only. Each test re-reads the object. From 10 October the pairs that
  cannot be tested are neither written nor read (see the section above); the
  pairs that pass pair QC still set the time.
- **Features.** The marker filter for peaks, isotype-control exclusion for
  antibodies and promoter-peak positive controls. A guide design is accepted
  for the CAT-ATAC profile only, so the protein modality is not reachable from
  `count` yet.
- **A pairs file for several modalities** (a `modality` column).
- **Gate G-P3 on high-MOI data.** The high-MOI runs here are the low-MOI
  CAT-ATAC fixture with `moi,high` declared: a test of the mechanics. A
  high-MOI fixture, the comparison with the standalone RapidGLM program, null
  negative controls and recovered positive controls at depth remain.
- **Other gates not rerun here:** analysis parity against a standalone build,
  and the screen gate G-C1/G-C2 (`gates.py rung`); the thread-count and resume
  ladders of the runbook.
- `validation/rapidglm_release/` and `validation/reference_chains/` hold the
  development pin in their scripts and notes; they describe earlier cloud
  runs and were left as they are.
