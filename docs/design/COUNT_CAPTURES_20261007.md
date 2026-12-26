# One `multiomics count` for a screen with many captures

Design note, 7 October 2026. Branch `feat/count-captures-20261007`, from
`ab00b82`. Milestone M6 of the 1.1.0 runbook. Written before the code; the
section "Changes made while building" at the end records what moved.

## 1. Goal and limits

Today `multiomics count` processes one capture: processing, the ATAC
fragments file, packaging and analysis. A screen with many captures needs
`count` once per capture and then `multiomics analyze run --samples` by hand.

After this change the experiment file can list every capture of a screen, and
one `multiomics count` runs them all: each capture through packaging, then one
pooled analysis (`analyze run`, `regulatory`, `perturbation`), with one run
record and one `outs/summary.json`.

Two things must not change:

- **A file with one capture, written as today, behaves exactly as today.** Its
  parse, plan, commands, layout, record and outputs are the same.
- **The separate path stays and gives the same results.** A group that runs
  its own cluster jobs runs each capture alone up to packaging, then one
  pooled command over those run directories.

Out of scope here: the tests the design calls for (M2), the report (M5), and
running captures in parallel inside one `count` process.

## 2. Terms

- **Capture:** one channel of a droplet run with its own libraries (RNA, ATAC
  and any feature libraries) and its own barcode space. A lane of a
  DOGMA-plex screen and a sample of a CAT-ATAC screen are captures.
- **Screen:** the captures of one experiment, analysed together.
- **Screen file:** an experiment file that lists captures.
- **Capture run directory:** a `count` run directory of one capture, in
  today's layout.

## 3. The experiment file

### 3.1 Format

A screen file is today's sectioned CSV with two additions.

1. `[libraries]` has a `capture` column. Each row belongs to the capture it
   names.
2. An optional `[captures]` section holds one row per capture: the capture's
   identifier and its own values of `[design]` keys.

```csv
[run]
id,SCREEN01
reference,refs/grch38.json
threads,16

[captures]
capture,lane
DP01,1
DP02,2

[libraries]
capture,fastqs,sample,library_type,feature_types,star_chemistry,star_library_id,star_feature_ref
DP01,/data/lane_01/gex,DP01,Gene Expression,Gene Expression,TRU,gex,
DP01,/data/lane_01/atac,DP01,Chromatin Accessibility,Chromatin Accessibility,,,
DP01,/data/lane_01/ct,DP01,Custom,CellTag,TRU,celltag,refs/celltag_feature_ref.csv
DP02,/data/lane_02/gex,DP02,Gene Expression,Gene Expression,TRU,gex,
DP02,/data/lane_02/atac,DP02,Chromatin Accessibility,Chromatin Accessibility,,,
DP02,/data/lane_02/ct,DP02,Custom,CellTag,TRU,celltag,refs/celltag_feature_ref.csv

[design]
hash_sample_attributes,manifests/hto_pair_plate_map.tsv
feature_call_conditions,manifests/celltag_compound_map.tsv
condition_library,celltag

[analysis]
target_column,compound
control,DMSO
```

### 3.2 Rules

- **What makes a file a screen file:** a `capture` column in `[libraries]`.
  Without it the file is a single-capture file and nothing below applies. A
  `[captures]` section without the column is an error.
- **Capture identifiers** match `[A-Za-z0-9][A-Za-z0-9._-]*`, at most 64
  characters. The identifier names the capture's directory, its packaged
  object (`<capture>.h5mu`) and the prefix of its barcodes in the pooled
  analysis.
- **Order of captures:** the order of the `[captures]` rows when the section
  is present, else the order of first appearance in `[libraries]`. This order
  is the order of processing and of the cells in the pooled object.
- **`[captures]` columns:** `capture`, then any of `lane`,
  `condition_library`, `hash_sample_attributes` and
  `feature_call_conditions`. A value in the table replaces the shared
  `[design]` value for that capture; an empty cell leaves the shared value.
  When the section is present it lists exactly the captures of `[libraries]`.
- **Shared sections:** `[run]`, `[design]`, `[analysis]` and
  `[processing-options]` apply to every capture. `[design] guide_to_target`
  is always shared, because the pooled perturbation stage needs one control
  label.
- **Within a capture** the rules are today's: one Gene Expression row, one
  Chromatin Accessibility row, `star_library_id` unique. Two captures may use
  the same `star_library_id` (for example `celltag` in every capture), so one
  shared `condition_library` serves all of them.
- **One profile per screen.** Every capture must give the same profile.
- **`[run] id`** names the screen. `[run] threads` is the budget of each stage;
  captures run one after another.
- **New `[analysis]` key `per_capture`** (`yes` or `no`, default `no`), valid
  only in a screen file: whether each capture also runs its own analysis
  stages after packaging.

### 3.3 Why this form

- A column keeps the `[libraries]` table one table, as a spreadsheet user
  would write it, and leaves every existing column untouched. Repeating the
  section per capture would need a new section syntax.
- The existing `sample` column is not reused: it is the library's FASTQ sample
  name in STAR Suite's table and already has a meaning.
- Per-capture design values go in a table, not in `[design]`, so `[design]`
  stays a plain key and value list and the per-capture lane is next to the
  capture's name.
- The column switches the layout even for one capture. A rule that depends on
  the number of captures would change a screen's layout when a capture is
  added.

### 3.4 The derived capture file

For each capture, `count` writes a **derived single-capture experiment file**
and plans the capture from that text with the unchanged single-capture
parser and planner:

- `[run]`: the shared keys, with `id` set to the capture's identifier and
  `reference` made absolute;
- `[libraries]`: the header without the `capture` column and the capture's
  rows, with path columns made absolute;
- `[design]`: the shared keys with the capture's own values applied, and
  file paths made absolute;
- `[analysis]`: `run,no`, or the shared keys (without `per_capture`) when
  `[analysis] per_capture` is `yes`;
- `[processing-options]`: as given.

Reasons:

- The capture is then, by construction, a run of a single-capture file
  "written as today". Gate G-C2 follows from that.
- The file stands alone. It is saved as `experiment.csv` in the capture's run
  directory, and `multiomics count --experiment <that file>` reruns the
  capture anywhere.
- Its SHA-256 changes only when that capture's own description changes.

## 4. Commands

```text
multiomics count --experiment SCREEN.csv --out-dir DIR            the single command
multiomics count --experiment SCREEN.csv --out-dir CAPDIR --capture ID
                                                                  one capture alone (separate path)
multiomics count --experiment SCREEN.csv --out-dir DIR --captures-from PARENT [--capture-run ID=CAPDIR ...]
                                                                  the pooled command (separate path)
```

Existing options keep their meaning: `--reference`, `--threads`,
`--stop-after`, `--resume`, `--dry-run`, `--verify-reference`.

- **`--capture ID`** runs one capture of a screen file as a single-capture
  run in `CAPDIR`, through packaging (and its own analysis when
  `per_capture` is `yes`). `CAPDIR` is an ordinary capture run directory.
- **`--captures-from PARENT`** makes `count` the pooled command: every capture
  is taken from `PARENT/<capture>` and nothing is processed. `--capture-run
  ID=CAPDIR` names one capture's directory explicitly and takes precedence.
  With either option every capture of the screen file must be found; a
  missing one is an error. One command either processes all its captures or
  adopts all of them.
- **`--stop-after processing|package`** applies to each capture; the pooled
  stages do not run and the screen's status is `stopped`.
- **`--dry-run`** checks every capture's inputs, renders every capture's
  commands into `DIR/captures/<capture>/rendered/` and the pooled commands
  into `DIR/rendered/`, and exits.

**Preflight covers the whole screen before any stage runs.** Every capture is
planned first (inputs found, references checked, design validated), so a
mistake in the last capture's rows stops the run at the start.

**A failed capture stops the screen.** The captures before it are complete,
the ones after it have not started, and `--resume` continues from the failed
one. This is today's rule for stages, applied to captures. Continuing past a
failed capture is left out: a failure that repeats in every capture (memory,
a full disk) would then use the whole run's time before reporting.

## 5. Directory layout

```text
DIR/
  multiomics_run.json     the screen's run record
  experiment.csv          byte copy of the screen file
  reference.json          byte copy of the reference manifest
  captures/<capture>/     one capture run directory each, in today's layout:
      multiomics_run.json, experiment.csv (derived), reference.json, rendered/,
      processing/, tmp/, atac/, package/, logs/, outs/, .lock
      (and analysis/ when per_capture is yes)
  rendered/               samples.tsv, analysis_*.argv and .sh, analysis_spec, plan.json
  analysis/run/           pooled analyze run
  analysis/regulatory/    pooled, when enabled
  analysis/perturbation/  pooled, when enabled
  logs/                   one log per pooled stage
  outs/                   summary.json, analysis.h5mu, analysis_tables, samples.tsv,
                          captures/<capture> -> ../../captures/<capture>/outs
  .lock
```

- **A capture's directory is a complete single-capture run directory**, with
  its own run record and stage records. Tools that read a run directory read
  a capture's directory unchanged.
- **In the pooled command** `DIR/captures/<capture>` is a symbolic link to the
  adopted capture run directory. The layout under `DIR` is then the same on
  both paths, and the pooled commands name the same paths relative to `DIR`.
  `count` never writes into an adopted directory.

## 6. The run records

### 6.1 A capture's record

Schema `multiomics-run/1`, as today. For a capture of a screen file the
`experiment` object gains three fields:

```json
"experiment": {"path": "<screen file>", "sha256": "<of the derived file>", "copy": "experiment.csv",
               "capture": "DP01", "screen_id": "SCREEN01", "source_sha256": "<of the screen file>"}
```

The record of a run from a single-capture file has no new field.

### 6.2 The screen's record

Schema `multiomics-screen-run/1`. A different schema name, because the stages
of the captures are one level down and a reader of `multiomics-run/1` should
not mistake the pooled stages for the whole run.

```json
{
  "schema": "multiomics-screen-run/1",
  "id": "SCREEN01",
  "status": "pending|running|complete|stopped|failed|interrupted",
  "created": "...", "updated": "...",
  "executable": {"path": "...", "sha256": "...", "version": "...", "input_digest": "...", "components": {}},
  "argv": [], "cwd": "...", "threads": 16, "environment": {},
  "experiment": {"path": "...", "sha256": "...", "copy": "experiment.csv"},
  "guide_design": {}, "reference": {}, "profile": {"name": "dogmaplex", "sha256": "..."},
  "processing_options": [], "analysis_spec": {}, "analysis": {"atac_markers": "lr", "per_capture": "no"},
  "stop_after": null,
  "captures": [
    {"id": "DP01", "directory": "DIR/captures/DP01", "adopted": false, "adopted_from": null,
     "status": "complete", "fingerprint": "<sha256, section 8>",
     "run_record": {"path": "DIR/captures/DP01/multiomics_run.json", "sha256": "..."},
     "stages": [ "...the capture record's stages, copied when the capture ends..." ],
     "pooled_inputs": {"h5mu": "...", "h5mu_sha256": "...", "atac_sidecar": "...", "atac_sidecar_bytes": 0,
                       "processing_record_sha256": "...", "package_record_sha256": "..."}}
  ],
  "pooled": {"samples": "DIR/rendered/samples.tsv", "samples_sha256": "...",
             "inputs_sha256": "<of every capture's pooled_inputs; null until the pooled stages start>"},
  "stages": [ "...the pooled stages, in today's stage form..." ],
  "outs": [], "attempts": []
}
```

- `captures[i].stages` lists every stage of the capture as its own record has
  it (commands, argv, status, times, peak RSS, the stage's record and its
  SHA-256).
- `captures[i].status` is `complete` once every stage of the capture is
  complete, and otherwise what the capture's own record says (`stopped`,
  `failed`, `interrupted`, `running`).
- `stages` holds the pooled stages in the form `multiomics-run/1` uses for a
  stage.
- The record is rewritten at every transition: when a capture starts, when
  it ends, and at each pooled stage.

`pooled.perturbation_tests` is filled when the pooled perturbation stage has
run: the label column, the cells entering, the cells left out for want of a
single label, the cells analysed, and the comparisons against the control for
each modality. `tested_nothing` is true when no comparison was made, and a
`statement` then says that the stage ran and tested no target and is not a
perturbation analysis of the screen. A statement is also written when more
than half the cells were left out. On a high-MOI screen nearly every cell
carries guides of several targets and has no single label, so this stage
tests little or nothing; the association test for such screens belongs to
another milestone.

### 6.3 `outs/summary.json` for a screen

Schema `multiomics-screen-summary/1`: the screen's identifier and profile;
for each capture its status, its stage statuses and the numbers its own
`summary.json` holds (reads, peaks, packaged cells and features); for the
pooled analysis the stage statuses, the cells entering and passing QC in
total and for each capture, the batch key, the peak-marker and
perturbation numbers that a single run's summary reports, and
`perturbation_tests` as in the record.

## 7. Pooled inputs

### 7.1 What the pooled analysis reads

| Input | Source | Why |
|---|---|---|
| RNA counts | each capture's packaged object | the packaged object holds the final cells |
| Protein counts | each capture's packaged object | same |
| Per-cell labels (conditions, guide targets, hashtag samples) | the packaged object's observations | they are decided per capture, at packaging |
| Guide, hashtag, CellTag and other feature modalities | each capture's packaged object, carried to the output | as a single run carries them |
| ATAC | each capture's fragments (the AEV1 sidecar, with the reference's barcode translation) | peaks are called once, on the pooled data |
| Empty droplets for protein normalisation | each capture's raw matrix (protein and DOGMA-plex profiles) | as a single run uses them |

The per-capture peak matrix inside each packaged object is not pooled: each
capture's peaks are its own, so the columns differ. The pooled record says so.

### 7.2 The samplesheet

`count` writes `rendered/samples.tsv` and runs
`multiomics analyze run --samples rendered/samples.tsv ...`:

```text
sample  h5mu                               fragments                                   barcode_translate  protein_raw_mex
DP01    DIR/captures/DP01/package/DP01.h5mu  DIR/captures/DP01/processing/atac_fragments.bin  <atac_to_gex>   DIR/captures/DP01/processing/outs/raw_feature_bc_matrix
```

`h5mu` and `protein_raw_mex` are new samplesheet columns. `protein_raw_mex`
is written only for the profiles whose single run passes `--protein-raw-mex`.

### 7.3 Rules in `analyze run`

- **Existing samplesheets are unchanged.** A sheet with no `h5mu` value takes
  the code path it takes today.
- **A sheet with `h5mu` values** needs one in every row, and no `rna_h5`,
  `rna_mex` or `cells` value. `fragments` and `protein_raw_mex` are given for
  every row or for none. `--cells` and `--protein-raw-mex` are refused with
  such a sheet.
- **Barcodes** become `<sample>_<barcode>`, the existing samplesheet rule.
  Each capture's own barcodes must be unique.
- **Order:** rows of the sheet, then each object's own cell order.
- **Observations:** a column is pooled when every object has it. Columns of
  one type are joined in that type; categorical columns are rebuilt over the
  union of labels; columns whose types differ become text. A column that
  some object lacks is left out and named in the record. A `capture` column
  holding the sample name is added; an object that already has a `capture`
  column stops the run.
- **Modalities:** RNA and protein must have the same features in every
  object, or the run stops. Any other modality is carried when every object
  has it with the same features, and otherwise left out and named in the
  record. A modality's cells must be the object's cells (true of every
  packaged object).
- **A cell's guides are never dropped or collapsed** (author, 7 October: the
  workflow must handle high-MOI screens). The guide count modality and every
  observation column named `guide_*` (the full list of a cell's guides, the
  guide count, the single-target label, the assignment status) must be in
  every object when any has them, with the same guide features, and are
  pooled whole; otherwise the run stops. The single-target label is a
  low-MOI convenience; the full guide list and the counts are what a
  high-MOI test reads.
- **After pooling** the run continues as `--input-h5mu` does: the same
  feature-name rule, counts layers, QC and so on.
- **Batch key:** the sample, as for any samplesheet with more than one
  sample. `--batch-key` and `--batch-correct` still override it. Per-sample
  steps (mitochondrial threshold, doublet scoring) use the sample.
- **Protein normalisation:** with `protein_raw_mex`, dsb runs within each
  capture, against that capture's own empty droplets, and the results are
  stacked. Without it, CLR per cell, as for a single object without a raw
  matrix.
- **Protein counts with a raw matrix:** the cells' counts are read from the
  raw matrix, as `--protein-raw-mex` reads them for a single object. The
  packaged objects were built from the same matrices, so the two must agree:
  the run stops if the total protein counts of the analysed cells differ.
- **Record:** `results.pooled_captures` names what was pooled and what was
  left out, and gives the cells of each capture entering the analysis and in
  its result.

### 7.4 Choices

- **Extend `--samples`, not a new command.** The sheet already means "several
  captures, prefixed barcodes, sample as batch key". The separate path's
  users can also run `analyze run --samples` by hand on the same sheet.
- **Protein normalisation within each capture.** The ambient protein profile
  belongs to a capture's own droplets, and this choice keeps a capture's
  normalised values independent of which other captures are pooled with it.
  The alternative, one background from every capture's empty droplets
  together, is not offered; it can be added as an option if the author wants
  it.
- **Fragments from the sidecar,** the input a single run's analysis uses, so
  the fragment content is the same in both.
- **Columns missing from some object are left out, not filled.** A filled
  value would be a guess. If the missing column is the perturbation target,
  the perturbation stage then stops with its usual message.

## 8. Adopting capture runs (the separate path)

The pooled command accepts a capture run directory when all of these hold:

1. its run record lists the processing, fragments (if any) and package stages
   as complete, and each stage's record file still has the recorded SHA-256;
2. the record's executable SHA-256 equals the pooled command's;
3. the record's reference manifest SHA-256 equals the pooled command's;
4. the run's profile equals the screen's;
5. the run's **capture fingerprint** equals the one the screen file gives
   that capture.

**Capture fingerprint:** the SHA-256 of a canonical text built from a
single-capture experiment: the capture identifier, the profile, the `[run]`
keys other than `threads`, `chromap_threads`, `reference` and `profile`, the
library rows as column and value pairs, the `[design]` values, and the
`[processing-options]` lines. Paths are made absolute; empty values are left
out. `[analysis]` is not part of it. The fingerprint reads no file, so the
pooled command needs neither the FASTQ files nor the feature references. The
guide design is compared separately, by the SHA-256 each run recorded.

The fingerprint of an adopted run is computed from the `experiment.csv` saved
in its directory, with relative paths resolved where the original file was.
So these are all accepted when they describe the same capture:

- a run of the screen file with `--capture ID` (its saved file is the derived
  capture file);
- a run of the derived capture file;
- a run of a single-capture file written by hand, with
  `--stop-after package`.

The comparison is of the description, key by key. A hand-written file must
therefore give the same keys and values as the screen file gives the capture;
a key written out in one and left to its default in the other is a
difference, and the message names it.

Reasons:

- **Same executable and reference:** the single command uses one of each, so
  the separate path must too if the results are to be the same.
- **Threads are left out** because results do not depend on the thread count
  (a gate), and cluster jobs often differ from the pooled job in cores.
- **`[analysis]` is left out** because it does not affect processing or
  packaging. A screen can therefore be re-analysed with new settings from
  its finished captures: a new output directory, `--captures-from` the old
  `captures/` directory.

## 9. Resume

`count --resume` on a screen directory:

1. **Identity, as today:** the executable, the screen file, the guide design,
   the reference manifest and the analysis spec must have the recorded
   SHA-256s, and the pooled commands must render as recorded.
2. **Each capture in order:**
   - a capture whose stages are complete with intact records is kept;
   - any other capture is resumed with the single-capture rules: its complete
     stages are kept, its first incomplete stage's directory is renamed
     `<stage>.failed-<UTC time>`, and that stage and the later ones run;
   - a capture with no directory yet is started;
   - an adopted capture is checked again (section 8) and never run. If it no
     longer passes, the command stops and names it.
3. **The pooled stages** are kept only when the captures' pooled inputs are
   the ones the recorded pooled stages used, and the stages are complete with
   intact records. Otherwise every pooled stage from the first runs again.

**Pooled inputs of a capture:** the packaged object's SHA-256 (from the
packaging record), the SHA-256 of the processing stage's record (`Log.out`,
which differs between any two runs), the SHA-256 of the packaging record,
and the sidecar's size. The SHA-256 of all captures' pooled inputs is stored
with the pooled stages.

Reason for the fingerprint's parts: a rerun capture always changes its
`Log.out`, so "any capture's outputs changed" is detected without hashing the
sidecar, which is several gigabytes per capture at full depth.

## 10. Code

| Part | Where |
|---|---|
| Parsing the `capture` column and `[captures]`; deriving a capture's file; the fingerprint | `native/run/src/experiment.cpp` |
| Planning a capture (unchanged planner) and the pooled stages | `native/run/src/plan.cpp` |
| Running a capture (today's `execute`, callable per capture) | `native/run/src/count.cpp` |
| The screen: preflight, capture loop, adoption, pooled stages, record, summary, resume | `native/run/src/screen.cpp` (new) |
| Pooling packaged objects | `analysis/src/pool.cpp` (new), called from `analysis/src/pipeline.cpp` |
| Unit tests | `native/run/tests/mrun_tests.cpp`, `analysis/tests/` |
| Gate driver and comparisons | `validation/count_captures/` (new) |

Each capture runs in the `count` process through the same function a
single-capture run uses, and each stage remains a child process of the
executable. No new process level is added.

## 11. Gates

- **Unchanged single-capture behaviour:** every existing fixture's `count`
  output equals a build of `ab00b82` (byte-identical, or equal under the
  committed policy lists); unit tests; the analysis parity gate.
- **G-C1:** the single command and the separate path give identical pooled
  results.
- **G-C2:** in a two-capture run, each capture's cells and assignments equal
  those of that capture run alone.
- **Determinism:** the same results at 1, 4 and 16 threads, and after
  `--resume` from a stop at every stage boundary.
- **Unit tests** for parsing, planning and the record.

The ladder: two captures of the 100,000-read fixtures; two captures at about
2 million read pairs; two full captures. Larger runs are not part of this
milestone.

## 12. Open points for the author

1. **Thread counts (section 14).** The gate "identical results at 1, 4 and 16
   threads" does not hold, in the base build either. The ladder therefore
   stopped at rung 1. The author decides whether the check becomes "identical
   at one thread count, and stated differences between thread counts", or
   stays and the engines change.
2. Protein normalisation within each capture (section 7.4), or one pooled
   background.
3. Whether a failed capture should stop the screen (as built) or let the
   later captures run.
4. Whether the pooled command should accept capture runs made by a different
   build of the same version. As built it requires the same executable.

## 13. Changes made while building

- **The fingerprint reads no file** (section 8). The first draft hashed the
  design files. The pooled command would then have needed every design file
  and, to plan a capture, its FASTQ directories. The guide design, which the
  pooled perturbation stage itself reads, is still compared by SHA-256.
- **The pooled command does not plan the captures.** It derives each
  capture's file and fingerprint from the screen file and checks the finished
  runs; FASTQ discovery and the per-capture preflight are skipped.
- **A kept capture is not touched.** On `--resume`, a capture whose needed
  stages are complete with intact records is neither rerun nor re-recorded,
  so its record and its checksum stay as they were.
- **The pooled command's `--resume`** takes the adopted directories from the
  run record; `--captures-from` and `--capture-run` may be repeated but must
  name the same directories. A run that processed its captures cannot be
  resumed as a pooled command, and the reverse.
- **`--stop-after processing|package` with the pooled command is refused:**
  it has no capture stage to stop after.
- **`[analysis] per_capture` in a single-capture file is an error,** as is
  `--capture`, `--captures-from` or `--capture-run` with one.
- **Samplesheet:** `protein_raw_mex` without `h5mu` values is an error. This
  is the one way an existing sheet could be read differently, and only if it
  already had a column of that name, which was ignored before.
- **`rendered/samples.tsv` is linked in `outs/`,** so the pooled analysis can
  be rerun by hand from the stable names.
- **Each capture's own peak matrix is not read** (`H5ReadOptions::skip_mods`).
  The pooled analysis never used it, and reading it for every capture would
  hold all of them in memory before dropping them.
- **The Harmony objective is summed in cell order** (`analysis/src/doublets_batch.cpp`).
  It was a parallel reduction, whose partial sums are added in the order the
  threads finish. Two identical runs at one thread count gave objectives that
  differed in the last bits, in the record and in the convergence tests.
  Pooling several captures makes Harmony part of a default `count` run, so
  gates G-C1 and the resume gate met this at once. Each cell's terms are now
  computed in parallel and summed in order. The corrected embeddings of the
  gate runs were already equal; only the recorded objective had differed. No
  single-capture output changes (Harmony does not run without batches), and
  the unchanged-behaviour and analysis parity gates pass with the change.
- **A cell's guides are never dropped** (section 7.3) and **the record says
  what the pooled perturbation stage tested** (section 6.2): the author's
  requirement of 7 October for high-MOI screens.
- **Comparison of the two paths:** a packaged object records the directory
  it was packaged in. The gate driver maps a capture directory the pooled
  command took from elsewhere to its place in the screen, as the single-run
  gates map the two run directories.

## 14. Findings that are not part of this milestone

**Thread counts.** Checked at rung 1 with the gate build and, for one
capture, with the base build (`ab00b82`).

| Compared | Finding |
|---|---|
| Same thread count, any two runs (single command, separate path, stop and resume, interrupt and resume) | identical |
| Captures at 16 and 4 threads, multiome fixture | identical apart from the thread options in `processing/multiomics_runtime.json` |
| Captures at 16 and 4 threads, CAT-ATAC fixture; at 16 and 1 thread, multiome and CAT-ATAC fixtures | STAR Suite's EmptyDrops outputs differ, so the cells differ |
| Captures at 16 and 4 or 1 threads, protein fixture | cells, fragments and the packaged object identical; a feature-assignment run log records the thread count |
| Pooled analysis at 16 and 4 threads on equal captures (multiome) | cells, counts, peaks and cluster labels identical; Harmony-corrected embeddings, neighbour graphs and weights differ in floating point; UMAP layouts differ |
| Pooled analysis when the clusters differ between thread counts | the peaks differ too, because peaks are called by cluster |
| Base build, one capture, 16 and 4 threads | processing and the packaged object identical; the analysis differs (PCA in floating point, the WNN clusters, UMAP) |
| Base build, one capture, 16 and 1 thread | EmptyDrops outputs differ |

These are properties of the pinned engines and of the analysis layer at the
base commit. They are not caused by pooling, and removing them means
changing released behaviour, so nothing was changed. Because a rung passes
only when all its checks pass, the ladder stopped at rung 1.

**`[run] max_reads` limits only the RNA library** (it renders
`--readMapNumber`). ATAC and feature libraries are read in full. A downsample
rung therefore needs sliced FASTQ files for those libraries
(`validation/count_captures/slice_fastqs.py`).

**The guide-to-target design and the pinned guide list.** At `ab00b82`
`[design] guide_to_target` needs `id` and `sequence` columns in the counting
reference, and the CAT-ATAC guide list in the pinned STAR Suite has
`name,sequence,feature_type`, so `count --dry-run` stops in the base build
too. The 1.1.0 integration branch fixes this. On the original base the
CAT-ATAC screens therefore ran without the design; the design screen ran on
the integration branch.

## 15. Projection for a 28-lane DOGMA-plex screen

Only rung 1 was run, and at fixture depth the pooled analysis is dominated by
fixed costs, so it supports no measured projection. What can be said from
record sizes and one full-depth lane already on this machine:

- One full lane has about 17,800 final cells and a 7.6 GB fragment sidecar,
  about 316 million fragment records. Twenty-eight lanes are then about
  500,000 final cells before analysis QC and about 8.9 billion records.
- The analysis holds 12 bytes for each fragment of an analysed cell until the
  peak, tile and gene-activity matrices are built: about 100 GiB for the
  screen, before any matrix.
- The peak matrix, its normalised copy, the gene-activity matrix and the RNA
  matrices come on top, each proportional to cells times features detected.
  The tile matrix is skipped automatically at this size.

A peak of 150 to 250 GiB is the plausible range. That is not a statement that
the screen fits a 32-core machine with 256 GiB: it may not, and the margin
cannot be known before rungs 2 and 3 are measured. Time cannot be projected
from rung 1 at all.
