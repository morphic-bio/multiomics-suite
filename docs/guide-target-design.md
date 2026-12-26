# Guide-to-target design in count

For CAT-ATAC, add a tab-separated guide design to the experiment:

```csv
[design]
guide_to_target,guide_to_target.tsv
moi,low

[analysis]
perturbation_type,KD

[processing-options]
--crGuideCaller,ambient-fdr
--crGuideFdr,0.01
--crGuideFdrMinUmi,1
```

The design has columns `guide_id`, `sequence`, `target`, `non_targeting`
(`true` or `false`), and `analysis_control_label`. It must cover the counting
reference exactly, with matching IDs and sequences. Targeting rows have a
target and an empty control label. Non-targeting rows share an explicit control
label (for example `NT`). Duplicate IDs, missing guides and control/target
label collisions are errors. `count --dry-run` validates this contract.

`moi` is required with a guide design and is `low` or `high`: the multiplicity
of infection is declared, never inferred. Without it `count` stops before
anything runs. It selects the perturbation tests (see "The association test"
below).

An optional `eligible_for_tests` column accepts `true` (the default) or
`false`. An unresolved guide can be retained in the counting reference with
`eligible_for_tests=false`, an empty target/control label and
`non_targeting=false`. This preserves its counts and call while excluding any
cell carrying it from the single-target perturbation subset. It must not be
silently treated as a control or discarded from a co-call.

With the default `guide_caller,ambient-fdr`, the package stage reads this run's
`outs/crispr_analysis/ambient_fdr/guide_fdr_calls_per_cell.csv`. It writes
`guide_targets.tsv` and attaches `guide_call`, `guide_count`, `guide_target`
and `guide_assignment_status` to the MuData observations:

- No guides: empty target, `no_call`.
- One or more guides for one target: that target, `single_target`.
- Only non-targeting guides: the control label, `non_targeting`.
- Multiple targets, including a target mixed with controls: empty target,
  `mixed_target`.
- Any ineligible guide, alone or co-called with a target/control: empty target,
  `unresolved_guide`.

The ambient caller requires a row for every final cell. All final cells remain in the packaged object. The perturbation
stage excludes empty target labels with the existing `unlabelled_cells,drop`
default. Cells with several guides for the same target remain assigned. At low multiplicity a cell without a call does not count as a non-targeting control.

## The association test

With a design, `count` runs the guide-target association test
(`multiomics analyze differential --method sceptre`, on RapidGLM) as the stage
`analysis_association`, after the regulatory analysis. One capture and the
pooled stages of a screen with several captures get the same stage.

| Declared MOI | Controls | Resampling | Cells | Mixscape |
|---|---|---|---|---|
| `low` | cells carrying a non-targeting guide | permutations | the test leaves out cells with more than one guide | runs, as before |
| `high` | complement: for each target, the cells that carry none of its guides | conditional resampling | every cell, with its full guide set (`guide_call`) | skipped, with the reason in the record |

`[analysis] perturbation,yes` at high MOI runs Mixscape all the same, on the
cells with a single target label. Every other setting is the test's own
default.

The stage requests these pairs, one test for each modality and family group:

- **discovery:** every testable target against every tested feature of the
  modality;
- **negative controls:** every group of non-targeting guides against every
  tested feature. A group is the `target` entry of the non-targeting rows (in
  the example below `NTC22` holds two guides), or the guide's own ID when that
  entry is empty;
- **positive controls (RNA):** a target against the gene of the same name,
  when the RNA modality has one. Such a pair is left out of the discovery
  family, so each hypothesis is in one family.

A tested feature has a nonzero count in at least 7 cells (the test's
`--min-nonzero`): a feature with fewer can never pass the test's own
requirement. The discovery and negative-control pairs are requested without a
list. The test first applies its requirement to each pair (pair QC: a nonzero
count in at least 7 of the target's cells and in at least 7 control cells).
The pairs that pass are tested; the others are counted by target, kind and
reason and take no further work. The positive-control family is a list
(`pairs/rna_positive.tsv`) and runs with fixed budgets
(`--sequential-screen no --early-stop-p 0 --approximation no`).

A pair's p-value depends on the seed, the feature's name and the target only:
it does not change with the order of the features or targets, with what else
is tested or with the number of threads. Multiple testing is
Benjamini-Hochberg within each family of each modality, over the pairs that
passed pair QC; a discovery has an adjusted p-value at or below 0.1.

`[analysis]` keys:

- `association,no` turns the stage off (`auto`, the default, runs it with a
  design).
- `association_modalities,rna|atac` names the modalities, separated by `|`
  (default: every one of `rna`, `atac`, `protein` in the object).
- `association_pairs,FILE` replaces the requested pairs with a tab-separated
  file with the header `feature`, `target`, `kind` (`discovery`, `negative`,
  `positive`). It applies to one modality, named with
  `association_modalities`. Its positive pairs still run as their own
  fixed-budget test. Every listed pair gets a row in the table; a pair that
  fails pair QC has no adjusted p-value. Use it to test chosen pairs only.

Guides with `eligible_for_tests=false` stay in every cell's guide set, so they
count towards a cell's guides and towards the complement controls, and are
never the target of a pair. The record counts them and the cells that carry
them.

`count` renders two tables from the design under `rendered/`:
`association_guides.tsv` (`id`, `target`, `non_targeting`; the test's
`--guides` table) and `association_targets.tsv` (`target`, `kind`; the targets
that may be tested). Their SHA-256 values are in the run record and are
checked on `--resume`.

Outputs, under `analysis/association/` (linked as `outs/association`):

- `pairs/rna_positive.tsv` (with a supplied file, `pairs/<modality>.tsv` and
  `pairs/<modality>_positive.tsv`);
- for each test, `association_<modality>[_positive]/tables/<name>.tsv` and its
  own `run_record.json`. The discovery and negative-control table holds the
  tested pairs only: those that passed pair QC (one whose test then failed
  keeps its row, with the reason in `fit_status`). Beside it,
  `<name>.tally.tsv` has one row for each target and kind: `requested`,
  `passing`, `few_treatment` (too few of the target's cells with a nonzero
  count) and `few_control` (enough of those, too few control cells with one).
  The table of a list (positive controls, a supplied file) has a row for
  every pair, failures included;
- `run_record.json`: the command line of each test
  (`results.tests.<name>.argv`), so that
  `multiomics analyze differential <argv>` with another `--out-dir` repeats
  it; pairs requested, tested and failed by family; the size of each family;
  the reasons pairs failed (`pairs_failed_by_status`,
  `pairs_failed_pair_qc_by_reason`); discoveries by modality and family; cells
  per target; cells with one, several and no guides; `stream_keys`,
  `adjustment_family` and the RapidGLM tag;
- `association_summary.json`: the same numbers without paths. `count` copies
  it into `multiomics_run.json` (`association`, or `pooled.association` for a
  screen) and into `outs/summary.json` (`association`).

The stage writes no object: `outs/analysis.h5mu` is the object of the last
stage that writes one.

Changed with RapidGLM 1.3.0 (10 October 2026): the discovery and
negative-control tables used to hold every requested pair; p-values differ
from earlier runs as two seeds differ; and adjusted p-values used to be
computed over every requested pair, the untested ones counting with p = 1.

**A stage that tests nothing is reported as not evaluable.** If no requested
pair could be tested, the association stage writes its record with
`status: not_evaluable` and the reason, and fails; `count` stops there. With
named tests (`association_tests`) the stage records the same status without
failing, and `count` prints it. A family or a target without a tested pair is
listed in the record (`evaluable: false`, `targets_without_a_tested_pair`). When Mixscape ran and
compared no target with the control, `perturbation_tests` in the record and in
`outs/summary.json` has `status: not_evaluable` with the reason, and `count`
prints a note.

## Mixscape

With a design, the analysis defaults to `target_column,guide_target` and the
table's control label, scheduling `analysis_perturbation` after the
association test (low MOI, or `perturbation,yes`). Explicit incompatible target/control settings are rejected.
`[analysis] perturbation,no` still disables this stage. The existing perturbation
implementation is unchanged; this does not add the planned analyst-stage CRT.
`perturbation_type,KD` labels CRISPRi effects as knockdown; the existing default
is `KO`. Use `perturbation_type,perturbed` for neutral labels on CRISPRa or drug
responses. This option changes the Mixscape classification label, not its test;
neutral perturbed cells also participate in LDA.

`[analysis] perturbation_neighbors` sets a positive number of control neighbors
for the perturbation signature (default 20). `signature_split` optionally names
an observation column, such as `donor`, that constrains those neighbors within
each group. Every group must contain at least that many control cells. This
option does not split classification or introduce replicate/dose inference.
The five-neighbor setting used for the shallow Zhao/DOGMA integration checks is
an explicit fixture setting, not a change to the production default.

`[analysis] effect_compat` selects the parameter set of the perturbation effect
tables: `none` (default), `seurat5` or `seurat4` (`analysis/METHODS.md`). `none`
is the suite's set: Seurat 5's detection fraction, fold-change threshold and
fold change with a floor of ten detecting cells. `seurat5` and `seurat4` are the
parameters of that Seurat release's `FindMarkers` and nothing else: no floor on
detecting cells, detection fractions rounded to three decimals, the continuity
correction of its Wilcoxon test and three cells per arm. Before this change the
default set was named `seurat5` and `seurat4` carried a floor of three cells; an
experiment file that names `seurat5` or `seurat4` now gets Seurat's parameters,
and omitting the key or giving `none` keeps the earlier default. The accessibility
options (`perturbation.effect-atac-*`) are not part of a set. The key is passed
to the stage as `--effect-compat`. The single effect options use the
stage-qualified keys below.

The run record hashes the design and checks its hash on resume. The packaging
record also stores the design, reference and own-call hashes, caller threshold
and cell counts by assignment status. The design remains optional.

In 1.1.0, CAT-ATAC final cells are this run's EmptyDrops `is_simple_cell` rows,
with or without a guide design. This matches the guide caller's cell universe;
missing call rows still stop packaging. See [the final-cell policy](final-cell-policy.md)
for the recorded change from 1.0.0.

## Other analysis CLI options

In `[analysis]`, `STAGE.FLAG,value` passes `--FLAG value` to that stage:
`run`, `regulatory`, `association` or `perturbation`. Use the exact CLI spelling
(hyphens within the flag), quote CSV values containing commas, and give file
paths as absolute paths. For example:

```csv
[analysis]
run.peak-compat,signac
run.doublet-compat,doubletfinder
run.rna-compat,seurat5
run.cluster-compat,seurat5
run.joint-compat,seurat5
run.leiden-engine,seurat5
run.annoy-trees,50
regulatory.seed,1
effect_compat,seurat5
perturbation.effect-atac-test,lr
perturbation.effect-min-pct,0.01
association.seed,1
association.min-nonzero,7
```

This is a forwarding mechanism, not a new compatibility preset. Omitted values
retain the stage's defaults. A stage must already be scheduled; supplying one
of its options does not enable it. `count --dry-run` validates the effective
options using the same parser and option checks as the analysis CLI, before
opening any biological input. Unknown options, invalid values, incompatible
combinations, empty values and options for unscheduled stages fail preflight.
Checks that need biological inputs still run when the stage executes.

Use existing experiment keys for options that already have one: `spec`,
`atac_markers`, `effect_compat`, the named perturbation keys, and the
`regulatory_*` and `association_*` keys described above. A qualified alias of
one of those keys is rejected with the existing key's name. `count` retains
ownership of chain inputs, reference files, outputs and thread allocation;
qualified keys cannot replace them or suppress a required output object.

`spec` continues to configure `run` only. Stage-qualified run options override
spec values, just as explicit CLI arguments do; the spec record records those
overrides. Non-executable specs are rejected by `count` preflight. The rendered
commands and experiment hash retain all configured options for replay and
resume, including pooled analysis and `per_capture,yes` analysis.


For the low-MOI CAT-ATAC paper analysis, set
`association.atac-positive-controls,promoter` under `[analysis]` to request
accessibility promoter positive controls as well as the existing RNA family.
The reference must contain `gtf` and `chrom_sizes`. Definition and fixed-budget
family rules are in `analysis/METHODS.md`, "Accessibility promoter positive
controls". Omitting the option retains the existing stage behavior.

## Guides with antibodies, hashtags or another tag library

An experiment with a CRISPR Guide Capture row may also have one Antibody
Capture row, one Multiplexing Capture row and one Custom row. `count` then
uses the `multifeature` profile. Each feature library names its own feature
table in `star_feature_ref`:

```csv
[libraries]
fastqs,sample,library_type,feature_types,star_chemistry,star_library_id,star_feature_ref
raw/gex,S1,Gene Expression,Gene Expression,TRU,gex,
raw/atac,S1,Chromatin Accessibility,Chromatin Accessibility,,,
raw/guide,S1,CRISPR Guide Capture,CRISPR Guide Capture,,guides,guides.csv
raw/adt,S1,Antibody Capture,Antibody Capture,,adt,antibodies.csv
```

The guide design, guide calling and the perturbation tests are those of a
CAT-ATAC run, and the antibody counts are packaged as the `protein` modality,
as in a run without guides. Hashtags become the `hash` modality and a Custom
library the `state` modality. Both are counted and packaged only: sample
demultiplexing and the condition tables of the DOGMA-plex profile
(`condition_library`, `hash_sample_attributes`, `feature_call_conditions` and
`lane`) are not available together with guides, and `count` stops if they are
given. In a screen with several captures, either every capture has antibodies or
none does.

## Counting guides at high multiplicity

Set `guide_caller,min-umi` with a positive integer `guide_min_umi` in
`[design]`. The package stage uses the guide library's own raw MEX under
`cr_assign/<feature_types>/<star_library_id>/`, with the row's `feature_types`
written as STAR Suite writes it in a directory name (`CRISPR_Guide_Capture`). It
takes the matrix in that directory, or else in its one subdirectory that holds a
matrix, whatever the FASTQ directory is called. A guide is present when its
integer count reaches the threshold. Each guide contributes at most once.
Keep every cell, including cells absent from that matrix, with zero calls for
absent cells. The four fields above still describe the
calls. The additional `guide_count_targeting` column counts distinct eligible
targeting guides, excluding non-targeting and ineligible guides. The run
record includes the caller and minimum. Use `moi,high` to compare carriers
of any guide for a target with all cells carrying none of its guides.

## Separate RNA, site and peak tests

The [Zhao example](examples/zhao/experiment.csv) uses a
[guide design](examples/zhao/zhao_guides.tsv), [positions](examples/zhao/zhao_sites.tsv)
and [RNA pairs](examples/zhao/zhao_pairs.tsv). Its 551 guides include 422
targeting guides for 217 elements and 39 non-targeting guides. The other
90 guides, including 13 positive controls, retain their calls and are
excluded from these discovery tests. Supply the public input reads under
`raw/gex`, `raw/guide` and `raw/atac`, the matching feature reference
`guides.csv`, barcode whitelist `737K-arc-v1.txt` and a suite GRCh38 reference
manifest `grch38.json` beside the example. The example needs a `--cuda` build of
`multiomics`, one usable CUDA GPU, and `pigz` on the `PATH`, which its
`--readFilesCommand` line calls.
Run from the example directory with

```sh
multiomics count --experiment experiment.csv --out-dir zhao
```

Under `[analysis]`, `association_tests` accepts a subset of `rna|sites|peaks`
in any order. Use it in place of `association_pairs` and
`association_modalities`. Each family inherits the `association.*` options.
Only these keys can be set for one family, with the prefix `association_rna.`,
`association_sites.` or `association_peaks.`: `covariates`, `factor-covariates`,
`tail-calibration`, `calibration-folds`, `log-depth`, `budgets`, `min-nonzero`,
`alpha`, `adaptive-empirical`, `prior-m`, `prior-r` and `confirmation-seed`, and
besides them `association_rna.pairs`, `association_rna.feature-key`,
`association_sites.width` and `association_peaks.window`. Set every other option
once, as `association.*`. The independent adjustments use only pairs that
pass pair QC within each family.

| Input or option | Meaning |
|---|---|
| `association_rna.pairs` | TSV with feature, target and kind. The feature is a unique `gene_ids` value. The result reports the ID and symbol. For feature names set `association_rna.feature-key,index`. |
| `[design] guide_sites` | TSV with target, chrom and position. Provide one 1-based position per discovery target on the reference. |
| `association_sites.width` | Odd window width in bases. The default 4,001 includes the centre and both bases 2,000 bases away. |
| `association_peaks.window` | Distance in bases on either side of a target. The default is 1,000,000. Any called peak overlapping the interval is included. |
| `covariates` | A quoted list of numeric observation columns and expressions such as `log1p(rna_n_genes)`. |
| `log-depth` | Natural log of the response count total, floored at one. Off by default for sites, where only the selected windows contribute to the total. The example retains RNA depth and uses `log1p(atac_n_fragment)` in its place for both accessibility families. The sites family never uses the detected-feature covariate (`log_detected`). |
| `tail-calibration` and `calibration-folds` | Optional held-out calibration on non-targeting guides. Check the warning in the summary and report if any held-out pairs pass after calibration. |

Site counts stay in `analysis/association/sites/sites.h5mu`. The original
analysis object is unchanged. Each family has a directory under
`analysis/association/` with its pair list, tables and run records. Look at
the number tested before interpreting discoveries. A family with too few
cells is marked unevaluable. A change confined to association covariate
lists on `--resume` repeats the association and report stages. Changed input
tables require a fresh run.
