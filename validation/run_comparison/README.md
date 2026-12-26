# Comparing the final results of two runs

`compare_runs.py` compares the `analysis` directories of two `multiomics count` runs and reports,
stage by stage, how far the final results differ, each measure beside the control or floor it
should be read against. It is for questions of the form "does this change (a seed, a clustering
algorithm, a build) move the results more than a change of seed does": run it once on two seeds of
one build and once on the two builds, and read the two outputs side by side.

It only reads tables and HDF5 objects. Nothing in the inputs is executed and no analysis is rerun.

```sh
python3 -I validation/run_comparison/compare_runs.py \
  --a /path/to/run_a/analysis --label-a "seed 0" \
  --b /path/to/run_b/analysis --label-b "seed 1" \
  --out /fresh/output/directory --threads 4
```

`--a` and `--b` take any pair of `analysis` directories. A run compared with itself must give
identity on every measure; `--expect-identity` checks that and exits 1 otherwise.

## Why clusters matter for everything downstream

Clusters depend on the seed, and peaks are called per RNA cluster. The peak set, and every result
computed on it, therefore varies with the seed and with the clustering algorithm. The script
separates results that do not use the peak set (gene activity, RNA variable genes, RNA neighbours,
RNA markers, RNA association, perturbation classes) from results that do, and reads the second
group against the first.

## Output

- `comparison.json`: every number unrounded, the definitions and the options used, and the rows
  of the table (`table`, each with an `id` that is stable across comparisons, so two outputs can be
  joined row by row).
- `comparison.md`: one table: stage, measure, A -> B and B -> A where the measure has a
  direction, and what to read it against; then what could not be measured, and the definitions.
- Per-item tables: `clusters.tsv` (cluster matching, both directions, every labelling),
  `markers_per_cluster.tsv`, `motifs.tsv` (per motif), `motif_groups.tsv` (per cluster and per
  target), `association_targets.tsv`, `perturbation_targets.tsv`,
  `perturbation_effects_targets.tsv`.

The output is deterministic: the same inputs and options give the same files.

## Measures

| Stage | Measure | Read against |
|---|---|---|
| run | Final cells; doublet calls before QC | identity |
| run | Cluster ARI for every `<modality>_leiden` column; clusters matched by their cells | identity |
| run | Peak set: identical intervals, overlap by at least 1 bp and by at least half, base-level and identical-interval Jaccard, the stronger half against the other run's full set and stronger half | identity; all peaks against the stronger half |
| run | Gene activity matrix, RNA matrix on the shared cells | identity is expected: neither uses the peak set |
| run | RNA variable genes; RNA neighbour overlap; stored RNA graph; RNA and gene-activity markers of matched clusters (top N in top N) | these are the controls for the peak-dependent rows |
| run | Peak counts on identical intervals and on shifted counterparts; fraction of fragments in peaks | identity on identical intervals |
| run | ATAC neighbour overlap; stored ATAC graph; joint (WNN) graph | the RNA rows |
| run | Peak markers of matched clusters: top N overlapping a tested peak, a top-pool marker, a top-N marker of the other run; correlation of z | the RNA marker row |
| regulatory | Motif activity per cell (per-motif correlation across cells); variable motifs; cluster means under one fixed labelling; target means minus control; motif markers of matched clusters | identity; a repeat on one peak set is the floor for the per-cell row and is not measured here |
| regulatory | Peak-gene links found again (same gene, overlapping peak); strength of links found in both | ceiling: the peak has a counterpart; floor: links on identical intervals |
| association | Per table: valid tests in both runs, discoveries found again, effect and P correlations, top pairs in common, positive controls | the RNA table is the control for the accessibility table; identical intervals |
| perturbation | Perturbation classes: agreement, kappa, targets with a model, signature genes | peak-independent |
| perturbation | Effect tables, per modality: what each run did, calls at BH and at Bonferroni, the detection rows, the calls with the detection floor | see below |

Protein outputs (`protein_leiden`, the `protein` modality, `markers_protein.tsv`,
`protein_perturbation_effects.tsv`) are compared when both runs have them. That path follows the
documented output names and has not been exercised on a run with protein.

### Perturbation effect tables: two formats

The script reads the effect tables of the perturbation stage in either format and tells them
apart by their columns.

**Tables that list tested features only** (current stage) carry `pct_target`, `pct_control` and
`padj_bonferroni`. A feature is listed when it passes the stage's detection rules and, for RNA and
protein, its fold-change threshold; `padj` is Benjamini-Hochberg over the features that pass the
detection rules, of which those under the fold-change threshold are not listed. For these tables
the script reads the stage's run record (`perturbation/run_record.json`) and reports, per modality:

1. what each run did: the test (Wilcoxon or LR), the parameter set and the resolved rules, and
   whether the two runs differ in any of them; a comparison of two different procedures says so
   in every row that would otherwise be read as an identity;
2. the recorded `padj` checked against BH over the family size the stage recorded for each
   comparison (`bh_family`), a missing P value counting as 1; "not checked" when the record has no
   family size;
3. calls at `--bh-effects` by BH and by Bonferroni (`padj_bonferroni`, P times all features of the
   modality), and the share found again;
4. the detection rows: the share of BH calls with no detection in any control cell, detected in
   one cell only, and below `--detection-floor` cells across the two arms. Detection comes from
   the table's own columns (`pct_target * n_target`, `pct_control * n_control`), for every
   comparison. With the stage's detection rules these read zero or near zero; they are kept to
   show it;
5. the BH calls restricted to features at or above the floor, with the recorded adjusted P. BH is
   not re-adjusted within the floor for these tables: their family includes features that are not
   listed, so a re-adjustment over the listed rows would not be the stage's BH.

**Tables that list every feature** (earlier stage: Wilcoxon with a normal approximation,
Benjamini-Hochberg over all features per comparison) have none of the three columns. For a small
target group, a feature with a count in one or two target cells and in no control cell gets a
small P value from the approximation, so a large share of the recorded discoveries rest on one or
two cells. Whether such discoveries recur between two runs says little about either run. The
script therefore reports each of these tables three ways, as before:

1. as recorded: discoveries at `--bh-effects` and the share found again;
2. the share of recorded discoveries with no detection in any control cell, detected in one cell
   only, and below the floor (a property of each run, not a difference between runs);
3. restricted to features detected in at least `--detection-floor` cells (default 10) across the
   target and control arms of the comparison, with the recorded adjusted P and, beside it, with
   Benjamini-Hochberg recomputed over the restricted rows.

For these tables detection is counted in the count layers of `run/analysis.h5mu`, on the cells and
labels of `perturbation/tables/cells.tsv`. It is computed for stratum `all` comparisons whose arm
sizes equal the table's `n_target` and `n_control`; other comparisons are counted and left out of
2 and 3. The recorded `padj` is checked against BH over the listed rows.

Two every-feature tables give the same rows and numbers as before this format was added. A pair
of one table of each kind is compared too: the rows say that the formats differ, Bonferroni calls
are given for the run that has them, and nothing is re-adjusted.

Row ids: `effects_<modality>_method` and `effects_<modality>_bonferroni` exist when a table lists
tested features only; `effects_<modality>_recorded`, `_artefact`, `_floor` and `_r` exist for both
formats. `perturbation_effects_targets.tsv` has `calls_bonferroni` and `found_again_bonferroni`
when both tables list tested features only, and `discoveries_floor_readjusted` when both list
every feature.

## Behaviour

- Cells are compared on the barcodes in `run/tables/cells.tsv` of both runs.
- Clusters are matched by their cells: mutual best match with Jaccard at least
  `--cluster-jaccard` (default 0.8). Unmatched clusters are listed and left out; when no cluster
  is matched the marker rows say so. The marker groups are `wnn_leiden` when present
  (`--marker-groups` to choose another column).
- A stage, table, column or modality missing from either run gives a "not present" row and the
  script continues. A measure that fails for another reason gives a "failed" row, the remaining
  measures still run, and the exit status is 2.
- Peaks of one run must not overlap one another (they may touch).
- One process. Memory is a few times the size of the largest count matrix read (ATAC counts of
  both runs are held while peak counts and detection are computed).

Options: `--k` (20) and `--k-wide` (50) neighbours, `--graph-k` (15) strongest stored neighbours,
`--cluster-jaccard` (0.8), `--top-markers` (100), `--marker-pool` (500), `--top-motifs` (20),
`--motif-pool` (50), `--top-variable-motifs` (50), `--top-pairs` (100), `--bh-links` (0.05),
`--bh-effects` (0.05), `--bh-association` (default: the level the stage recorded),
`--detection-floor` (10), `--min-group-cells` (20), `--threads` (4).

## Requirements

Python 3 with `numpy`, `scipy`, `pandas` and `h5py`; nothing else. Written and checked with
Python 3.10.12, numpy 2.2.6, scipy 1.15.3, pandas 2.3.2, h5py 3.14.0. Run it with `python3 -I`
when the inputs are downloaded archives.

## Checks (11 October 2026, suite revision d215586)

Inputs: full-depth runs of a 3k PBMC multiome sample (run and regulatory stages only) and of a
CAT-ATAC screen (all four stages, 10.5k cells, 134k peaks, 20 targets), seeds 0 and 1 of one build.

1. **Identity.** Each seed-0 run compared with itself under `--expect-identity`: every value at its
   identity value within 1e-9 (ARI 1, overlaps 100%, correlations 1, no differing value): 76 of 76
   values for PBMC, 115 of 115 for CAT-ATAC, and no row unmeasured other than the two stages PBMC
   does not have. With A and B swapped (PBMC), the 17 rows that have a direction are mirrored and
   the 19 that have none are unchanged.
2. **Reproduction.** Seed 0 against seed 1, compared value by value with two earlier evaluations
   of the same runs: an ad hoc comparison of every measure in the table above, and an independent
   comparison of the cells, clusters and peak sets made where the runs were produced. PBMC: 135 of
   135 values equal within 1e-9. CAT-ATAC: 179 of 179 comparable values equal within 1e-9; a
   further 20 marker values are not measurable in either evaluation, because no joint cluster of
   the two seeds reaches Jaccard 0.8. Three definitions differ from the ad hoc comparison without
   changing a number: neighbours come from an exact k-d tree instead of a brute-force search; a
   discovery is an adjusted P at or below the level instead of below it; and the number of shifted
   peak pairs counts every pair, while the correlation summary uses the pairs with a defined
   correlation (15,466 and 15,465 in PBMC). With `--cluster-jaccard 0.7`, which matches 7 of 9
   CAT-ATAC clusters, the 12 marker values of the ad hoc comparison at that threshold are equal
   within 1e-9.
3. **Stages present or not.** PBMC completes with the association and perturbation stages reported
   as not present; CAT-ATAC completes with every stage. With the doublet table, the gene-activity
   and full peak-marker tables and the link table removed from one PBMC run, those rows say "not
   present", the peak-marker z row falls back to the displayed markers and says so, and every
   other row is unchanged. Two runs on the same inputs give byte-identical
   output files. A run with every threshold option changed completes with no failed row. One
   core: about 5 s and 1 GB for PBMC, about 40 s and 3.1 GB for CAT-ATAC.

4. **Effect tables that list tested features only** (stage with `--effect-compat`, same CAT-ATAC
   input, 11 October 2026). Two default runs compared under `--expect-identity`: 78 of 78 values
   at identity (run and perturbation stages). The `seurat5` set against the `seurat4` set, and an
   every-feature table against a tested-features table: both complete, the rows name the
   differences, and repeated runs give byte-identical output. With two every-feature tables,
   check 1 still gives 115 of 115 for CAT-ATAC, and seed 0 against seed 1 gives the output of
   check 2 byte for byte except the text of the "perturbation effects" definition.

What check 2 shows for the perturbation effect tables (CAT-ATAC, seed 0, BH 0.05): of 9,463
recorded accessibility discoveries, 62% have no detection in any control cell and 51% are detected
in one cell only; of 2,373 recorded RNA discoveries, 42% have no detection in any control cell.
With the floor of 10 cells, 2,062 accessibility and 1,129 RNA discoveries remain; between the two
seeds 73% and 95% of them are found again, against 59% and 95% for the tables as recorded.
