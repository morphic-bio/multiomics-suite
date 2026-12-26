# Native GEX doublets: independent implementation

The author requested a clean-room scDblFinder implementation on 27 September 2026.
Implement the published method independently; do not translate, inspect or copy the
GPL scDblFinder implementation. The R package is an isolated black-box comparator.
The public API documentation, parameter defaults and methods paper are specifications,
not a promise of numerical identity. Name the native algorithm `iterative-xgb`.

Status: `iterative-xgb` with five averaged runs is the default doublet caller of `run` and
of `multiomics count`. The sections below are kept in the order they were written; the
last three describe run averaging, the default and cells with no RNA counts.

## Sources and boundary

- Germain et al., *Doublet identification in single-cell sequencing data using
  scDblFinder*, version 2 (2022), doi:10.12688/f1000research.73600.2:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC9204188/.
- Public method/API documentation:
  https://plger.github.io/scDblFinder/articles/scDblFinder.html and
  https://plger.github.io/scDblFinder/reference/scDblFinder.html.
- Bais and Kostka, *scds*, for the coexpression-score rationale:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC7703774/.
- XGBoost public C API and its Apache-2.0 native engine.

Previously inspected: production STAR Suite wrapper (seed/default call), exported
R function formals, package DESCRIPTION/licence and black-box scores. No scDblFinder
algorithm implementation has been read or incorporated. Do not follow source-code
links from the API documentation. This records the engineering separation; it is
not a claim of a formal two-team legal clean-room process.

## Initial native specification, before benchmark evaluation

1. Work independently per capture on upstream-called GEX cells. Default scoring is
   before downstream QC, with removal after QC and across all aligned modalities.
   Post-QC scoring remains explicit for matched comparator experiments.
2. Require finite nonnegative integer counts and positive library size. Select
   up to 1,352 genes by total expression, with deterministic ties. Use all genes
   for library size and detected-gene predictors.
3. Generate max(1,500, number of real cells) artificial doublets from distinct
   parents within the 5th–95th library-size percentiles. Use count sums for 75%;
   use independent Poisson draws with half-sum means for 25%. No cluster mode in
   this first implementation. Record seeds and parent rows.
4. Joint log-normalization/PCA of real and artificial cells: library-size scaling
   to the mean real library size, log1p, centered unscaled PCA, up to 20 PCs.
   This preprocessing is a native choice, not an R numerical emulation.
5. Predictors: simulated fractions at k=5,10,20,50,100 (capped by available cells),
   distance-weighted fractions, local distances, library size, detected genes,
   first 19 PCs, and a documented coexpression-surprise variant. No hashtags,
   cell-type labels, guide calls or reference scores enter the model.
6. Three training passes. Native XGBoost logistic trees, depth 4, learning rate
   0.3, full row/column sampling. Choose boosting rounds using three stratified
   folds and held-out log loss, a 200-round cap and early stopping; select the
   earliest round within 0.25 standard deviations of the best mean loss.
   Exclude real cells called doublets and artificial cells scoring below 0.25
   from the next pass. Record exclusions and chosen rounds.
7. Threshold by minimizing simulated false-negative fraction + observed called
   fraction + squared relative distance outside the expected-rate interval.
   Use the identifiable simulated fraction to adjust expected heterotypic rate.
   Loading expectation is 0.008 per 1,000 upstream-called cells (bounded to
   0.01–0.3), unless supplied; uncertainty is 40% of that rate. The threshold
   and every term of its objective are recorded. Scores are classifier outputs,
   not a claim of calibrated biological probabilities.
8. Native RNG and single-thread XGBoost training provide reproducibility;
   parallel matrix/neighbor operations must also pass thread checks. No R/Python
   product runtime, no linked GPL comparator code.

## Validation and adoption

Check a planted heterotypic simulation, invalid inputs, deterministic repeats and
threads, capture isolation, and propagation to all modalities. Compare on the
frozen matched HIV and DOGMA-plex GEX inputs against existing scDblFinder 1.22.0
outputs. Record ranking metrics, precision/recall, called fractions, and seeds;
K562 has no doublet truth and is only a behaviour check. Evaluate production
pre-QC order separately. Keep all failed experiments and any specification changes.

## Revision 2: selected-feature preprocessing

The public `returnType='full'` output of scDblFinder 1.22.0 was inspected as a
black box on lane 1. The 1,352 selected genes match the native selection exactly.
The returned `lsizes` and `nfeatures` equal, cell for cell, total counts and
detected genes on that selected matrix, rather than the full GEX assay.
The returned object contains only those selected genes. This agrees with the
paper's sequence of reducing features before the other processing steps.

Revision 2 therefore uses selected-gene totals/detection for preprocessing,
simulation-parent depth selection and classifier features. The normalization
target is the mean real selected-gene depth. All original counts still undergo
input validation. Everything else in the initial specification remains unchanged.
This is a correction to the initial native choice, not threshold tuning against
hashtag labels. The prototype-v1 results and frozen binary remain external.

## Revision 3: public returned-feature coverage

The same public returned table includes an `nAbove2` expression feature, verified
to be the number of selected genes with counts >2. Add its log1p transform to the
native predictors. Extend the neighbourhood sizes to 3,10,15,20,25,50 and
round(sqrt(n_real/2)), sorted/deduplicated; the lane-1 set agrees with the seven
sizes named in the returned data. The dynamic term is an explicit native choice.
Training, coexpression scoring and threshold selection remain unchanged.

## Revision 4: score without training on the cell's label

The paper motivates iterative removal because real doublets are initially
labelled as training negatives. An independent native extension uses the existing
three training folds to score included cells with the model that held them out,
at the selected boosting round. Cells excluded from training use the full-model
prediction, since their labels were not used by that model. This avoids scoring
a cell with a model trained on its own potentially incorrect singlet label.
It also estimates artificial misclassification on held-out artificial cells.

This is an explicit native methodological choice, not a claim about scDblFinder's
implementation. `op iterative-xgb --cross-fit-scores no` retains the previous
behaviour for a controlled ablation. It uses no external doublet labels. Preserve
the v1–v3 results and evaluate this revision on the same matrices.

The existing default is not changed merely because a prototype runs (it changed later:
see the last section). The native
method must be assessed against the measured scDblFinder gap. The full analysis
handoff remains active; motif drafts are preserved externally while this work
takes priority.

## Gap investigation before revision 5: known deviations

The follow-up [gap investigation](../../validation/analysis_layer/NATIVE_DOUBLETS_GAP_20260927.md)
found that the published iterative FPR term excludes previously called doublets, whereas
the original native threshold penalizes calls among all real cells on every pass. Predictor
selection, initial negative-set exclusions and the refitting/stopping schedule also affect
the remaining gap. These findings qualify the original specification; they do not silently
revise the implemented method. Experimental variants and black-box mask transfers remain
diagnostics, and neither numerical parity nor an independently validated replacement is claimed.

## Revision 5: native initialization and iterative corrections

The author requested implementing the identified fixes to close the remaining recall gap.
The selected independent procedure uses no R scores, masks or hashtag labels:

1. Initialize candidate exclusions from the equal-weight arithmetic mean of the largest-k
   artificial-neighbour fraction and the coexpression score's empirical CDF among real cells.
   The CDF uses the fraction of real scores <= the query, including ties. If real coexpression
   is constant, use the neighbour fraction alone. Apply the existing rate/error objective
   for this initial threshold; artificial scores below 0.25 are excluded as before.
2. Retain each unweighted neighbour fraction, only the largest-k weighted fraction, nearest
   distance, the three expression-count predictors, coexpression and the first 19 PCs.
   Remove the extra weighted fractions and mean-neighbour distance.
3. Perform four cross-fitted boosting passes, each with a 100-round maximum and the existing
   three-fold log-loss selection rule. The initialization is not a boosting pass.
4. In every subsequent threshold calculation, compute the false-positive fraction among
   real cells used in that pass's training. Keep all real cells in the loading-rate term.
   Record both fractions and the number of real training cells. The simulated FNR definition
   and 0.25 identifiability cutoff remain unchanged.

`op iterative-xgb --bootstrap no` is an ablation. This initialization is an independent
native extension, not a claim about scDblFinder's internal implementation. Arithmetic and
geometric initializations, shorter first fits, and a combined-fixes-only baseline were tested;
preserve every result. Selection used the existing development captures; confirm second-seed
behaviour and full pipeline propagation before reporting the integrated result. These data
do not become an independent validation cohort merely because another seed is used.

The [completed revision-5 validation](../../validation/analysis_layer/NATIVE_DOUBLETS_FIXES_20260927.md)
records the committed build, both native seeds, all ten matched captures, real four-modality
propagation and remaining HIV/per-capture differences. The pooled T10 precision/recall gap
is closed on these development data; an independently validated replacement is not claimed.

## Threshold-calibration follow-up: revision 5 retained

The author requested threshold calibration next. The
[frozen-score audit](../../validation/analysis_layer/NATIVE_DOUBLETS_THRESHOLD_CALIBRATION_20260927.md)
examines rate uncertainty, error weighting and denominator choices across both seeds,
all ten matched captures and separate HIV production scoring. More permissive policies
exchange precision for recall; no cutoff on either HIV post-QC score vector matches
the full reference's precision and recall simultaneously. The native threshold defaults
and specification remain revision 5. Reference threshold calls and label-informed
attainability bounds remain diagnostics and do not enter the product method.

## Run averaging

`--doublet-runs N` (1 to 25, default 5) repeats the whole revision-5 procedure N times for
each capture and averages each cell's score. Run 1 uses the capture's seed; run k > 1 uses
a seed derived from the capture's seed and k. The threshold rule is applied once: to the
averaged scores of the real cells, the artificial-doublet scores of every run, and the real
cells that more than half of the runs kept in their last training set. The record gives
the number of runs and, for each run, its seed, passes, threshold and call count. One run
is the single-run method of revision 5, with the same scores and calls. No scores, masks
or labels from any reference enter the averaging. The reason for five runs and the
numbers are in [METHODS](../../analysis/METHODS.md#doublets-predicted-doublets-removed-across-modalities).

## Default

The author made `iterative-xgb` with five averaged runs the default of `--doublets` on
10 October 2026, in place of Scrublet. `scrublet`, `supplied` and `none` stay selectable and
unchanged; `--doublets scrublet` gives the earlier default's calls. The default is the
method itself, with no other method behind it:

- A run with no doublet option equals a run with `--doublets iterative-xgb --doublet-runs 5`,
  and the record shows the method and the runs in both.
- A build without the XGBoost option stops before reading any input, with one message
  that names `--doublets scrublet`.
- An input without an RNA modality stops after the inputs are loaded, with a message that
  names `--doublets scrublet` and `--doublets none`.
- A capture with fewer than 100 cells is not scored: its cells are kept, with class
  `unscored` and a NaN score, and the record and the log say so.

The qualifications above still hold: the comparisons are on development inputs, and
neither numerical parity with scDblFinder nor an independently validated replacement is
claimed.

## Cells with no RNA counts

On 11 October 2026 the author changed step 2 of the initial specification for one case: a
called cell with no RNA counts no longer stops the run. Such a cell is set aside before
the procedure starts.

- The cell is kept, with class `unscored` and a NaN score, and is never called a doublet.
- It takes no part in scoring the other cells, in any run: it is not a training cell, not
  a parent of an artificial doublet and not in the threshold rule.
- The other cells go through the revision-5 procedure with run averaging, unchanged. Their
  scores and calls are those of the same capture without the cell, at the same seed and
  expected rate. The expected rate still follows the number of upstream-called cells,
  which includes cells with no RNA counts.
- A capture with fewer than 100 cells that have counts is not scored, by the rule above.
- The record gives `n_unscored_zero_count_cells` for each capture and in total, and the
  log has one line.
- `op iterative-xgb` sets such cells aside in the same way and writes them with score
  `nan`; with fewer than 100 cells that have counts it stops, as it does for a small input.

Counts must still be finite nonnegative integers. A cell with counts but none among the
selected genes still stops the run.
