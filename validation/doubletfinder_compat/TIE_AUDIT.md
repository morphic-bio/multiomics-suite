# Variable-feature tie audit — 13 October 2026

This audit describes implementation `8518ea9`. The subsequent RNG alignment and
adoption of the zero-count variance arithmetic correction are reported in
[RNG_MATCH.md](RNG_MATCH.md); the observations below remain historical evidence.

**The native caller already reproduces Seurat's exact-tie ranking rule.**
The remaining feature substitutions arise because the scores supplied to that
ranking rule are not bit-identical. There is no random tie-generation policy in
this step. This audit does not pass or relax the compatibility acceptance gates.

The production caller is unchanged from implementation commit `8518ea9`.
The audit and documentation are on `feat/doubletfinder-compat-20261012` and are
committed locally only.

## Ranking and score-generation checks

Seurat 5.3.0's MIT `FindVariableFeatures.Assay` orders the unrounded standardized
variances in decreasing order, after excluding zero-mean genes. Exactly equal
scores retain input gene order. Native `features_vst` applies a stable sort to
the same input order. Neither adds jitter, rounds scores, nor draws a random seed.

The test starts with the 384-cell PBMC fixture: initial feature selection, all
six parameter-sweep matrices and the final simulated matrix. It then checks
initial feature selection on the saved full PBMC and CAT-ATAC inputs. No GEX,
ATAC, PCA, UMAP or doublet-calling stages are rerun.

Across **all ten cases**:

- R's ranking applied to the native score vector reproduces the complete native
  selected-feature order, not just its membership.
- R's ranking applied to its own score vector reproduces the saved reference
  feature order.
- R's public `SparseRowVarStd`, given native means and expected variances,
  reproduces every native standardized-variance value exactly: maximum error zero.

Thus the sort and standardized-score arithmetic already agree on identical inputs.
The remaining distinction is in the values being supplied to them.

| Input/stage | Earlier gene in input order | Later gene | R standardized scores, earlier / later | Native scores, earlier / later | Selected by R / native |
| --- | --- | --- | --- | --- | --- |
| PBMC 384, sweep 5 | ENSG00000153820 | ENSG00000250974 | 1.2890793160633001 / 1.2890793160633003 | 1.2890793160633254 / 1.2890793160633254 | later / earlier |
| PBMC full, initial | ENSG00000172014 | ENSG00000123892 | 1.2671727876739718 / 1.2671727876739722 | 1.2671727876740393 / 1.2671727876740393 | later / earlier |
| CAT-ATAC full, initial | ENSG00000153283 | ENSG00000285844 | 1.0671622998935475 / 1.0671622998935475 | 1.0671622998935801 / 1.0671622998935804 | earlier / later |

Each gene pair has the same count histogram, with nonzero counts occurring in
different cells. In PBMC, R's accumulation produces unequal scores and selects
the later gene; native scores are exactly tied and correctly select the earlier
gene. CAT-ATAC has the reverse situation. These are deterministic floating-point
effects, not seed-dependent tie breaking. Sweep 5's recomputed feature list is
unused for scaling/PCA in the DoubletFinder workflow, but remains part of the
strict feature diagnostic.

## Tested alternatives

Rounding native scores to 12, 13 or 14 decimal places repairs the CAT-ATAC
cutoff, but still misses the reference choice in full PBMC and the small
fixture's sweep 5. Rounding both sides makes the selected sets agree in all ten
cases, while changing the original R selection in those two PBMC cases.
Rounding to 15 places does not repair any of the three mismatches.
No rounding policy has been applied to either production caller or reference.

A separate native experiment changes the zero-count contribution to raw variance
from `(n_zero * mean) * mean` to `(mean * mean) * n_zero`, matching Seurat's
arithmetic order. Before that change, 208 and 315 raw variances differ from R on
the small and full initial PBMC inputs respectively, and 488 differ on CAT-ATAC.
With it, **all raw means and variances match R exactly in all ten cases**. The
three feature substitutions above remain. This correction is retained as an
isolated experiment, not applied to the production caller in this audit.

After matching the raw moments, the remaining difference is the independently
implemented loess fit and its evaluation. At the three disputed cutoffs, the
expected variances differ only in their last digits; that is sufficient to change
the subsequent summation's exact equality. Some other, near-singular fits have
larger numerical differences. The sparse-fixture R fits emit near-singularity
warnings; these are retained in the logs. Matching the exact feature selection
therefore requires further work on score generation, not another stable-sort rule.

This feature issue is separate from the large-pK PBMC result. The earlier
controlled substitution of R's feature list, retaining native parent draws and
annotations, still selected pK=0.22. Repairing feature identity alone does not
establish independent-seed statistical acceptance.

## Same-seed repeatability

A follow-up runs the 384-cell fixture twice per tool, with seed 0, the production
default parameters and one computational thread. The native diagnostic executable
draws its own parents; reference parents or features are not supplied.

- Native repeats: all 60 TSV/binary exports are byte-identical, including parents,
  features, scaled matrices, PCs, scores, calls and sweep results. Both choose
  pK=0.05 and call one doublet. Their result records are identical.
- R repeats: all 53 TSV/binary exports are byte-identical. Both choose pK=0.04
  and call one doublet. Result records are identical after excluding elapsed time.
- Across tools with the same numeric seed, none of the 128 final parent pairs
  agree at corresponding draw positions. All six sweep parent arrays differ too.
  R uses Mersenne-Twister with its configured normal and sampling algorithms;
  native uses xoshiro256** with native normal and integer sampling.

Same-seed repeatability within each tested implementation therefore passes.
Same-seed cross-tool equality is not implemented: it also requires matching the
random stream and its consumption, as well as deterministic numerical stages.
The variable-feature tie issue itself is deterministic and is not repaired by
setting a seed. Evidence is in `same-seed/summary.json`, per-run trace directories,
`same-seed/commands.json`, and `logs/same-seed.log` in the external output directory.

## Reproduction and scope

`audit_hvg_ties.R` consumes the saved input/trace manifest and creates fresh audit
outputs. The existing Seurat 5.3.0 package is used under its checked MIT license;
no GPL implementation source is read. Public R statistical functions remain
black boxes. The existing container and libraries are unchanged.

Evidence in the external task output directory:

- `tie-audit-v2/summary.json`, `cutoffs.tsv` and `rounding.tsv`: production-score
  audit, full-precision reference score exports and all alternative-policy checks.
- `tie-audit-manifest.json`: ten cases across three inputs.
- `tie-order-build/receipt.json`: source hash, isolated arithmetic change and
  compiler/linker commands for the experimental feature-only executable.
- `tie-order-audit/`: the same checks with Seurat's zero-count arithmetic order.
- `logs/tie-audit-v2.log` and `logs/tie-order-audit.log`: complete R logs.

All computation used CPU 0 with one BLAS/OMP thread, outside the timing lock.
Administrative inspection/editing/git commands were not all affinitized. No
cloud resource was used. Only the diagnostic script and documentation changed;
the passing production test suites and the failed compatibility gates reported
in [RESULTS.md](RESULTS.md) remain the results of the earlier implementation.
