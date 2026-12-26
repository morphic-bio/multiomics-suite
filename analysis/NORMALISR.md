# Normalisr for high-MOI RNA screens

Select `--method normalisr` to use the CPU implementation of RNA differential
expression from [Normalisr 1.0.0](https://pypi.org/project/normalisr/1.0.0/).
The association stage continues to default to SCEPTRE. Both analyses use the
same cells, fixed guide calls and target definitions. This implementation covers
two modes of the [published method](https://doi.org/10.1038/s41467-021-26682-1).
It requires a build with RapidGLM enabled and runs without Python or R.

```sh
multiomics-analyze association --method normalisr --moi high --modalities rna \
    --input analysis.h5mu --guides guides.tsv --targets targets.tsv \
    --normalisr-mode covariate --out-dir normalisr --threads 4
```

For a high-MOI count experiment with a guide design, use these entries in the
existing analysis section. Count owns the MOI and guide inputs.

```csv
[analysis]
association,yes
association_modalities,rna
association.method,normalisr
association.normalisr-mode,covariate
```

Use separate output directories for a method comparison. Leave the SCEPTRE
preset, draw options and ATAC positive controls off for Normalisr. To select
particular tests, supply `--pairs` with columns `feature`, `target` and `kind`.
The lower-level `differential --method normalisr --modality rna --moi high`
takes either `--pairs` or `--targets`. Set `--guide-calls-column guide_call`
there to match the association stage. Its standalone default is `feature_call`.

## Model and input choices

* Each row of the guide table gives `id`, `target` and `non_targeting` (0 or 1).
  An observation belongs to a target when at least one of its pipe-separated
  guide calls maps there. Its other targets remain present. Guide read counts
  have no role in this step. The controls for a target are all cells without it.
* The suite default for this method, `covariate` (upstream `de(single=4)`),
  fits each target conditional on all other variable target indicators in the
  guide table. These include non-targeting groups and groups outside the list
  of tested targets. A target with the same assignment in every cell is
  omitted from the adjustment set. The `ignore` mode (`single=0`) fits each
  target with technical covariates alone. The two coefficients answer different
  questions when guides co-occur. The suite groups guides by target. Assign
  distinct target IDs to request separate guide indicators.
* The RNA counts layer must contain nonnegative integers. The suite excludes
  all-zero genes from normalization and requires positive depth per cell.
  It computes Bayesian log CPM using the digamma posterior mean and normalizes
  each cell to a million. The technical design includes log depth, the number
  of zero genes, squared log depth and an intercept. A varying `capture`
  column supplies the batch factor unless `--factor-covariates` is specified.
  Numeric columns can be added with `--covariates`. Binary indicators retain
  their coding. Other columns are centered and divided by their population
  standard deviation. Constant automatic columns are recorded and omitted.
* The implementation follows `compute_var(stepmax=1)`, `scaling_factor` and
  `normvar(cat=1, keepvar=True)`. It estimates the cell variance trend from
  standardized residuals across expressed genes with residual variation.
  For the gene-specific weighted projection the exponent is the zero fraction
  divided by the largest gene zero fraction. It preserves variance using the
  upstream power rule. Weighted continuous covariates and the weighted
  intercept, together with the binary factors, enter the association fit.
  Normalization needs at least two expressed genes and some zero counts.
  Select pairs after normalization. Subsetting the count matrix would change
  depth, zero fractions and the variance trend.

## Interpreting the background

The test compares cells with and without the focal target conditional on
the chosen covariates. This high-MOI comparison can be sensitive to differences
in guide burden, capture, cell state or selection into the assayed population.
The analytic p-values assume the model describes the relevant background.
The suite does not recalibrate them against non-targeting guides.

For a screen with controls, inspect non-targeting and genomic control guides
separately. Similar median effects can coexist with different rates of extreme
p-values. A threshold calibrated on one class can be too strict or too lenient
for another. Report the control definitions, the comparison cells, the number
of tests and the tail frequencies for each class. Agreement with a numerical
reference alone cannot establish a screen's false discovery rate.

## Output

The coefficient and its ordinary least-squares standard error are in normalized
expression units. The shared table's `log2fc` and `log2fc_se` columns divide
these by ln(2). Interpret that scale as a normalized coefficient. A raw count
ratio cannot be inferred from it. The statistic is partial R². Under the
linear model the two-sided p-value is the beta CDF at 1 − R² with parameters
df/2 and 1/2, where df is the number of cells minus the rank of the nuisance
design minus one. No draws or fitted tails are used. The common seed option
has no effect on this method.

The suite applies its pair QC and BH adjustment to these p-values. The default
requires seven cells with nonzero RNA counts on each side. Discovery, negative
and positive control families are adjusted separately. A listed pair failing
QC or missing its gene has no adjusted p-value. The grid reports QC failures
in its tally. A QC-passing pair with an aliased target, a degenerate response or
insufficient degrees of freedom is marked invalid and counts as p = 1 for BH.
These explicit failure statuses are suite safeguards. Run records include the
mode, adjustment set, normalization universe size, omitted constants and solver.

## RapidOLS

[SparseDesign](include/msa/rapidols_sparse.hpp) accepts cells by predictors in
the suite's CSR format and optional dense nuisance rows by cell. It handles
signed and fractional predictor values and specializes the all-ones case for
binary guide indicators. Stored CSR values are floats. Accumulation, dense
covariates and responses use double precision. The suite uses OpenBLAS for
dense products and LAPACK for factorizations. Each CSR traversal accumulates
up to 16 responses. The Normalisr caller limits the queued response vectors
per worker to 8 MiB or one response, whichever is larger. That limit excludes
normalization scratch and the model. The design adds no intercept.

[The C++ model](include/msa/rapidols.hpp) consumes the design Gram matrix and
per-response cross-products. In a well-conditioned joint design it factors
the Gram matrix once. For target j, the reciprocal of the jth diagonal of the
inverse gives the residual sum of squares of that predictor conditional on all
others. Multiplying it by the squared coefficient gives the additional sum of
squares explained by the predictor. This avoids deleting and refitting each
column. In separate fits a scalar Schur complement adds each target to a
shared nuisance fit. This is the same algebra as the added diagonal in
[fastBMA getR2_up](https://github.com/lhhunghimself/fastBMA/blob/a03ce6922b0bc8cf007fbc1a46e0a883a74d0251/src/fastBMA.hpp#L2185).
No fastBMA source is included.

The full Cholesky shortcut requires estimated reciprocal condition above 1e−7.
For a poorly conditioned joint fit, each target's reduced Gram matrix is
handled separately. The pseudoinverse drops eigenvalues below 1e−8 of the
largest, matching the reference DE cutoff. The initial cell weight regression
uses a tighter 1e−14 Gram cutoff. The fallback holds one reduced inverse and
the requested response cross-products. It can still be expensive for many
correlated targets. The implementation does not form a dense RNA expression
matrix. It does require a dense square matrix in the number of design columns.

For coefficient-only problems where the Gram matrix would be too large,
the separate C++ [LSQR](https://web.stanford.edu/group/SOL/software/lsqr/)
entry point uses CSR matrix-vector products and O(cells + predictors)
workspace. It starts at zero and returns coefficients, iterations, a convergence
flag and the two residual norms. With r = Xb − y and tolerance t, it checks
‖r‖ ≤ t (‖y‖ + ‖X‖F ‖b‖) or ‖Xᵀr‖ ≤ t ‖X‖F ‖r‖ from the actual iterate.
Here ‖X‖F is the Frobenius norm. Check convergence before using the fit.
LSQR supplies no standard errors, rank or tests. Normalisr always uses the
inferential path described above.

```cpp
#include "msa/rapidols_sparse.hpp"
// predictors is CSR, nuisance is a DenseMatrix and responses is a vector of
// response vectors. Include any intercept explicitly in the design.
msa::rapidols::SparseDesign design(predictors, nuisance, true);
const auto term = design.model().prepare(0);
for (const auto& fit : design.solve_block(responses)) {
  const auto estimate = design.model().test(term, fit);
  // Check estimate.error before consuming the coefficient and standard error.
}
// For a separate wide CSR design containing every required column
auto fit = msa::rapidols::lsqr(wide_predictors, responses.front());
```

This interface is currently internal to the suite. Forming cross-products
squares the design condition number. A general-purpose R fitter would also
need a route to the original design for pivoted QR or SVD, a stated aliasing
policy and an explicit return-object contract.

## Validation

CTest's `normalisr_association` uses a fixed synthetic RNA screen with 192
cells, 24 expressed genes, two guides sharing a target, a correlated untested
target, a negative control and a capture factor. It checks selected frozen
reference values, pair lists, grids, BH families, exclusions, rank deficiency
and one versus two threads. The unit tests also cover known coefficients,
standard errors, partial R² and exhausted degrees of freedom. Sparse tests
compare signed panels to dense fits, LSQR to pivoted QR, and exercise empty
rows, a partial panel, an iteration limit and a 100,000-column singular design.

To repeat the optional full comparison, use the analysis test environment
with Normalisr 1.0.0. The second option adds R with limma.

```sh
python tests/python/test_normalisr.py /path/to/multiomics-analyze /tmp/normalisr-check \
    --reference --r-reference
```

This checks 48 pairs in each mode against the Python package. The R check uses
the package's normalized responses and covariates, then compares the ordinary
unmoderated fits with `stats::lm.fit` and `limma::lmFit`. These checks validate
the implementation on synthetic inputs. They provide no timing, calibration
or biological performance estimate for a screen.
