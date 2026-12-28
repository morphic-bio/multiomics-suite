# RapidGLM analysis-layer contract, revision 2

## Release 1.9.4

The pin is the release `v1.9.4`: commit
`6e31532c5c4de71dd946b78a22565bc4eac44ee9`, tree
`02808e01ff6df161caad8b329428422a357f9dae`. Both
the CPU header interface and the optional CUDA adapter require that
revision. CUDA builds include `adaptive_recount.hpp` alongside the
adaptive planner. Counted binary calibration uses independent pilot
and confirmation seeds and a separate held-out family. See
[high-MOI options](../../analysis/METHODS.md#high-moi-association-options).

Since 1.9.1, `rapidglm::pareto_status()` names two more tails,
`pareto_extended` and `exponential`, and rules have the schema
`rapidglm-pareto-v2`. The adapter trains its rule in the same run, so no saved
rule crosses versions. Since 1.9.3, effect fits run on the GPU whenever null
fits do. The adapter sets the fit modes itself and writes the number of effect
fits on the GPU and on the CPU to the run record.

1.9.4 changes no interface that the adapter uses. It corrects the design that a
CUDA build could use when one process runs several tests with different designs,
and it uses the AVX2 routines for weighted products and inverses in every build.
With the compiler options of this suite the results of the CPU build are the same
to the last bit.

## Historical pin after 1.7.0, 19 December 2026

The pin is an untagged revision of the main branch, four commits after the
release `v1.7.0`: commit `437a25b49f7bfc2079e10cbf6f7dc5a55d564a71`, tree
`e9b9a070e4b14b694443468e8897b3d1bdc1889d`. The library's version string is
still 1.7.0 and its changelog lists these changes as unreleased, so the
manifest's tag is null and run records give the tag as `untagged` beside the
revision. A release build needs a RapidGLM release that contains this revision.

What changes in the code the adapter compiles (`rapidglm.hpp`, `tiles.hpp`):

- `SceptreOptions::reuse_draws` is an optional value. Left unset, the library
  shares draws by target where it can; its default fit check is the KS check
  and it runs no confirmation draws. The adapter sets `reuse_draws`, the fit
  check, the confirmation draws, the screens and the early stop on every call,
  so this layer's settings are those of the previous pin: strict fit check,
  independent draws and confirmation by default, and SCEPTRE's settings with
  `--association-compat sceptre`.
- Numerical corrections: extreme fitted skew-normal p-values by direct
  integration where subtraction loses precision; the Poisson boundary check in
  warm-started negative binomial fits; Gaussian residual degrees of freedom
  from the fitted rank; zero-weight aliased terms in contrasts; explicit sparse
  zeros in size factors; undersized listed testing families are rejected.
- The optional CUDA backend is not compiled: the adapter links the header-only
  CPU target.

The licence and attribution files are unchanged. Checked against a build of
the same revision of this layer at v1.7.0, one thread: the regulatory and
perturbation stages of two 20M-read DMSO1 runs and the association stage of
one give equal tables and arrays. Six association runs on the full-depth DMSO1
unit (RNA and accessibility; default settings, positive controls, and
`--association-compat sceptre`) give equal tables but for the p-values of 4 to
7 of the 36 or 39 pairs in each of the four discovery tables, all below 1e-6,
which differ by 5e-13 to 3e-8 (relative); coefficients, standard errors,
statistics and the tallies are equal. The first numerical correction above is
the one that concerns such p-values. The 40 analysis test suites pass. The
1.6.0 changes below remain the description of the adapter's behaviour.

## Release pin 1.7.0, 22 November 2026

The pin is the release `v1.7.0`: commit
`bcc4f3a3d78d5d7cb0d666a3a52a49a1d7e556ca`, tree
`a7eedc05812025c40c8cc7a9b9989668ff586393`. The release extends `reuse_draws`
to low-MOI permutation resampling. The option is off by default and this adapter
does not enable it. The adapter compiles `rapidglm.hpp`, which includes the
changed `workflows.hpp`, and `tiles.hpp`. With `reuse_draws` off, the changed
code selects the same random streams as 1.6.1. The only other compiled change is
the version string. The licence and attribution files are unchanged. Replays of
the PBMC default stages, four compatibility cases, the four DMSO1 association
pairs and the 35 analysis test suites give numerically identical tables and
arrays to the build at v1.6.1. The 1.6.0 changes below remain the description of
the adapter's behaviour.

## Release pin 1.6.1, 21 November 2026

The pin is the release `v1.6.1`: commit
`c9a061e0f009e55b509cde332d2e95aabc441154`, tree
`9a437edfacf997a9290edc4ec02b79ce3ff951e9`. Its changelog states that the
numerical code and results are those of 1.6.0; the release adds cis-QTL mapping
to the C interface and the R and Python packages (C API version 5) and a
benchmark of the CRT null-draw steps. None of these is compiled or used by this
adapter, which links the header-only target and includes only `tiles.hpp`. The
source files the adapter compiles differ from 1.6.0's only in the version
string. Fresh validation of unchanged outputs is pending. The 1.6.0 changes
below remain the description of the adapter's behaviour.

## Release pin 1.6.0, 6 November 2026

The pin is the release `v1.6.0`: commit
`9c22070b60dc5c9a1839c6914155c4ea6931beba`, tree
`09c5124df28d5af787fa8844de6ce6eefa4f5dfb`. Contract revision 2, portable
checked solves and the strict association policy below are unchanged. The
1.6.0 changes that reach this adapter:

- **Null start.** With NT controls and the SCEPTRE null, a pair's null now starts
  from the response's all-cells reference and is refined to the cold fit's
  convergence criteria. The suite's default null is `direct`, so the default
  association is outside it. `--null-start cold` gives the earlier nulls; the
  record states `null_start` and `null_start_used`.
- **Batch scoring** of high-MOI CRT pairs is on; its records are those of the pair
  pipeline bit for bit. RapidGLM uses it only without sequential screening and
  early stopping, so the suite's defaults keep the pair pipeline.
- **CRT sampler.** `hazard` is now RapidGLM's default; the suite already passed it.
- **Special functions and division policy.** `log`, `log1p`, `exp`, `digamma` and
  `trigamma` are RapidGLM's own kernels, the same bits on every path; the default
  division policy is `slow`. Fitted values can change in their last bits against
  1.4.0-dev.2. The record states the resolved `division`; the environment variable
  `RAPIDGLM_DIVISION` selects `fast`.
- New bulk-DE, edgeR and QTL workflows are not enabled by this pin change.

## 1.4 development pin, 19 October 2026 (superseded by the release pin above)

The candidate pin is public `v1.4.0-dev.2`, commit
`751835673bb1a62162b6c74b6b8cbfe52a22fbe9`, tree
`573c196df83b0d023677aa11b022a21fed092dee`. This is the upstream 1.4 code,
explicitly a prerelease; there is no published stable `v1.4.0` tag at preparation.
Source selection is recorded in the upgrade review. Contract revision 2 and
portable checked solves (`RAPIDGLM_LAPACK_SOLVES=OFF`) remain unchanged.

Every production SCEPTRE-method entry point uses RapidGLM, including the
association stage called by `count` and `screen`. Association explicitly passes
`--fit-check strict`: the null-fit KS check alone cannot accept a fitted tail.
The fit must also pass the observed-side tail check. A sound fitted tail beyond
the final budget's reach receives automatic confirmation at
`10*(last_budget+1)-1` total draws: 199,999 for budgets 499, 4,999, 19,999.
A rejected fit uses the empirical p-value. Positive-control families retain
their fixed budgets with no approximation, sequential screen or early stop;
their confirmation count is zero. Resolved child records are authoritative for
the numerical options; the parent summary also records the strict policy.
No family, pair/cell QC, significance cutoff, negative-control group or seed
changes. Explicit lower-level `differential --fit-check ks` and
`--confirm-draws 0` remain available for historical replays only.

The previous pin already defaulted to strict checking and automatic
confirmation. The upstream perturbation, model, resampling and linear algebra
headers are unchanged from 1.3.0. The 1.4 bulk-DE changes do not affect this
adapter's `pseudobulk-nb`: it uses aggregation followed by regression, not
`bulk_de`. New edgeR and QTL workflows are not enabled by this pin change.
Existing scientific evidence keeps its original 1.3.0 labels. The R SCEPTRE
script remains an independent reference comparator, never a runtime dependency.

## Release pin, 11 October 2026 (superseded by the development pin above)

The pin is the release `v1.3.0`: commit
`5a60a09f5af42ae0dacf4df564d7d59ce646c489`, tree
`795b32bdb50b22fff7168e2bc6c0983029f2eadb`. Its library sources (`include/`,
`src/`, the build files, bindings and tests) equal `v1.3.0-dev.1`; the two
tags differ in the changelog, the README, four documents, the validation
records and one added validation script. Results are therefore unchanged, and
only the identity fields of records (`rapidglm_tag`, `rapidglm_revision`, the
build identity) differ. The interfaces and numerical backend contract remain
revision 2. Cloud qualification is pending. The section below describes the
development pin it replaces; what it says about the association test holds
for the release.

## Development pin, 10 October 2026 (superseded by the release pin above)

The pin is the development release `v1.3.0-dev.1`: commit
`c28a7a93694a4083b24f1c1277b67d9d487884dd`, tree
`57875642ff0e65de4fffd891574f5bdb0b3bcffd`. Its changelog confines the changes
to the perturbation workflow (`sceptre`); regression, differential
accessibility and pseudobulk are unchanged. The interfaces and numerical
backend contract remain revision 2. What changes in the association test:

- A pair's random stream is keyed by the seed, its response and its target
  (`stream_keys`, default `identity`), no longer by its place in the list.
  The adapter passes the feature names as the response IDs.
- Adjusted p-values are computed over the pairs that pass pair QC
  (`adjustment_family`, default `tested`); a pair that fails pair QC has no
  adjusted p-value.
- Targets and responses can be requested without a list of pairs
  (`sceptre_pair_qc`, `sceptre_grid`): the pairs that pass pair QC are tested
  and the others are counted by target and kind.
- `stream_keys position` with `adjustment_family listed` reproduces the tables
  of `v1.2.0`; the adapter exposes both options (`--stream-keys`,
  `--adjustment-family`).

For the association test this amends two rules of the output contract below.
The adjusted p-values are the library's, within the family the user selects;
the adapter no longer adjusts the declared family itself, and with the listed
family it gives the library the family's size when a listed pair names a
feature that is not in the object. A request without a list (`--targets`)
keeps a row for every pair that passes pair QC, not for every requested pair;
the others are counted by target, kind and reason in `tables/ID.tally.tsv`.
Regression, differential accessibility and pseudobulk keep both rules.

It was a development release. The section below describes the release pin
it replaced.

## Release pin, 8 October 2026 (superseded by the development pin above)

The pin is the release `v1.2.0`: commit
`1af779c3b9ba07856f11f92b57042e3fc87615a2`, tree
`2837d6efda9a669c7e3f6dbd3fe0c90bf3ab9610`. Its library sources (`include/`,
`src/`, the build files) equal `v1.2.0-dev.1`; the two tags differ in the
changelog, the README, documents, validation records and one validation
script. Results are therefore expected to be unchanged, and only the identity
fields of records (`rapidglm_tag`, `rapidglm_revision`, the build identity)
differ. The interfaces and numerical backend contract remain revision 2. The
section below describes the development pin it replaces.

## Development pin, 7 October 2026 (superseded by the release pin above)

The author explicitly approved `v1.2.0-dev.1` for the next cloud validation.
The annotated public tag resolves to commit
`9bc218b088081ee2813f832c7e9469445747b73e`, tree
`fd098412407a2668b7d091a4c762357bb8450000`. It supersedes the source pin below;
the interfaces and numerical backend contract remain revision 2. This is a
development release, and cloud qualification is pending. The 1.1.0 evidence
below is preserved as baseline evidence, not relabelled as a 1.2.0 result.

The tagged changelog records solver refinements and changes in the final digits
of estimates; flat dispersion likelihoods can produce larger changes. The
comparison checks test families, validity, discoveries and numerical agreement,
and reports changed diagnostics separately. The suite's `pseudobulk-nb` method
uses `aggregate_pseudobulk` followed by regression tests, not `bulk_de`, so the
release's changed `BulkOptions::legacy_cooks` default does not add Cook's-distance
filtering to that method. Portable checked solves remain selected with
`RAPIDGLM_LAPACK_SOLVES=OFF`.

Builds, numerical regression checks and the seven repeated 2M benchmarks run
on the dedicated cloud instance. Full-depth runs follow successful cloud gates;
the original-package comparison outputs keep their original provenance.

## Release integration, 6 October 2026

The 1.1.0 end-to-end runbook and the author's implementation decisions authorize
this revision. It supersedes revision 1 below for the current composition;
historical validation statements below continue to describe their original pin.

- Public source: `https://github.com/morphic-bio/rapidglm`, tag `v1.1.0`.
- Commit: `965d82887af12985b1bea7ceba019c6f36a6226a`.
- Tree: `90f8acc39a13b34fdb6ada5244c46075401ade70`.
- MIT, C++17, header-only `rapidglm` target, privately linked to `msanalysis`
  inside the composed binary. No runtime R/Python or external statistics process.
- Checkouts are isolated, clean and verified against the manifest. The author's
  development checkout is read-only and is not the source of the public release
  pin. The public tag and full commit are checked independently.

The existing regression, differential-accessibility and pseudobulk interfaces
remain in use. Association count responses use `CountMatrix::from(SparseCSC)`;
non-count families retain `SparseCSC`. This conversion preserves the existing
exact-integer check below 2^24 and does not densify the matrix. Cell/feature order,
full-assay depth, explicit guide calls and the no-second-cell-QC policy remain
unchanged.

The first unchanged-method fixture exposed a release 1.1.0 DA edge case: the
batch workflow calls `likelihood_ratio` for a rank-deficient alternative, and
the new effective-rank check throws instead of returning an invalid row.
`analysis/src/rapidglm_da.hpp` therefore composes the public `fit`,
`likelihood_ratio` and `adjust_pvalues` APIs: LR is called only for regular fits
whose alternative increases rank. Failed fits keep their diagnostics and p=NA,
remain in the BH family and do not abort unrelated peaks. Both the explicit DA
command and peak markers use this adapter. No numerical fitting or inference
formula is reimplemented, and the release pin is unchanged.

### Association options

`analyze differential --method sceptre` invokes RapidGLM's native association
implementation. It does not invoke the external SCEPTRE program. Every option
below is resolved into the run record:

| Option | Suite default and meaning |
|---|---|
| `--fit-check` | `strict`; `ks` is an explicit compatibility choice |
| `--confirm-draws` | Release default, ten times `(last budget + 1)` minus one; zero when approximation is disabled; explicit 0 disables confirmation |
| `--screen` | 0.02, the release's empirical first-stage screen |
| `--sequential-screen` | yes, as approved by the author |
| `--early-stop-p` | 0.002, as approved by the author; use 0 for fixed-budget families |
| `--crt-draw` | hazard; records `crt_draw_used=thinned` when AES instructions are unavailable and `not_used` for permutations |
| `--null-start` | refine, the 1.6.0 default; applies only with NT controls and `--null-model sceptre` (`null_start_used` records `not_used` otherwise); `cold` gives the nulls of releases before 1.6.0 |
| Shared draws | Disabled: independent per-test draws; shared screening is also disabled |
| `--effect-fits` | significant, the release default; all/none can be selected explicitly |
| `--sampler-cache-mb` | 4096; a memory limit, not a scientific parameter |
| `--null-model` | direct, retaining the suite's existing default; `sceptre` remains explicit |

The approved small-family policy is selected with `--sequential-screen no
--early-stop-p 0 --approximation no` and an explicit final budget. M2 will choose
that policy automatically from the declared family size; M1 exposes it through
the existing differential command. MOI, controls, covariates, seeds, budgets,
integration and pair kinds retain the explicit contracts below. Association
tables now retain the engine's nonzero treatment/control counts as well.

New release defaults can change association results: screen/early stopping,
strict tail checks, confirmation draws, hazard RNG streams and deferred effect
fits are recorded differences. Existing regression/DA/pseudobulk outputs are
compared against the preserved working binary, and association outputs against
the release CLI with the same resolved settings. Neither comparison equates the
native implementation with external SCEPTRE.

### Checkpoints and numerical backend

`--checkpoint-dir` wraps the pinned release's `rapidglm::cli::sceptre_tiled`
helper from `src/tiles.hpp`. This is a private source interface tied to this
exact commit, not an installed public header guarantee. The engine owns task
ordering, raw tile serialization, null reuse, adjustment and deferred effect
fits; the suite supplies the data, options and a fingerprint. No engine code is
copied. CMake exposes this source include directory privately to `msanalysis`.

The fingerprint includes input and pair-file SHA-256, build identity and
scientific command options. Output location and thread count can change on
resume. The engine's plan fixes the tile sizes; incompatible inputs/options are
rejected. Repeating the invocation reuses complete tiles and replaces incomplete
temporary files. A fresh output directory is required for an already completed
analysis, while the same checkpoint directory can be reused. Only one invocation
may write a checkpoint directory at a time. M2 connects this to `count --resume`.

The build forces `RAPIDGLM_LAPACK_SOLVES=OFF`, using the release's in-house
triangular solves. The linked thread-safe OpenBLAS remains pinned, with one
internal BLAS worker during statistical fits. No CPU-kernel override is selected.
The hazard sampler's runtime AES availability and actual fallback are recorded.
After the author reauthorized one cloud instance on 6 October, the release
adapter and standalone CLI produced identical fixture records on an Intel
Xeon 6975P-C at 1/4/16 threads with `OPENBLAS_CORETYPE` unset. Local validation
is recorded separately from this hardware check.

The downsample validation report is
[`RAPIDGLM_1_1_0_DOWNSAMPLE_VALIDATION_20261006.md`](../RAPIDGLM_1_1_0_DOWNSAMPLE_VALIDATION_20261006.md).
For CAT-ATAC, the explicit validation input retains single-target cells from
the suite's own guide calls. It disables the engine's additional assignment QC,
which otherwise keeps only single-guide cells, so multiple guides to the same
target are retained. This is an explicit test setting; M2 still owns automatic
design-driven orchestration.

M1 qualification requires unchanged-method comparisons, exact standalone
association record parity on a fixture and Gasperini tier 1, and two clean builds
with identical executable hashes. Gate evidence is recorded separately; this
contract does not by itself declare any gate passed.

## Historical revision 1

Date: 2026-09-27. **Status: author approved in this session on 2026-09-27.**
Approval: "Approve this contract and proceed" (contract commit `5fa4918`).
This records the API actually present at the pin below, including its limitations.
It does not declare the upstream API frozen or Gate G4 passed. The continuation
runbook requires author confirmation before Phase 4 is wired into production.

## Pin and linkage

Read-only source: `/data/rapidglm`, branch `feat/engine`.
Commit: `56a1561c6ef816207ef64373e77ac529fb655e63`.
Tree: `ab55c21cc10af57e9cca4f7e55163b507836602e`.
MIT licence, copyright 2026 Ling-Hong Hung. Source inspected:
`include/rapidglm/{model,inference,sparse,resampling,workflows,rapidglm}.hpp`,
`docs/CLI.md`, `CMakeLists.txt`, and `validation/STATUS.md` at this commit.

The pin lives under `analysis_components.rapidglm` in
`compatibility_manifest.json`. It is deliberately separate from `components`:
the latter enumerates the already composed STAR binary's runtime prerequisites,
and STAR does not yet consume this analysis layer. Adding an unlinked dependency
there would invalidate the existing composition. Phase 9 must explicitly move
or include this pin when it changes that composition.

The engine is **header-only**, C++17. In a pinned source build use its CMake
target `rapidglm`; the installed package exports `rapidglm::rapidglm`. Link that
target privately into `msanalysis`; no copied engine code and no R/Python runtime.
The target carries Boost >=1.65, LAPACKE, LAPACK/BLAS and optionally OpenMP.
The dependency is enabled with `MSA_WITH_RAPIDGLM=ON` (default). Configuration
resolves a checkout of the exact commit (not a moving development HEAD), verifies
its tree and absence of tracked edits, and fails on mismatch.
Do not check out, tag, or edit the author's working repository. A tag can replace
the descriptive version only if it resolves to the recorded commit.

## Layout, identity and ownership

| Input | Layout and ownership |
|---|---|
| `SparseCSC responses` | Logical **cells × features**, one compressed column per feature. `rows=n_cells`, `cols=n_features`. |
| Seam `Responses::feature_by_cell` | CSR **features × cells**, obtained by sparse transpose of AnnData's cells × features CSR. Its arrays are the CSC structure above; its shape must be swapped when constructing `SparseCSC`. |
| CSC storage | `column_ptr` and `row_index` are `std::vector<std::size_t>`; `values` is `std::vector<double>`. Row indices within a column must be sorted and unique. No implicit deletion, duplicate summation, or missing values at the API boundary. |
| Native storage | `int64_t` pointers, `int32_t` indices, float32 values. Validate nonnegative/in-range indices and dimensions before checked conversion to `size_t`; widen values to double. No pointer reinterpretation or zero-copy claim. |
| `Matrix design` | Dense **cells × covariates**, row-major `std::vector<double>`; intercept is explicit. Finite values only. Covariate names and factor reference levels accompany the run record. |
| Offset | Optional per-cell double vector in `FitOptions::offset`, additive on the link scale. Empty means zero. Same rows, weights and offsets for null and alternative fits. |
| Guide assignments | CSC **cells × guides**, fixed binary calls 0/1, aligned exactly to response cell IDs; raw guide UMI counts are not assignments. |

All public RapidGLM structures own their vectors. The adapter constructs owned
buffers, passes const references during the synchronous call, and can release
them on return. It never shares mutable scratch between workers. The engine may
materialize a single feature's dense response per active worker; the adapter must
not densify the complete count matrix. Count data already rounded in float32
cannot be made exact by widening: pseudobulk conversion must reject input counts
whose exactness cannot be guaranteed and keep aggregation sums in double.

Match cell IDs, guide IDs, feature IDs and covariate IDs explicitly before calls.
No intersection or row reordering without recording it. Refuse missing or duplicate
IDs and incomplete covariates. Factors use a recorded reference level and omit one
column with an intercept; no unrequested formula interpretation. The existing seam
builds numeric covariates and `log(max(total_count,1))` from full-assay raw counts.
Do not calculate depth from a target-only response subset. Record the depth source,
log base (natural), floor (1), and any centering/scaling.

## Entry points and statistical meaning

1. `regression_tests(design, responses, options, coefficient, lr, threads)`.
   Families: `negative_binomial`, `poisson`, `binomial` (logistic), `gaussian`.
   `coefficient` is zero-based. `lr=false` requests a two-sided Wald test;
   `lr=true` removes exactly that design column for a nested LR comparison.
   Use `ridge=0` for ordinary inference. NB defaults to ML dispersion; any
   fixed/moment/shared/trend strategy must be explicit and recorded. Do not
   label NB log-link coefficients as Gaussian mean differences or logistic
   log-odds ratios. Ordinary LR rejects coefficient-boundary fits.
2. `aggregate_pseudobulk(counts, unit, units)` then `regression_tests` with NB.
   `unit` is a zero-based unit ID per cell; all units must contain cells. Units
   are biological replicate × group, optionally stratified by cell type. The
   dense design and offsets now have **one row per unit**, never one per cell.
   Record unit membership, replicate pairing, raw library totals and the exact
   offset vector. Initial offset convention: natural log of positive full-assay
   pseudobulk library totals. Normalization/size-factor alternatives are explicit
   options, not a claim of edgeR or DESeq2 equivalence. Reject zero-depth units
   and comparisons without biological replication.
3. `differential_accessibility(covariates, peaks, group, options, threads)`.
   This fits **`group ~ intercept + log_depth + other_covariates + peak_count`**,
   comparing it to the common model without that peak by LR. `group` is 0/1;
   it is the response, and a peak column is the tested predictor. The API does
   not binarize peak counts automatically. Pass raw nonnegative peak counts
   by default and record the transformation; binarization, if requested, is
   explicit. The effect is a log-odds coefficient per count, not log2FC.
   `log_depth` uses the total counts across all input peaks before feature
   selection. A fragments-depth alternative must be explicitly named.
4. `sceptre(design, responses, assignments, guides, pairs, qc, options)`.
   `Guide{id,target,non_targeting}` is in assignment-column order;
   `Pair{response,target,kind}` uses zero-based response indices, target names,
   and separate discovery/negative-control/positive-control testing families.
   No-call cells must not become non-targeting controls. Retain requested pairs
   whose feature is absent as `missing_feature` adapter rows outside the API.
   Record gene/guide identifier mappings and the complete ordered pair list.

### SCEPTRE options

Pass and record every resolved `SceptreOptions` field, including
`high_moi`, `nt_controls`, `crt`, `cell_qc`, `assignment_qc`, `integration`,
`min_nonzero`, `alpha`, `bonferroni_adjustment`, `model`, `resampling`,
`parallel_draws`, `parallel_pairs`, `warm_start_effects`, `threads`, and
**`null_model`**. The initial choices are low MOI, explicit NT controls,
permutations, union-of-guides integration, `min_nonzero=7`, BH and alpha 0.1.
High MOI requires complement controls; CRT must be selected and recorded.
The caller must declare MOI/control semantics rather than infer them from labels.

The analysis layer has already performed per-sample QC, so set `cell_qc=false`
and supply the frozen retained cell universe. This prevents the engine's
default fixed `max_mito=0.2` and depth-quantile trimming from silently applying a
second filter. Keep assignment QC enabled unless the author explicitly supplies
an already curated assignment universe. Keep the pair minimum-nonzero check.
Any supplied mitochondrial QC is a fraction (0–1), not the analysis percentage.

`null_model=FitMethod::direct` is the default. It fits full NB ML when NB/ML
is selected and uses nuisance-projected scores.
`FitMethod::sceptre_null` is an explicit compatibility option: Poisson
coefficients/means, conditional NB ML dispersion and the documented SCEPTRE
score. It requires NB, ML, no ridge and no null NB warm start. Effect log2FC and
SE still come from a separate direct fit. It does not reproduce SCEPTRE's
resampling/tail policy or imply identical p-values.

Initial resampling choices follow the engine: cumulative budgets
`[499,4999,19999]`, two-sided, approximation enabled with empirical fallback;
record actual draws and approximation use on every pair. Explicit empirical
mode uses the final budget. Forward the analysis seed to `resampling.seed`
(including seed 0); never retain the engine's default seed 1 silently.

## Output schema and diagnostic limitations

Store the same full tables as TSV and column arrays under
`uns['analysis']['differential'][test_id]`, with method/options, modality, feature
universe, tested coefficient, group direction and contract/pin metadata.
Do not restrict this statistical table to top markers. Standard columns:
`feature_id`, `feature_name`, `group`, `target`, `coefficient`, `standard_error`,
`statistic`, `p_value`, `p_adj_bh`, `log2fc`, `log2fc_se`, `test_valid`,
`fit_status`, `coefficient_boundary`, `theta_boundary`, `rank_deficient`,
`separation`, `iterations`, `diagnostics_available`.

For `FeatureTest`, take the coefficient and SE from `fit` at the tested column;
LR `TestResult::estimate` and SE are NaN. Retain convergence/boundary/separation
from `FitResult`, including the distinction between `converged` and
`converged_boundary`. `ok()` alone does not establish valid inference.
Count-family log2FC is coefficient / ln(2) and its SE comes from the valid
log-link effect test. Gaussian/logistic log2FC columns are missing by design.
Retain a flagged boundary coefficient as an iteration diagnostic, never label
it a finite MLE. The API does not return the reduced fit's full diagnostics;
record that limitation separately from alternative-fit status.

**Pinned-API limitation requiring sign-off:** `PairResult` does not expose full
null/effect `FitResult`s, raw coefficient/SE or individual boundary/separation
flags. Carry its `status` verbatim (`failed_pair_qc`, `null_*`, `propensity_*`,
`invalid_score`, `ok`, `ok_effect_boundary`, `ok_effect_fit_failed`) and its
counts, draws, approximation, p/q, log2FC and SE, `sceptre_mean_ratio` and
`mean_ratio_log2`. For count families only, a finite valid log2FC and SE can be
converted back to log-link coefficient and SE with ln(2). Detailed unavailable
diagnostics are **missing**, with `diagnostics_available=pair_status_only`;
they are never encoded as false/converged. A richer API must be added on the
engine side if full diagnostics on each pair are required. No duplicate fits
are proposed merely to reconstruct unavailable diagnostics.

Engine adjustment includes failed features with p=1 in the denominator.
Preserve all requested rows, including invalid/missing features; an adapter
inserting missing-feature rows must adjust the complete declared family with
`adjust_pvalues`, not shrink the denominator. Separate testing families match
the pair kinds. Missing raw statistics stay missing, TSV `NA`, JSON `null` and
HDF5 numeric NaN; adjusted values follow the declared failed-test policy.
If Bonferroni is explicitly selected, name the column accordingly, not `p_adj_bh`.

## Errors, threads and provenance

Malformed dimensions, nonfinite design, invalid CSC, invalid guide calls or
unknown pairs are execution errors: propagate the engine's exception with test
context and return nonzero. Workers capture and rethrow exceptions after joining.
Fit failures are scientific result rows, not execution exceptions or silently
dropped features. Publish the statistical table only after a complete call.

Use the single analysis `--threads` budget; do not nest an external worker pool
around RapidGLM's pool. Require a thread-safe BLAS implementation and one internal
BLAS worker (`OPENBLAS_NUM_THREADS=1` for the validated pthread OpenBLAS build).
The engine audit found its previous serial OpenBLAS build unsafe for concurrent
callers; a thread-count environment variable alone does not make that build safe.
Record compiler, BLAS/LAPACK identity, OpenMP, seed, thread count, sorted feature
and pair order, null model, all fit options, pin, contract revision, inputs and
checksums. The upstream scientific tables are identical at 1/2/8/16 threads on
its measured panels for a fixed seed. This is a validation observation, not a
cross-platform or arbitrary-BLAS guarantee. Test the adapter independently.

## Validation at the pin; G4 remains open

`validation/STATUS.md` explicitly says the runbook is not fully qualified and
the API is not frozen. The current storage receipt reports 44 C++ cases, nine
CLI cases, sanitizer builds and an external consumer passing. These do not clear
the retained calibration failures or turn proposed thresholds into approved ones.

- G3 retains the known-propensity Poisson CRT KS failure in original E1.
- G5 retains the original dense-null S6 alpha=0.01 upper-bound failure;
  later extensions do not erase it.
- Public S2 (Gasperini K562, high MOI): 13 vs 11 discoveries, Jaccard 0.846
  against the proposed 0.9. Optional SCEPTRE null fitting does not clear it.
- Complete matched negative-control panels and clean-host timing qualification
  remain open. Shared-host timings are diagnostic only.
- Existing analysis Wilcoxon marker evidence is
  `validation/analysis_layer/evidence/T1_markers.json`. It is not evidence that
  the new regression adapter or T2/T3 biology checks have passed.

Before G4 passes: author signs off this contract (including coarse pair
diagnostics or a revised API); implement and test the adapter at the frozen pin;
recover T2 PD-L1 and T3 target effects with every failure retained; record matched
Signac/SCEPTRE 0.99.0 timings. No engine-side changes are made by this repo.

## Revision and approval

Any change to pin, signature, layout, index/value type, ownership, inference
semantics, QC universe, output diagnostics, threading or determinism requires a
new contract revision and rerun of affected adapter checks. A new pin alone is
not proof of compatibility. Author approval: **granted 2026-09-27**, including the
coarse pair-diagnostic limitation. API freeze/tag: **not
declared**. Standalone analysis linkage: **implemented**; biological G4
qualification remains separate. Linkage inside composed STAR: **not enabled**.
