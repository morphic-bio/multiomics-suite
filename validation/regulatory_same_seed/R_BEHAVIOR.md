# Regulatory compatibility reference

Reference environment: R 4.5.0, Signac 1.15.0, chromVAR 1.30.1,
Seurat 5.3.0 and SeuratObject 5.2.0. The four package licences were checked
before inspecting their MIT implementations. R, RcppArmadillo, nabor,
motifmatchr, TFBSTools and qlcMatrix were treated as black boxes: public calls,
formals and observed outputs only. No implementation from those packages is
incorporated here. The export scripts record the R session used.

## Motif matching and activity

The reference obtains the peak sequences in peak order. GC bias is the number
of C or G bases divided by the full sequence length. Ambiguous bases therefore
remain in this denominator. The four background frequencies used for motif
matching are the pooled A/C/G/T counts, divided by their sum; ambiguous bases
do not contribute to that denominator.

The reference reads JASPAR count profiles, converts them with
`toPWM(type="log2probratio", pseudocounts=0.8, bg=bg)`, and calls
`matchMotifs(pwm, seqs, bg=bg, p.cutoff=5e-5)` on both strands. This is
deterministic. The native scanner still quantizes log odds and computes a
discrete tail; its threshold arithmetic is not claimed to reproduce
motifmatchr. Its explicit maximum-score policy allows matches to short
profiles whose requested tail is unattainable. A precomputed match matrix
isolates background sampling and deviations from this scanner difference.
An exhaustive public-call check on five short JASPAR profiles uses all
7- or 8-base words with ambiguous flanks, so the exact-length boundary cannot
explain a difference. At uniform background and P=5e-5, FOXL1/FOXO6 each match
the same two strand-related words in both tools. R additionally accepts two
words each for HOXA5, ZBTB17 and HSF5 that the native strict-tail scanner
rejects. The corresponding counts are 7 versus 5, 5 versus 3, and 8 versus 6.
Public `out="positions"` calls confirm those extra hits lie wholly inside
the word and do not use its ambiguous flanks. Enumerating the exported PWM's
forward scores gives probability 4/65,536 (6.1035e-5) at or above each extra
hit's score, whereas native retains a 3/65,536 (4.5776e-5) tail. Thus R's
observed selection includes the next score tier across the requested 5e-5
boundary in these examples. This isolates a threshold-selection difference
without a genome or random draws; it does not establish one correction for every motif/background.
`export_short_words_reference.R`, `scan_words_probe.cpp` and
`check_short_words.py` retain this diagnostic.

Public `toPWM` calls with unequal column totals confirmed the columnwise
formula `(count + 0.8 * background) / (column_total + 0.8)` before log odds,
to 5e-15 in the exported values. A four-position profile also exposed a
scanner boundary difference: motifmatchr detected the consensus in a longer
sequence but not in a sequence of exactly four bases. Independent scanning
is therefore measured separately from score arithmetic.

`set.seed(seed); getBackgroundPeaks(counts, bias=gc)` uses 50 iterations,
50 bins per coordinate and Gaussian width 0.1. Every peak must have positive
total accessibility. The two covariates are `log10(rowSums(counts))` and GC.
After calculating their sample covariance and Cholesky factor, the procedure
transforms the uncentred covariates by the inverse lower factor. It lays out
a rectangular grid over the transformed ranges. The first coordinate is the
outer grid index and the second the inner index. Each peak joins its nearest
grid point. Candidate weight is a Gaussian function of distance between bins
divided by the number of peaks in the candidate bin.

Exactly equidistant grid points are a remaining exception. Public `nabor::knn`
calls on grids of size 2, 3, 4 and 50 show tie choices that differ from the
native coordinate rounding rule. `export_grid_ties_reference.R` records those
queries and choices without inspecting nabor source. The biological checks
establish equality of their complete background matrices, not a universal
equivalence of nearest-grid tie resolution on other inputs.

The stream is the session's Mersenne-Twister stream. Occupied bins are visited
in ascending order, peaks in original order within each bin, then iterations
within each peak. Each draw uses one uniform through chromVAR's alias sampler.
Alias construction and its equal-weight ordering were established through
calls to the MIT package's helper; they are not R's `sample.int` algorithm.
The independent native implementation also reproduces the observed two-way
accumulation of the normalization sum. `export_background_reference.R`
exercises many populations, weights and seeds and observes the next uniforms.
Singular covariance and zero-accessibility peaks are errors in this mode;
the native default's regularization remains separate.
Signac's MIT `RunChromVAR.ChromatinAssay` wrapper removes zero-count peaks
before calling these chromVAR functions. The native compatibility value does
not implement that wrapper preprocessing; matching the wrapper requires its
positive-count subset as input. The HIV probes explicitly make that selection.

`computeDeviations` uses each peak's share of total counts as its expectation.
For a motif, expected counts are the sum of those shares over matching peaks,
times the cell's depth. The uncorrected deviation is
`(observed - expected) / expected`. Each background column substitutes one
background peak for each matching peak; duplicates retain their multiplicity.
The corrected deviation subtracts the mean background deviation; its z-score
divides by the sample standard deviation (denominator iterations minus one).
Expected motif count below 1 and empty annotations produce missing scores.
The native double-precision accumulation order differs from R; the public
file representation can additionally round to single precision.

## Serial Signac links

The target is one `LinkPeaks` call after `set.seed(seed)`, with no workers or
L'Ecuyer stream splitting. Defaults are peak counts, RNA `data`, Pearson
correlation, distance 500,000, `min.cells=10`, `n_sample=200`,
`score_cutoff=0.05`, and `pvalue_cutoff=0.05`. The RNA data layer is used as
supplied; LinkPeaks does not log-normalize it. `gene.id=FALSE` is its default;
the biological reference explicitly chooses IDs because its RNA features are
IDs. That data choice is not a compatibility preset default.

When coordinates are omitted, Signac collapses the annotation by gene using
minimum start and maximum end, retains the first strand/name/biotype, and
makes names unique. Annotation gene order is retained. Exact comparison
therefore requires identical collapsed coordinates, names and order; simply
providing a different GTF is not equivalent.

Both genes and peaks must be detected in **more than** 10 cells. A cis peak
must overlap the strand-aware TSS window, not merely have its midpoint in
it. A gene needs at least two candidate peaks. Genes are visited in annotation
order and peaks in matrix order. Pearson correlations are evaluated through
`qlcMatrix::corSparse`; only pairs with absolute correlation strictly greater
than 0.05 consume backgrounds. Changing that cutoff changes later draws.

For each passing pair, candidate background peaks are the detected peaks
whose names do not start with the gene's chromosome. Signac implements this
as a regular-expression prefix test; for example, `chr1` also excludes
`chr10`. Matching covariates are GC percent, **raw total count**, and sequence
length. They are not standardized or log-transformed.

`MatchRegionStats` calls R `density` for each singleton query covariate, with
Gaussian kernel and bandwidth 1. Defaults give 512 grid points; `approx`
interpolates candidate values and assigns 0.0001 outside the grid. The three
weights are multiplied in feature order. R `sample.int` samples 200 distinct
rows with those probabilities. The call uses the one session stream, freshly
for every pair. The native weighted sampler's descending weight ordering and
tie handling were established by public `sample.int` experiments; fixtures
also verify the next uniforms. A fixed Gaussian singleton convolution exported
through public R 4.5.0 `density` calls implements the density calculation,
with translated grids and interpolation. An analytic convolution agreed to
approximately 1e-16 but did not preserve the ordering of nearly tied weights;
retaining the observed FFT rounding resolved the small fixture's differences.
Nine convolution states, identified by the rounded internal grid width and
query displacement, covered 4,037 generic fractional-GC queries without state
collisions. A separate 8,526-value holdout matched R bit for bit. An unrecognized
floating-point grid is an explicit error, not an analytic-density fallback.
Exactness is tied to the observed R 4.5.0 density behavior.

GC for link matching is recomputed from the peak sequence as the combined
C+G count divided by full sequence length, then multiplied by 100, as
`RegionStats` does. Motif GC can instead be a sum of two separately rounded
frequencies. The distinction and preservation of numeric H5AD GC values
matter for ties in the sampling weights. Native defaults retain their
previous text conversion; the opt-in chromVAR path preserves numeric GC.

Background correlation mean and sample standard deviation give
`z = (score - mean) / sd`; P is `pnorm(-abs(z))`, one-sided and unadjusted.
Pairs are returned at P strictly below 0.05. Validation uses P cutoff 1 to
retain every pair that reached this background test, with the same stream.
Signac returns a genomic `GRanges` ordering; the suite retains its table schema
and gene/peak traversal ordering. A shortage of 200 background candidates is
reported explicitly by the native compatibility path rather than silently
claiming compatibility with Signac's downstream indexing of 200 samples.
Constant correlation inputs also fail explicitly. Degenerate zero-variance
backgrounds retain the suite's missing/status representation rather than
promising R's exceptional-value behavior.

## Experiments

- `export_sampling_reference.R`, `sampling_probe.cpp`, `check_sampling.py`:
  weighted sampling without replacement, ties, zero weights, skewed weights,
  population sizes around boundaries, ten seeds, following uniforms.
- `export_background_reference.R`, `alias_probe.cpp`, `check_alias.py`:
  chromVAR alias draws, bin and peak traversal, following uniforms.
- The same R export with `background_probe.cpp`, `check_background.py`:
  complete small backgrounds and deviations, using identical counts, GC and
  matches. This separates the scanner from the random and arithmetic steps.
- `prepare_real_background.py` and `real_background_probe.cpp`: the same
  comparison on saved biological inputs, preserving cell and peak order.
- `export_links_reference.R`, `links_probe.cpp`, `check_links.py`: serial
  Signac, intentionally different annotation and RNA orders, a window-boundary
  peak, a peak detected in exactly ten cells, chromosome prefixes, all tested
  pairs, and the ordered background peaks of every pair. GC is exported
  before conversion to percent so both sides multiply the identical value;
  a percent-to-fraction-to-percent round trip need not preserve a double.

The campaign report distinguishes exact identities, floating-point agreement,
statistical comparisons and checks not completed. None of these compatibility
options changes the existing default procedure.
