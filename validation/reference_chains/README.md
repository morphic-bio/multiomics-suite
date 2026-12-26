# Original-package reference chains

This directory is a comparator environment, not a product dependency. The
current first case is the frozen **PBMC 2M pairs per library** fixture. The
author explicitly requested all work on 2M inputs before larger runs. Do not
substitute the historical full-depth PBMC timings.

`run_pbmc.py` executes two fresh arms serially under the existing instance's
timing lock. Both use CPUs 0–15 (16 physical Intel cores, SMT disabled), the
same FASTQ files and GRCh38 reference release, no BAM and no cell typing:

1. The pinned suite count command, including simple cell calling, native
   pre-QC iterative-XGB doublets, filtering, RNA analysis, cluster peak calling,
   gene activity, ATAC analysis, WNN, Leiden, UMAP and markers. An explicit
   regulatory command adds motif scanning, chromVAR, motif markers and
   peak–gene links. Count cannot yet forward `--links yes`, so its automatic
   regulatory stage is disabled and this stage is executed once separately.
2. Cell Ranger ARC **2.2.0 with secondary analysis enabled**, then
   `pbmc_reference.R`, using actual scDblFinder, Seurat, Signac, MACS3,
   motifmatchr/TFBSTools and chromVAR. It starts with ARC's own filtered RNA and
   peak counts and fragments; it receives no native calls, clusters, motifs,
   background selections or statistical outputs.

PBMC has no ADT, hashtag, guide or perturbation library. Cell Ranger GEX/feature
counting, DSB, sample demultiplexing and Mixscape are therefore **not applicable
to this case**, rather than successful PBMC tests of those modules. The other
six arms remain the next scope after this first complete chain is validated.

## Runtime and settings

The previously used immutable comparator image is
`sha256:4b3eed2736194576a7f0001f5cc50498bb42185afbbc6ff5947b7f65c771df8a`
(`multiomics-suite/dogma-hiv-paper-downstream:20260615`). It contains R 4.5.0,
Seurat 5.3.0, Signac 1.15.0, scDblFinder 1.22.0, chromVAR 1.30.1,
motifmatchr 1.30.0, TFBSTools 1.46.0 and MACS3 3.0.3. Execution records capture
actual package versions and session information. This is a frozen method
comparator, not a claim to reproduce every paper's historical package version.
The container is supplemented with Presto 1.0.0 from tag commit
`7636b3d0465c468c35853f82f1717d3a64b3c8f6`, compiled inside this exact image and
mounted as an isolated R library. Seurat automatically uses its faster
Wilcoxon implementation. The upstream source archive SHA256 is
`0a1c9e9e3c1566c5a66502d94cec05eec9c61d0bd3ca8bd64308e6e44b9653f3`;
the runner records every installed library file's checksum.
The R container explicitly sets `OPENBLAS_CORETYPE=Haswell`. On this instance,
its old OpenBLAS 0.3.20 automatically chose Cooperlake and silently produced
invalid SVDs: the saved leading singular value exceeded 10^45 and singular
vectors were not orthogonal. The same saved TF-IDF matrix decomposed correctly
with Haswell and Sandybridge kernels on the same instance, and on the development machine.
The first pair was interrupted and preserved as a failed numerical validation;
the earlier shared-input smokes are also excluded from correctness claims.
The wrapper now checks the actual fitted SVD's orthogonality and residual, and
the auditor checks both arms' embedding ranks. Merely finishing every stage
or producing finite numbers does not pass this gate. No package code was
changed to select the supported BLAS kernel.
The reference enables the documented Signac `future` multicore plan for
fragment QC, peak quantification and gene activity with eight workers,
BiocParallel with eight workers, and single-threaded
BLAS/OpenMP to avoid multiplying worker and BLAS thread counts. Motif tests use
eight original R `parallel` workers. All remain inside the 16-core CPU set.
Other stages use the sequential future plan: the old Seurat WNN code emitted
a future RNG misuse warning under a global multicore plan. The final wrapper
retains its seeded sequential execution and turns future RNG misuse into an
error rather than suppressing that check. Signac 1.15.0's internal LinkPeaks
future loop also lacks a declared RNG seed. The wrapper instead partitions
the expressed genes through its public `genes.use` argument and calls the
unmodified function in eight R `parallel` workers with independent
L'Ecuyer-CMRG streams. It passes the shared GTF's gene coordinates explicitly.
The full exon/CDS annotation is released after gene activity; keeping it live
would penalize Signac's per-gene garbage collections unnecessarily.

Both arms request the previously approved shallow-fixture settings: RNA
counts ≥50, RNA genes ≥30, ATAC fragments ≥25, TSS enrichment ≥1, nucleosome
signal ≤2, mitochondrial percentage ≤median+3 scaled MAD, pre-QC doublet
scoring followed by removal, 500 RNA HVGs, ten RNA PCs and up to ten ATAC components,
resolution 1, seed 0, and one-versus-rest LR peak markers with a 5% prevalence
filter and BH adjustment within each group. RNA and motif markers use
Wilcoxon. Links use a 500-kb window, ten expressing cells and 200 background
peaks. Signac requests `score_cutoff=0` and `pvalue_cutoff=1` to retain computed
link tests, matching the native all-tested-table contract. Its default
correlation/significance prescreen is a smaller workload; this benchmark must
be described using the recorded full-output settings.
The ATAC dimension count is bounded by variable-peak count minus one and cell
count minus one, with at least two components required. Requested and effective
dimensions are recorded; SVD orthogonality and residual checks remain mandatory.

The 7 October cloud diagnostics identified an original Signac 1.15.0 LinkPeaks
failure on shallow DOGMA-plex and Zhao CRISPRi/CRISPRa objects: its public
background-matching call can return fewer than the requested 200 regions, while
the subsequent correlation indexing still assumes 200. Controlled calls using
100 backgrounds for DOGMA-plex/CRISPRa and 20 for CRISPRi completed for the tested
gene subsets. These were diagnostic trials, not replacement benchmark results;
the benchmark's 200-background setting has not been changed. CRISPRko had five
merged reference peaks and only two above the ten-cell link-detection filter.
A four-component SVD passed its numerical checks, but this does not establish
adequate link-testing coverage. Failed worker messages are now retained under
`links.worker_errors` rather than hidden by a generic GRanges assertion.
ChromVAR uses the same pinned 1,019-profile untrimmed JASPAR collection
and 50 background iterations, with backgrounds generated independently.
Seurat's Leiden API requires a positive seed; its seed is explicitly recorded
as 1 (the value it would otherwise substitute for 0 with a warning).
The wrapper calls `set.seed(0)` before Signac SVD; Signac 1.15 does not consume
the otherwise silently ignored `seed.use` argument.
ChromVAR can yield cell-specific undefined z-scores on shallow inputs. The
reference exports them unchanged. Motif markers call original R
`stats::wilcox.test` on each motif's finite cells, recording sample sizes and
invalid tests; they never impute missing scores as zero. RNA markers use
Seurat/Presto.

The PBMC pilot exposed an empty native motif-marker table under the existing
complete-case rule: every motif had at least one missing cell score. The new
explicit regulatory option `--marker-missing finite --marker-min-cells 3`
tests each motif using its finite cells, retaining invalid rows and sample
sizes and adjusting only valid tests within each group. It uses tie and
continuity corrections, matching original R `wilcox.test(exact=FALSE)`.
The product default remains `complete`; the full-coverage benchmark selects
`finite` explicitly. An empty marker table now fails the comparator audit.

Equal parameter values do not mean equal algorithms. In particular native
iterative-XGB is not identical scDblFinder; native fuzzy graphs differ from
Seurat SNN graphs; native summit selection/paired-insertion matrices differ
from Signac/MACS3 reduced peaks/fragment matrices; motifmatchr's treatment of
unattainable thresholds differs from native strict missing scores. QC metric
definitions, cell calls and retained cell counts can differ. The audit reports
cell overlap and cluster ARI, without inventing an equivalence threshold.

ARC's full built-in secondary analysis is retained by explicit author choice.
The R workflow must recompute embeddings, peaks and markers after its own
doublet/QC filtering. Both components are timed separately and their actual
combined cost is reported. Do not describe the sum as containing each
algorithm exactly once, or compare an incomplete reference arm to a complete
native arm.

## Execution

All data and outputs stay outside the repository. On the already provisioned
instance, after the original references/runtime have been staged and verified:

```sh
taskset -c 0-15 python3 run_pbmc.py \
  --cloud /data/cloud_e2e_110_20261006 \
  --out /data/cloud_e2e_110_20261006/reference-chains/pbmc-pair-reproduction-001 \
  --binary /data/cloud_e2e_110_20261006/reference-chains-control/multiomics-finite-markers \
  --r-library /data/cloud_e2e_110_20261006/reference-chains-control/presto/library \
  --motifs /data/cloud_e2e_110_20261006/reference-chains-control/JASPAR2026_CORE_vertebrates_untrimmed.jaspar
python3 audit_pbmc.py /data/cloud_e2e_110_20261006/reference-chains/pbmc-pair-reproduction-001
```

The output directory must be fresh. The runner validates binary/motif pins,
affinity and ARC version and records FASTQ SHA256 values, commands, hardware,
stage exit codes, wall time and maximum RSS. The auditor permits a complete
comparison only after checking both arms' outputs. `archive_results.py`
preserves successful **or failed** outputs and verifies a full S3 readback.
Do not delete a failed attempt or resume it as though it were a fresh timing.
When only the native implementation changes, `--reference-run PATH` can reuse
an entire completed, archived fresh reference arm. It validates identical
inputs, R script, library files and settings and records the original timing
and archive explicitly. It does not splice stages from separate R attempts or
claim a newly measured reference run. The final PBMC pair uses this mode after
the finite-cell native marker fix; its reference arm is the untouched v2 run.
The v3 reference directory is a relative symlink, so restore the archived v2
and v3 directories together when reproducing its audit.

For a preliminary method smoke, `pbmc_reference.R` accepts a config with
`scope=shared_input_smoke`, `h5mu`, and native-exported `fragments`. That mode
exercises the original methods on existing raw counts. It is explicitly
excluded from an independent end-to-end timing claim. It normalizes the native
MuData barcode suffix to the exported fragment convention without changing
counts or selecting cells from native analysis results.

## Public method APIs

- [Signac multiome workflow](https://stuartlab.org/signac/articles/pbmc_multiomic)
- [Signac's supported parallel stages](https://stuartlab.org/signac/articles/future)
- [Presto Wilcoxon accelerator](https://github.com/immunogenomics/presto)
- [Signac CallPeaks](https://stuartlab.org/signac/reference/callpeaks),
  [FeatureMatrix](https://stuartlab.org/signac/reference/featurematrix),
  [GeneActivity](https://stuartlab.org/signac/reference/geneactivity), and
  [LinkPeaks](https://stuartlab.org/signac/reference/linkpeaks)
- [chromVAR deviations and independently sampled backgrounds](https://greenleaflab.github.io/chromVAR/articles/Articles/Deviations.html)
- Existing comparator precedents: `../analysis_layer/scripts/t1_signac.R`,
  `gex_scdblfinder_reference.R`, `g4_signac_reference.R`,
  `phase56_chromvar_reference.R`, and `../../scripts/hiv_dogma_paper_downstream_macs3.R`.

Cell Ranger is used only as a black-box command-line application. These scripts
do not inspect its source or implementation, or modify any original analysis
package implementation.

## Remaining 2M pilots

All further tests and benchmark runs execute on the provisioned cloud instance,
inside its serialized timing queue and 16-core CPU set. Local feature-method
diagnostics were stopped at the author's request and do not qualify these
pilots. The full cloud reference runs exercise hash demultiplexing and protein
normalization and their numerical checks on the independent counter outputs.

`run_remaining_counts.py` covers CAT-ATAC, HIV DOGMA, DOGMA-plex and the three
Zhao arms on the same frozen two-million-read inputs. It runs ARC 2.0.1 and
Cell Ranger 5.0.1 independently, with secondary analysis and no BAM. These
versions follow the established CAT/HIV comparator; the added DOGMA/Zhao
cases are method pilots, not exact historical software reproductions.

The CAT three-read guide layout needs an explicit conversion to barcode+UMI
and feature reads. The driver applies the documented capture motifs, reverse
complements barcode positions 8–23 and translates exact whitelist matches to
GEX barcodes. It records rejected reads and times conversion. It does not
borrow the native corrected barcodes. The caller algorithms and their retained
reads can therefore differ. Zhao uses its supplied `CACCG(BC)GTTT` construct:
CR5's untethered search for 551 guides exceeds the application's 10-MB compiled
regex limit. Native free-search matching remains unchanged. CellTags enter
CR5 as CRISPR feature barcodes; ADT and hashtags enter as Antibody Capture.

`run_remaining_analysis.py` runs fresh native analysis with explicit full
regulatory output, followed by `multiassay_reference.R`. The latter uses
CR's own filtered RNA/features, raw protein backgrounds and protospacer calls,
and projects ARC peaks/fragments onto CR's cells. It includes the PBMC methods
plus original DSB, protein PCA/Leiden/UMAP, three-modality WNN, gene-activity
and protein markers, MULTIseqDemux, CalcPerturbSig/RunMixscape, and eligible
PrepLDA/RunLDA. DOGMA's two hash pools are demultiplexed independently and
joined through the shared experimental design. Ambiguous hashes/guides remain
in primary analysis and are excluded only where a perturbation label is needed.
HIV's previously approved imported viral-state table remains explicitly marked.
The existing inferred DOGMA plate/compound map still needs production review.

Original DSB cannot standardize a protein whose background log-count variance
is zero. The wrapper records per-protein eligibility, preserves all raw ADT
features, and exports NA scores for unscorable proteins. Only eligible proteins
enter the original DSB fit and the separate normalized assay used for protein
PCA and markers. The native implementation instead floors the background
variance; this method difference is recorded explicitly, without imputing the
reference scores or modifying DSB. The cloud audit verifies that missing scores
correspond exactly to the recorded unscorable features.

`audit_remaining.py` separates functional/numerical gates from descriptive
cell/cluster agreement. Insufficient controls and NP-only classifications do
not demonstrate positive mixture fitting or LDA coverage. The scripts preserve
those outcomes without changing QC or injecting control cells. Successful
execution alone is insufficient: embeddings, markers, protein scores and
regulatory outputs are audited. Do not report a comparative timing until the
relevant complete outputs pass their checks.

Every attempt gets a fresh output directory. A completed ARC component may
be reused with `--arc-runs`, validating identical inputs and settings and
retaining its original measured timing explicitly. The downstream driver
records its counter origins; a retry is never presented as a newly measured
full chain. Restore origin archives alongside any directories linking to them.

The author approved RapidGLM `v1.2.0-dev.1`, public commit
`9bc218b088081ee2813f832c7e9469445747b73e`. Two reproducible cloud builds,
56 analysis unit tests, all fixtures, and the PBMC 2M old/new comparison passed.
The author then accepted PBMC as the launch gate for all seven full units,
prioritizing the four independent R chains limited by shallow data. Those
earlier failures remain explicit; no smaller LinkPeaks background setting has
been substituted into the benchmark.

`run_full_campaign.py` stages, verifies, runs and archives one full unit at a
time on the dedicated cloud host. Order: Zhao CRISPRa, Zhao CRISPRko,
DOGMA-plex, Zhao CRISPRi, PBMC, CAT-ATAC, HIV. Each unit has fresh native and
independent original counters/R chains. Counter failures do not suppress the
native run. Audits retain incomplete perturbation coverage separately from
core functional completion. Scientific failures are archived and the queue
continues with unrelated units; storage or preservation failures stop it.
Completed result archives receive a full S3 SHA256 readback before the staged
input cache is removed. Original S3 FASTQs and local result directories remain.

This covers the same seven biological units, including all technical FASTQ
lanes for PBMC and each Zhao arm, and DOGMA-plex lane 1. Pooled DOGMA-plex
analysis across 28 lanes remains deferred. The input plan is external at
`/data/multiomics_1_1_0_20261006/m1/cloud/full-inputs-plan.json`;
it records existing verified S3 objects. The campaign records the later author
instruction that supersedes that original plan's all-seven gate and PBMC-first
order. Input staging alone is never a scientific pass.

The author subsequently requested two additional identical cloud instances.
`run_full_campaign.py --samples ... --archive-prefix ...` supports disjoint
assignments and separate archive namespaces on each host. The original host
retains the active Zhao CRISPRa pair, followed by CRISPRi and PBMC; the second
host runs CRISPRko then CAT-ATAC; the third runs DOGMA-plex then HIV. Each host
serializes its own benchmarks. The additional hosts use verified copies of the
qualified executable and original-package runtime, and record their source in
`--qualification-origin`; they also run their own hardware, library, numerical
and input preflight checks. Source-host qualification is not reported as a
fresh build or PBMC rerun on the added hosts.
