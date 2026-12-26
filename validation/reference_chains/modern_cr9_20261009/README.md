# Fresh CR 9 / ARC 2.2 controls, 9 October 2026

The author requested fresh CAT-ATAC, HIV and DOGMA-plex controls after the
saved `_versions` audit showed that their earlier counters used CR 5.0.1 and
ARC 2.0.1. Zhao CRISPRa was already authorized for this rerun. Use **Cell
Ranger 9.0.1**, explicitly replacing the abandoned CR 10.1.0 plan, and **ARC
2.2.0**. PBMC already used ARC 2.2.0 and is outside this version correction.

This directory snapshots the deployed controller, output audit and qualified
16-worker R scripts. It is a campaign record with explicit cloud paths, not a
portable installation utility. No vendor source was inspected. Runtime
archives are opaque copies held in the existing private benchmark bucket;
their hashes are in `manifest.json`.

## Protocol and scope

- One measured job per host under the existing `timing.lock`; 16 physical
  Intel cores, SMT off. CR/ARC receive `--localcores=16 --localmem=120`.
- Fresh independent counts and original-package R analyses. No native matrix,
  corrected barcodes, final cells or fitted classifications enter the controls.
- Secondary analysis enabled, BAM disabled, cell annotation disabled/omitted
  according to the installed CLI. CR includes introns.
- CAT-ATAC and Zhao CRISPRa receive explicit `--min-crispr-umi=3`. DOGMA
  CellTags retain their assay-specific one-UMI setting. HIV has no guide caller.
- Existing full inputs, reference assets and feature patterns are unchanged.
  The CAT capture adapter is retained and timed. HIV state remains imported
  published metadata. DOGMA is the previously defined lane-1 unit, not all lanes.
- Frozen 2M pilots run before full depth. An execution or functional gate
  failure holds that sample for diagnosis; no failed pilot is silently passed.
  Earlier authorization to proceed for proven depth limitations remains valid,
  but requires an explicit diagnosis/record before overriding a hold.
- R stages use the previously qualified 16-worker control scripts, including
  bounded PSOCK Seurat LR markers, parallel peak–gene links and explicit
  BLAS/BiocParallel budgets. Single-resolution Leiden is one graph task.
- Current perturbation scope is the existing original-package Mixscape chain.
  **High-MOI SCEPTRE applies only to Zhao CRISPRa in this benchmark** (author
  clarification, 9 October). Its matching native and original-R analyses are
  a separate follow-up, currently excluded from the Zhao timing. PBMC,
  CAT-ATAC, HIV and DOGMA-plex do not require this stage for completion.
  Zhao CRISPRi and CRISPRko remain canceled.

## Launched campaign

Cloud root: `/data/cloud_e2e_110_20261006/reference-modern-cr9-20261009-v1`.

| Worker | Order | Prerequisite |
|---|---|---|
| 1 | Zhao CRISPRa, 2M then full | Completed PBMC native run and audit |
| 2 | CAT-ATAC, 2M then full | Completed CAT native run and audit |
| 3 | HIV, then DOGMA-plex, each 2M then full | Finish native DOGMA and native review |

Services are `modern-reference-wN-20261009-v1.service` and the independent
`modern-reference-wN-20261009-v1-watch.service`. All three instance shutdown
leases were extended to approximately 07:19 UTC on 11 October 2026.

Inspect `status.json`, `watchdog.json`, per-attempt `execution.json`,
`counter-audit.json` and `audit.json`. Failures preserve the logs, exact argv and
outputs. The watchdog separately records service death and stale heartbeats.
The shared S3 prefix
`results/e2e110-20261006/reference-modern-cr9-20261009-control/` holds live
worker status/watchdog receipts and the opaque runtime/input archives.
Per-attempt result archives use the sibling
`reference-modern-cr9-20261009-v1/workerN/` prefix, with SHA256 readback.

Timings sum fresh CR, ARC and R wall times plus mandatory CAT conversion.
Installation, downloads, input hashing, audits and archival are excluded.
Do not report a replacement speedup until the full chain and audit complete.
Functional gates do not establish biological agreement; compare the final
counts, guide assignments and analysis outputs separately.

At commit time, cloud syntax checks passed and the CR9 pilots were being
started. Full controls and scientific agreement were still pending.

## Pilot results and Zhao R recovery

CAT's 2M chain passed all execution/numerical/output gates: CR 407.811 s,
ARC 398.066 s, R 399.212 s, capture adapter 16.987 s; total **1222.076 s**.
It automatically advanced to fresh full-depth preparation.

Zhao CRISPRa's fresh CR9 (187.635 s) and ARC2.2 (324.678 s) both completed and
passed the counter audit. All 2,193 guide assignments across 1,608 called
cells met the explicit three-UMI floor. These are 2M results, not full-depth
guide coverage or evidence of agreement with native.

Zhao's R stage failed when Signac combined cluster peak results: clusters 14
and 15 had zero MACS3 peaks, and reduction was dispatched on a plain list.
The initial `combine.peaks=FALSE` retry exposed another Signac empty-result
error before the list was returned (`attempt to set an attribute on NULL`).
The final recovery retains the original public
[CallPeaks invocation](https://stuartlab.org/signac/reference/callpeaks).
Only for those two known exceptions, it checks complete public MACS
narrowPeak/XLS files for every requested cluster and reduces their nonempty
interval union. It verifies agreement of row counts and coordinates between
the two file formats. Empty groups remove no cells; thresholds are unchanged.
All-empty, missing/inconsistent output and unexpected exceptions remain
failures. Cloud checks cover these cases and Zhao's actual MACS files: 15
groups, two empty, **535 merged peaks**, exactly the same union as combining
the nonempty outputs directly.

Worker 1's active recovery is `reference-modern-cr9-20261009-v3`, service
`modern-reference-w1-20261009-v3.service`. `recover_zhao_reference.py` starts
R afresh using the already audited counters, with reused counter timing
explicitly disclosed; it does not redo those 2M counts. The failed original
attempts (v1 and v2) and archives remain intact. A successful retry launches fresh full
counts and R. At this amendment, the complete R retry is still running.

The peak-handling change is currently deployed to the Zhao recovery only.
CAT's ongoing full controller and worker 3 retain their original snapshot.
Their completed per-attempt script hashes remain the authority for comparison.
The updated phase watchdog is deployed on all hosts and flags failed/held
sample attempts even when the controller exits normally; the initial watcher
recorded those nested failures but did not surface a top-level error.

## Required correction: five R doublet runs, 9 October

The previous R analyses are **not done for the requested protocol**. Native
runtime reports confirm five independent doublet runs for PBMC, CAT, HIV and
DOGMA; the R scripts called scDblFinder only once. Sixteen BiocParallel workers
do not provide five repetitions. Earlier functional gates missed this contract.
Retain their timings as superseded observations; do not report their ratios as
current completed comparisons. Correctness comparisons must wait for the
corrected five-run R analyses and audits.

The running one-call Zhao R container and its controller were stopped. Existing
CR9/ARC2.2 counters remain intact. Worker 3's old controller may finish current
counters, but its future one-call R entrypoint is explicitly blocked. No MEX
is recreated for an existing successful counter arm.

`rerun_doublet5.py` schedules fresh R outputs under
`/data/cloud_e2e_110_20261006/reference-doublet5-20261009-v2`:

| Worker | Corrected R order |
|---|---|
| 1 | Zhao CRISPRa 2M, then full |
| 2 | CAT 2M, PBMC full, CAT full |
| 3 | HIV 2M/full, DOGMA 2M/full |

DOGMA's still-unmade modern counter outputs must be generated as previously
authorized. Existing counters are hardlinked into corrected attempts for
complete result archival. PBMC retains the documented ARC input archive and
counter timing. Fresh R starts from the independent count/fragment inputs,
not a saved object filtered using the old doublet calls.

### Chain audit and repetition contract

- Original scDblFinder **1.22.0**, public APIs only. Its installed public
  formals were checked; the development-only `xgb.nthreads` parameter is not
  passed to this older version's `...` interface.
- Five independently seeded calls, with seeds `base + k*104729` for k=0..4,
  modulo 2147483647. Both R and BiocParallel receive each run's seed. The
  caller restores the surrounding RNG state for later pipeline stages.
- Each call receives the same upstream-called RNA cells before downstream
  QC; these assay arms each represent one capture. Hash/sample labels do not
  partition a physical capture. Runs execute sequentially with a 16-worker
  BiocParallel capacity, and BLAS/OMP are one thread within the doublet stage.
- Arithmetic mean of real-cell scores; pool all artificial scores; retain
  real cells in the threshold-training set if included in at least three
  returned training masks. Apply the original public
  `doubletThresholding(method="optim")` API to this aggregate table.
- Preserve the R package's existing loading-rate/uncertainty defaults
  (`dbr=NULL`, `dbr.sd=NULL`, `dbr.per1k=0.008`, `stringency=0.5`). Native
  thresholding remains an independent implementation; equal repeat counts
  and aggregation inputs do not imply identical R/native thresholds or calls.
- Per-run public tables, seeds, times, real scores, masks and classes are
  saved. The pooled threshold table, aggregate scores and final threshold
  are saved separately. No reference fit uses native scores or calls.
- `chain_preflight.R` verifies installed public APIs, versions, complete
  required files, QC/embedding settings, five-run settings and R parsing
  before starting the timed analysis. PBMC's baseline wrapper is preserved
  with the doublet block replaced; other assays retain their feature stages.
- Downstream stages retain original Seurat/Signac/DSB/MULTIseqDemux/Mixscape,
  numerical SVD checks, bounded 16-worker LR and regulatory tests, guide
  floors and assay eligibility. Reported LDA errors now fail the audit;
  documented insufficient-cell coverage remains separately reported.

Cloud black-box checks used the actual Zhao 2M CR9 matrix (6,763 cells), ran
all five R calls, independently verified arithmetic means and replayed the
public threshold exactly. They reject four runs, reordered barcodes,
nonfinite scores and a one-run configuration. The surrounding seed is
preserved. These are implementation checks, not R/native correctness results.

`audit_doublet5.py` requires five completed run records and distinct seeds,
recomputes mean scores and majority masks, verifies pooled artificial counts,
and checks that `qc.tsv` and final retained cells use the aggregate calls.
The complete R output audit must pass before a pilot advances to full. The
controller and watchdog preserve and surface failures. At this amendment,
the corrected campaigns are launched; complete downstream results remain
pending.

The first corrected Zhao/CAT pilot attempts (v1) exposed the previously known
R barcode lookup-cache attribute issue in the new helper's strict equality
check. The stored barcode strings and order were verified identical. The v2
helper compares their values/order while ignoring transient vector attributes;
permutations still fail. Both failed attempts and their archives are retained.
PBMC v1 already completed all five repeats without that attribute issue and
continues downstream; v2 reuses it only if its full five-run/output audit
passes. Worker3's queued v1 controller was stopped before it ran any analysis.
