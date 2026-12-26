# Input and consumer permit pairs

`--dynamicThreadInputPairs 1` gives input and its dependent consumer one parent
allocation within the existing shared permit pool. Cloud validation preserves
all compared count outputs and improves GEX feeding. Total processing time is
unchanged on the diagnostic 20M fixture and 8.6% shorter on full Zhao CRISPRa.

## Allocation rule

MAP, FEATURE and EXTERNAL retain their parent accounting and configured
borrowable floors. Within a parent, copied input-queue hints select input or
consumer work. The pool never locks an input reader.

- A live input/consumer parent protects one input permit from long consumer
  leases when its usable budget is greater than one. A temporary I/O wait or
  full small buffer must not allow every permit to enter long mapping tasks.
- Independent work may borrow idle input capacity. When a reader is queued
  and its buffer is at or below one-quarter capacity, the parent reclaims
  that minimum on a borrower's release. The admission floor is the greater
  of the configured floor and current consumer occupancy plus the input
  minimum. It does not reserve additional consumer demand.
- Once input holds its minimum, ordinary root admission resumes. Extra input
  workers compete for shared capacity. A full buffer preserves ordinary root
  admission; queued children may subassign their parent's ticket without
  moving the other parents' tickets relative to one another.
- Reader unregister/completion releases the reservation. A one-permit pool
  uses ordinary root admission and alternates contested child grants, so
  neither stage requires an impossible simultaneous reservation.
- Consumers acquire after obtaining input. Readers release before blocking
  I/O or waiting for buffer space. No extra root permit or controller thread
  is created.

The existing BGZF adaptive hierarchy remains separate and cannot be combined
with this mode. Runtime root resizing and the PF controller are excluded from
this qualification. Input pairing defaults off; enable it explicitly for a
later approved native run. Configured floor telemetry remains the user's root
policy; the reclaimable input minimum is an internal admission rule.

## Cloud validation

Qualified STAR commit: `a1ff145a4934a329249d56f18a3eb2ca89700e2d`.
Qualified native build source: `d98dd5cb6a13f424df3b82d6873a28aa32db2dd5`, based
on the requested `b88dd2f` plus the previously tested regulatory forwarding fix.
Binary SHA256:
`ff9c38707f1e2beda7dbcf44369f3a1a8a668b2b27a38b73adcc01678c05f65f`.

All compilation, tests and processing runs took place on cloud worker 1, with
16 physical cores, 16 shared permits and 16 worker ceilings. The final clean
build passed three native CTests, existing permit instrumentation/BGZF hierarchy
regressions and `tests/test_input_permit_pairs.cpp` in STAR. The new tests cover
one-permit progress, three competing parents, full/empty buffers, delayed
input, EOF, borrowing, accounting and reclamation of an input loan.

| Same-binary comparison | Pairing off | Pairing on |
| --- | ---: | ---: |
| 2M processing wall | 45.391 s | 45.385 s |
| 20M processing wall | 113.577 s | 113.566 s |
| 20M GEX mapping | 65 s | 55 s |
| Mate-1 filler waiting for input | 46.760 s | 27.060 s |
| Mate-1 reader waiting for permits | 42.853 s | 22.879 s |
| Mate-2 reader waiting for permits | 43.113 s | 21.292 s |
| Chromap-reported total | 93.364 s | 93.280 s |

All 15 scientific MEX content hashes match off/on at both sizes. The paired
20M outputs also match the older qualified binary. GEX mapping is about 15%
shorter in this pilot. ATAC finishes later in both cases, leaving total
processing unchanged. Each condition ran once, mapping timestamps have
one-second resolution, and wait intervals overlap work. The 20M diagnostic
uses 20M GEX pairs, 20M ATAC pairs and 2M guide reads. Do not infer a full-depth
or end-to-end speedup from it.

Cloud evidence root:
`/data/cloud_e2e_110_20261006/thread-audit-20261008`.
The final comparison is `input-pairs-validation-v4`; the clean build is
`input-pairs-build-v5`. Earlier prototypes and failed gates remain preserved.
The main E2E worktree records small receipts and results in
`provenance/dev/INPUT_PERMIT_PAIR_AUDIT_20261008.json`; `archive-receipt.json`
in the cloud evidence root records the S3 backup and readback checksum.

## Full Zhao CRISPRa validation

The owner subsequently authorized the full set. The same qualified binary,
with pairing explicitly enabled, completed all six native stages on cloud
worker 1. The inputs contain 417,095,863 GEX pairs, 393,912,291 ATAC pairs and
38,058,543 guide reads. All 15 processing MEX content hashes match the preceding
full run exactly.

| Measurement | Previous full, pairing off | Full, pairing on |
| --- | ---: | ---: |
| GEX mapping | 1,734 s | 1,301 s |
| Chromap-reported total | 1,475.27 s | 1,775.87 s |
| Combined processing | 2,048.819 s | 1,871.793 s |
| Entire native invocation | 3,627.987 s | 3,428.087 s |

GEX mapping is 25.0% shorter; ATAC takes 20.4% longer and now finishes later,
limiting the combined processing improvement to 8.6%. Each condition ran once.
The preceding full run uses an older binary and one doublet run; the new full
run explicitly uses five doublet runs and completes regulatory and high-MOI
association stages. Downstream timings therefore are not an isolated scheduler
comparison. The same-binary off/on processing comparisons remain the 2M/20M
pilots above. High-MOI biological validation, including the RNA positive-control
label mapping, remains open.

The full evidence and its completion record are kept outside this repository.
The output archive has SHA-256
`420d9bf2396f8813993e528230d604624602fa9be4d21e891959265850c8dc1a`.

## Remaining scope

Other native dataset rollouts remain held. External rapidgzip subprocesses,
ordinary-gzip feature producers and ordinary ATAC input helpers are not all
metered by this permit pool. A 16-permit setting must not be described as a
strict cap on every runnable helper thread.
