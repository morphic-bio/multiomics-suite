# RapidGLM release adapter checks

The author-approved development pin is `v1.2.0-dev.1`, commit
`9bc218b088081ee2813f832c7e9469445747b73e`. Cloud qualification is incomplete;
the linked 6 October evidence below applies to the previous `v1.1.0` pin.
The composed build sets
`RAPIDGLM_LAPACK_SOLVES=OFF` and keeps the pinned thread-safe numerical libraries.

`fixture_parity.py` creates matched MuData and standalone inputs for low-MOI
permutations and high-MOI CRT, with strict fit checking, confirmation draws,
independent draws and the hazard sampler. It compares all shared scientific
fields exactly and checks 1/4/16-thread invariance:

```sh
python validation/rapidglm_release/fixture_parity.py \
  --multiomics /path/to/multiomics \
  --rapidglm /path/to/pinned/rapidglm \
  --out /fresh/output/directory
```

The existing `analysis/tests/python/test_differential.py` covers regression,
DA, pseudobulk, fixed-budget associations, complete/partial checkpoint resume,
changed-input rejection, missing responses and guide alignment. The peak-marker
fixture checks DA equivalence, prevalence boundaries, tiny groups, displayed
versus complete families, and thread invariance. Both take the analysis-command
wrapper and an external output directory.

Real-data runs preserve their input manifests, exact commands, binaries and
comparison reports outside git. See the
[6 October report](../../docs/RAPIDGLM_1_1_0_DOWNSAMPLE_VALIDATION_20261006.md)
and its small provenance manifest. A fixed 4,096-cell Gasperini panel is an
adapter check; it does not satisfy the runbook's full 15,130-pair tier-1 gate.

The development-pin cloud queue is recorded in
[`RAPIDGLM_1_2_0_DEV1_CLOUD_20261007.json`](../../provenance/dev/RAPIDGLM_1_2_0_DEV1_CLOUD_20261007.json).
`cloud_build_dev1.py` builds twice in the pinned toolchain container and links
the existing analysis unit suite against the candidate archives.
`cloud_repeat_2m.py` repeats selected native chains (`--samples` defaults to all
seven), preserves complete original reference arms, and checks count identity
and ATAC marker changes against 1.1.0. These scripts require the dedicated
cloud instance. The v4 attempt passed two byte-identical clean builds, all 56
analysis unit tests, and the differential, ATAC-marker, regulatory/perturbation
and standalone-parity fixtures. The PBMC 2M comparison also passed: identical
counts and cell/feature identities, unchanged ATAC p-values, adjusted p-values
and discoveries, with coefficient differences bounded by 2.11e-15.

The author accepted PBMC as the full-depth launch gate and instructed all seven
units to proceed, starting with the shallow-failed DOGMA/Zhao units.
`../reference_chains/run_full_campaign.py` implements that current authorization.
The older `cloud_full_pbmc.py` all-seven-gate queue is stopped and superseded.
The other shallow reference failures remain recorded failures; accepting PBMC
as the launch gate does not establish their biological or numerical agreement.
Each full unit has its own fresh independent counters, native and original R
chains, audit, and verified S3 archive. The initial build
mismatch was confined to HTSlib's embedded build-directory strings and the
resulting ELF build ID; the canonical builder now records the original strings
and normalizes their paths in the generated diagnostic header.
