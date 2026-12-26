# Multiome permit-controller composition contract

The composed RNA/ATAC runtime uses one shared permit pool. STAR Suite owns
admission and policy; Chromap Suite owns the lifetime of ATAC leases.
The controller operates on runnable work, observed permit demand, and optional
remaining-work estimates. It is independent of sharding, input decomposition,
and the transport used to deliver work to either arm.

Controller mode 2 uses a deliberately coarse, reproducible policy:

1. Probe sustained ATAC occupancy with all but one available permit.
2. Preserve the observed ATAC demand while probing MAP with the remainder.
3. When both observed demands fit, retain them as borrowable floors. An idle
   arm never prevents the other arm from borrowing unused capacity.
4. When the two demands do not fit, use remaining-work ETA with hysteresis to
   move one floor at a time, never beyond a known saturation point.

This is saturation-aware rather than a marginal-throughput optimizer. Total
work estimates are optional public composition inputs; without them the
saturation probes and borrowable-floor behavior remain active, while the
capacity-limited ETA refinement remains inactive.

Chromap must release partial leases at permit-batch, logical task-grain, task-
group, and final parallel-region boundaries. It must not reserve a permit
while a worker is waiting at an OpenMP task boundary or executing a non-mapping
phase.

The authoritative component revisions and capability names are pinned in
`compatibility_manifest.json`. Engine implementation remains in the component
repositories; Multiomics Suite records and tests only the composed contract.

## STAR Suite 1.9.4 input integration

The 1.9.4 composition retains the existing shared MAP/FEATURE/ATAC pool and
the recipes' existing controller settings. Availability of controller mode 2
does not mean these recipes enable it by default.

GEX and process_features select native BGZF independently with
`readFilesBgzfMode` and `crAssignBgzfMode`. Their decoder work can share the
existing pool. The newer `dynamicThreadBgzfHierarchy=1` and
`dynamicThreadBalance=1` path is **not supported with ATAC enabled** in 1.9.4;
do not turn it on for these compositions. The runtime adapter rejects that
combination. ATAC retains its existing libchromap FASTQ/CBQ reader.

The historical capability `since_revision` values record introduction, while
the top-level component revision pins the current validated source. Chromap
`84fd604` has the same source tree as the older `f4a1ffe` pin after the
attribution history rewrite. RapidMACS remains at `34df448`.
