# Local changes to GVE-Leiden

Upstream: https://github.com/puzzlef/leiden-communities-openmp, commit f741a40 (MIT).
The diff against upstream is `gve_leiden_local.patch` in this directory.

## What upstream already provides (checked 2026-09-26)

- **Weighted graphs.** Every quality computation reads edge weights through
  `forEachEdge(u, (v, w))`; the graph type carries an edge-value type. Nothing to add.
- **Resolution (RB-configuration objective).** `LeidenOptions::resolution` enters the
  modularity gain as `(k_i,C - k_i,D)/m - R * k_i (k_i + K_C - K_D) / (2 m^2)`
  (`deltaModularity`, `inc/properties.hxx`), which is the Reichardt-Bornholdt
  configuration-model quality with resolution R. The header comments say "(0, 1]", but only
  `R > 0` is asserted and values above 1 are mathematically valid. Nothing to add.

## Change 1: community 0 could never be a move target

`leidenChooseCommunity` and `louvainChooseCommunity` returned community id `K()` (that is 0)
to mean "no better community", and the callers tested `if (c)`. A vertex could therefore
never move into community 0.

- Upstream's own driver avoids this in the first pass only by reading 1-based Matrix Market
  files, so vertex 0 does not exist.
- After aggregation, communities are renumbered from 0 (`leidenRenumberCommunitiesW`), so in
  every pass after the first the aggregated vertex holding community 0 could not be joined.
- Any caller that builds a 0-based `DiGraphCsr` directly (as this analysis layer does) hits
  the defect in the first pass as well.

Fix: the sentinel is now `K(-1)` and the four call sites test `c != K(-1)`
(`inc/leiden.hxx`, `inc/louvain.hxx`). No other behaviour changes.

Effect (measured 2026-09-26): the defect is usually masked, because the vertex holding
community 0 can still move out and a merge of two singleton communities has a symmetric gain.
On 3,000 random weighted planted-partition graphs (20-80 vertices, serial path, same seeded
vertex order), the fixed version reached higher modularity on 2 graphs (0.3731 -> 0.3905 and
0.3879 -> 0.3961) and lower on none. The first graph is the regression test
`leiden_community_zero_is_reachable` in `analysis/tests/unit/test_algorithms.cpp`, which fails
with the upstream headers.

## Not changed, handled in the wrapper (`analysis/src/leiden_gve.cpp`)

- **Seed.** GVE-Leiden has no random component: its refinement merges singletons greedily
  instead of sampling (the upstream report describes this). The wrapper makes runs seedable by
  relabelling vertices with a seeded permutation before the call, which changes the visiting
  order, and maps memberships back.
- **Determinism.** The serial entry point (`leidenStatic`) is deterministic for a given vertex
  order. The OpenMP entry point is not, because concurrent moves race. The wrapper uses the
  serial path by default and records which path ran.
