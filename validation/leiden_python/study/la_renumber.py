"""Black box: how leidenalg 0.12.0 numbers communities. (a) renumber_communities() on chosen memberships;
(b) the ids after move_nodes and after merge_nodes_constrained compared with the ids before. Public interfaces only."""
import random, sys
import igraph as ig, leidenalg as la

rng = random.Random(3)
print('(a) renumber_communities on a graph without edges')
for init in ([3, 3, 1, 1, 2, 2, 0, 0], [5, 5, 5, 0, 0, 8, 8, 2, 2], [4, 1, 4, 1, 0, 2, 0, 2, 7], [2, 2, 2, 1, 1, 1, 0, 0, 0, 3], [4, 3, 2, 1, 0]):
    G = ig.Graph(n=len(init))
    P = la.CPMVertexPartition(G, initial_membership=init, resolution_parameter=1)
    before = list(P.membership)
    P.renumber_communities()
    print('   given', init, 'held as', before, 'renumbered', list(P.membership))
bad_stable = bad_firstv = 0; tot = 0
for t in range(300):
    n = rng.randrange(4, 30); k = rng.randrange(1, n + 1)
    init = [rng.randrange(k) for _ in range(n)]
    P = la.CPMVertexPartition(ig.Graph(n=n), initial_membership=init, resolution_parameter=1)
    P.renumber_communities()
    got = list(P.membership)
    size = {}
    for c in init: size[c] = size.get(c, 0) + 1
    first = {}
    for i, c in enumerate(init): first.setdefault(c, i)
    by_id = {c: r for r, c in enumerate(sorted(size, key=lambda c: (-size[c], c)))}
    by_first = {c: r for r, c in enumerate(sorted(size, key=lambda c: (-size[c], first[c])))}
    tot += 1
    bad_stable += got != [by_id[c] for c in init]
    bad_firstv += got != [by_first[c] for c in init]
print(f'   300 random memberships: decreasing size then increasing old id fails in {bad_stable}; decreasing size then first vertex fails in {bad_firstv}')

print('(b) ids after single steps (a symmetric directed random graph, modularity)')
n = 14
pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < 0.3]
G = ig.Graph(n=n, edges=sorted(pairs + [(j, i) for i, j in pairs]), directed=True)
for seed in (1, 2, 3):
    o = la.Optimiser(); o.set_rng_seed(seed)
    P = la.RBConfigurationVertexPartition(G)
    o.move_nodes(P)
    print('   seed', seed, 'after move_nodes:', list(P.membership))
    R = la.RBConfigurationVertexPartition(G)
    o.merge_nodes_constrained(R, P)
    print('          after merge_nodes_constrained:', list(R.membership))
    A = R.aggregate_partition(P)
    print('          aggregate: node sizes', A.graph.vs['node_size'], 'membership', list(A.membership))
