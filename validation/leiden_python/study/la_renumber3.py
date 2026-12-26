"""Black box: (a) does move_nodes renumber when nothing moves? (b) which id does a vertex get that moves into an
empty community, relative to the ids of other communities of the same size (read from the order after the
renumbering)? leidenalg 0.12.0, public interfaces only."""
import sys
import igraph as ig, leidenalg as la

# (a) no edges: nothing can move
for init in ([1, 1, 0], [2, 0, 0, 1, 1, 1], [3, 2, 1, 0]):
    P = la.CPMVertexPartition(ig.Graph(n=len(init)), initial_membership=init, resolution_parameter=1)
    o = la.Optimiser(); o.set_rng_seed(1)
    d = o.move_nodes(P)
    R = la.CPMVertexPartition(ig.Graph(n=len(init)), initial_membership=init, resolution_parameter=1)
    C = la.CPMVertexPartition(ig.Graph(n=len(init)), initial_membership=[0] * len(init), resolution_parameter=1)
    d2 = o.merge_nodes_constrained(R, C)
    print('(a) no edges, membership', init, '-> after move_nodes', list(P.membership), 'improvement', d, '; after merge_nodes_constrained', list(R.membership), d2)

# (b) vertex x sits in a community with two others it has no edge to (CPM, resolution 1): leaving for an empty
# community gains. Other single vertices keep their ids. Where does x's new community come among the singles?
for init, x in (([0, 0, 0, 1, 2, 3], 0), ([3, 3, 3, 0, 1, 2], 0), ([1, 1, 1, 0, 2, 3], 0), ([2, 2, 2, 0, 1, 3], 2), ([0, 0, 0, 5, 4, 3], 1)):
    n = len(init)
    res = []
    for seed in (1, 2, 3, 4, 5, 6):
        # the two others are joined by a heavy edge so that only x leaves
        others = [v for v in range(n) if init[v] == init[x] and v != x]
        G = ig.Graph(n=n, edges=[(others[0], others[1])])
        P = la.CPMVertexPartition(G, initial_membership=init, weights=[10.0], resolution_parameter=1)
        o = la.Optimiser(); o.set_rng_seed(seed); o.move_nodes(P)
        res.append(tuple(P.membership))
    print('(b) membership', init, 'vertex', x, 'leaves; after move_nodes (seeds 1-6, distinct results):', sorted(set(res)))
