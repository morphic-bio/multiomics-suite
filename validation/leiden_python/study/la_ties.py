"""Black box: ties in leidenalg 0.12.0's move_nodes (public interfaces only; the library's own diff_move is shown).
 (a) an empty community against a neighbouring community with the same gain
 (b) two neighbouring communities with the same gain: the one of the lower or the higher numbered neighbour, the
     one met first or last, the lower or higher community number?"""
import sys
import igraph as ig, leidenalg as la

# (a) vertices 0 and 1 together (no edge), vertex 2 alone, edge 0-2 of weight w; CPM resolution 1, sizes 1:
# leaving for an empty community gains 1; joining 2 gains w - 1 + 1 = w.
for directed in (False, True):
    edges = [(0, 2)] if not directed else [(0, 2), (2, 0)]
    for w in (1.5, 1.0, 0.5):
        res = set()
        for seed in range(1, 9):
            G = ig.Graph(n=3, edges=edges, directed=directed)
            P = la.CPMVertexPartition(G, initial_membership=[0, 0, 1], weights=[w / (2 if directed else 1)] * len(edges), resolution_parameter=1.0 / (2 if directed else 1))
            d = (P.diff_move(0, 1), P.diff_move(0, 2))
            o = la.Optimiser(); o.set_rng_seed(seed); o.move_nodes(P)
            res.add(tuple(P.membership))
        print(f'(a) directed {directed}, edge weight {w}: diff_move(0 -> community of 2) = {d[0]!r}, diff_move(0 -> empty) = {d[1]!r}; after move_nodes over 8 seeds: {sorted(res)}')

# (b) vertex 0 alone, joined with weight 1 to vertex 1 (community A) and vertex 2 (community B), both communities of
# one vertex with a second vertex each (3 with 1, 4 with 2) held by heavy edges; CPM resolution 0.2: the gains of 0
# joining A or B are equal. Vertex numbers and community numbers are permuted.
import itertools
for perm in ([0, 1, 2, 3, 4], [0, 2, 1, 4, 3]):
    for ids in ([0, 1, 2], [0, 2, 1]):
        v0, a, b, a2, b2 = perm
        init = [0] * 5
        init[v0] = ids[0]; init[a] = ids[1]; init[a2] = ids[1]; init[b] = ids[2]; init[b2] = ids[2]
        edges = [(v0, a), (v0, b), (a, a2), (b, b2)]
        res = {}
        for seed in range(1, 21):
            G = ig.Graph(n=5, edges=edges)
            P = la.CPMVertexPartition(G, initial_membership=init, weights=[1.0, 1.0, 50.0, 50.0], resolution_parameter=0.2)
            d = (P.diff_move(v0, ids[1]), P.diff_move(v0, ids[2]))
            o = la.Optimiser(); o.set_rng_seed(seed); o.move_nodes(P)
            m = P.membership
            key = 'with neighbour %d (community %d before)' % ((a, ids[1]) if m[v0] == m[a] else (b, ids[2]))
            res[key] = res.get(key, 0) + 1
        print(f'(b) vertex 0 between neighbour {a} (community {ids[1]}) and neighbour {b} (community {ids[2]}); gains {d}: {res}')
