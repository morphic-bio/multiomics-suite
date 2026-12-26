"""Black box: leidenalg 0.12.0's merge_nodes_constrained (default settings) on one pair of vertices in one cluster.
For each seed: the raw draws that follow the shuffle, and whether the pair was merged. Public interfaces only."""
import sys
import igraph as ig, leidenalg as la
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from mtstream import MT


def run(G, res, seed, weights=None, node_sizes=None):
    o = la.Optimiser(); o.set_rng_seed(seed)
    n = G.vcount()
    R = la.CPMVertexPartition(G, resolution_parameter=res, weights=weights, node_sizes=node_sizes)
    C = la.CPMVertexPartition(G, initial_membership=[0] * n, resolution_parameter=res, weights=weights, node_sizes=node_sizes)
    d = o.merge_nodes_constrained(R, C)
    return list(R.membership), d


for label, G in (('undirected edge', ig.Graph(n=2, edges=[(0, 1)])), ('arc 0->1', ig.Graph(n=2, edges=[(0, 1)], directed=True)),
                 ('arcs both ways', ig.Graph(n=2, edges=[(0, 1), (1, 0)], directed=True))):
    for res in (0.5, 0.9, 0.1):
        rows = []
        for seed in range(1, 41):
            m, d = run(G, res, seed)
            g = MT(seed); r = [g.raw() for _ in range(4)]
            rows.append((r[1] / 2 ** 32, r[2] / 2 ** 32, r[0] >> 31, m[0] == m[1]))
        merged_first = sorted(x[0] for x in rows if x[3])
        print(f'{label}, resolution {res}: merged {sum(x[3] for x in rows)} of {len(rows)}')
        print('   second raw draw / 2^32 where merged:    ', ' '.join(f'{x[0]:.3f}' for x in sorted(rows) if x[3]))
        print('   second raw draw / 2^32 where not merged:', ' '.join(f'{x[0]:.3f}' for x in sorted(rows) if not x[3]))
        print('   third raw draw / 2^32 where not merged: ', ' '.join(f'{x[1]:.3f}' for x in sorted(rows) if not x[3]))
