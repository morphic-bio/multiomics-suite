"""Black box: how many draws leidenalg 0.12.0's merge_nodes_constrained (default settings) consumes on constructed
graphs, with the draw counter of la_counter.py. Public interfaces only."""
import sys
import igraph as ig, leidenalg as la
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from la_counter import count_draws


def refine_op(G, constrained, res=0.5, weights=None):
    def op(o):
        R = la.CPMVertexPartition(G, resolution_parameter=res, weights=weights)
        C = la.CPMVertexPartition(G, initial_membership=constrained, resolution_parameter=res, weights=weights)
        o.merge_nodes_constrained(R, C)
        op.result = list(R.membership)
    return op


def report(name, G, constrained, res=0.5, seeds=(1, 2, 3, 4), weights=None):
    out = []
    for s in seeds:
        op = refine_op(G, constrained, res, weights)
        k = count_draws(op, s)
        out.append((k, len(set(op.result))))
    n = G.vcount()
    print(f'{name}: n={n} shuffle={n - 1}; (positions, refined clusters) per seed: {out}', flush=True)


for m in (1, 2, 5, 20):
    n = 2 * m
    match = [(2 * i, 2 * i + 1) for i in range(m)]
    report(f'matching of {m} pairs, undirected, one cluster', ig.Graph(n=n, edges=match), [0] * n)
    report(f'matching of {m} pairs, undirected, every vertex its own cluster', ig.Graph(n=n, edges=match), list(range(n)))
    report(f'matching of {m} pairs, undirected, one cluster, resolution 2 (no merge improves)', ig.Graph(n=n, edges=match), [0] * n, res=2.0)
    report(f'matching of {m} pairs, one arc u->v, one cluster', ig.Graph(n=n, edges=match, directed=True), [0] * n)
    report(f'matching of {m} pairs, arcs both ways, one cluster', ig.Graph(n=n, edges=match + [(v, u) for u, v in match], directed=True), [0] * n)
for d in (2, 3, 7):
    n = d + 1
    star = [(0, i) for i in range(1, n)]
    report(f'star with {d} leaves, undirected, one cluster, resolution 0.01', ig.Graph(n=n, edges=star), [0] * n, res=0.01)
    report(f'star with {d} leaves, undirected, one cluster, resolution 0.6', ig.Graph(n=n, edges=star), [0] * n, res=0.6)
for n in (5, 12):
    full = [(i, j) for i in range(n) for j in range(i + 1, n)]
    report(f'complete graph on {n}, undirected, one cluster, resolution 0.01', ig.Graph(n=n, edges=full), [0] * n, res=0.01)
    report(f'complete graph on {n}, undirected, one cluster, resolution 2', ig.Graph(n=n, edges=full), [0] * n, res=2.0)
    report(f'complete graph on {n}, undirected, own clusters, resolution 0.01', ig.Graph(n=n, edges=full), list(range(n)), res=0.01)
    report(f'complete graph on {n}, undirected, two halves, resolution 0.01', ig.Graph(n=n, edges=full), [i % 2 for i in range(n)], res=0.01)
