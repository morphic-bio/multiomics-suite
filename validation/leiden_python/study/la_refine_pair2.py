"""Black box: per seed, on small graphs in one cluster, what merge_nodes_constrained (leidenalg 0.12.0, defaults)
did, how many draws it consumed (la_counter.py) and the raw draws that follow the shuffle. Public interfaces only."""
import sys
import igraph as ig, leidenalg as la
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from mtstream import Stream, raws
from la_counter import count_draws
from common import canon


def trace(label, G, res, seeds, constrained=None):
    n = G.vcount()
    print(label, 'n', n, 'edges', G.get_edgelist(), 'directed', G.is_directed(), 'resolution', res)
    for seed in seeds:
        def op(o):
            R = la.CPMVertexPartition(G, resolution_parameter=res)
            C = la.CPMVertexPartition(G, initial_membership=constrained or [0] * n, resolution_parameter=res)
            o.merge_nodes_constrained(R, C)
            op.m = list(R.membership)
        k = count_draws(op, seed, kmax=200)
        order = Stream(seed).shuffle(n)
        r = raws(seed, n + 12)[n - 1:n + 7]
        print(f'  seed {seed:3d} order {order} draws after shuffle {k[0] - (n - 1) if len(k) == 1 else k} result {list(canon(op.m))} next raws/2^32: ' + ' '.join(f'{x / 2 ** 32:.4f}' for x in r))


S = range(1, 31)
trace('pair, undirected', ig.Graph(n=2, edges=[(0, 1)]), 0.5, S)
trace('pair, arcs both ways', ig.Graph(n=2, edges=[(0, 1), (1, 0)], directed=True), 0.5, S)
trace('two pairs, undirected', ig.Graph(n=4, edges=[(0, 1), (2, 3)]), 0.5, S)
trace('path of three, undirected, resolution 0.01', ig.Graph(n=3, edges=[(0, 1), (1, 2)]), 0.01, S)
trace('triangle, undirected, resolution 0.01', ig.Graph(n=3, edges=[(0, 1), (1, 2), (0, 2)]), 0.01, S)
