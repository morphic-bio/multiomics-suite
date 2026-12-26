"""Black box: (a) which gains leidenalg 0.12.0 accepts in merge_nodes_constrained and in move_nodes (a pair of
vertices under the Constant Potts Model with an edge weight chosen so that the gain of a merge is negative, exactly
zero or positive; the library's own diff_move is printed); (b) whether the aggregate graph has a loop arc for a
cluster without internal edges. Public interfaces only."""
import sys
import igraph as ig, leidenalg as la
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from common import canon

for directed, edges in ((False, [(0, 1)]), (True, [(0, 1), (1, 0)])):
    G = ig.Graph(n=2, edges=edges, directed=directed)
    for w in (0.5 - 2 ** -40, 0.5, 0.5 + 2 ** -40):
        ws = [w] * len(edges)
        res = 0.5
        P0 = la.CPMVertexPartition(G, weights=ws, resolution_parameter=res)
        d = P0.diff_move(0, 1)
        merged_refine = 0; merged_move = 0; S = 40
        for seed in range(1, S + 1):
            o = la.Optimiser(); o.set_rng_seed(seed)
            R = la.CPMVertexPartition(G, weights=ws, resolution_parameter=res)
            C = la.CPMVertexPartition(G, weights=ws, initial_membership=[0, 0], resolution_parameter=res)
            o.merge_nodes_constrained(R, C)
            merged_refine += R.membership[0] == R.membership[1]
            o = la.Optimiser(); o.set_rng_seed(seed)
            M = la.CPMVertexPartition(G, weights=ws, resolution_parameter=res)
            o.move_nodes(M)
            merged_move += M.membership[0] == M.membership[1]
        print(f'directed {directed}: weight 0.5{w - 0.5:+.3e}, resolution 0.5: diff_move(0 -> cluster of 1) = {d!r}; merged by merge_nodes_constrained in {merged_refine} of {S} seeds, by move_nodes in {merged_move} of {S}')

# (b)
G = ig.Graph(n=5, edges=sorted([(0, 1), (1, 0), (1, 2), (2, 1), (3, 4), (4, 3), (2, 3), (3, 2)]), directed=True)
P = la.RBConfigurationVertexPartition(G, initial_membership=[0, 0, 1, 2, 3])
H = P.aggregate_partition().graph
print('aggregate with clusters {0,1},{2},{3},{4}: arcs', H.get_edgelist(), 'weights', H.es['weight'], 'node sizes', H.vs['node_size'])
Gu = ig.Graph(n=5, edges=[(0, 1), (1, 2), (3, 4), (2, 3)], directed=False)
Hu = la.RBConfigurationVertexPartition(Gu, initial_membership=[0, 0, 1, 2, 3]).aggregate_partition().graph
print('undirected: edges', Hu.get_edgelist(), 'weights', Hu.es['weight'])
