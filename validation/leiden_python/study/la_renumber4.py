"""Black box: does leidenalg 0.12.0's move_nodes renumber the communities when nothing moves? A graph without
edges under the Constant Potts Model with resolution 0: no move changes the quality. Public interfaces only."""
import igraph as ig, leidenalg as la

for init, sizes in (([1, 1, 0], None), ([2, 0, 0, 1, 1, 1], None), ([0, 1, 1], None), ([0, 0, 1, 1, 1, 2], [3, 3, 1, 1, 1, 9])):
    n = len(init)
    P = la.CPMVertexPartition(ig.Graph(n=n), initial_membership=init, node_sizes=sizes, resolution_parameter=0)
    o = la.Optimiser(); o.set_rng_seed(1)
    d = o.move_nodes(P)
    print('membership', init, 'node sizes', sizes, '-> after move_nodes', list(P.membership), 'improvement', d)
