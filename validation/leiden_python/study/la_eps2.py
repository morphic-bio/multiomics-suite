"""Black box: the smallest gain leidenalg 0.12.0 acts on, to the last place. A pair of vertices under the Constant
Potts Model (resolution 0.5), edge weight 0.5 + j * 2^-53: the gain diff_move reports is j * 2^-52 on an undirected
edge. move_nodes merges or not (5 seeds); merge_nodes_constrained merges in some seeds or in none (40 seeds).
Public interfaces only."""
import igraph as ig, leidenalg as la

EPS = 2.0 ** -52
G = ig.Graph(n=2, edges=[(0, 1)])
rows = []
for j in list(range(-14, 0)) + list(range(0, 15)):
    w = 0.5 + j * 2.0 ** -53
    P = la.CPMVertexPartition(G, weights=[w], resolution_parameter=0.5)
    d = P.diff_move(0, 1)
    mv = 0
    for seed in range(1, 6):
        o = la.Optimiser(); o.set_rng_seed(seed)
        M = la.CPMVertexPartition(G, weights=[w], resolution_parameter=0.5); o.move_nodes(M); mv += M.membership[0] == M.membership[1]
    rf = 0
    for seed in range(1, 41):
        o = la.Optimiser(); o.set_rng_seed(seed)
        R = la.CPMVertexPartition(G, weights=[w], resolution_parameter=0.5)
        C = la.CPMVertexPartition(G, weights=[w], initial_membership=[0, 0], resolution_parameter=0.5)
        o.merge_nodes_constrained(R, C); rf += R.membership[0] == R.membership[1]
    rows.append((j, d, d / EPS, mv, rf))
print('gain in units of 2^-52 (DBL_EPSILON): local moving merged (of 5 seeds) / refinement merged (of 40 seeds)')
for j, d, u, mv, rf in rows: print(f'   {u:6.1f}  ({d!r}): {mv} / {rf}')
