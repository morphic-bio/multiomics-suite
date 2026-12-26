"""Black box: is there a smallest gain leidenalg 0.12.0's move_nodes acts on? A pair of vertices under the Constant
Potts Model (resolution 0.5) joined by an edge of weight 0.5 + 2^-k: the gain of merging is 2^-k (2^(1-k) as
diff_move reports it on arcs both ways). Also on a larger scale: weights 1000 times larger. Public interfaces only."""
import igraph as ig, leidenalg as la

for scale in (1.0, 1024.0):
    for directed in (False, True):
        out = []
        for k in range(30, 54):
            w = (0.5 + 2.0 ** -k) * scale
            edges = [(0, 1), (1, 0)] if directed else [(0, 1)]
            G = ig.Graph(n=2, edges=edges, directed=directed)
            ws = [w / (2 if directed else 1)] * len(edges)
            res = 0.5 * scale / (2 if directed else 1)
            P = la.CPMVertexPartition(G, weights=ws, resolution_parameter=res)
            d = P.diff_move(0, 1)
            merged = 0
            for seed in range(1, 6):
                o = la.Optimiser(); o.set_rng_seed(seed)
                M = la.CPMVertexPartition(G, weights=ws, resolution_parameter=res)
                o.move_nodes(M); merged += M.membership[0] == M.membership[1]
            out.append((k, d, merged))
        moved = [(k, d) for k, d, m in out if m == 5]; not_moved = [(k, d) for k, d, m in out if m == 0]; mixed = [(k, d, m) for k, d, m in out if 0 < m < 5]
        print(f'scale {scale:g}, directed {directed}: merged in 5 of 5 seeds for gains down to {min(d for k, d in moved) if moved else None!r}; never merged for gains {[f"{d:.3g}" for k, d in not_moved]}; mixed {mixed}')
