"""Black box, continued: the floating-point form of leidenalg 0.12.0's gain on aggregate graphs, whose vertices
have loop arcs. Aggregate partitions are obtained from the library (aggregate_partition); candidate expressions
differ in how the loop weight enters. Values come from the documented accessors; compared bit for bit with
diff_move. Public interfaces only."""
import random, sys
import numpy as np
import igraph as ig, leidenalg as la

rng = random.Random(9)
rows = []
for g in range(60):
    n = rng.choice((20, 40, 80))
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < rng.choice((0.15, 0.4))]
    unit = g % 2 == 0
    w = {p: (1.0 if unit else float(np.float32(0.05 + 0.95 * rng.random()))) for p in pairs}
    arcs = sorted(pairs + [(j, i) for i, j in pairs])
    W = [w[(min(i, j), max(i, j))] for i, j in arcs]
    G = ig.Graph(n=n, edges=arcs, directed=True)
    res = rng.choice((1.0, 1.0, 0.5, 2.0))
    k = max(3, n // 5)
    refined = [rng.randrange(k) for _ in range(n)]
    R = la.RBConfigurationVertexPartition(G, weights=W, initial_membership=refined, resolution_parameter=res)
    R.renumber_communities()
    coarse = [c // 2 for c in range(len(set(R.membership)))]            # pairs of refined clusters share a community
    Pc = la.RBConfigurationVertexPartition(G, weights=W, initial_membership=[coarse[c] for c in R.membership], resolution_parameter=res)
    A = R.aggregate_partition(Pc)
    H = A.graph; HW = H.es['weight']
    na = H.vcount()
    loop = [0.0] * na
    for (a, b), x in zip(H.get_edgelist(), HW):
        if a == b: loop[a] += x
    kout = H.strength(mode='out', weights=HW); kin = H.strength(mode='in', weights=HW)
    m = sum(W)
    comms = sorted(set(A.membership))
    for t in range(60):
        v = rng.randrange(na); old = A.membership[v]
        cands = [x for x in comms if x != old]
        if not cands: continue
        c = rng.choice(cands)
        rows.append(dict(d=A.diff_move(v, c), res=res, unit=unit, L=loop[v], m=m,
                         wto_o=A.weight_to_comm(v, old), wfr_o=A.weight_from_comm(v, old), wto_n=A.weight_to_comm(v, c), wfr_n=A.weight_from_comm(v, c),
                         Kout_o=A.total_weight_from_comm(old), Kin_o=A.total_weight_to_comm(old), Kout_n=A.total_weight_from_comm(c), Kin_n=A.total_weight_to_comm(c),
                         kout=kout[v], kin=kin[v]))
print('gains collected on aggregate graphs:', len(rows), '; with a loop on the vertex:', sum(1 for r in rows if r['L'] > 0))


def form(r, c_new, old_minus):
    old = (r['wto_o'] + r['wfr_o'] - old_minus * r['L']) - (r['kout'] * r['Kin_o'] + r['kin'] * r['Kout_o']) * r['res'] / r['m']
    new = (r['wto_n'] + r['wfr_n'] + c_new * r['L']) - (r['kout'] * (r['Kin_n'] + r['kin']) + r['kin'] * (r['Kout_n'] + r['kout'])) * r['res'] / r['m']
    return new - old


for c_new in (0, 1, 2):
    for old_minus in (0, 1, 2):
        ok = sum(form(r, c_new, old_minus) == r['d'] for r in rows)
        oku = sum(form(r, c_new, old_minus) == r['d'] for r in rows if r['unit']); nu = sum(1 for r in rows if r['unit'])
        mx = max(abs(form(r, c_new, old_minus) - r['d']) for r in rows)
        print(f'new side + {c_new} x loop, old side - {old_minus} x loop: bit-identical in {ok} of {len(rows)} (unit-weight graphs {oku} of {nu}); largest difference {mx:.3g}')
# what the accessors hold for a vertex with a loop
r = next(x for x in rows if x['L'] > 0)
print('example: loop', r['L'], 'weight_to_comm(v, own)', r['wto_o'], 'weight_from_comm(v, own)', r['wfr_o'], 'out-strength', r['kout'], 'in-strength', r['kin'])
