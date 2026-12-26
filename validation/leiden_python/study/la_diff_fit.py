"""Black box: in which floating-point form does leidenalg 0.12.0 evaluate the gain of a move for
RBConfigurationVertexPartition on a directed graph? Candidate expressions, built from values the partition object
itself returns through its documented methods (weight_to_comm, weight_from_comm, total_weight_to_comm,
total_weight_from_comm) and from the vertex strengths, are compared bit for bit with diff_move. Public interfaces
only; the candidates are algebraic rearrangements of the modularity gain, not taken from any source."""
import itertools, random, sys
import numpy as np
import igraph as ig, leidenalg as la

rng = random.Random(5)
rows = []
for g in range(40):
    n = rng.choice((8, 15, 30, 60))
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < rng.choice((0.2, 0.5))]
    if not pairs: continue
    unit = g % 4 == 0
    w = {p: (1.0 if unit else float(np.float32(0.05 + 0.95 * rng.random()))) for p in pairs}
    arcs = sorted(pairs + [(j, i) for i, j in pairs])
    W = [w[(min(i, j), max(i, j))] for i, j in arcs]
    G = ig.Graph(n=n, edges=arcs, directed=True)
    res = rng.choice((1.0, 1.0, 0.5, 2.0))
    init = [rng.randrange(max(2, n // 4)) for _ in range(n)]
    P = la.RBConfigurationVertexPartition(G, weights=W, initial_membership=init, resolution_parameter=res)
    kout = G.strength(mode='out', weights=W); kin = G.strength(mode='in', weights=W)
    msum = {'sum in arc order': sum(W), 'sum of out-strengths': sum(kout), 'numpy sum': float(np.sum(np.asarray(W))), 'fsum': __import__('math').fsum(W)}
    comms = sorted(set(init))
    for t in range(60):
        v = rng.randrange(n); old = P.membership[v]
        c = rng.choice([x for x in comms if x != old])
        if c == old: continue
        rows.append(dict(d=P.diff_move(v, c), res=res, unit=unit,
                         wto_o=P.weight_to_comm(v, old), wfr_o=P.weight_from_comm(v, old), wto_n=P.weight_to_comm(v, c), wfr_n=P.weight_from_comm(v, c),
                         Kout_o=P.total_weight_from_comm(old), Kin_o=P.total_weight_to_comm(old), Kout_n=P.total_weight_from_comm(c), Kin_n=P.total_weight_to_comm(c),
                         kout=kout[v], kin=kin[v], m=msum))
print('gains collected:', len(rows))


def forms():
    F = {}
    def f1(r, m):   # the two sides separately, the vertex counted in its own community and added to the new one
        old = (r['wto_o'] + r['wfr_o']) - (r['kout'] * r['Kin_o'] + r['kin'] * r['Kout_o']) * r['res'] / m
        new = (r['wto_n'] + r['wfr_n']) - (r['kout'] * (r['Kin_n'] + r['kin']) + r['kin'] * (r['Kout_n'] + r['kout'])) * r['res'] / m
        return new - old
    def f2(r, m):   # resolution applied to each product, one division each
        old = (r['wto_o'] + r['wfr_o']) - r['res'] * (r['kout'] * r['Kin_o'] + r['kin'] * r['Kout_o']) / m
        new = (r['wto_n'] + r['wfr_n']) - r['res'] * (r['kout'] * (r['Kin_n'] + r['kin']) + r['kin'] * (r['Kout_n'] + r['kout'])) / m
        return new - old
    def f3(r, m):   # products divided separately
        old = r['wto_o'] - r['res'] * r['kout'] * r['Kin_o'] / m + r['wfr_o'] - r['res'] * r['kin'] * r['Kout_o'] / m
        new = r['wto_n'] - r['res'] * r['kout'] * (r['Kin_n'] + r['kin']) / m + r['wfr_n'] - r['res'] * r['kin'] * (r['Kout_n'] + r['kout']) / m
        return new - old
    def f4(r, m):   # as f3 with the two directions grouped
        old = (r['wto_o'] - r['res'] * r['kout'] * r['Kin_o'] / m) + (r['wfr_o'] - r['res'] * r['kin'] * r['Kout_o'] / m)
        new = (r['wto_n'] - r['res'] * r['kout'] * (r['Kin_n'] + r['kin']) / m) + (r['wfr_n'] - r['res'] * r['kin'] * (r['Kout_n'] + r['kout']) / m)
        return new - old
    def f5(r, m):   # the vertex taken out of its community first (the engine's form), doubled
        stay = (r['wto_o'] + r['wfr_o']) - (r['kout'] * (r['Kin_o'] - r['kin']) + r['kin'] * (r['Kout_o'] - r['kout'])) * r['res'] / m
        new = (r['wto_n'] + r['wfr_n']) - (r['kout'] * r['Kin_n'] + r['kin'] * r['Kout_n']) * r['res'] / m
        return new - stay
    def f6(r, m):   # f2 with the division by the total first
        old = (r['wto_o'] + r['wfr_o']) - r['res'] * ((r['kout'] * r['Kin_o']) / m + (r['kin'] * r['Kout_o']) / m)
        new = (r['wto_n'] + r['wfr_n']) - r['res'] * ((r['kout'] * (r['Kin_n'] + r['kin'])) / m + (r['kin'] * (r['Kout_n'] + r['kout'])) / m)
        return new - old
    def f7(r, m):   # products with the resolution inside, old and new per direction
        a = r['kout'] * r['Kin_o'] / m; b = r['kin'] * r['Kout_o'] / m
        c = r['kout'] * (r['Kin_n'] + r['kin']) / m; e = r['kin'] * (r['Kout_n'] + r['kout']) / m
        old = r['wto_o'] + r['wfr_o'] - r['res'] * (a + b)
        new = r['wto_n'] + r['wfr_n'] - r['res'] * (c + e)
        return new - old
    return {'f1 (sum of products) * res / m': f1, 'f2 res * (sum of products) / m': f2, 'f3 each product divided, left to right': f3,
            'f4 each direction grouped': f4, 'f5 vertex removed first': f5, 'f6 each product divided, then summed': f6, 'f7 products over m summed, times res': f7}


for mname in ('sum in arc order', 'sum of out-strengths', 'numpy sum', 'fsum'):
    for name, f in forms().items():
        ok = sum(f(r, r['m'][mname]) == r['d'] for r in rows)
        oku = sum(f(r, r['m'][mname]) == r['d'] for r in rows if r['unit']); nu = sum(1 for r in rows if r['unit'])
        mx = max(abs(f(r, r['m'][mname]) - r['d']) for r in rows)
        if ok > len(rows) * 0.3: print(f'total as {mname}; {name}: bit-identical in {ok} of {len(rows)} (unit-weight graphs {oku} of {nu}); largest difference {mx:.3g}')
print('done')
