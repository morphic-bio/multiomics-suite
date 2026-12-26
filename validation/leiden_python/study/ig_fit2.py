"""Black box: which rules of the model matter. Each rule of igmodel.py is switched in turn and the model compared
with igraph 1.0.0's community_leiden (objective modularity) on random graphs, parallel edges included, same
generator values on both sides. usage: ig_fit2.py [n graphs] [max vertices]"""
import random, sys
import igraph as ig
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from igtools import Scripted, leiden
from igmodel import Rules, leiden_model

NG = int(sys.argv[1]) if len(sys.argv) > 1 else 200
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 60
rng = random.Random(777)
cases = []
for g in range(NG):
    n = rng.choice([x for x in (6, 10, 16, 30, 60, 120, 250) if x <= NMAX])
    kind = rng.choice(('er', 'planted', 'knn'))
    if kind == 'er':
        p = rng.choice((0.1, 0.3))
        edges = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < p]
    elif kind == 'planted':
        k = rng.choice((2, 3, 5))
        edges = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < (0.5 if i % k == j % k else 0.04)]
    else:
        # neighbour lists that are not symmetric, one edge per entry in row-major order: mutual neighbours are joined twice
        k = min(n - 1, rng.choice((3, 5, 8)))
        pts = [(rng.random(), rng.random()) for _ in range(n)]
        edges = []
        for i in range(n):
            d = sorted(range(n), key=lambda j: (pts[i][0] - pts[j][0]) ** 2 + (pts[i][1] - pts[j][1]) ** 2)
            edges += [(i, j) for j in sorted(d[1:k + 1])]
    twice = rng.random() < 0.3 and kind != 'knn'
    if twice: edges = sorted(edges + [(j, i) for i, j in edges])          # every pair twice, as scanpy hands a symmetric matrix over
    weighted = rng.random() < 0.5
    weights = None
    if weighted:
        w = {}
        for (i, j) in edges: w.setdefault((min(i, j), max(i, j)), round(rng.random() + 0.05, 4))
        weights = [w[(min(i, j), max(i, j))] for i, j in edges]
    res = rng.choice((1.0, 1.0, 1.0, 0.5, 2.0))
    nit = rng.choice((2, -1, -1))
    G = ig.Graph(n=n, edges=edges)
    gen = Scripted(seed=g)
    p = leiden(G, gen, objective_function='modularity', weights=weights, resolution=res, beta=0.01, n_iterations=nit)
    cases.append((n, edges, weights, res, nit, g, list(p.membership), gen.pattern(), kind))

variants = {'the rules as found': Rules(stop='moves'),
            'aggregate levels: only a cluster emptied during the pass is offered': Rules(stop='moves', empty_agg='freed'),
            'all levels: only a cluster emptied during the pass is offered': Rules(stop='moves', empty_all='freed'),
            'until the labels repeat': Rules(stop='labels'),
            'integers without rejection': Rules(stop='moves', reject=False),
            'empty cluster before the neighbouring clusters': Rules(stop='moves', empty='first'),
            'no empty cluster': Rules(stop='moves', empty='none'),
            'the package\'s fastExp': Rules(stop='moves', exp='fast'),
            'no draw for a cluster of one vertex': Rules(stop='moves', single_cluster_draw=False),
            'vertices not tested for being well connected': Rules(stop='moves', well_node=False),
            'clusters not tested for being well connected': Rules(stop='moves', well_cluster=False),
            'a gain of zero does not enter the draw': Rules(stop='moves', nonneg='gt'),
            'clusters refined in order of their number': Rules(stop='moves', cluster_order='id'),
            'final labels by first appearance': Rules(stop='moves', final='first')}
for name, R in variants.items():
    same = 0; same_pat = 0; fails = []
    for (n, edges, weights, res, nit, g, want, pat, kind) in cases:
        gen = Scripted(seed=g)
        try:
            got, it = leiden_model(n, edges, weights, gen, 'modularity', res, 0.01, nit, R)
        except Exception as e:
            got = None
        mp = gen.pattern()
        same += got == want; same_pat += mp == pat
        if got != want or mp != pat: fails.append((g, n, kind, weights is not None, res, nit, len(pat), len(mp)))
    print(f'{name}: membership equal {same} of {len(cases)}; requests equal {same_pat}')
    if name == 'the rules as found':
        for f in fails[:10]: print('     differs: graph %d n=%d %s weighted=%s res=%s nit=%d requests igraph %d model %d' % f)
