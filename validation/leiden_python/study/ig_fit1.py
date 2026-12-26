"""Black box: the model of igmodel.py against igraph 1.0.0's community_leiden on random small graphs, with the same
generator values on both sides. Reports, per rule set, how often the membership and the sequence of requests agree,
and where the requests first differ. usage: ig_fit1.py [objective] [n graphs]"""
import random, sys
import igraph as ig
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from igtools import Scripted, leiden
from igmodel import Rules, leiden_model

objective = sys.argv[1] if len(sys.argv) > 1 else 'modularity'
NG = int(sys.argv[2]) if len(sys.argv) > 2 else 150
rng = random.Random(4242)
cases = []
for g in range(NG):
    n = rng.choice((5, 8, 12, 20, 40))
    kind = rng.choice(('er', 'planted'))
    if kind == 'er':
        p = rng.choice((0.15, 0.3, 0.5))
        edges = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < p]
    else:
        k = rng.choice((2, 3, 4))
        edges = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < (0.7 if i % k == j % k else 0.05)]
    weighted = rng.random() < 0.5
    weights = [round(rng.random() + 0.05, 3) for _ in edges] if weighted else None
    res = rng.choice((1.0, 1.0, 0.5, 2.0)) if objective == 'modularity' else rng.choice((0.05, 0.2, 0.5))
    nit = rng.choice((1, 2, -1))
    G = ig.Graph(n=n, edges=edges)
    gen = Scripted(seed=g)
    p = leiden(G, gen, objective_function=objective, weights=weights, resolution=res, beta=0.01, n_iterations=nit)
    cases.append((n, edges, weights, res, nit, g, list(p.membership), gen.pattern()))

variants = {'moves dropped when an aggregate level ends with every vertex alone; until no vertex moves': Rules(stop='moves', alone_lost='aggregate'),
            'until no vertex moves': Rules(stop='moves'), 'until no vertex moves; no empty cluster at aggregate levels': Rules(stop='moves', empty_agg='none'),
            'labels as the levels number them, until the labels repeat': Rules(),
            'labels by first appearance, until no vertex moves': Rules(stop='moves', final='first')}
for name, R in variants.items():
    same = 0; same_pat = 0; firstdiff = []
    for (n, edges, weights, res, nit, g, want, pat) in cases:
        gen = Scripted(seed=g)
        try:
            got, it = leiden_model(n, edges, weights, gen, objective, res, 0.01, nit, R)
        except Exception as e:
            got = None
        mp = gen.pattern()
        same += got == want; same_pat += mp == pat
        if got != want:
            from common import canon
            print(f'    graph {g} n={n} nit={nit} res={res} weighted={weights is not None}: membership differs; same partition: {got is not None and canon(got) == canon(want)}; requests equal: {mp == pat}\n        igraph {want}\n        model  {got}')
        if mp != pat:
            k = next((i for i in range(min(len(mp), len(pat))) if mp[i] != pat[i]), min(len(mp), len(pat)))
            firstdiff.append((g, n, len(edges), weights is not None, res, nit, k, len(pat), len(mp), pat[max(0, k - 6):k + 6], mp[max(0, k - 6):k + 6]))
    print(f'{objective}: {name}: membership equal {same} of {len(cases)}; requests equal {same_pat}')
    for d in firstdiff[:12]: print('    graph %d n=%d edges=%d weighted=%s res=%s nit=%d: first difference at request %d (igraph asks %d, model %d): igraph ..%s.. model ..%s..' % d)
