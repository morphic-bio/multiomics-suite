"""Black box: when does igraph 1.0.0's Leiden stop with a negative number of iterations? For the cases of
ig_fit1.py in which the model's rules disagree with igraph on the number of iterations, the quality igraph reports
after 1, 2, 3, ... iterations (same generator values) is printed with full precision. Public interfaces only.
usage: ig_stop.py <objective> <graph index>..."""
import random, sys
import igraph as ig
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from igtools import Scripted, leiden

objective = sys.argv[1]; wanted = [int(x) for x in sys.argv[2:]]
rng = random.Random(4242)
for g in range(max(wanted) + 1):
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
    if g not in wanted: continue
    G = ig.Graph(n=n, edges=edges)
    gen = Scripted(seed=g)
    p = leiden(G, gen, objective_function=objective, weights=weights, resolution=res, beta=0.01, n_iterations=-1)
    total = len(gen.log)
    print(f'graph {g} n={n} edges={len(edges)} weighted={weights is not None} resolution={res}: until stable: {total} requests, quality {p.quality!r}')
    for k in range(1, 9):
        gen = Scripted(seed=g)
        q = leiden(G, gen, objective_function=objective, weights=weights, resolution=res, beta=0.01, n_iterations=k)
        print(f'    {k} iterations: {len(gen.log)} requests, quality {q.quality!r}, clusters {len(set(q.membership))}, membership {q.membership}')
        if len(gen.log) > total: break
