"""Random test graphs for the igraph study (the generator of ig_fit2.py as a function)."""
import random


def cases2(NG, NMAX, seed=777, objective='modularity'):
    rng = random.Random(seed)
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
            k = min(n - 1, rng.choice((3, 5, 8)))
            pts = [(rng.random(), rng.random()) for _ in range(n)]
            edges = []
            for i in range(n):
                d = sorted(range(n), key=lambda j: (pts[i][0] - pts[j][0]) ** 2 + (pts[i][1] - pts[j][1]) ** 2)
                edges += [(i, j) for j in sorted(d[1:k + 1])]
        twice = rng.random() < 0.3 and kind != 'knn'
        if twice: edges = sorted(edges + [(j, i) for i, j in edges])
        weighted = rng.random() < 0.5
        weights = None
        if weighted:
            w = {}
            for (i, j) in edges: w.setdefault((min(i, j), max(i, j)), round(rng.random() + 0.05, 4))
            weights = [w[(min(i, j), max(i, j))] for i, j in edges]
        res = rng.choice((1.0, 1.0, 1.0, 0.5, 2.0))
        nit = rng.choice((2, -1, -1))
        yield dict(g=g, n=n, edges=edges, weights=weights, res=res, nit=nit, kind=kind)
