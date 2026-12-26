"""Black box: the sequence of requests (g = 32-bit word, r = real) igraph 1.0.0's Leiden makes, on graphs whose
partition after the first local moving is known. Public interfaces only."""
import random, sys
import igraph as ig
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from igtools import Scripted, leiden


def show(label, G, t, **kw):
    gen = Scripted(seed=t)
    p = leiden(G, gen, **kw)
    pat = gen.pattern()
    # run-length form
    out = []; i = 0
    while i < len(pat):
        j = i
        while j < len(pat) and pat[j] == pat[i]: j += 1
        out.append(f'{pat[i]}{j - i}'); i = j
    print(f'{label} seed {t}: {" ".join(out)} | membership {p.membership}')


n = 16; centre = 7
star = ig.Graph(n=n, edges=[(centre, l) for l in range(n) if l != centre])
for t in range(8): show('star of 15 leaves, CPM 0.6, 1 iteration', star, t, objective_function='CPM', resolution=0.6, n_iterations=1)
for t in range(4): show('star of 15 leaves, CPM 0.01, 1 iteration', star, t, objective_function='CPM', resolution=0.01, n_iterations=1)
cl = ig.Graph(n=10, edges=[(i, j) for i in range(5) for j in range(i + 1, 5)] + [(i, j) for i in range(5, 10) for j in range(i + 1, 10)])
for t in range(6): show('two cliques of 5, CPM 0.5, 1 iteration', cl, t, objective_function='CPM', resolution=0.5, n_iterations=1)
for t in range(4): show('two cliques of 5, modularity, 1 iteration', cl, t, objective_function='modularity', n_iterations=1)
for t in range(3): show('two cliques of 5, modularity, 2 iterations', cl, t, objective_function='modularity', n_iterations=2)
for t in range(3): show('two cliques of 5, modularity, until stable', cl, t, objective_function='modularity', n_iterations=-1)
iso = ig.Graph(n=7, edges=[(0, 1), (0, 2), (1, 2)])
for t in range(4): show('triangle and four single vertices, CPM 0.5, 1 iteration', iso, t, objective_function='CPM', resolution=0.5, n_iterations=1)
