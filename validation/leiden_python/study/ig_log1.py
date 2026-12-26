"""Black box: which random numbers does igraph 1.0.0's Graph.community_leiden ask its generator for? A generator
object handed to igraph.set_random_number_generator (a public interface) records every call. Small graphs, the two
callers' settings. Public interfaces only."""
import random, sys
from collections import Counter
import numpy as np
import igraph as ig

sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))


class Logger:
    """Wraps a generator; records (method, arguments, value)."""

    def __init__(self, inner, methods=('random', 'randint', 'gauss', 'getrandbits')):
        self.inner = inner; self.calls = []
        for m in methods:
            if hasattr(inner, m): setattr(self, m, self._wrap(m))

    def _wrap(self, m):
        f = getattr(self.inner, m)

        def g(*a):
            v = f(*a); self.calls.append((m, a, v)); return v
        return g


def summarize(calls, limit=40):
    c = Counter((m, a if m != 'randint' else ('lo=%d' % a[0],)) for m, a, v in calls)
    return dict(c), [(m, a, v if not isinstance(v, float) else round(v, 6)) for m, a, v in calls[:limit]]


def run(G, label, gen, **kw):
    L = Logger(gen)
    ig.set_random_number_generator(L)
    try:
        p = G.community_leiden(**kw)
    finally:
        ig.set_random_number_generator(random)
    counts, first = summarize(L.calls)
    print(label, '| vertices', G.vcount(), 'edges', G.ecount(), '| calls', len(L.calls), counts)
    print('   first calls:', first)
    print('   membership', p.membership, 'quality', p.quality)
    return L.calls, p


rng = random.Random(5)
n = 12
pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < 0.35]
G = ig.Graph(n=n, edges=pairs, directed=False)
print('edges', pairs)
# the generator SnapATAC2 sets: Python's random module, seeded
random.seed(1)
run(G, 'modularity, n_iterations -1, random module seed 1', random, objective_function='modularity', weights=None, resolution=1, beta=0.01, initial_membership=None, n_iterations=-1)
# without getrandbits
random.seed(1)


class NoBits:
    def random(self): return random.random()
    def randint(self, a, b): return random.randint(a, b)
    def gauss(self, m, s): return random.gauss(m, s)


run(G, 'the same, generator without getrandbits', NoBits(), objective_function='modularity', weights=None, resolution=1, beta=0.01, initial_membership=None, n_iterations=-1)
# scanpy's generator object
from scanpy._utils.random import _RNGIgraph
run(G, 'modularity, n_iterations 2, scanpy _RNGIgraph(0)', _RNGIgraph(0), objective_function='modularity', n_iterations=2, resolution=1)
G0 = ig.Graph(n=6)
random.seed(1)
run(G0, 'six vertices without edges, random module', random, objective_function='modularity', n_iterations=2)
G1 = ig.Graph(n=6, edges=[(0, 1), (2, 3), (4, 5)])
random.seed(1)
run(G1, 'three separate edges, random module', random, objective_function='modularity', n_iterations=2)
random.seed(1)
run(G1, 'three separate edges, random module, CPM resolution 0.5', random, objective_function='CPM', resolution=0.5, n_iterations=2)
