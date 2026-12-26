"""Black box: leidenalg 0.12.0 with seed 0, seed None, negative and large seeds. The visiting order of move_nodes on
a perfect matching (as in la_counter.py) is compared with the shuffle of MT19937 seeded with candidate values.
Public interfaces only."""
import sys
import igraph as ig, leidenalg as la
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from la_counter import _probe, M
from mtstream import Stream


def pattern_of(seed_value):
    s = Stream(seed_value); order = s.shuffle(2 * M); pos = {v: i for i, v in enumerate(order)}
    return [pos[2 * i] < pos[2 * i + 1] for i in range(M)]


def observe(seed):
    o = la.Optimiser()
    if seed is not None: o.set_rng_seed(seed)
    return _probe(o)


def match(obs, value):
    return all(a is None or a == b for a, b in zip(obs, pattern_of(value)))


for seed in (0, 1, 2, 2 ** 31 - 1, 2 ** 31, 2 ** 32 - 1, 2 ** 32, 2 ** 32 + 5, -1, -7):
    try:
        runs = [observe(seed) for _ in range(3)]
    except Exception as e:
        print('seed', seed, 'refused:', type(e).__name__, str(e)[:120]); continue
    stable = runs[0] == runs[1] == runs[2]
    cands = [v for v in (seed & 0xffffffff, seed % (2 ** 31), abs(seed), 5489, 4357, 1, 42) if match(runs[0], v)]
    print('seed', seed, 'three calls equal:', stable, '; equal to MT19937 seeded with:', sorted(set(cands)))
runs = [observe(None) for _ in range(3)]
print('no seed set (fresh Optimiser), three Optimisers equal:', runs[0] == runs[1] == runs[2])
# find_partition with seed 0 and seed None, repeated
G = ig.Graph.Famous('Zachary')
for seed in (0, None, 5):
    ms = [tuple(la.find_partition(G, la.RBConfigurationVertexPartition, n_iterations=-1, seed=seed).membership) for _ in range(6)]
    print('find_partition on the karate club graph, seed', seed, ': distinct results in six calls:', len(set(ms)))
