"""Constructed inputs of test_scanpy_compat.py, shared with the script that wrote its reference
files (validation/scanpy_compat/make_reference.py). Everything is drawn from numpy's legacy
RandomState, whose streams do not change between numpy versions."""
import numpy as np
from scipy import sparse

N_CELLS, N_GENES, N_GROUPS = 250, 300, 4
N_TOP, N_COMPS, N_NEIGHBORS = 60, 10, 15


def counts():
    """Counts of four groups of cells; some genes without counts, some duplicated."""
    rs = np.random.RandomState(20261013)
    group = rs.randint(0, N_GROUPS, N_CELLS)
    base = rs.gamma(0.3, 1.0, size=N_GENES)
    lift = np.ones((N_GROUPS, N_GENES))
    for k in range(N_GROUPS):
        lift[k, rs.choice(N_GENES, 25, replace=False)] = rs.uniform(3, 12, 25)
    depth = rs.uniform(0.5, 2.0, size=N_CELLS)
    x = rs.poisson(depth[:, None] * base[None, :] * lift[group]).astype(np.float32)
    x[:, 5] = 0
    x[:, 17] = 0
    x[:, 40] = x[:, 41]
    x[:, 123] = 0
    x[rs.uniform(size=x.shape) < 0.35] = 0
    x[:, 200] = 0
    x[3, 200] = 2
    x[:, 201] = 0
    x[3, 201] = 2
    return sparse.csr_matrix(x), group.astype(np.int32)


# Embeddings for the approximate search: (name, cells, dimensions, seed of the embedding).
# The dimensions cover every path of the two kernels: fewer than 4 values, 4 to 31, blocks of 32
# with and without a four-wide and a one-by-one remainder.
NND_CASES = [("d3", 1200, 3, 11), ("d20", 1500, 20, 12), ("d35", 1300, 35, 13), ("d50", 2500, 50, 14), ("d64", 1100, 64, 15)]
NND_SEEDS = [0, 5]


def embedding(n, d, seed):
    rs = np.random.RandomState(seed)
    centres = rs.normal(scale=4.0, size=(8, d))
    which = rs.randint(0, 8, n)
    x = centres[which] + rs.normal(size=(n, d)) * rs.uniform(0.5, 2.0, size=(n, 1))
    x[7] = x[3]  # two identical rows
    return np.ascontiguousarray(x, dtype=np.float32)


# Fewer cells than the 16 items of the search: the leaves cannot fill the heaps, so every cell
# draws random cells from the index's generator, and lists keep -1 where no cell was found.
NND_SMALL_CASES = [("small12", 12, 5, 21), ("small9", 9, 50, 23), ("small16", 16, 3, 22)]
NND_SMALL_SEEDS = [0, 3]


def small_embedding(n, d, seed):
    return np.ascontiguousarray(np.random.RandomState(seed).normal(size=(n, d)), dtype=np.float32)


def nnd_arguments(n):
    """n_trees and n_iters as scanpy's neighbors() sets them."""
    return int(min(64, 5 + round(n ** 0.5 / 20.0))), int(max(5, round(np.log2(n))))


def graph_lists():
    """Neighbour lists (cell itself first) with the degenerate rows of the graph step: equal
    distances, distances of 0 to other cells, very large and very small distances, a list that
    does not start with the cell."""
    rs = np.random.RandomState(99)
    n, k = 60, N_NEIGHBORS
    idx = np.zeros((n, k), dtype=np.int32)
    dist = np.zeros((n, k), dtype=np.float64)
    for i in range(n):
        others = np.array([j for j in rs.permutation(n) if j != i][: k - 1])
        d = np.sort(rs.gamma(2.0, 1.0, size=k - 1)).astype(np.float32)
        idx[i, 0], idx[i, 1:] = i, others
        dist[i, 1:] = d
    dist[1, 1:] = 0.75                      # all equal
    dist[2, 1:5] = 0.0                      # four cells at distance 0
    dist[3, 1:] = 0.0                       # every cell at distance 0
    dist[4, 1:] *= 1e6                      # very large
    dist[5, 1:] *= 1e-6                     # very small
    dist[6, 1:] = np.float32(3.0) + np.arange(k - 1) * np.float32(1e-6)   # nearly equal
    idx[7, 0], idx[7, 1] = idx[7, 1], idx[7, 0]                             # the cell is the second item
    dist[7, 0], dist[7, 1] = 0.0, 0.0
    dist[9, 1:] = np.sort(rs.gamma(2.0, 1.0, size=k - 1)).astype(np.float32) * 40 + 1e-3
    return idx, dist.astype(np.float32).astype(np.float64)


def big_counts():
    """Counts up to tens of thousands: their squares are not single-precision numbers, so the
    variance of flavour seurat_v3 depends on whether the counts are integers or single precision."""
    rs = np.random.RandomState(6)
    n, g = 120, 40
    x = rs.poisson(rs.gamma(0.5, 4000.0, size=(1, g)) * rs.uniform(0.2, 3.0, size=(n, 1))).astype(np.float32)
    x[rs.uniform(size=x.shape) < 0.2] = 0
    return sparse.csr_matrix(x)


def wide_matrix():
    """Single-precision values over sixty binary orders of magnitude: per-gene sums that depend
    on the order of addition, so on the number of numba threads in scanpy."""
    rs = np.random.RandomState(4)
    n, g = 257, 40
    x = (2.0 ** rs.uniform(-30, 30, size=(n, g))).astype(np.float32)
    x[rs.uniform(size=x.shape) < 0.3] = 0
    return sparse.csr_matrix(x)
