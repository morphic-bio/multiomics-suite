#!/usr/bin/env python3
"""Print the expected values of tests/unit/test_numpy_random.cpp and test_scanpy_rna.cpp from
numpy, pynndescent and umap-learn through their public interfaces (run once; paste the output)."""
import numpy as np

np.set_printoptions(floatmode="unique", linewidth=10**6)


def cxx(values, fmt):
    return "{" + ", ".join(fmt(v) for v in values) + "}"


def dbl(v):
    return float(v).hex()


def flt(v):
    return float(v).hex() + "f"


def i64(v):
    return str(int(v)) + "LL"


for seed in (0, 42, 4294967295):
    rs = np.random.RandomState(seed)
    print(f"// seed {seed}")
    print("uint32", cxx(rs.randint(0, 2**32, size=6, dtype=np.uint32), lambda v: str(int(v)) + "u"))
    print("random_sample", cxx(np.random.RandomState(seed).random_sample(6), dbl))
    print("uniform(-1,1)", cxx(np.random.RandomState(seed).uniform(-1, 1, 6), dbl))
    print("randint(0,17)", cxx(np.random.RandomState(seed).randint(0, 17, 8), i64))
    print("randint(tau range)", cxx(np.random.RandomState(seed).randint(-2147483647, 2147483646, 6), i64))
    print("randint(-5,5e9)", cxx(np.random.RandomState(seed).randint(-5, 5000000000, 6), i64))
    print("standard_normal", cxx(np.random.RandomState(seed).standard_normal(7), dbl))
    print("permutation(10)", cxx(np.random.RandomState(seed).permutation(10), i64))
    print("choice(20,5,False)", cxx(np.random.RandomState(seed).choice(20, 5, replace=False), i64))
    from pynndescent.utils import tau_rand, tau_rand_int
    state = np.random.RandomState(seed).randint(-2147483647, 2147483646, 3).astype(np.int64)
    print("tau_rand_int", cxx([tau_rand_int(state) for _ in range(6)], lambda v: str(int(v))))
    print("tau_rand", cxx([tau_rand(state) for _ in range(4)], flt))

# kernels
from pynndescent.distances import squared_euclidean
from pynndescent.rp_trees import euclidean_random_projection_split
rs = np.random.RandomState(3)
for dim in (1, 3, 4, 7, 31, 32, 33, 36, 50, 64, 67, 100):
    a = rs.normal(size=dim).astype(np.float32) * 3
    b = rs.normal(size=dim).astype(np.float32) * 3
    print(f"squared_euclidean dim {dim}", flt(squared_euclidean(a, b)))
print("// values of the kernel test are regenerated in the test from RandomState(3).normal")

# argsort with ties
v = np.asarray([3, 1, 2, 1, 3, 2, 2, 1, 0, 3, 1, 2, 0, 0, 3, 1, 2, 2, 1, 0, 3, 3, 1, 0, 2], dtype=np.float64)
print("argsort", cxx(np.argsort(v), i64))
