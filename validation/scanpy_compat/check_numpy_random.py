#!/usr/bin/env python3
"""Every value of the library's numpy generator against numpy, through numpy's public interface.

  check_numpy_random.py PROBE WORK_DIR [--seeds 0,1,2,...] [--sizes 1,2,3,17,1000,...]

For each seed and size the probe (msa_scanpy_compat_probe mode=rng) writes the draws of
RandomState(seed): 32-bit outputs, random_sample, uniform, randint over ten ranges,
standard_normal, normal, permutation (two calls on one stream), choice with and without
replacement, a stream of mixed calls, and the three-word generator of umap-learn and pynndescent
seeded as those packages seed it. Each array must equal numpy's value for value (bit for bit).
Prints one line per routine with the number of seed x size cases and values compared; exits 1 on
any difference.
"""
import argparse
import os
import subprocess
import sys

import numpy as np

RANGES = [(0, 1), (0, 2), (0, 17), (0, 256), (0, 65537), (-2147483647, 2147483646), (0, 4294967296),
          (0, 4294967297), (-5, 5000000000), (0, 9007199254740993)]


def reference(seed, n):
    from pynndescent.utils import tau_rand, tau_rand_int
    ref = {}
    rs = np.random.RandomState(seed)
    ref["uint32.u32"] = rs.randint(0, 2**32, size=n, dtype=np.uint32)
    ref["random_sample.f64"] = np.random.RandomState(seed).random_sample(n)
    ref["uniform_m1_1.f64"] = np.random.RandomState(seed).uniform(-1, 1, n)
    ref["arpack_start.f64"] = np.random.RandomState(seed).uniform(-1, 1, n)
    ref["uniform_2p5_17p25.f64"] = np.random.RandomState(seed).uniform(2.5, 17.25, n)
    for r, (lo, hi) in enumerate(RANGES):
        ref[f"randint_{r}.i64"] = np.random.RandomState(seed).randint(lo, hi, n).astype(np.int64)
    ref["standard_normal.f64"] = np.random.RandomState(seed).standard_normal(n)
    ref["normal_1p5_0p25.f64"] = np.random.RandomState(seed).normal(1.5, 0.25, n)
    rs = np.random.RandomState(seed)
    ref["permutation.i64"] = rs.permutation(n).astype(np.int64)
    ref["permutation_second.i64"] = rs.permutation(n).astype(np.int64)
    ref["choice_replace.i64"] = np.random.RandomState(seed).choice(n, n, replace=True).astype(np.int64)
    ref["choice_no_replace.i64"] = np.random.RandomState(seed).choice(n, n // 2, replace=False).astype(np.int64)
    rs = np.random.RandomState(seed)
    mixed = []
    for _ in range(n):
        mixed.append(rs.standard_normal())
        mixed.append(rs.uniform(0.0, 1.0))
        mixed.append(float(rs.randint(0, 1000)))
    ref["mixed.f64"] = np.asarray(mixed, dtype=np.float64)
    rs = np.random.RandomState(seed)
    state = rs.randint(np.iinfo(np.int32).min + 1, np.iinfo(np.int32).max - 1, 3).astype(np.int64)
    ref["tau_state.i64"] = state.copy()
    ref["tau_rand_int.i32"] = np.asarray([tau_rand_int(state) for _ in range(n)], dtype=np.int32)
    ref["tau_rand.f32"] = np.asarray([tau_rand(state) for _ in range(n)], dtype=np.float32)
    ref["tau_state_after.i64"] = state.copy()
    return ref


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("probe")
    ap.add_argument("work")
    ap.add_argument("--seeds", default="0,1,2,3,4,5,7,42,123,1000,65535,65536,2147483647,2147483648,4294967295")
    ap.add_argument("--sizes", default="1,2,3,5,16,17,100,1000,4097")
    args = ap.parse_args()
    seeds = [int(s) for s in args.seeds.split(",")]
    sizes = [int(s) for s in args.sizes.split(",")]
    kinds = {"u32": np.uint32, "f64": np.float64, "i64": np.int64, "i32": np.int32, "f32": np.float32}
    cases, values, bad = {}, {}, {}
    for seed in seeds:
        for n in sizes:
            out = os.path.join(args.work, f"rng_{seed}_{n}")
            subprocess.run([args.probe, "mode=rng", f"out={out}", f"seed={seed}", f"n={n}"], check=True)
            for name, expect in reference(seed, n).items():
                got = np.fromfile(os.path.join(out, name), dtype=kinds[name.rsplit(".", 1)[1]])
                same = got.shape == expect.shape and got.tobytes() == np.ascontiguousarray(expect).tobytes()
                cases[name] = cases.get(name, 0) + 1
                values[name] = values.get(name, 0) + int(expect.size)
                if not same:
                    bad[name] = bad.get(name, 0) + 1
                    if bad[name] == 1:
                        print(f"DIFFERENT {name} seed={seed} n={n}: {got[:4]} vs {expect[:4]}", file=sys.stderr)
    print("routine\tcases\tvalues\tcases_different")
    for name in cases:
        print(f"{name}\t{cases[name]}\t{values[name]}\t{bad.get(name, 0)}")
    print("numpy", np.__version__, "seeds", len(seeds), "sizes", len(sizes), "all equal" if not bad else "DIFFERENCES")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
