"""Helpers of the experiment scripts: a partition in canonical form, the adjusted Rand index."""
from collections import Counter


def canon(lab):
    m = {}; out = []
    for x in lab:
        if x not in m: m[x] = len(m)
        out.append(m[x])
    return tuple(out)


def ari(a, b):
    n = len(a)
    nij = Counter(zip(a, b)); ai = Counter(a); bj = Counter(b)
    c2 = lambda x: x * (x - 1) / 2.0
    s = sum(c2(v) for v in nij.values()); sa = sum(c2(v) for v in ai.values()); sb = sum(c2(v) for v in bj.values())
    exp = sa * sb / c2(n); mx = 0.5 * (sa + sb)
    return 1.0 if mx == exp else (s - exp) / (mx - exp)
