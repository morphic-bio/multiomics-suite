"""Black box: how igraph 1.0.0's Leiden turns 32-bit words into its first vertex order. A star with 15 leaves under
the Constant Potts Model with resolution 0.6 (two single vertices merge, a third does not join a pair): the leaf
visited before every other leaf and before the centre ends with the centre. The words are chosen here, so every
candidate shuffle and integer rule predicts the vertex visited first. Public interfaces only; candidates are generic."""
import itertools, random, sys
import igraph as ig
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from igtools import Scripted, leiden

n = 16; centre = 7
leaves = [v for v in range(n) if v != centre]
G = ig.Graph(n=n, edges=[(centre, l) for l in leaves])


def maps():
    def m_mod(W, m): return next(W) % m
    def m_mul(W, m): return (next(W) * m) >> 32
    def m_mask_low(W, m):
        mask = 1
        while mask < m: mask <<= 1
        mask -= 1
        while True:
            r = next(W) & mask
            if r < m: return r
    def m_mask_high(W, m):
        bits = max(1, (m - 1).bit_length())
        while True:
            r = next(W) >> (32 - bits)
            if r < m: return r
    def m_lemire(W, m):
        x = next(W); p = x * m; l = p & 0xffffffff
        if l < m:
            t = (2 ** 32 - m) % m
            while l < t: x = next(W); p = x * m; l = p & 0xffffffff
        return p >> 32
    def m_modrej(W, m):
        lim = (2 ** 32 // m) * m
        while True:
            r = next(W)
            if r < lim: return r % m
    return {'word % m': m_mod, 'floor(word * m / 2^32)': m_mul, 'low bits with rejection': m_mask_low, 'high bits with rejection': m_mask_high,
            'multiply-shift with rejection': m_lemire, 'word % m with rejection': m_modrej}


def shuffles():
    def back(n, R):
        a = list(range(n))
        for i in range(n - 1, 0, -1): j = R(i + 1); a[i], a[j] = a[j], a[i]
        return a
    def fwd(n, R):
        a = list(range(n))
        for i in range(n - 1): j = i + R(n - i); a[i], a[j] = a[j], a[i]
        return a
    def insideout(n, R):
        a = list(range(n))
        for i in range(1, n): j = R(i + 1); a[i], a[j] = a[j], a[i]
        return a
    def naive(n, R):
        a = list(range(n))
        for i in range(n): j = R(n); a[i], a[j] = a[j], a[i]
        return a
    return {'backward Fisher-Yates (i = n-1..1, j in [0,i])': back, 'forward Fisher-Yates (i = 0..n-2, j in [i,n-1])': fwd,
            'inside-out (i = 1..n-1, j in [0,i])': insideout, 'swap each i with any j': naive}


rng = random.Random(99)
obs = []
words_used = []
for t in range(400):
    words = [rng.getrandbits(32) for _ in range(64)]
    gen = Scripted(words=words, seed=t)
    p = leiden(G, gen, objective_function='CPM', resolution=0.6, n_iterations=1)
    m = p.membership
    mates = [l for l in leaves if m[l] == m[centre]]
    first_run = 0
    for k, v in gen.log:
        if k != 'g': break
        first_run += 1
    obs.append((words, mates))
    words_used.append(first_run)
print('runs', len(obs), '; leaves with the centre per run:', sorted(set(len(m) for w, m in obs)), '; words asked before the first real:', sorted(set(words_used)))
hits = []
for (sn, sh), (mn, mp) in itertools.product(shuffles().items(), maps().items()):
    for view in ('order', 'reversed order', 'inverse permutation'):
        ok = 0; centre_first = 0
        for words, mates in obs:
            W = iter(words)
            a = sh(n, lambda m: mp(W, m))
            if view == 'reversed order': a = a[::-1]
            if view == 'inverse permutation':
                b = [0] * n
                for i, v in enumerate(a): b[v] = i
                a = b
            if a[0] == centre: centre_first += 1; continue
            ok += mates == [a[0]]
        hits.append((ok, centre_first, sn, mn, view))
for h in sorted(hits, reverse=True)[:6]:
    print(f'{h[0]} of {len(obs) - h[1]} runs with a leaf first predicted (centre first in {h[1]}): {h[2]}; {h[3]}; read as {h[4]}')
