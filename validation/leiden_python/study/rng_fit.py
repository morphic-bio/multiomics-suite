"""Which generic generator + shuffle reproduces the visiting orders recovered by black box (q4_order.py)?
MT19937 is written here from its published reference algorithm (Matsumoto and Nishimura 1998; init_genrand seeding of 2002).
Candidates are generic textbook variants; nothing is taken from any implementation's source."""
import json, sys, itertools
class MT:
    def __init__(self, seed):
        self.mt = [0] * 624; self.mt[0] = seed & 0xffffffff
        for i in range(1, 624): self.mt[i] = (1812433253 * (self.mt[i - 1] ^ (self.mt[i - 1] >> 30)) + i) & 0xffffffff
        self.i = 624
    def raw(self):
        if self.i >= 624:
            mt = self.mt
            for k in range(624):
                y = (mt[k] & 0x80000000) | (mt[(k + 1) % 624] & 0x7fffffff)
                mt[k] = mt[(k + 397) % 624] ^ (y >> 1) ^ (0x9908b0df if y & 1 else 0)
            self.i = 0
        y = self.mt[self.i]; self.i += 1
        y ^= y >> 11; y ^= (y << 7) & 0x9d2c5680; y ^= (y << 15) & 0xefc60000; y ^= y >> 18
        return y & 0xffffffff
assert MT(5489).raw() == 3499211612
def maps():
    def m_mod(g, m): return g.raw() % m
    def m_mul(g, m): return (g.raw() * m) >> 32
    def m_real53(g, m):
        a = g.raw() >> 5; b = g.raw() >> 6
        return int((a * 67108864.0 + b) / 9007199254740992.0 * m)
    def m_mask_low(g, m):
        mask = 1
        while mask < m: mask <<= 1
        mask -= 1
        while True:
            r = g.raw() & mask
            if r < m: return r
    def m_mask_high(g, m):
        bits = max(1, (m - 1).bit_length())
        while True:
            r = g.raw() >> (32 - bits)
            if r < m: return r
    def m_mod31(g, m): return (g.raw() >> 1) % m
    def m_lemire(g, m):
        x = g.raw(); p = x * m; l = p & 0xffffffff
        if l < m:
            t = (2 ** 32 - m) % m
            while l < t: x = g.raw(); p = x * m; l = p & 0xffffffff
        return p >> 32
    def m_modrej(g, m):
        lim = (2 ** 32 // m) * m
        while True:
            r = g.raw()
            if r < lim: return r % m
    return {'raw % m': m_mod, 'floor(raw * m / 2^32)': m_mul, 'floor(53-bit real * m)': m_real53, 'low bits with rejection': m_mask_low,
            'high bits with rejection': m_mask_high, '(raw >> 1) % m': m_mod31, 'multiply-shift with rejection': m_lemire, 'raw % m with rejection': m_modrej}
def shuffles():
    def back(n, R):   # i = n-1 .. 1, j in [0, i]
        a = list(range(n))
        for i in range(n - 1, 0, -1): j = R(i + 1); a[i], a[j] = a[j], a[i]
        return a
    def fwd(n, R):    # i = 0 .. n-2, j in [i, n-1]
        a = list(range(n))
        for i in range(n - 1): j = i + R(n - i); a[i], a[j] = a[j], a[i]
        return a
    def insideout(n, R):
        a = list(range(n))
        for i in range(1, n): j = R(i + 1); a[i], a[j] = a[j], a[i]
        return a
    def back_n(n, R):  # i = n-1 .. 0, j in [0, i] (one extra draw)
        a = list(range(n))
        for i in range(n - 1, -1, -1): j = R(i + 1); a[i], a[j] = a[j], a[i]
        return a
    def naive(n, R):
        a = list(range(n))
        for i in range(n): j = R(n); a[i], a[j] = a[j], a[i]
        return a
    return {'backward Fisher-Yates (i = n-1..1, j in [0,i])': back, 'forward Fisher-Yates (i = 0..n-2, j in [i,n-1])': fwd, 'inside-out (i = 1..n-1, j in [0,i])': insideout,
            'backward with i down to 0': back_n, 'swap each i with any j': naive}
if __name__ == '__main__':
    obs = json.load(open(sys.argv[1]))
    hits = []
    for (sn, sh), (mn, mp) in itertools.product(shuffles().items(), maps().items()):
        for view in ('order', 'reversed order', 'inverse permutation'):
            ok = 0
            for key, o in obs.items():
                n, seed = map(int, key.split(':'))
                g = MT(seed); a = sh(n, lambda m: mp(g, m))
                if view == 'reversed order': a = a[::-1]
                if view == 'inverse permutation':
                    b = [0] * n
                    for i, v in enumerate(a): b[v] = i
                    a = b
                ok += a == o
            if ok: hits.append((ok, sn, mn, view))
    for h in sorted(hits, reverse=True)[:8]: print(f'{h[0]}/{len(obs)} orders reproduced: {h[1]}; {h[2]}; read as {h[3]}')
    if not hits: print('no candidate reproduces any order')
