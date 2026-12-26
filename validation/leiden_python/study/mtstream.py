"""MT19937 from its published reference algorithm (Matsumoto and Nishimura 1998; init_genrand seeding of 2002), and
the conventions established for leidenalg 0.12.0 by black box: an integer below b is floor(raw * b / 2^32) (with the
rejection that makes it even, 'lemire', as an option), a permutation is a Fisher-Yates shuffle from the last
position down. Nothing here is taken from any implementation's source."""


class MT:
    def __init__(self, seed):
        self.mt = [0] * 624; self.mt[0] = seed & 0xffffffff
        for i in range(1, 624): self.mt[i] = (1812433253 * (self.mt[i - 1] ^ (self.mt[i - 1] >> 30)) + i) & 0xffffffff
        self.i = 624
        self.count = 0

    def raw(self):
        if self.i >= 624:
            mt = self.mt
            for k in range(624):
                y = (mt[k] & 0x80000000) | (mt[(k + 1) % 624] & 0x7fffffff)
                mt[k] = mt[(k + 397) % 624] ^ (y >> 1) ^ (0x9908b0df if y & 1 else 0)
            self.i = 0
        y = self.mt[self.i]; self.i += 1
        y ^= y >> 11; y ^= (y << 7) & 0x9d2c5680; y ^= (y << 15) & 0xefc60000; y ^= y >> 18
        self.count += 1
        return y & 0xffffffff


assert MT(5489).raw() == 3499211612

_cache = {}


def raws(seed, k):
    """The first k raw draws of a seed (cached and extended)."""
    g, lst = _cache.get(seed) or (MT(seed), [])
    while len(lst) < k: lst.append(g.raw())
    _cache[seed] = (g, lst)
    return lst


class Stream:
    """Raw draws of a seed, with a position; integers and shuffles by the conventions above."""

    def __init__(self, seed, lemire=True, skip=0):
        self.seed = seed; self.lemire = lemire; self.count = skip

    def raw(self):
        lst = raws(self.seed, self.count + 1 + 256) if self.count >= len(_cache.get(self.seed, (None, []))[1]) else _cache[self.seed][1]
        r = lst[self.count]; self.count += 1
        return r

    def below(self, b):
        p = self.raw() * b
        if self.lemire:
            l = p & 0xffffffff
            if l < b:
                t = (2 ** 32 - b) % b
                while l < t:
                    p = self.raw() * b; l = p & 0xffffffff
        return p >> 32

    def real(self):
        return self.raw() / 4294967296.0

    def shuffle(self, n):
        a = list(range(n))
        for i in range(n - 1, 0, -1):
            j = self.below(i + 1); a[i], a[j] = a[j], a[i]
        return a
