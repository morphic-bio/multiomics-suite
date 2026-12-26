"""The two generator objects igraph is handed by the callers, rebuilt from MT19937's published reference algorithm
(init_genrand and init_by_array of Matsumoto and Nishimura, 2002) and checked value for value through the objects'
public methods:
 - SnapATAC2: Python's random module after random.seed(s): getrandbits(32) and random()
 - scanpy: scanpy._utils.random._RNGIgraph(s) (readable, BSD): getrandbits(32) = RandomState(s).tomaxint() & (2^32 - 1),
   random() = RandomState(s).random()"""
import random, sys
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from scanpy._utils.random import _RNGIgraph

N = 624


class MT:
    def __init__(self):
        self.mt = [0] * N; self.i = N

    def init_genrand(self, s):
        self.mt[0] = s & 0xffffffff
        for i in range(1, N): self.mt[i] = (1812433253 * (self.mt[i - 1] ^ (self.mt[i - 1] >> 30)) + i) & 0xffffffff
        self.i = N
        return self

    def init_by_array(self, key):
        self.init_genrand(19650218)
        mt = self.mt; i = 1; j = 0
        for _ in range(max(N, len(key))):
            mt[i] = ((mt[i] ^ ((mt[i - 1] ^ (mt[i - 1] >> 30)) * 1664525)) + key[j] + j) & 0xffffffff
            i += 1; j += 1
            if i >= N: mt[0] = mt[N - 1]; i = 1
            if j >= len(key): j = 0
        for _ in range(N - 1):
            mt[i] = ((mt[i] ^ ((mt[i - 1] ^ (mt[i - 1] >> 30)) * 1566083941)) - i) & 0xffffffff
            i += 1
            if i >= N: mt[0] = mt[N - 1]; i = 1
        mt[0] = 0x80000000
        self.i = N
        return self

    def word(self):
        if self.i >= N:
            mt = self.mt
            for k in range(N):
                y = (mt[k] & 0x80000000) | (mt[(k + 1) % N] & 0x7fffffff)
                mt[k] = mt[(k + 397) % N] ^ (y >> 1) ^ (0x9908b0df if y & 1 else 0)
            self.i = 0
        y = self.mt[self.i]; self.i += 1
        y ^= y >> 11; y ^= (y << 7) & 0x9d2c5680; y ^= (y << 15) & 0xefc60000; y ^= y >> 18
        return y & 0xffffffff

    def real53(self):
        a = self.word() >> 5; b = self.word() >> 6
        return (a * 67108864.0 + b) / 9007199254740992.0


def python_key(seed):
    s = abs(seed); key = []
    while True:
        key.append(s & 0xffffffff); s >>= 32
        if s == 0: break
    return key


ok = tot = 0
for seed in [0, 1, 2, 3, 5, 42, 12345, 2 ** 31 - 1, 2 ** 31, 2 ** 32 - 1, 2 ** 32, 2 ** 32 + 5, 2 ** 40 + 77, 2 ** 64 - 1, -1, -5]:
    random.seed(seed)
    g = MT().init_by_array(python_key(seed))
    good = True
    for k in range(3000):
        if k % 3 == 2: good &= random.random() == g.real53()
        else: good &= random.getrandbits(32) == g.word()
    ok += good; tot += 1
print(f'Python random module, random.seed(s) with 16 seeds (0, small, 2^31, 2^32 and above, negative): 3,000 mixed getrandbits(32) and random() calls each equal: {ok} of {tot}')

ok = tot = 0
for seed in [0, 1, 2, 3, 5, 42, 12345, 2 ** 31 - 1, 2 ** 31, 2 ** 32 - 1]:
    r = _RNGIgraph(seed)
    g = MT().init_genrand(seed)
    good = True
    for k in range(3000):
        if k % 3 == 2: good &= r.random() == g.real53()
        else:
            hi = g.word(); lo = g.word()
            good &= r.getrandbits(32) == (((hi & 1) << 31) | (lo >> 1))
    ok += good; tot += 1
print(f'scanpy _RNGIgraph(s) with 10 seeds: 3,000 mixed getrandbits(32) and random() calls each equal to (two outputs: low bit of the first, upper 31 bits of the second) and the 53-bit real: {ok} of {tot}')
print('numpy', np.__version__, 'python', sys.version.split()[0])
