"""Instruments for the black-box study of igraph 1.0.0's Graph.community_leiden. igraph asks the generator object
given to igraph.set_random_number_generator for 32-bit words (getrandbits(32)) and for reals (random()); the
objects here hand out chosen or recorded values and record what was asked. Public interfaces only."""
import random
import igraph as ig


class Scripted:
    """Words and reals from lists (then from a seeded Python generator); records the requests as 'g'/'r'."""

    def __init__(self, words=(), reals=(), seed=0):
        self.words = list(words); self.reals = list(reals); self.fallback = random.Random(seed)
        self.log = []        # ('g', value) / ('r', value)
        self.wi = 0; self.ri = 0

    def getrandbits(self, k):
        assert k == 32, k
        if self.wi < len(self.words): v = self.words[self.wi]
        else: v = self.fallback.getrandbits(32)
        self.wi += 1; self.log.append(('g', v)); return v

    def random(self):
        if self.ri < len(self.reals): v = self.reals[self.ri]
        else: v = self.fallback.random()
        self.ri += 1; self.log.append(('r', v)); return v

    def randint(self, a, b):
        raise AssertionError('randint asked')

    def gauss(self, m, s):
        raise AssertionError('gauss asked')

    def pattern(self):
        return ''.join(k for k, v in self.log)


def leiden(G, gen, **kw):
    ig.set_random_number_generator(gen)
    try:
        return G.community_leiden(**kw)
    finally:
        ig.set_random_number_generator(random)
