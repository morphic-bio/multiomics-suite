"""Black box, crafted cases for igraph 1.0.0's Leiden (public interfaces only):
 (a) does a word get rejected when it would make an integer uneven? Six vertices without edges: the first integer is
     below 6; a word w is rejected by the unbiased multiply-shift method when (w * 6 mod 2^32) < (2^32 mod 6) = 4,
     that is for w = 0 and w = 2863311531 (6w = 2^34 + 2). Count the words asked.
 (b) an empty cluster against a neighbouring cluster with the same gain: which is taken?
 (c) does a cluster with a gain of exactly zero enter the draw of the refinement?"""
import sys
import igraph as ig
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from igtools import Scripted, leiden

# (a)
G = ig.Graph(n=6)
for first in (0, 2863311531, 2863311530, 1, 4294967295, 12345):
    gen = Scripted(words=[first], seed=1)
    leiden(G, gen, objective_function='modularity', n_iterations=1)
    print(f'(a) first word {first}: words asked for one shuffle of 6: {gen.pattern().count("g")}; (first * 6) mod 2^32 = {(first * 6) % 2 ** 32}')
G = ig.Graph(n=3)
for first in (0, 1431655765, 2863311531, 7):
    gen = Scripted(words=[first], seed=1)
    leiden(G, gen, objective_function='modularity', n_iterations=1)
    print(f'(a) three vertices, first word {first}: words asked: {gen.pattern().count("g")}; (first * 3) mod 2^32 = {(first * 3) % 2 ** 32} (rejected below 2^32 mod 3 = 1)')

# (b) vertex 0 starts with vertex 1 (no edge between them: staying costs 1 * 1 * resolution), and has an edge of
# weight 1 to vertex 2, which is alone: joining 2 gains 1 - 1 * 1 * 1 = 0 at resolution 1, as an empty cluster does.
for init, label in (([0, 0, 1], 'vertices 0 and 1 together, 2 apart'),):
    res = set()
    for s in range(8):
        gen = Scripted(seed=s)
        p = leiden(ig.Graph(n=3, edges=[(0, 2)]), gen, objective_function='CPM', weights=[1.0], resolution=1.0, n_iterations=1, initial_membership=init, node_weights=[1.0, 1.0, 1.0])
        res.add((tuple(p.membership), gen.pattern()))
    print('(b)', label, ': joining 2 and an empty cluster both gain 0 over leaving; results over 8 seeds:', sorted(res))
for w in (1.5, 1.0, 0.5):
    res = set()
    for s in range(8):
        gen = Scripted(seed=s)
        p = leiden(ig.Graph(n=3, edges=[(0, 2)]), gen, objective_function='CPM', weights=[w], resolution=1.0, n_iterations=1, initial_membership=[0, 0, 1], node_weights=[1.0, 1.0, 1.0])
        res.add((tuple(p.membership), gen.pattern()))
    print(f'(b) the same with edge weight {w} (joining 2 gains {w - 1.0}):', sorted(res))

# (c) one cluster {0, 1, 2}: edges 0-1 weight 1 and 0-2 weight 1.05, vertex weights 1, resolution 1: for vertex 0 the
# gain of joining 1 is exactly 0, of joining 2 it is 0.05. beta = 0.01: exp(0) = 1 for staying, 1 for cluster of 1
# if it enters, exp(5) = 148.4 for cluster of 2. A real of 0.01 falls in the second slot only if that slot exists.
import math
for real in (0.004, 0.01, 0.012, 0.02, 0.5):
    res = {}
    for s in range(40):
        # words are from the seed; the reals are all `real`
        gen = Scripted(reals=[real] * 50, seed=s)
        p = leiden(ig.Graph(n=3, edges=[(0, 1), (0, 2), (1, 2)]), gen, objective_function='CPM', weights=[1.0, 1.05, 3.0], resolution=1.0, beta=0.01, n_iterations=1,
                   initial_membership=[0, 0, 0], node_weights=[1.0, 1.0, 1.0])
        res[(tuple(p.membership), gen.pattern())] = res.get((tuple(p.membership), gen.pattern()), 0) + 1
    print(f'(c) every real = {real}: results over 40 seeds: {res}')
print('(c) slots for vertex 0 visited first: stay 1; cluster of 1: 1 if a zero gain enters; cluster of 2: exp(5) =', math.exp(5), '-> thresholds 1/150.4 =', 1 / (2 + math.exp(5)), 'and 2/150.4 =', 2 / (2 + math.exp(5)), '; without the zero-gain slot 1/149.4 =', 1 / (1 + math.exp(5)))
