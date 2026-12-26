"""Black box, continued: self-loops, parallel arcs and the aggregate graphs the library itself builds.
 (a) what aggregate_partition returns (public attributes of the graph): directedness, arcs, loops, order
 (b) candidate rules for merge_nodes_constrained on directed graphs with self-loops and parallel arcs
Public interfaces only."""
import itertools, random, sys
import igraph as ig, leidenalg as la
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from mtstream import Stream
from common import canon

rng = random.Random(7)

# (a) the aggregate graph
n = 9
pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < 0.5]
arcs = sorted(pairs + [(j, i) for i, j in pairs])
G = ig.Graph(n=n, edges=arcs, directed=True)
w = [round(rng.random(), 3) for _ in arcs]
wd = {}
for (i, j), x in zip(arcs, w): wd[(min(i, j), max(i, j))] = x
w = [wd[(min(i, j), max(i, j))] for i, j in arcs]
P = la.RBConfigurationVertexPartition(G, weights=w, initial_membership=[2, 2, 0, 0, 0, 1, 1, 1, 1])
A = P.aggregate_partition()
H = A.graph
print('aggregate of a symmetric directed graph: directed', H.is_directed(), 'vertices', H.vcount(), 'arcs', H.get_edgelist())
print('  edge attributes', H.es.attributes(), {a: H.es[a] for a in H.es.attributes()})
print('  vertex attributes', H.vs.attributes(), {a: H.vs[a] for a in H.vs.attributes()})
print('  membership of the aggregate partition', A.membership)
tot = {}
for (i, j), x in zip(arcs, w):
    k = (P.membership[i], P.membership[j]); tot[k] = tot.get(k, 0) + x
print('  weight between clusters, summed here:', {k: round(v, 6) for k, v in sorted(tot.items())})
Gu = ig.Graph(n=n, edges=pairs, directed=False)
Pu = la.RBConfigurationVertexPartition(Gu, initial_membership=[2, 2, 0, 0, 0, 1, 1, 1, 1])
Hu = Pu.aggregate_partition().graph
print('aggregate of an undirected graph: directed', Hu.is_directed(), 'edges', Hu.get_edgelist(), {a: Hu.es[a] for a in Hu.es.attributes()}, {a: Hu.vs[a] for a in Hu.vs.attributes()})


# (b) rules with loops and parallel arcs
def lib(G, constrained, seed, res):
    o = la.Optimiser(); o.set_rng_seed(seed)
    R = la.CPMVertexPartition(G, resolution_parameter=res)
    C = la.CPMVertexPartition(G, initial_membership=constrained, resolution_parameter=res)
    o.merge_nodes_constrained(R, C)
    return canon(R.membership)


def entries(n, edges, directed, loops):
    """neighbour entries in increasing order; loops: 'no' left out, 'once' one entry per loop arc, 'twice' two"""
    e = [[] for _ in range(n)]
    for (u, v) in edges:
        if u == v:
            if loops == 'once': e[u].append(u)
            elif loops == 'twice': e[u] += [u, u]
            continue
        e[u].append(v); e[v].append(u)
    return [sorted(x) for x in e]


def model(n, nbrs, constrained, seed):
    s = Stream(seed)
    order = s.shuffle(n)
    comm = list(range(n)); size = [1] * n
    for x in order:
        if size[comm[x]] != 1: continue
        cand = [u for u in nbrs[x] if constrained[u] == constrained[x]]
        if not cand: continue
        if s.below(len(cand) + 1) == 0: continue
        u = cand[0 if len(cand) == 1 else s.below(len(cand))]
        if u == x: continue
        size[comm[x]] -= 1; comm[x] = comm[u]; size[comm[u]] += 1
    return canon(comm)


for kind in ('directed with loops', 'undirected with loops', 'directed with parallel arcs', 'undirected with parallel edges'):
    cases = []
    for g in range(80):
        n = rng.choice((4, 6, 9, 14))
        p = rng.choice((0.2, 0.4))
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < p]
        directed = kind.startswith('directed')
        edges = sorted(pairs + [(j, i) for i, j in pairs]) if directed else list(pairs)
        if 'loops' in kind: edges += [(i, i) for i in range(n) if rng.random() < 0.6]
        else: edges += [e for e in edges if rng.random() < 0.4]
        if directed: edges.sort()
        constrained = [rng.randrange(2) for _ in range(n)]
        G = ig.Graph(n=n, edges=edges, directed=directed)
        for seed in range(1, 6): cases.append((n, edges, directed, constrained, seed, lib(G, constrained, seed, 0.0001)))
    for loops in ('no', 'once', 'twice'):
        ok = sum(model(n, entries(n, edges, directed, loops), constrained, seed) == want for (n, edges, directed, constrained, seed, want) in cases)
        print(f'{kind}: loop entries {loops}: {ok} of {len(cases)} equal')
