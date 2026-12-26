"""Black box: candidate rules for leidenalg 0.12.0's merge_nodes_constrained at its default settings, each run from
the same MT19937 stream and compared with what the library returns on random small graphs (Constant Potts Model with
a resolution so small that every merge of connected vertices improves). Public interfaces only; the candidates are
written from the observations of la_refine_pair2.py, not from any source."""
import itertools, random, sys
import igraph as ig, leidenalg as la
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from mtstream import Stream
from common import canon


def lib(G, constrained, seed, res):
    o = la.Optimiser(); o.set_rng_seed(seed)
    R = la.CPMVertexPartition(G, resolution_parameter=res)
    C = la.CPMVertexPartition(G, initial_membership=constrained, resolution_parameter=res)
    o.merge_nodes_constrained(R, C)
    return canon(R.membership)


def neighbour_lists(n, edges, directed, how):
    """how: 'sorted' all neighbour entries in increasing order (an entry per arc end);
            'out-in' the out-neighbours in increasing order, then the in-neighbours in increasing order;
            'in-out' the reverse; 'edge' in the order of the edge list"""
    out = [[] for _ in range(n)]; inn = [[] for _ in range(n)]; inc = [[] for _ in range(n)]
    for (u, v) in edges:
        out[u].append(v); inn[v].append(u); inc[u].append(v)
        if u != v: inc[v].append(u)
    if not directed:
        if how == 'edge': return inc
        return [sorted(x) for x in inc]
    if how == 'sorted': return [sorted(out[v] + inn[v]) for v in range(n)]
    if how == 'out-in': return [sorted(out[v]) + sorted(inn[v]) for v in range(n)]
    if how == 'in-out': return [sorted(inn[v]) + sorted(out[v]) for v in range(n)]
    if how == 'edge': return inc
    raise ValueError(how)


def model(n, nbrs, constrained, seed, v):
    """v: dict of switches.
    restrict: candidates are the neighbours in the vertex's own cluster of the constrained partition ('in'), or all
              neighbours with a move only when the one drawn is in the cluster ('all')
    first:    'd+1' a first draw as an integer below (candidates + 1), zero meaning no move; 'none' no such draw
    one:      True: a single candidate is taken without a draw"""
    s = Stream(seed)
    order = s.shuffle(n)
    comm = list(range(n)); size = [1] * n
    for x in order:
        if size[comm[x]] != 1: continue
        cand = [u for u in nbrs[x] if u != x and (v['restrict'] == 'all' or constrained[u] == constrained[x])]
        if v['restrict'] == 'all' and not any(constrained[u] == constrained[x] for u in cand): cand = [] if v.get('skip_alone', True) else cand
        if not cand: continue
        if v['first'] == 'd+1':
            if s.below(len(cand) + 1) == 0: continue
        idx = 0 if (len(cand) == 1 and v['one']) else s.below(len(cand))
        u = cand[idx]
        if constrained[u] != constrained[x]: continue
        size[comm[x]] -= 1; comm[x] = comm[u]; size[comm[u]] += 1
    return canon(comm), s.count


def random_graph(rng, n, p, kind):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < p]
    if kind == 'undirected': return pairs, False
    if kind == 'symmetric': return sorted(pairs + [(j, i) for i, j in pairs]), True     # row-major order of a symmetric matrix
    if kind == 'directed': return [(i, j) if rng.random() < 0.5 else (j, i) for i, j in pairs], True
    raise ValueError(kind)


if __name__ == '__main__':
    rng = random.Random(20261013)
    variants = []
    for how, restrict, first, one in itertools.product(('sorted', 'out-in', 'in-out', 'edge'), ('in', 'all'), ('d+1', 'none'), (True, False)):
        variants.append(dict(how=how, restrict=restrict, first=first, one=one))
    for kind in ('undirected', 'symmetric', 'directed'):
        for cl in ('one cluster', 'three clusters'):
            cases = []
            for g in range(60):
                n = rng.choice((4, 6, 9, 14, 25))
                edges, directed = random_graph(rng, n, rng.choice((0.15, 0.3, 0.6)), kind)
                constrained = [0] * n if cl == 'one cluster' else [rng.randrange(3) for _ in range(n)]
                G = ig.Graph(n=n, edges=edges, directed=directed)
                for seed in range(1, 6):
                    cases.append((n, edges, directed, constrained, seed, lib(G, constrained, seed, 0.001)))
            res = []
            for v in variants:
                ok = 0
                for (n, edges, directed, constrained, seed, want) in cases:
                    got, _ = model(n, neighbour_lists(n, edges, directed, v['how']), constrained, seed, v)
                    ok += got == want
                res.append((ok, v))
            res.sort(key=lambda t: -t[0])
            print(f'{kind}, {cl}: {len(cases)} graph-seeds')
            for ok, v in res[:6]: print(f'    {ok:4d} equal: {v}')
