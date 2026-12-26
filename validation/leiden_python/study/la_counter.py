"""Black-box instrument: how many raw draws has a leidenalg Optimiser consumed? After the operation under test,
move_nodes is run on a perfect matching of 2m vertices under the Constant Potts Model (resolution 0.5): in each pair
the vertex visited first moves into the other's community, and the surviving ids show which. The pattern of m
comparisons is compared with the shuffle predicted from every stream position 0..K (MT19937, conventions of
mtstream.py); the position that reproduces it is the number of draws consumed. Public interfaces only."""
import sys
import igraph as ig, leidenalg as la
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from mtstream import Stream

M = 24  # pairs


def _probe(o):
    """-> for each pair (2i, 2i+1): True if 2i was visited before 2i+1 (None where not decodable)"""
    n = 2 * M
    matching = [(2 * i, 2 * i + 1) for i in range(M)]
    init = [0] * n
    for i, (u, v) in enumerate(matching):
        init[u] = i; init[v] = 2 * M - 1 - i
    G = ig.Graph(n=n, edges=matching, directed=False)
    p = la.CPMVertexPartition(G, initial_membership=init, resolution_parameter=0.5)
    o.move_nodes(p)
    m = p.membership
    final = [m[u] for u, v in matching]
    assert all(m[u] == m[v] for u, v in matching), 'pair not merged'
    assert sorted(final) == list(range(M)), 'unexpected numbering'
    remaining = sorted(final); res = []
    for i, (u, v) in enumerate(matching):
        if len(remaining) == 1: res.append(None)
        elif final[i] == remaining[0]: res.append(False); remaining.pop(0)   # u's id survived: u was visited later
        elif final[i] == remaining[-1]: res.append(True); remaining.pop()
        else: raise AssertionError('decoding inconsistent')
    return res


def _predict(seed, k, lemire=True):
    s = Stream(seed, lemire=lemire, skip=k)
    order = s.shuffle(2 * M)
    pos = {v: i for i, v in enumerate(order)}
    return [pos[2 * i] < pos[2 * i + 1] for i in range(M)]


def count_draws(operation, seed, kmax=1500, lemire=True):
    """operation(o) is run on a fresh Optimiser seeded with `seed`; returns the list of stream positions consistent
    with what move_nodes does next (one element when the count is determined)."""
    o = la.Optimiser(); o.set_rng_seed(seed)
    operation(o)
    obs = _probe(o)
    hits = []
    for k in range(kmax + 1):
        pr = _predict(seed, k, lemire)
        if all(a is None or a == b for a, b in zip(obs, pr)): hits.append(k)
    return hits


if __name__ == '__main__':
    # self-check: nothing before -> 0; one move_nodes on n isolated vertices -> n - 1
    for seed in (1, 2, 3):
        print('seed', seed, 'no operation:', count_draws(lambda o: None, seed))
        for n in (2, 5, 17, 100):
            def op(o, n=n):
                o.move_nodes(la.CPMVertexPartition(ig.Graph(n=n), resolution_parameter=0.5))
            print('seed', seed, f'move_nodes on {n} isolated vertices:', count_draws(op, seed))
            def op2(o, n=n):
                G = ig.Graph(n=n)
                o.merge_nodes_constrained(la.CPMVertexPartition(G, resolution_parameter=0.5), la.CPMVertexPartition(G, initial_membership=[0] * n, resolution_parameter=0.5))
            print('seed', seed, f'merge_nodes_constrained on {n} isolated vertices in one cluster:', count_draws(op2, seed))
