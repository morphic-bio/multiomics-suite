"""Black-box recovery of the order in which the installed Python leidenalg visits vertices in move_nodes, for a given
seed and number of vertices (public API only). Gadget: a perfect matching under CPM with resolution 0.5; in each pair
exactly one vertex moves into the other's community, and the surviving community id (read through the renumbering by
nested initial ids) says which one stayed. Round-robin matchings give every pairwise comparison; a consistent total
order is required. The direction (does the earlier or the later vertex move) is checked with a three-vertex path."""
import sys, json
import igraph as ig, leidenalg as la

def round_robin(n):
    """n even: n-1 perfect matchings covering all pairs"""
    v = list(range(n)); out = []
    for r in range(n - 1):
        out.append([(v[i], v[n - 1 - i]) for i in range(n // 2)])
        v = [v[0]] + [v[-1]] + v[1:-1]
    return out

def stayed(n, matching, seed, flip=False):
    """returns for each pair the vertex whose community id survived, or raises if the decoding is inconsistent"""
    P = len(matching)
    init = [0] * n
    for i, (u, v) in enumerate(matching):
        if flip: u, v = v, u
        init[u] = i; init[v] = 2 * P - 1 - i
    G = ig.Graph(n=n, edges=matching, directed=False)
    p = la.CPMVertexPartition(G, initial_membership=init, resolution_parameter=0.5)
    o = la.Optimiser(); o.set_rng_seed(seed); o.move_nodes(p)
    m = p.membership
    final = []
    for i, (u, v) in enumerate(matching):
        assert m[u] == m[v], 'pair not merged'
        final.append(m[u])
    assert sorted(final) == list(range(P)), 'unexpected numbering'
    remaining = sorted(final); res = []
    for i, (u, v) in enumerate(matching):
        if flip: u, v = v, u
        if len(remaining) == 1: res.append(None)   # innermost pair: its two ids are adjacent, not decodable
        elif final[i] == remaining[0]: res.append(u); remaining.pop(0)
        elif final[i] == remaining[-1]: res.append(v); remaining.pop()
        else: raise AssertionError('decoding inconsistent')
    return res

def order(n, seed):
    """visiting order under the reading 'the vertex whose id survives was visited later'"""
    later = {}
    for M0 in round_robin(n):
        for M in (M0, M0[1:] + M0[:1]):
            s1 = stayed(n, M, seed); s2 = stayed(n, M, seed, flip=True)
            assert s1 == s2, 'result depends on which id is given to which vertex'
            for (u, v), w in zip(M, s1):
                if w is None: continue
                assert later.get((u, v), w) == w, 'result depends on the order of the pairs'
                later[(u, v)] = w; later[(v, u)] = w
    wins = [sum(1 for u in range(n) if u != v and later[(u, v)] == v) for v in range(n)]   # number of vertices visited before v
    assert sorted(wins) == list(range(n)), 'comparisons are not a total order'
    o = [0] * n
    for v in range(n): o[wins[v]] = v
    return o

def path_check(n, seed, ordr):
    """three-vertex path a-b-c placed on vertices of an n-vertex graph (others isolated), CPM resolution 0.6: who gets b"""
    pos = {v: i for i, v in enumerate(ordr)}; out = []
    for (a, b, c) in [(0, 1, 2), (3, 4, 5), (2, 0, 4), (5, 3, 1)]:
        G = ig.Graph(n=n, edges=[(a, b), (b, c)], directed=False)
        p = la.CPMVertexPartition(G, resolution_parameter=0.6); o = la.Optimiser(); o.set_rng_seed(seed); o.move_nodes(p)
        m = p.membership
        got = 'a' if m[a] == m[b] and m[c] != m[b] else 'c' if m[c] == m[b] and m[a] != m[b] else 'other'
        first = min((a, b, c), key=lambda v: pos[v])
        out.append((got, 'a' if first == a else 'b' if first == b else 'c', 'a' if pos[a] < pos[c] else 'c'))
    return out

if __name__ == '__main__':
    res = {}
    for n in (6, 8, 10, 16, 32):
        for seed in range(1, 13):
            o = order(n, seed); res[f'{n}:{seed}'] = o
            if n <= 8 and seed <= 6: print(n, seed, o, path_check(n, seed, o) if n >= 6 else '')
    json.dump(res, open(sys.argv[1], 'w'))
    print('orders recovered:', len(res))
