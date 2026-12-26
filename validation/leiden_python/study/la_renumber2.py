"""Black box: the key of leidenalg 0.12.0's community numbering when vertices have sizes (aggregate levels):
renumber_communities() on partitions with chosen node sizes; and the ids move_nodes leaves. Public interfaces only."""
import random, sys
import igraph as ig, leidenalg as la

rng = random.Random(11)
sizes = [4, 1, 1, 1, 1, 2, 2, 3, 1]
init = [0, 2, 2, 2, 2, 1, 1, 3, 3]
P = la.CPMVertexPartition(ig.Graph(n=9), initial_membership=init, node_sizes=sizes, resolution_parameter=1)
P.renumber_communities()
print('node sizes', sizes, 'membership', init, '-> renumbered', list(P.membership))
fail = {'size desc, id asc': 0, 'size desc, members desc, id asc': 0, 'members desc, id asc': 0, 'size desc, members asc, id asc': 0}
T = 400
for t in range(T):
    n = rng.randrange(4, 24); k = rng.randrange(1, n + 1)
    init = [rng.randrange(k) for _ in range(n)]
    sizes = [rng.choice((1, 1, 2, 3)) for _ in range(n)]
    P = la.CPMVertexPartition(ig.Graph(n=n), initial_membership=init, node_sizes=sizes, resolution_parameter=1)
    P.renumber_communities()
    got = list(P.membership)
    cs = {}; cm = {}
    for c, s in zip(init, sizes): cs[c] = cs.get(c, 0) + s; cm[c] = cm.get(c, 0) + 1
    keys = {'size desc, id asc': lambda c: (-cs[c], c), 'size desc, members desc, id asc': lambda c: (-cs[c], -cm[c], c),
            'members desc, id asc': lambda c: (-cm[c], c), 'size desc, members asc, id asc': lambda c: (-cs[c], cm[c], c)}
    for name, key in keys.items():
        m = {c: r for r, c in enumerate(sorted(cs, key=key))}
        fail[name] += got != [m[c] for c in init]
print(f'{T} random partitions with vertex sizes; failures per candidate key:', fail)
