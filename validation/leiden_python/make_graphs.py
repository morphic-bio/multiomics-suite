"""Writes the small graphs of analysis/tests/unit/test_leiden_python.cpp as matrices: one line 'i j value' per
stored entry (0-based, row-major), values in single precision with nine significant digits.
  symmetric graphs (both triangles stored, weights in [0.05, 1)): two_cliques, ring_of_cliques, random_30,
    planted_60, planted_120
  a neighbour matrix that is not symmetric (8 nearest of 80 points in the plane, the distance as value): knn_80
usage: make_graphs.py OUT_DIR"""
import random, struct, sys
out = sys.argv[1]; rnd = random.Random(20261013)


def f32(x):
    return struct.unpack('f', struct.pack('f', x))[0]


graphs = {}
graphs['two_cliques'] = (10, [(i, j) for i in range(5) for j in range(i)] + [(i, j) for i in range(5, 10) for j in range(5, i)] + [(4, 5)])
graphs['ring_of_cliques'] = (40, [(c * 5 + i, c * 5 + j) for c in range(8) for i in range(5) for j in range(i)] + [(c * 5 + 4, ((c + 1) % 8) * 5) for c in range(8)])
graphs['random_30'] = (30, [(i, j) for i in range(30) for j in range(i) if rnd.random() < 0.3])
blk = [rnd.randrange(3) for _ in range(60)]
graphs['planted_60'] = (60, [(i, j) for i in range(60) for j in range(i) if rnd.random() < (0.3 if blk[i] == blk[j] else 0.03)])
blk = [rnd.randrange(4) for _ in range(120)]
graphs['planted_120'] = (120, [(i, j) for i in range(120) for j in range(i) if rnd.random() < (0.2 if blk[i] == blk[j] else 0.03)])
with open(f'{out}/graphs.tsv', 'w') as t:
    for name, (n, e) in graphs.items():
        e = sorted({(min(i, j), max(i, j)) for i, j in e})
        w = {p: f32(0.05 + 0.95 * rnd.random()) for p in e}
        ent = sorted([(i, j, w[(i, j)]) for i, j in e] + [(j, i, w[(i, j)]) for i, j in e])
        with open(f'{out}/{name}.entries', 'w') as f:
            for i, j, x in ent: f.write(f'{i}\t{j}\t{x:.9g}\n')
        t.write(f'{name}\t{n}\t{len(ent)}\tsymmetric\n')
    n = 80; k = 8
    pts = [(rnd.random(), rnd.random()) for _ in range(n)]
    ent = []
    for i in range(n):
        d = sorted((((pts[i][0] - pts[j][0]) ** 2 + (pts[i][1] - pts[j][1]) ** 2) ** 0.5, j) for j in range(n) if j != i)[:k]
        ent += [(i, j, f32(x)) for x, j in d]
    ent.sort()
    with open(f'{out}/knn_80.entries', 'w') as f:
        for i, j, x in ent: f.write(f'{i}\t{j}\t{x:.9g}\n')
    t.write(f'knn_80\t{n}\t{len(ent)}\tneighbours\n')
