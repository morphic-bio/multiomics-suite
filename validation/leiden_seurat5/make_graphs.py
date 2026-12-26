"""Writes the small graphs of the unit test as edge lists (0-based, each pair once). usage: make_graphs.py OUT_DIR"""
import random, sys
out = sys.argv[1]; rnd = random.Random(20261013)
graphs = {}
graphs['two_cliques'] = (10, [(i, j) for i in range(5) for j in range(i)] + [(i, j) for i in range(5, 10) for j in range(5, i)] + [(4, 5)])
graphs['isolated'] = (7, [(0, 1), (1, 2), (0, 2), (4, 5)])
graphs['ring_of_cliques'] = (40, [(c * 5 + i, c * 5 + j) for c in range(8) for i in range(5) for j in range(i)] + [(c * 5 + 4, ((c + 1) % 8) * 5) for c in range(8)])
graphs['random_30'] = (30, [(i, j) for i in range(30) for j in range(i) if rnd.random() < 0.3])
blk = [rnd.randrange(3) for _ in range(60)]
graphs['planted_60'] = (60, [(i, j) for i in range(60) for j in range(i) if rnd.random() < (0.3 if blk[i] == blk[j] else 0.03)])
blk = [rnd.randrange(6) for _ in range(200)]
graphs['planted_200'] = (200, [(i, j) for i in range(200) for j in range(i) if rnd.random() < (0.25 if blk[i] == blk[j] else 0.02)])
with open(f'{out}/graphs.tsv', 'w') as t:
    for name, (n, e) in graphs.items():
        e = sorted({(min(i, j), max(i, j)) for i, j in e})
        with open(f'{out}/{name}.edges', 'w') as f:
            for i, j in e: f.write(f'{i}\t{j}\n')
        t.write(f'{name}\t{n}\t{len(e)}\n')
