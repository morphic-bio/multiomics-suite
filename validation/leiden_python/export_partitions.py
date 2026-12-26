"""What the Python packages return on the test graphs, through their public calls only:
  leidenalg   scanpy.tl.leiden(adata, adjacency=m, resolution, n_iterations, random_state)   (its default flavor:
              leidenalg.find_partition on a directed graph with one arc per stored entry and the stored weights)
  igraph      scanpy.tl.leiden(adata, adjacency=m, flavor='igraph', resolution, n_iterations, random_state)
  snapatac2   snapatac2.tl.leiden(m, resolution, n_iterations, random_state)   (igraph, no weights; '-1' for
              clusters under 5 cells)
on the symmetric graphs (all three) and on the neighbour matrix (snapatac2), for resolutions 0.5, 1 and 2 and
seeds 0, 1 and 2 at each function's own number of iterations (-1, 2 as scanpy's tutorial passes with
flavor='igraph', -1), and at resolution 1 for seeds 0 and 1 with the other number (2, -1, 2).
usage: export_partitions.py GRAPH_DIR OUT_DIR   (writes partitions.tsv and versions.txt)"""
import sys, warnings
import numpy as np, scipy.sparse as sp
import anndata as ad, scanpy as sc, snapatac2 as snap, igraph, leidenalg

src, out = sys.argv[1], sys.argv[2]
rows = []
for line in open(f'{src}/graphs.tsv'):
    name, n, m, kind = line.split(); n = int(n)
    e = np.loadtxt(f'{src}/{name}.entries', ndmin=2)
    mat = sp.csr_matrix((e[:, 2].astype(np.float32), (e[:, 0].astype(int), e[:, 1].astype(int))), shape=(n, n))

    def scanpy_call(seed, res, nit, **kw):
        a = ad.AnnData(np.zeros((n, 1), dtype=np.float32))
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            sc.tl.leiden(a, adjacency=mat, resolution=res, n_iterations=nit, random_state=seed, **kw)
        return [int(x) for x in a.obs['leiden']]

    calls = {'snapatac2': (-1, 2, lambda seed, res, nit: [int(x) for x in snap.tl.leiden(mat, resolution=res, n_iterations=nit, random_state=seed)])}
    if kind == 'symmetric':
        calls['leidenalg'] = (-1, 2, lambda seed, res, nit: scanpy_call(seed, res, nit))
        calls['igraph'] = (2, -1, lambda seed, res, nit: scanpy_call(seed, res, nit, flavor='igraph'))
    for target, (own, other, f) in calls.items():
        for res in (0.5, 1, 2):
            for seed in (0, 1, 2):
                rows.append((target, name, res, own, seed, f(seed, res, own)))
        for seed in (0, 1):
            rows.append((target, name, 1, other, seed, f(seed, 1, other)))
with open(f'{out}/partitions.tsv', 'w') as f:
    for target, name, res, nit, seed, lab in rows:
        f.write(f'{target}\t{name}\t{res}\t{nit}\t{seed}\t' + ','.join(map(str, lab)) + '\n')
with open(f'{out}/versions.txt', 'w') as f:
    f.write(f'scanpy {sc.__version__}\nleidenalg {leidenalg.__version__}\nigraph {igraph.__version__}\nsnapatac2 {snap.__version__}\nnumpy {np.__version__}\npython {sys.version.split()[0]}\n')
print(len(rows), 'runs')
