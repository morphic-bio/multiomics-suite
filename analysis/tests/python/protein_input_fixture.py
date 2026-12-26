"""Construct deposited-style protein counts with hashtags and no empty droplets."""
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
import scipy.io
import h5py


def fixture():
    rng = np.random.RandomState(23)
    names = [f"protein{j}" for j in range(36)] + [f"IgG{j}_isotype" for j in range(4)]
    ambient = rng.gamma(2, 1.5, len(names))
    empty = rng.poisson(ambient * np.exp(rng.normal(0, .35, (150, 1))))
    cells = rng.poisson(ambient * 10 * np.exp(rng.normal(0, .5, (80, len(names)))))
    cells[:, :10] += 200
    x = np.vstack([cells, empty])
    # Inclusive upper bound and both neighbouring excluded counts; lower bound is irrational.
    for j, total in enumerate([31, 32, 1000, 1001], 80):
        x[j] = 0
        x[j, 0] = total
    x = np.hstack([x, rng.poisson(500, (len(x), 6))])
    names += [f"hashtag{j}" for j in range(6)]
    barcodes = [f"CELL{j:04d}-1" for j in range(len(x))]
    # Interleave passing and failing RNA cells so source order matters.
    order = rng.permutation(len(x))
    x = x[order]
    barcodes = [barcodes[i] for i in order]
    rna = np.where(order[:, None] < 80, np.full((len(x), 40), 5), 0)
    genes = [f"gene{j}" for j in range(40)]
    a = ad.AnnData(sp.csr_matrix(rna), obs=pd.DataFrame(index=barcodes), var=pd.DataFrame(index=genes))
    return a, names, x, list(reversed(names[:40]))


def write_inputs(root):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    a, names, x, proteins = fixture()
    a.write_h5ad(root / 'rna.h5ad')
    (root / 'proteins.txt').write_text('\n'.join(proteins) + '\n')
    (root / 'cells.txt').write_text('\n'.join(a.obs_names) + '\n')
    (root / 'kept.txt').write_text('\n'.join(a.obs_names[np.asarray(a.X.sum(1)).ravel() > 0]) + '\n')
    for name, cols, rows in [('raw', list(range(len(names))), list(range(a.n_obs))),
                             ('selected', [names.index(p) for p in proteins], list(range(a.n_obs)))]:
        d = root / name
        d.mkdir(exist_ok=True)
        with gzip.open(d / 'features.tsv.gz', 'wt') as f:
            for j in cols:
                f.write(f'{names[j]}\t{names[j]}\tAntibody Capture\n')
        with gzip.open(d / 'barcodes.tsv.gz', 'wt') as f:
            f.write('\n'.join(a.obs_names[rows]) + '\n')
        with gzip.open(d / 'matrix.mtx.gz', 'wb') as f:
            scipy.io.mmwrite(f, sp.coo_matrix(x[rows][:, cols].T), symmetry='general')
    # Public HDF5 count format used by the reference chain's loader.
    m = sp.csc_matrix(np.vstack([x.T, np.ones((1, len(x)), dtype=np.int64)]))
    with h5py.File(root / 'raw.h5', 'w') as f:
        g = f.create_group('matrix')
        for key, value in [('data', m.data), ('indices', m.indices), ('indptr', m.indptr), ('shape', m.shape)]:
            g.create_dataset(key, data=value)
        g.create_dataset('barcodes', data=np.array(a.obs_names, dtype='S'))
        v = g.create_group('features')
        for key, value in [('id', names + ['gene0']), ('name', names + ['gene0']),
                           ('feature_type', ['Antibody Capture'] * len(names) + ['Gene Expression']),
                           ('genome', ['GRCh38'] * (len(names) + 1))]:
            v.create_dataset(key, data=np.array(value, dtype='S'))
    return a, names, x, proteins


if __name__ == '__main__':
    import sys
    write_inputs(sys.argv[1])
