"""Deterministic two-capture counts shared by the CLI test and the R oracle export."""
import numpy as np
import pandas as pd
from scipy import sparse
import anndata as ad


def fixture(small=False):
    rng = np.random.RandomState(7163)
    n, genes = 1200, 500
    # Interleave captures so that an accidental concatenation changes barcode alignment.
    capture = np.array(['DMSO1', 'DASA1'] * (n // 2))
    group = rng.randint(0, 4, n)
    rate = rng.gamma(1.1, 1.7, (4, genes - 1))
    for g in range(4):
        rate[g, 50*g:50*(g+1)] *= 3
    counts = rng.poisson(np.exp(rng.normal(0, .3, n))[:, None] * rate[group])
    pct = np.where(capture == 'DMSO1', 3., 22.) + rng.randint(-2, 3, n)
    pct[::37] += 30
    mito = np.rint(counts.sum(axis=1) * pct / (100 - pct)).astype(np.int64)
    counts = np.column_stack([mito, counts])
    rows = np.arange(n)
    if small:
        rows = rows[:400]
        counts = rng.binomial(counts[rows], .25)
    # A competing sample column verifies that capture has precedence in compatibility mode.
    obs = pd.DataFrame({'capture': pd.Categorical(capture[rows], categories=['DMSO1', 'DASA1']),
                        'sample': ['pooled'] * len(rows)}, index=[f'cell{i}' for i in rows])
    names = ['MT-CO1'] + [f'gene{i}' for i in range(1, genes)]
    var = pd.DataFrame({'gene_symbols': names}, index=[f'ENSG{i:011d}' for i in range(genes)])
    return ad.AnnData(sparse.csr_matrix(counts.astype(np.float32)), obs=obs, var=var)
