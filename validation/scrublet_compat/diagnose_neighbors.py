#!/usr/bin/env python3
"""Change only the Python neighbor backend, retaining each reference seed's parents."""
import argparse, json
from pathlib import Path
import anndata as ad
import numpy as np
import scipy.sparse as sp
from scipy.stats import spearmanr
import scrublet as scr

p=argparse.ArgumentParser();p.add_argument('--reference',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
if not hasattr(sp.csc_matrix((1,1)),'A'):sp.spmatrix.A=property(lambda s:s.toarray())
data=ad.read_h5ad(a.reference/'counts.h5ad');x=sp.csc_matrix(data.X,dtype=np.float64)
metadata=json.loads((a.reference/'metadata.json').read_text());rows=[]
for info in metadata['runs']:
    s=scr.Scrublet(x.copy(),random_state=info['seed'])
    score,calls=s.scrub_doublets(use_approx_neighbors=False)
    approx=np.load(a.reference/f"seed{info['seed']}.npz")
    assert np.array_equal(s.doublet_parents_,approx['parents'])
    np.savez_compressed(a.out/f"seed{info['seed']}.npz",scores=score,calls=calls if calls is not None else np.full(x.shape[0],-1))
    union=np.count_nonzero(calls|approx['calls']) if calls is not None and info['calls_available'] else None
    rows.append(dict(seed=info['seed'],approximate_calls=info['n_called'],approximate_threshold=info['threshold'],
                     exact_calls=int(calls.sum()) if calls is not None else None,exact_threshold=getattr(s,'threshold_',None),
                     jaccard=float(np.count_nonzero(calls&approx['calls'])/union) if union else 1.0 if union==0 else None,
                     spearman=float(spearmanr(score,approx['scores']).statistic)))
(a.out/'comparison.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(rows,indent=2))
