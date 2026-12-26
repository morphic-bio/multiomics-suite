#!/usr/bin/env python3
"""Export installed Scrublet results and deterministic intermediates; no package edits."""
import argparse, importlib.metadata, json, os, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import h5py
import anndata as ad
from anndata._io.specs import read_elem
import scrublet as scr
from scrublet import helper_functions as hf

p = argparse.ArgumentParser()
p.add_argument('--input', required=True, type=Path)
p.add_argument('--out', required=True, type=Path)
p.add_argument('--seeds', default='0,1,2,3,4')
p.add_argument('--threads', type=int, default=12)
a = p.parse_args()
a.out.mkdir(parents=True, exist_ok=False)
assert len(os.sched_getaffinity(0)) >= a.threads
# Scrublet 0.2.3's .A spelling predates SciPy's removal of that property.
shim = not hasattr(sp.csc_matrix((1, 1)), 'A')
if shim:
    sp.spmatrix.A = property(lambda self: self.toarray())
# Only constrain worker count; Annoy's default ten trees and query settings stay unchanged.
import annoy
OriginalAnnoy = annoy.AnnoyIndex
class LimitedAnnoy(OriginalAnnoy):
    def build(self, n_trees, n_jobs=-1):
        return super().build(n_trees, n_jobs=a.threads)
annoy.AnnoyIndex = LimitedAnnoy
with h5py.File(a.input) as h:
    data = read_elem(h['mod/rna']) if 'mod' in h else ad.read_h5ad(a.input)
X = sp.csc_matrix(data.layers['counts'] if 'counts' in data.layers else data.X, dtype=np.float64)
assert np.all(X.data >= 0) and np.all(np.isfinite(X.data))
raw = ad.AnnData(X.tocsr(), obs=data.obs.copy(), var=data.var.copy())
raw.write_h5ad(a.out/'counts.h5ad')
meta = {'shape': list(X.shape), 'nnz': X.nnz, 'cells': data.obs_names.tolist(),
        'versions': {name: importlib.metadata.version(name) for name in ['scrublet','numpy','scipy','scikit-learn','scikit-image','annoy']},
        'sparse_A_compatibility_property': shim, 'annoy_threads_only_override': a.threads,
        'CPU_affinity': sorted(os.sched_getaffinity(0)), 'runs': []}
(a.out/'metadata.json').write_text(json.dumps(meta, indent=2)+'\n')
for seed in map(int, a.seeds.split(',')):
    s = scr.Scrublet(X.copy(), random_state=seed)
    scores, calls = s.scrub_doublets()
    run = {'seed': seed, 'threshold': getattr(s, 'threshold_', None), 'calls_available': calls is not None,
           'n_called': int(calls.sum()) if calls is not None else None, 'selected_genes': len(s._gene_filter)}
    np.savez_compressed(a.out/f'seed{seed}.npz', scores=scores, errors=s.doublet_errors_obs_,
                        simulated_scores=s.doublet_scores_sim_, simulated_errors=s.doublet_errors_sim_,
                        calls=calls if calls is not None else np.full(X.shape[0], -1),
                        genes=s._gene_filter, parents=s.doublet_parents_)
    if not meta['runs']:
        norm0 = hf.tot_counts_norm(X, total_counts=s._total_counts_obs, target_total=s._total_counts_obs.mean())
        eligible = np.asarray((norm0 >= 3).sum(axis=0)).ravel() >= 3
        norm_obs = hf.tot_counts_norm(s._E_obs, total_counts=s._total_counts_obs, target_total=1e6)
        norm_sim = hf.tot_counts_norm(s._E_sim, total_counts=s._total_counts_sim, target_total=1e6)
        # Save little-endian doubles for the standalone C++ validation hook.
        np.savetxt(a.out/'parents.tsv', s.doublet_parents_, fmt='%d', delimiter='\t')
        with h5py.File(a.out/'deterministic.h5', 'w') as h:
            for key,value in {'genes':s._gene_filter, 'expression_filter':eligible,
                              'normalized_obs':norm_obs.toarray(), 'normalized_sim':norm_sim.toarray(),
                              'scaled_obs':np.asarray(s._E_obs_norm), 'scaled_sim':np.asarray(s._E_sim_norm),
                              'pcs_obs':s.manifold_obs_, 'pcs_sim':s.manifold_sim_}.items():
                h.create_dataset(key,data=value,compression='gzip')
            s.calculate_doublet_scores(use_approx_neighbors=False)
            for key,value in {'scores':s.doublet_scores_obs_, 'errors':s.doublet_errors_obs_,
                              'simulated_scores':s.doublet_scores_sim_, 'simulated_errors':s.doublet_errors_sim_}.items():
                h.create_dataset(key,data=value)
            from skimage.filters import threshold_minimum
            try: h.attrs['exact_threshold'] = float(threshold_minimum(s.doublet_scores_sim_))
            except RuntimeError: h.attrs['exact_threshold'] = np.nan
    meta['runs'].append(run)
    (a.out/'metadata.json').write_text(json.dumps(meta, indent=2)+'\n')
    print(json.dumps(run), flush=True)
print('Reference export complete', flush=True)
