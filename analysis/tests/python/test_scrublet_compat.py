"""Preset resolution, explicit overrides, unclassified calls and package stage parity."""
import json
from pathlib import Path
import subprocess
import sys
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

exe, probe, destination = sys.argv[1:]
out=Path(destination);out.mkdir(parents=True,exist_ok=False)
rng=np.random.default_rng(738)
rates=np.exp(rng.normal(0,1,(180,500)))
x=sparse.csr_matrix(rng.poisson(rates).astype(np.float32))
data=ad.AnnData(x,obs=pd.DataFrame(index=[f'cell{i}' for i in range(x.shape[0])]),
               var=pd.DataFrame(index=[f'gene{i}' for i in range(x.shape[1])]))
data.write_h5ad(out/'counts.h5ad')
common=[exe,'run','--input-h5ad',str(out/'counts.h5ad'),'--cell-filter','none',
        '--rna-hvg','none','--rna-reduction','none','--markers','none','--umap','no','--threads','1']
def run(name,extra):
    p=subprocess.run(common+extra+['--out-dir',str(out/name)],capture_output=True,text=True)
    assert p.returncode==0,p.stderr
    return json.loads((out/name/'run_record.json').read_text())
r=run('preset',['--doublet-compat','scrublet'])
d=r['results']['doublets'];resolved=d['per_batch']['all']['resolved']
assert d['stage']=='pre-qc' and d['action']=='flag' and d['batch_mode']=='pooled'
assert resolved['expected_doublet_rate']==.1 and resolved['stdev_doublet_rate']==.02
assert resolved['gene_selection']=='vscore' and resolved['gene_filter']=='normalized'
assert resolved['variance_ddof']==0 and resolved['n_comps']==30
assert resolved['threshold_rule']=='minimum' and resolved['threshold_fallback']=='none'
assert resolved['neighbors']=='exact' and resolved['not_reproduced']
cells=pd.read_csv(out/'preset/tables/cells_doublet_scoring.tsv',sep='\t')
assert len(cells)==180 and 'doublet_score_error' in cells
assert 'doublet_probability' not in cells
assert r['params']['resolved']['doublet_compat_applied_to_RNA']
skipped=run('skipped',['--doublet-compat','scrublet','--doublet-min-sample-cells','181'])
assert skipped['results']['doublets']['n_unclassified']==180
assert skipped['results']['doublets']['n_predicted_doublets'] is None
assert skipped['results']['doublets']['detected_rate'] is None
unclassified=pd.read_csv(out/'skipped/tables/cells_doublet_scoring.tsv',sep='\t')
assert (unclassified.doublet_class=='unclassified').all() and unclassified.doublet_score.isna().all()
unavailable=run('threshold_unavailable',['--doublet-compat','scrublet','--doublet-sim-ratio','0.006',
                                       '--doublet-action','remove'])
ud=unavailable['results']['doublets']
assert not ud['per_batch']['all']['calls_available'] and ud['n_unclassified']==180 and ud['n_removed']==0
uncalled=pd.read_csv(out/'threshold_unavailable/tables/cells_doublet_scoring.tsv',sep='\t')
assert (uncalled.doublet_class=='unclassified').all() and uncalled.doublet_score.notna().all()
assert uncalled.doublet_score_error.notna().all() and uncalled.doublet_z_score.isna().all()
r=run('overrides',['--doublet-threshold','0.2','--doublet-stage','post-qc','--doublet-rate','0.07',
                  '--doublet-compat','scrublet','--doublet-n-comps','7','--doublet-neighbors','9',
                  '--doublet-vscore-percentile','70','--doublet-variance-ddof','1',
                  '--doublet-sim-ratio','1.5','--doublet-rate-stdev','0.01','--doublet-log-transform','yes'])
d=r['results']['doublets'];resolved=d['per_batch']['all']['resolved']
assert d['stage']=='post-qc' and resolved['expected_doublet_rate']==.07
assert resolved['n_comps']==7 and resolved['n_neighbors']==9 and resolved['variance_ddof']==1
assert resolved['variability_percentile']==70 and resolved['threshold_rule']=='0.2'
assert resolved['sim_doublet_ratio']==1.5 and resolved['stdev_doublet_rate']==.01 and resolved['log_transform']
disabled=run('disabled',['--doublet-compat','scrublet','--doublets','none'])
assert not disabled['params']['resolved']['doublet_compat_applied_to_RNA']
atac=ad.AnnData(x.copy(),obs=data.obs.copy(),var=pd.DataFrame(
    {'feature_types':['Peaks']*x.shape[1]},index=[f'chr1:{100*i}-{100*i+50}' for i in range(x.shape[1])]))
atac.write_h5ad(out/'atac.h5ad')
p=subprocess.run([exe,'run','--input-h5ad',str(out/'atac.h5ad'),'--out-dir',str(out/'atac'),
                  '--doublet-compat','scrublet','--cell-filter','none','--atac-reduction','none',
                  '--atac-markers','none','--markers','none','--umap','no','--threads','1'],capture_output=True,text=True)
assert p.returncode==0,p.stderr
ar=json.loads((out/'atac/run_record.json').read_text())
assert ar['results']['doublets']['modality']=='atac' and not ar['results']['doublets']['RNA_compatibility_applied']
assert ar['results']['doublets']['action'].startswith('flag')
for option,value in [('doublet-compat','unknown'),('doublet-variance-ddof','2'),('doublet-min-cells','0'),
                     ('doublet-neighbors','0'),('doublet-neighbors','2147483647'),('doublet-n-comps','4294967303'),
                     ('doublet-umi-subsampling','1.1'),('doublet-rate-stdev','nan')]:
    p=subprocess.run(common+['--doublet-compat','scrublet','--'+option,value,'--out-dir',str(out/'invalid')],capture_output=True,text=True)
    assert p.returncode!=0,(option,p.stderr)
# Package comparison is an optional oracle; the native CLI checks above always run.
try:
    import scrublet
    import skimage
except ImportError:
    print('Native Scrublet compatibility checks passed; optional Python oracle unavailable')
else:
    scripts=Path(__file__).resolve().parents[3]/'validation/scrublet_compat'
    subprocess.run([sys.executable,str(scripts/'export_reference.py'),'--input',str(out/'counts.h5ad'),
                    '--out',str(out/'reference'),'--seeds','0','--threads','1'],check=True)
    subprocess.run([probe,str(out/'counts.h5ad'),str(out/'fixed_parents'),'0',str(out/'reference/parents.tsv')],check=True)
    subprocess.run([sys.executable,str(scripts/'compare_deterministic.py'),'--reference',str(out/'reference'),
                    '--native',str(out/'fixed_parents'),'--probe',probe,'--out',str(out/'deterministic.json')],check=True)
    result=json.loads((out/'deterministic.json').read_text())
    assert result['passed'],result
    print('Native Scrublet compatibility and package deterministic checks passed')
