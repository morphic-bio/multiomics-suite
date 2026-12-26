"""External classifications survive exact barcode alignment and filter every modality together."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse

exe, out = sys.argv[1], Path(sys.argv[2])
if out.exists(): shutil.rmtree(out)
out.mkdir(parents=True)
md.set_options(pull_on_update=False)
cells = [f'sampleA_c{i}' for i in range(20)]
obs = pd.DataFrame(index=cells)
obs['doublet_probability'] = 0.99
obs['predicted_doublet'] = True
rna = ad.AnnData(sparse.csr_matrix(np.tile([90, 10], (20, 1)), dtype=np.float32),
                 obs=obs.copy(), var=pd.DataFrame(index=['ACTB', 'MT-CO1']))
rna.layers['counts'] = rna.X.copy()
guide = ad.AnnData(sparse.csr_matrix(np.ones((20, 1)), dtype=np.float32), obs=obs.copy(), var=pd.DataFrame(index=['g1']))
m = md.MuData({'rna':rna, 'guide':guide}); m.obs = obs.copy(); m.write_h5mu(out/'input.h5mu')
calls = pd.DataFrame({'Barcode': cells[::-1]+['filtered_out'],
                     'Classification': ['doublet' if c in ('sampleA_c2','sampleA_c7') else 'singlet' for c in cells[::-1]]+['doublet'],
                     'Score': [0.13]*20+[0.9]})  # Labels, never scores, control removal.
calls.to_csv(out/'calls.tsv',sep='\t',index=False)
common = [exe,'run','--input-h5mu',str(out/'input.h5mu'),'--doublets','supplied','--doublet-calls',str(out/'calls.tsv'),
          '--cell-filter','none','--rna-hvg','none','--rna-reduction','none','--markers','none','--umap','no','--threads','1']
subprocess.run(common+['--out-dir',str(out/'remove')],check=True,capture_output=True)
r=json.loads((out/'remove/run_record.json').read_text()); result=md.read_h5mu(out/'remove/analysis.h5mu')
assert list(result.obs_names)==[c for c in cells if c not in ('sampleA_c2','sampleA_c7')]
assert list(result['guide'].obs_names)==list(result['rna'].obs_names)==list(result.obs_names)
assert r['results']['doublets']['n_removed']==2 and r['results']['doublets']['n_table_rows_outside_post_qc_cells']==1
assert np.allclose(result.obs.doublet_score,0.13)
assert 'doublet_probability' not in result.obs
assert all('doublet_probability' not in a.obs for a in result.mod.values())
subprocess.run(common+['--out-dir',str(out/'flag'),'--doublet-action','flag'],check=True,capture_output=True)
assert md.read_h5mu(out/'flag/analysis.h5mu').n_obs==20
for name, df, message in [
    ('duplicate',pd.concat([calls,calls.iloc[:1]]),'duplicate barcode'),
    ('missing',calls[calls.Barcode!='sampleA_c3'],'no supplied doublet call'),
    ('ambiguous',calls.assign(Classification='uncertain'),'classification must'),
    ('nonfinite',calls.assign(Score='NaN'),'score must')]:
    df.to_csv(out/'calls.tsv',sep='\t',index=False)
    p=subprocess.run(common+['--out-dir',str(out/name)],capture_output=True,text=True)
    assert p.returncode!=0 and message in p.stderr, (name,p.stderr)
calls.to_csv(out/'calls.tsv',sep='\t',index=False)
p=subprocess.run(common+['--out-dir',str(out/'rethreshold'),'--doublet-threshold','0.5'],capture_output=True,text=True)
assert p.returncode!=0 and 'cannot be combined' in p.stderr
print('Supplied doublet classifications preserved across modalities; invalid mappings rejected')
