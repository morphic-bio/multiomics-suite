"""Compare exported full biological matrices, preserving their cell/peak order."""
import argparse
import json
from pathlib import Path
import h5py
import numpy as np

p=argparse.ArgumentParser();p.add_argument('directory',type=Path);a=p.parse_args()
w=a.directory;j=json.loads((w/'input.json').read_text());r=Path(j['run'])
assert (r/'export/MANIFEST.tsv').is_file()
assert json.loads((r/'settings.json').read_text())['settings_name']=='package_defaults'
nb=np.fromfile(w/'native-background.bin',dtype='<i4').reshape(j['peaks'],50)
with h5py.File(r/'export/07_motifs/background_peaks.h5') as f:rb=f['values'][:].T
out={'cells':j['cells'],'peaks':j['peaks'],'motifs':len(j['motif_indices']),
     'backgrounds':{'entries':nb.size,'different':int((nb!=rb).sum())}}
for label,file,rf in [('deviations','native-deviations.bin','chromvar_deviations.h5'),
                       ('z','native-z.bin','chromvar_scores.h5')]:
    x=np.fromfile(w/file,dtype='<f8').reshape(j['cells'],-1)
    with h5py.File(r/'reference'/rf) as f:y=f['values'][:,j['motif_indices']]
    mask=np.isfinite(x)&np.isfinite(y)
    out[label]={'finite_pattern_equal':bool(np.array_equal(np.isfinite(x),np.isfinite(y))),
                'nan_pattern_equal':bool(np.array_equal(np.isnan(x),np.isnan(y))),
                'infinite_pattern_equal':bool(np.array_equal(np.isinf(x),np.isinf(y))),
                'finite_count':int(mask.sum()),'max_abs':float(np.max(abs(x[mask]-y[mask]))),
                'correlation':float(np.corrcoef(x[mask],y[mask])[0,1])}
    per=[]
    for k in range(x.shape[1]):
        valid=mask[:,k]
        per.append({'motif':j['motif_names'][k],'max_abs':float(np.max(abs(x[valid,k]-y[valid,k]))) if valid.any() else None,
                    'finite_equal':bool(np.array_equal(np.isfinite(x[:,k]),np.isfinite(y[:,k])))})
    (w/(label+'-by-motif.json')).write_text(json.dumps(per,indent=2)+'\n')
(w/'comparison.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
raise SystemExit(out['backgrounds']['different']!=0 or
                 any(not out[k][field] for k in ('deviations','z') for field in
                     ('finite_pattern_equal','nan_pattern_equal','infinite_pattern_equal')))
