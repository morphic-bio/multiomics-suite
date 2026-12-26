"""Confirm fixed-input seed 1 reproduces the saved R reference calculation."""
import argparse
import json
from pathlib import Path
import h5py
import numpy as np

p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('fixed',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
record=a.fixed/'complete-seed1.json'
if not record.exists():record=a.fixed/'record.json'
assert json.loads(record.read_text())['status']=='complete'
out={}
with h5py.File(a.fixed/'seed1.h5') as f:
    for key,path in [('backgrounds','export/07_motifs/background_peaks.h5'),
                     ('deviations','reference/chromvar_deviations.h5'),('z','reference/chromvar_scores.h5')]:
        x=f[key][:]
        with h5py.File(a.run/path) as g:y=g['values'][:]
        assert x.shape==y.shape,(key,x.shape,y.shape)
        valid=np.isfinite(x)&np.isfinite(y)
        out[key]=dict(values=x.size,equal=bool(np.array_equal(x,y,equal_nan=True)),
                      bit_equal=x.dtype==y.dtype and x.tobytes()==y.tobytes(),
                      max_abs=float(np.max(abs(x[valid]-y[valid]))),
                      finite_equal=bool(np.array_equal(np.isfinite(x),np.isfinite(y))))
a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
raise SystemExit(not(out['backgrounds']['equal'] and all(x['finite_equal'] for x in out.values())))
