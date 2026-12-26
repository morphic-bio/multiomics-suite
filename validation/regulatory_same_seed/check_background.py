import argparse,json,subprocess
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('probe');p.add_argument('reference',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
cases=[json.loads(f.read_text()) for f in sorted(a.reference.glob('small-*.json'))];inputs=[]
for x in cases:
 counts=np.asarray(x['counts']);matches=np.asarray(x['matches']).astype(int)
 inputs.append(' '.join(map(str,[x['seed'],*counts.shape,matches.shape[1],*counts.ravel(),*x['gc'],*matches.ravel()])))
r=subprocess.run([a.probe],input='\n'.join(inputs)+'\n',text=True,capture_output=True,check=True)
lines=r.stdout.splitlines();assert len(lines)==len(cases)*3
out=[]
for i,x in enumerate(cases):
 bg=np.fromstring(lines[3*i],sep=' ',dtype=np.int64).reshape(np.shape(x['back']))
 dev=np.fromstring(lines[3*i+1],sep=' ').reshape(len(x['counts'][0]),len(x['matches'][0])).T
 z=np.fromstring(lines[3*i+2],sep=' ').reshape(dev.T.shape).T
 rd=np.asarray(x['deviations'],float);rz=np.asarray(x['z'],float)
 out.append(dict(seed=x['seed'],background_equal=bool(np.array_equal(bg,x['back'])),background_mismatches=int(np.sum(bg!=x['back'])),background_entries=bg.size,deviations_max_error=float(np.nanmax(abs(dev-rd))),z_max_error=float(np.nanmax(abs(z-rz))),missing_equal=bool(np.array_equal(np.isfinite(z),np.isfinite(rz)))))
a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
raise SystemExit(any(not x['background_equal'] or not x['missing_equal'] or x['z_max_error']>1e-10 for x in out))
