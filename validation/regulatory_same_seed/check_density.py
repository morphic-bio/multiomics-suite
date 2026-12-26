"""Check all holdout values from public R density/approx calls bit for bit."""
import argparse
import json
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd

p=argparse.ArgumentParser();p.add_argument('probe');p.add_argument('reference',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
r=pd.read_csv(a.reference,sep='\t',float_precision='round_trip')
text=''.join(f'{q:.17g} {v:.17g}\n' for q,v in zip(r['query'],r['value']))
proc=subprocess.run([a.probe],input=text,text=True,capture_output=True,check=True)
y=np.fromstring(proc.stdout,sep='\n');x=r.expected.to_numpy();assert x.shape==y.shape
result=dict(values=len(x),produced=len(y),max_abs=float(np.max(abs(x-y))),bit_equal=int(np.sum(x.view('<u8')==y.view('<u8'))))
a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
raise SystemExit(result['bit_equal']!=result['values'])
