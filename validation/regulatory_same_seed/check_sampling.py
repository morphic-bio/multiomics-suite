"""Compare independently implemented weighted sampling to public R exports."""
import argparse,json,subprocess
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('probe');p.add_argument('reference',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
cases=[x for x in json.loads(a.reference.read_text()) if not x['replace']]
def arr(x): return x if isinstance(x,list) else [x]
text=''.join(' '.join(map(str,[x['seed'],x['n'],len(arr(x['selected'])),*arr(x['weights'])]))+'\n' for x in cases)
proc=subprocess.run([a.probe],input=text,text=True,capture_output=True,check=True)
lines=proc.stdout.splitlines();assert len(lines)==len(cases)
fail=[];draws=0
for x,line in zip(cases,lines):
 fields=line.split();expected=arr(x['selected']);values=list(map(int,fields[:-4]));after=list(map(float,fields[-4:]));draws+=len(values)
 if values!=expected or max(abs(u-v) for u,v in zip(after,x['after']))>6e-16:
  fail.append(dict(n=x['n'],kind=x['kind'],seed=x['seed'],selected_equal=values==expected,stream_equal=max(abs(u-v) for u,v in zip(after,x['after']))<6e-16,first_differences=[(i,v,r) for i,(v,r) in enumerate(zip(values,expected)) if v!=r][:5]))
result=dict(cases=len(cases),draws=draws,failures=len(fail),examples=fail[:30])
a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2));raise SystemExit(bool(fail))
