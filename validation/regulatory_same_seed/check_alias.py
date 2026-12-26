import argparse,json,subprocess
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('probe');p.add_argument('reference',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
cases=json.loads(a.reference.read_text());lines=[]
for x in cases:
 n=len(x['membership']);bins=len(x['density']);iters=len(x['back'][0])
 lines.append(' '.join(map(str,[x['seed'],n,bins,iters,*x['membership'],*x['density'],*[v for row in x['probability'] for v in row]])))
proc=subprocess.run([a.probe],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
fail=[];draws=0
for idx,(x,line) in enumerate(zip(cases,proc.stdout.splitlines())):
 fields=line.split();expected=[v for row in x['back'] for v in row];values=list(map(int,fields[:-4]));after=list(map(float,fields[-4:]));draws+=len(values)
 if values!=expected or max(abs(u-v) for u,v in zip(after,x['after']))>6e-16:
  fail.append(dict(case=idx,seed=x['seed'],n=len(x['membership']),differences=sum(v!=r for v,r in zip(values,expected))))
assert len(proc.stdout.splitlines())==len(cases)
result=dict(cases=len(cases),draws=draws,failures=len(fail),examples=fail[:20]);a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2));raise SystemExit(bool(fail))
