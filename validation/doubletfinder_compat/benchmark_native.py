"""Alternate two native binaries on saved counts; require exact biological output.

Run under the host's CPU affinity and timing-lock policy. Input loading and
output writing are outside the reported DoubletFinder stage timer. Each process
is fresh; peak RSS includes its runtime and input footprint.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


def sha256(path):
    digest=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):digest.update(block)
    return digest.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline',type=Path,required=True)
    p.add_argument('--candidate',type=Path,required=True)
    p.add_argument('--dataset',action='append',required=True,help='NAME=counts.h5ad')
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--seed',type=int,default=1)
    p.add_argument('--repeats',type=int,default=3)
    a=p.parse_args()
    if a.threads<1 or a.repeats<1:p.error('threads and repeats must be positive')
    if a.threads>len(os.sched_getaffinity(0)):p.error('CPU affinity must provide at least --threads CPUs')
    datasets=[]
    for value in a.dataset:
        name,sep,path=value.partition('=')
        if not sep or not name or Path(name).name!=name or name in {'.','..'}:p.error('dataset must be NAME=counts.h5ad')
        datasets.append((name,Path(path).resolve(strict=True)))
    if len({n for n,_ in datasets})!=len(datasets):p.error('duplicate dataset names')
    binaries={'baseline':a.baseline.resolve(strict=True),'candidate':a.candidate.resolve(strict=True)}
    a.out.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS=str(a.threads),OMP_THREAD_LIMIT=str(a.threads))
    manifest={'threads':a.threads,'cpus':sorted(os.sched_getaffinity(0)),'seed':a.seed,'repeats':a.repeats,
              'binaries':{name:{'path':str(path),'sha256':sha256(path)}
                          for name,path in binaries.items()},'datasets':[(n,str(f)) for n,f in datasets]}
    (a.out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    rows=[]
    for dataset,source in datasets:
        for repeat in range(a.repeats):
            order=['baseline','candidate'] if repeat%2==0 else ['candidate','baseline']
            paths={}
            for variant in order:
                dest=a.out/f'{dataset}-{repeat}-{variant}';paths[variant]=dest
                cmd=[str(binaries[variant]),'run','--input-h5ad',str(source),'--out-dir',str(dest),
                     '--doublet-compat','doubletfinder','--doublet-action','flag','--cell-filter','none',
                     '--rna-norm','none','--rna-hvg','none','--rna-reduction','none','--markers','none',
                     '--umap','no','--threads',str(a.threads),'--seed',str(a.seed)]
                with Path(str(dest)+'.log').open('w') as log:
                    subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
                record=json.loads((dest/'run_record.json').read_text())
                row={'dataset':dataset,'repeat':repeat,'variant':variant,'command':cmd,
                     'stage':record['stage_timings']['doublets_doubletfinder_rna'],'peak_rss_mib':record['peak_rss_mib']}
                rows.append(row)
                (a.out/'measurements.json').write_text(json.dumps(rows,indent=2)+'\n')
                print(f"{dataset} {repeat} {variant}: {row['stage']['wall_seconds']:.3f} s",flush=True)
            check=a.out/f'{dataset}-{repeat}-equivalence.json'
            with check.with_suffix('.log').open('w') as log:
                subprocess.run([sys.executable,str(Path(__file__).with_name('compare_legacy.py')),
                                str(paths['baseline']),str(paths['candidate']),str(check)],
                               env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    (a.out/'completed.json').write_text(json.dumps({'exact_pairs':len(datasets)*a.repeats})+'\n')


if __name__=='__main__':main()
