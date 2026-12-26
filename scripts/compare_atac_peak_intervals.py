#!/usr/bin/env python3
"""Compare exact peak IDs, reciprocal interval overlap, and merged covered bases."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import subprocess

import numpy as np


def load(path):
    rows=[]
    with path.open() as stream:
        for line in stream:
            if not line.strip() or line.startswith(('#','track','browser')):
                continue
            fields=line.split()
            chrom,start,end=fields[0],int(fields[1]),int(fields[2])
            if start<0 or end<=start:
                raise ValueError(f'Invalid peak: {line}')
            rows.append((chrom,start,end))
    if len(set(rows))!=len(rows):
        raise ValueError(f'Duplicate intervals in {path}')
    return rows


def merged(rows):
    result=defaultdict(list)
    for chrom,start,end in sorted(rows):
        intervals=result[chrom]
        if intervals and start<=intervals[-1][1]:
            intervals[-1]=(intervals[-1][0],max(intervals[-1][1],end))
        else:
            intervals.append((start,end))
    return result


def covered_bases(rows):
    return sum(end-start for intervals in rows.values() for start,end in intervals)


def intersection_bases(a,b):
    total=0
    for chrom in a.keys() & b.keys():
        x,y=a[chrom],b[chrom]
        i=j=0
        while i<len(x) and j<len(y):
            total+=max(0,min(x[i][1],y[j][1])-max(x[i][0],y[j][0]))
            if x[i][1]<=y[j][1]:
                i+=1
            else:
                j+=1
    return total


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('before',type=Path)
    parser.add_argument('after',type=Path)
    parser.add_argument('--out-dir',required=True,type=Path)
    args=parser.parse_args()
    args.out_dir.mkdir(parents=True,exist_ok=False)
    old,new=load(args.before),load(args.after)
    for name,rows in [('before',old),('after',new)]:
        (args.out_dir/f'{name}.bed').write_text(''.join(f'{c}\t{s}\t{e}\t{i}\n' for i,(c,s,e) in enumerate(rows)))
    overlap=args.out_dir/'reciprocal_50pct.tsv'
    cmd=['bedtools','intersect','-a',str(args.out_dir/'before.bed'),'-b',str(args.out_dir/'after.bed'),'-f','0.5','-r','-wo']
    with overlap.open('x') as output:
        subprocess.run(cmd,stdout=output,check=True)
    pairs=[]
    with overlap.open() as stream:
        for line in stream:
            f=line.split()
            pairs.append((int(f[3]),int(f[7]),int(f[8])))
    shared=set(old)&set(new)
    ma,mb=merged(old),merged(new)
    a,b=covered_bases(ma),covered_bases(mb)
    common=intersection_bases(ma,mb)
    hit_a={i for i,j,n in pairs};hit_b={j for i,j,n in pairs}
    high=[(i,j,n) for i,j,n in pairs if n/(old[i][2]-old[i][1])>=.99 and n/(new[j][2]-new[j][1])>=.99]
    shift=[max(abs(old[i][1]-new[j][1]),abs(old[i][2]-new[j][2])) for i,j,n in pairs]
    report=dict(before=str(args.before),after=str(args.after),bedtools_command=cmd,
                before_peaks=len(old),after_peaks=len(new),exact_shared_peaks=len(shared),
                exact_interval_jaccard=len(shared)/len(set(old)|set(new)),
                reciprocal_50pct_pairs=len(pairs),before_hit=len(hit_a),after_hit=len(hit_b),
                before_hit_fraction=len(hit_a)/len(old),after_hit_fraction=len(hit_b)/len(new),
                reciprocal_99pct_pairs=len(high),before_covered_bp=a,after_covered_bp=b,
                shared_covered_bp=common,merged_bp_jaccard=common/(a+b-common),
                max_boundary_shift_bp_quantiles_50pct_pairs={str(q):float(np.quantile(shift,q)) for q in [0,.5,.9,.99,1]})
    (args.out_dir/'results.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
