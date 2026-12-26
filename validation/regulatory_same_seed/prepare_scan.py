"""Metadata for an independent scan of exactly the reference motif peaks."""
import argparse
import json
from pathlib import Path
import h5py

p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
assert (a.run/'export/MANIFEST.tsv').is_file()
with h5py.File(a.run/'export/07_motifs/motif_matches.h5') as f:names=f['row_names'].asstr()[:]
peaks=[name.rsplit('-',2) for name in names]
chroms=list(dict.fromkeys(p[0] for p in peaks))
with a.output.open('w') as f:
    print(len(chroms),len(peaks),0,file=f);print(*chroms,file=f)
    for name,(chrom,start,end) in zip(names,peaks):print(name,chroms.index(chrom),int(start)-1,end,0,file=f)
