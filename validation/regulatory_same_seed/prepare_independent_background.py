"""Replace shared R motif matches/GC with an independently scanned matrix."""
import argparse
import json
from pathlib import Path
import shutil
import struct

p=argparse.ArgumentParser();p.add_argument('shared',type=Path);p.add_argument('scan_prefix',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
a.output.mkdir(parents=True,exist_ok=False)
with (a.shared/'input.bin').open('rb') as f,(a.output/'input.bin').open('wb') as out:
    header=f.read(24);nr,nc,nnz=struct.unpack('<qqq',header);out.write(header)
    remaining=(nr+1)*8+nnz*8
    while remaining:
        chunk=f.read(min(remaining,16*1024*1024));assert chunk
        out.write(chunk);remaining-=len(chunk)
    with Path(str(a.scan_prefix)+'-matches.bin').open('rb') as matches:
        peaks,motifs,entries=struct.unpack('<qqq',matches.read(24));assert peaks==nc
        matches.seek(0);shutil.copyfileobj(matches,out)
    with Path(str(a.scan_prefix)+'-gc.bin').open('rb') as gc:shutil.copyfileobj(gc,out)
(a.output/'input.json').write_text(json.dumps(dict(cells=nr,peaks=nc,motifs=motifs,seeds=list(range(1,6))),indent=2)+'\n')
