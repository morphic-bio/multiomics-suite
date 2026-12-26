"""Select short JASPAR count profiles for the public motifmatchr probe."""
import argparse
import json
from pathlib import Path

p=argparse.ArgumentParser();p.add_argument('jaspar',type=Path);p.add_argument('output',type=Path)
p.add_argument('ids',nargs='+');a=p.parse_args();wanted=set(a.ids);rows=[];current=None
for line in a.jaspar.read_text().splitlines():
    if line.startswith('>'):
        ident,name,*_=line[1:].split();current=dict(id=ident,name=name,counts=[])
        if ident in wanted:rows.append(current)
    elif line.strip() and current and current['id'] in wanted:
        base,*values=line.replace('[','').replace(']','').split()
        assert base=='ACGT'[len(current['counts'])]
        current['counts'].append([float(value) for value in values])
assert {row['id'] for row in rows}==wanted
assert all(len(row['counts'])==4 and len({len(v) for v in row['counts']})==1 for row in rows)
a.output.write_text(json.dumps(rows,indent=2)+'\n')
