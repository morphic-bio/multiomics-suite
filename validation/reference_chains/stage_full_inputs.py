#!/usr/bin/env python3
"""Download one full biological unit to NVMe and verify every byte with SHA256.

Presigned URLs are private transfer credentials, never included in receipts.
Existing verified files may be reused; partial files are retained on failure.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import urllib.request

from run_pbmc import sha, write


def stage(plan_path, sample, urls_path, root):
    plan = json.loads(plan_path.read_text())
    unit = next(x for x in plan['samples'] if x['name'] == sample)
    urls = json.loads(urls_path.read_text())
    root.mkdir(parents=True, exist_ok=True)
    if (root / 'plan.json').exists():
        assert json.loads((root / 'plan.json').read_text()) == unit
    else:
        write(root / 'plan.json', unit)
    destinations = [(x['library'], x['filename']) for x in unit['sources']]
    assert len(destinations) == len(set(destinations))

    def transfer(row):
        path = root / 'inputs' / row['library'] / row['filename']
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.exists():
            assert path.stat().st_size == row['bytes'] and sha(path) == row['sha256']
        else:
            temporary = path.with_name(path.name + '.partial')
            # Resume never trusts partial transfer contents.
            h = hashlib.sha256()
            size = 0
            with urllib.request.urlopen(urls[row['key']], timeout=300) as body, temporary.open('wb') as f:
                for block in iter(lambda: body.read(8 << 20), b''):
                    f.write(block)
                    h.update(block)
                    size += len(block)
            assert size == row['bytes'] and h.hexdigest() == row['sha256'], row['filename']
            temporary.rename(path)
        print('VERIFIED', sample, row['filename'], row['bytes'], flush=True)
        return dict(row, path=str(path), verified_bytes=row['bytes'], verified_sha256=row['sha256'])

    files = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        for record in pool.map(transfer, unit['sources']):
            files.append(record)
            write(root / 'download.json', {'complete': False, 'files': files})
    receipt = {'complete': True, 'files': files, 'sample': sample,
               'scope': 'Full-depth inputs; streaming SHA256 verification; no downsampling',
               'full_plan_sha256': sha(plan_path)}
    write(root / 'download.json', receipt)
    return receipt


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--plan', type=Path, required=True)
    p.add_argument('--sample', required=True)
    p.add_argument('--urls', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    stage(a.plan, a.sample, a.urls, a.out)
