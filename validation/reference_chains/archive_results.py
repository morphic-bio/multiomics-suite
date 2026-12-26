#!/usr/bin/env python3
"""Preserve successful or failed benchmark outputs; verify full S3 readback."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile

import boto3


def digest(stream):
    h=hashlib.sha256()
    for block in iter(lambda:stream.read(8<<20),b''):
        h.update(block)
    return h.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('--bucket',required=True)
    p.add_argument('--prefix',required=True);a=p.parse_args()
    root=a.root.resolve()
    assert (root/'plan.json').exists() and root.name not in ('','/')
    arc=root.parent/(root.name+'.tar.gz')
    assert not arc.exists(), 'Use a fresh archive name; do not overwrite prior evidence'
    # Preserve symlinks as symlinks: do not copy linked input FASTQs/references.
    with tarfile.open(arc,'w:gz',compresslevel=1,dereference=False) as f:
        f.add(root,arcname=root.name)
    with arc.open('rb') as f:
        sha=digest(f)
    key=a.prefix.rstrip('/')+'/'+arc.name
    s3=boto3.client('s3',region_name='us-east-1')
    s3.upload_file(str(arc),a.bucket,key,ExtraArgs={'Metadata':{'sha256':sha}})
    body=s3.get_object(Bucket=a.bucket,Key=key)['Body']
    try:
        verified=digest(body)
    finally:
        body.close()
    assert verified==sha
    receipt={'uri':f's3://{a.bucket}/{key}','bytes':arc.stat().st_size,
             'sha256':sha,'readback_sha256':verified,'root':str(root)}
    (root.parent/(root.name+'.archive.json')).write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))


if __name__=='__main__':
    main()
