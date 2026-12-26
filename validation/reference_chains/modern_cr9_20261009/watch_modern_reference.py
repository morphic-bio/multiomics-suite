#!/usr/bin/env python3
"""Independent service/heartbeat monitor, with durable status in shared S3."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time
import boto3

parser = argparse.ArgumentParser()
parser.add_argument('--worker', type=int, required=True)
parser.add_argument('--root', type=Path,
                    default=Path('/data/cloud_e2e_110_20261006/reference-modern-cr9-20261009-v1'))
parser.add_argument('--unit')
args = parser.parse_args()
root = args.root
unit = args.unit or f'modern-reference-w{args.worker}-20261009-v1.service'
prefix = ('reference-modern-cr9-20261009-control' if root.name=='reference-modern-cr9-20261009-v1'
          else root.name+'-control')
s3 = boto3.client('s3')
while True:
    state = subprocess.run(['systemctl','show',unit,'--property=ActiveState,SubState,Result,ExecMainStatus'],
                           text=True,capture_output=True,check=True).stdout
    controller = json.loads((root/'status.json').read_text()) if (root/'status.json').exists() else {}
    terminal = 'ActiveState=inactive' in state or 'ActiveState=failed' in state
    age = time.time()-controller.get('updated_unix',time.time())
    error = None
    failures = {f'{sample}/{depth}':run.get('error',run.get('state'))
                for sample,runs in controller.get('samples',{}).items()
                for depth,run in runs.items()
                if run.get('state') in ['failed_preserved','held_for_pilot_diagnosis','held_for_corrected_pilot']}
    if terminal and controller.get('state') not in ['finished','finished_with_failures','controller_failed','functional_checks_passed','superseded_doublet_protocol']:
        error = 'Controller stopped without recording terminal status'
        container = controller.get('container')
        if container and container.startswith((f'modern-cr9-w{args.worker}-',f'doublet5-w{args.worker}-')):
            subprocess.run(['sudo','docker','stop','--time','30',container],check=False)
    elif not terminal and age > 180:
        error = 'Controller heartbeat is stale'
    elif failures:
        error = 'One or more sample attempts failed or are held'
    result = {'updated_unix':time.time(),'worker':args.worker,'service':state,
              'controller_state':controller.get('state'),'heartbeat_age_seconds':age,'error':error,
              'samples':controller.get('samples',{}),'current':controller.get('current'),
              'failed_or_held_attempts':failures}
    tmp = root/'watchdog.json.tmp'
    tmp.write_text(json.dumps(result,indent=2)+'\n')
    tmp.replace(root/'watchdog.json')
    try:
        s3.upload_file(str(root/'watchdog.json'),os.environ.get('REFERENCE_BUCKET', ''),
            f'results/e2e110-20261006/{prefix}/worker{args.worker}-watchdog.json')
    except Exception as exc:
        print('Watchdog upload failed:',exc,flush=True)
    if terminal:
        raise SystemExit(1 if error or controller.get('state')=='controller_failed' else 0)
    time.sleep(30)
