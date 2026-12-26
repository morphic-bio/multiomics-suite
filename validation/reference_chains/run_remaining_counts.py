#!/usr/bin/env python3
"""Independent original counters on frozen 2M arms or verified full inputs.

No native counts, cell lists or classifications enter a reference arm. Software
images must already be installed. Fresh attempts only; all compute serialized.
"""
import argparse
import csv
import fcntl
import gzip
import itertools
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import time
import traceback

from run_pbmc import REF, R_IMAGE, sections, sha, write, run_command

ARC_IMAGE = 'litd/docker-cellranger-arc@sha256:c6aa911d25d6cf13de9f6ce8f41c4ced54b492ec4c6290b72a98de5da788552d'
CR_IMAGE = 'papaemmelab/cellranger@sha256:9cae00779d36f803d88f3926f2d0465a5ce3485497b5b49f7c980431cc408dc4'
GEX_REF = '/data/home_offload_20260903/refdata-gex-GRCh38-2020-A'
SAMPLES = ['catatac', 'hiv', 'dogmaplex', 'zhao_CRISPRi', 'zhao_CRISPRa', 'zhao_CRISPRko']


def docker(image, entry, cwd):
    return ['sudo', 'docker', 'run', '--rm', '--network', 'none', '--cpuset-cpus', '0-15',
            '--user', f'{os.getuid()}:{os.getgid()}', '-v', '/data:/data',
            '-w', str(cwd), '--entrypoint', entry, image]


def write_csv(path, rows):
    with path.open('w') as f:
        w = csv.writer(f, lineterminator='\n'); w.writerows(rows)


def fastq(path):
    with gzip.open(path, 'rt') as f:
        while True:
            h = f.readline()
            if not h:
                return
            s, plus, q = f.readline().rstrip(), f.readline(), f.readline().rstrip()
            assert h.startswith('@') and plus.startswith('+') and len(s) == len(q)
            yield h.split()[0].removesuffix('/1').removesuffix('/2').removesuffix('/3'), s, q


def cat_guide_adapter(lib, out, expected_reads=2000000):
    """Documented CAT capture layout -> ARC-v1 barcode+UMI / feature FASTQs.

    The adapter performs exact barcode translation only. Non-whitelist barcodes
    are excluded explicitly (never translated by guessing, nor copied from suite
    assignments); original Cell Ranger still handles feature/UMI counting.
    """
    out.mkdir()
    mapping = dict(csv.reader(Path(lib['star_barcode_output_map']).open(), delimiter='\t'))
    inputs = [next(Path(lib['fastqs']).glob('*_'+r+'_001.fastq.gz')) for r in ['R1','R2','R3']]
    dest = [out/f'CATguide_S1_L001_R{r}_001.fastq.gz' for r in [1,2]]
    stats = dict(total=0, no_capture=0, untranslatable_barcode=0, written=0)
    complement = str.maketrans('ACGTN', 'TGCAN')
    with gzip.open(dest[0], 'wt', compresslevel=1) as a, gzip.open(dest[1], 'wt', compresslevel=1) as b:
        for records in itertools.zip_longest(*(fastq(p) for p in inputs)):
            assert all(x is not None for x in records), 'mismatched FASTQ lengths'
            r1,r2,r3 = records
            assert r1[0] == r2[0] == r3[0], 'mismatched FASTQ names'
            stats['total'] += 1
            if not any(c in r1[1] for c in lib['star_capture_sequences'].split('|')):
                stats['no_capture'] += 1; continue
            bc = r2[1][8:24].translate(complement)[::-1]
            if bc not in mapping:
                stats['untranslatable_barcode'] += 1; continue
            cb = mapping[bc].removesuffix('-1')
            assert len(cb) == 16 and len(r1[1]) >= 12
            a.write(f'{r1[0]}\n{cb}{r1[1][:12]}\n+\n{r2[2][8:24][::-1]}{r1[2][:12]}\n')
            b.write(f'{r3[0]}\n{r3[1]}\n+\n{r3[2]}\n')
            stats['written'] += 1
    assert stats['written'] > 0
    if expected_reads is not None:
        assert stats['total'] == expected_reads
    stats['barcode_policy'] = 'exact reverse-complement ATAC[8:24] to GEX translation; no borrowed corrected barcodes'
    stats['outputs'] = [{'path': str(p), 'sha256': sha(p)} for p in dest]
    write(out/'adapter.json', stats)
    return out, 'CATguide'


def prepare(cloud, sample, root, *, depth='2000000', experiment=None, inputs_receipt=None):
    root.mkdir(parents=True, exist_ok=False)
    assert depth in ['2000000', 'full']
    if depth == 'full':
        assert experiment and inputs_receipt, 'full depth requires experiment and verified inputs'
    exp = sections(experiment or cloud/'fixed/ladder/experiments/2000000'/f'{sample}.csv')
    libs = [dict(zip(exp['[libraries]'][0], row)) for row in exp['[libraries]'][1:]]
    files = [p for lib in libs for p in sorted(Path(lib['fastqs']).glob('*.fastq.gz'))]
    plan = {'sample': sample, 'depth': 2000000 if depth == '2000000' else 'full', 'scope': 'independent_original_counters',
        'inputs': [{'path': str(p), 'sha256': sha(p), 'bytes': p.stat().st_size} for p in files],
        'ARC_image': ARC_IMAGE, 'CR_image': CR_IMAGE, 'R_image': R_IMAGE,
        'driver_sha256': sha(Path(__file__)), 'affinity': sorted(os.sched_getaffinity(0)),
        'secondary_analysis': True, 'BAM': False, 'cell_typing': False,
        'notes': ['ARC 2.0.1 and CR 5.0.1 are frozen comparators. Versions match CAT/HIV precedent; DOGMA/Zhao are method pilots, not exact published-version reproductions.',
            'CR includes introns; ARC includes introns by default.',
            'CAT guide conversion is timed and excludes non-exact whitelist translations explicitly.',
            'HIV imported state table is disclosed metadata, not de novo viral counting.']}
    if inputs_receipt:
        receipt = json.loads(inputs_receipt.read_text())
        assert receipt['complete']
        expected = {x['path']: (x['verified_bytes'], x['verified_sha256']) for x in receipt['files']}
        assert len(expected) == len(receipt['files']) == len(plan['inputs'])
        assert expected == {x['path']: (x['bytes'], x['sha256']) for x in plan['inputs']}
        plan['inputs_receipt_sha256'] = sha(inputs_receipt)
    if experiment:
        shutil.copyfile(experiment, root/'experiment.csv')
        plan['experiment_sha256'] = sha(experiment)
    shutil.copyfile(Path(__file__), root/'driver.py')
    write(root/'plan.json', plan)
    arc_rows = [['fastqs','sample','library_type']]
    cr_rows = [['fastqs','sample','library_type']]
    features = [['id','name','read','pattern','sequence','feature_type']]
    feature_sets = {'protein': [], 'hash': [], 'guide': [], 'celltag': []}
    for lib in libs:
        kind = lib['library_type']
        if lib.get('star_input_format') == 'table':
            continue
        prefixes = {re.split(r'_S[0-9]+_L[0-9]+_',p.name)[0] for p in Path(lib['fastqs']).glob('*.fastq.gz')}
        assert len(prefixes) == 1, prefixes
        prefix = prefixes.pop()
        if kind in ['Gene Expression','Chromatin Accessibility']:
            arc_rows.append([lib['fastqs'], prefix, kind])
        if kind == 'Chromatin Accessibility':
            continue
        path = lib['fastqs']
        if kind == 'Gene Expression':
            cr_rows.append([path,prefix,kind]); continue
        if sample == 'catatac':
            start = time.monotonic()
            path, prefix = cat_guide_adapter(lib, root/'guide_fastqs',
                expected_reads=2000000 if depth == '2000000' else None)
            plan['adapter_seconds'] = time.monotonic()-start
        typ = 'CRISPR Guide Capture' if kind in ['CRISPR Guide Capture','Custom'] else 'Antibody Capture'
        group = 'guide' if kind == 'CRISPR Guide Capture' else 'celltag' if kind == 'Custom' else 'hash' if kind == 'Multiplexing Capture' else 'protein'
        cr_rows.append([str(path),prefix,typ])
        ref = Path(lib['star_feature_ref'])
        plan.setdefault('feature_references', []).append({'path': str(ref), 'sha256': sha(ref)})
        for f in csv.DictReader(ref.open()):
            f['id'] = f.get('id') or f['name']
            g = 'hash' if sample == 'hiv' and re.search('hashtag',f['id'],re.I) else group
            feature_sets[g].append(f['id'])
            # Use the supplied construct when available. CR5's untethered search
            # for all 551 Zhao guides exceeds its regex compiler's 10 MB limit.
            # This remains original counting, with explicitly different matching
            # from native free search (do not claim count identity).
            pattern = f.get('pattern') or ('(BC)' if lib.get('star_feature_search_mode') == 'free' else '5P(BC)')
            features.append([f['id'], f.get('name') or f['id'],'R2',pattern,f['sequence'],typ])
    unique={}
    for row in features[1:]:
        assert row[0] not in unique or row==unique[row[0]],('conflicting feature ID',row[0])
        unique[row[0]]=row
    plan['identical_duplicate_feature_rows_removed']=len(features)-1-len(unique)
    features=[features[0],*unique.values()]
    feature_sets={key:list(dict.fromkeys(ids)) for key,ids in feature_sets.items()}
    write_csv(root/'arc_libraries.csv',arc_rows)
    write_csv(root/'cr_libraries.csv',cr_rows)
    write_csv(root/'features.csv',features)
    write(root/'feature_sets.json',feature_sets)
    plan['feature_matching']={'patterns':sorted({r[3] for r in features[1:]}),
        'policy':'Supplied feature construct where available; otherwise declared free search or TotalSeq-A start. CR5 permits its own feature correction; native matching can differ.'}
    write(root/'plan.json',plan)
    return plan


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cloud',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--samples',nargs='+',choices=SAMPLES,default=SAMPLES)
    p.add_argument('--depth',choices=['2000000','full'],default='2000000')
    p.add_argument('--experiment',type=Path)
    p.add_argument('--inputs-receipt',type=Path)
    p.add_argument('--arc-runs',type=Path,nargs='*',default=[],help='Reuse complete ARC components with identical inputs/image; preserve original timings explicitly')
    a=p.parse_args()
    if a.depth == 'full':
        assert len(a.samples) == 1 and a.experiment and a.inputs_receipt and not a.arc_runs
    elif a.experiment or a.inputs_receipt:
        assert len(a.samples) == 1
    assert sorted(os.sched_getaffinity(0)) == list(range(16))
    a.out.mkdir(parents=True,exist_ok=False)
    for image in [ARC_IMAGE,CR_IMAGE]:
        subprocess.run(['sudo','docker','image','inspect',image],stdout=subprocess.DEVNULL,check=True)
    env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='8')
    summary={}
    with (a.cloud/'timing.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        for sample in a.samples:
            root=a.out/sample
            result={'completed':False,'steps':{}}
            summary[sample]=result
            try:
                plan=prepare(a.cloud,sample,root,depth=a.depth,
                    experiment=a.experiment,inputs_receipt=a.inputs_receipt)
                for name, image, program, args in [
                    ('arc',ARC_IMAGE,'cellranger-arc',['--reference='+str(REF),'--libraries='+str(root/'arc_libraries.csv')]),
                    ('cr',CR_IMAGE,'cellranger',['--transcriptome='+GEX_REF,'--libraries='+str(root/'cr_libraries.csv'),
                        '--feature-ref='+str(root/'features.csv'),'--chemistry=ARC-v1','--include-introns'])]:
                    print('START',sample,name,flush=True)
                    try:
                        if name=='arc' and a.arc_runs:
                            candidates=[p/sample for p in a.arc_runs if (p/sample/'arc.execution.json').is_file()
                                and json.loads((p/sample/'arc.execution.json').read_text())['exit_code']==0]
                            assert len(candidates)==1,('need one completed ARC origin',sample,candidates)
                            origin=candidates[0].resolve()
                            prior=json.loads((origin/'plan.json').read_text())
                            for key in ['inputs','ARC_image','affinity','secondary_analysis','BAM','cell_typing']:
                                assert prior[key]==plan[key],('ARC reuse mismatch',key)
                            assert list(csv.reader((root/'arc_libraries.csv').open()))==list(csv.reader((origin/'arc_libraries.csv').open()))
                            state=json.loads((origin/'arc/_finalstate').read_text())
                            assert not any(x['state']=='failed' for x in state)
                            assert any(x['name']=='SC_ATAC_GEX_COUNTER_CS' and x['state']=='complete' for x in state)
                            (root/'arc').symlink_to(os.path.relpath(origin/'arc',root),target_is_directory=True)
                            result['steps'][name]=dict(json.loads((origin/'arc.execution.json').read_text()),
                                timing_reused=True,origin_root=str(origin))
                            write(root/'arc.execution.json',result['steps'][name])
                            plan['ARC_origin']={'root':str(origin),'plan_sha256':sha(origin/'plan.json'),
                                'scope':'Complete untouched ARC component; original measured timing, not a fresh paired observation'}
                            write(root/'plan.json',plan)
                            continue
                        result['steps'][name]=run_command([*docker(image,program,root),'count','--id='+name,*args,
                            '--no-bam','--localcores=16','--localmem=120','--disable-ui'],root,name,env)
                    except Exception as e:
                        result['steps'][name]={'error':str(e),'completed':False}
                    write(root/'summary.json',result);write(a.out/'summary.json',summary)
                result['completed']=all(s.get('exit_code')==0 for s in result['steps'].values())
            except Exception as e:
                result.update(error=str(e),traceback=traceback.format_exc())
            if root.exists():write(root/'summary.json',result)
            write(a.out/'summary.json',summary)
            print('FINISH',sample,result['completed'],flush=True)
    if not all(x['completed'] for x in summary.values()):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
