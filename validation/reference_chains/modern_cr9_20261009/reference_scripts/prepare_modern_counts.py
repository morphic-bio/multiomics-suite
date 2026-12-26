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

from reference_utils import REF, R_IMAGE, sections, sha, write, run_command

ARC_VERSION = '2.2.0'
CR_VERSION = '9.0.1'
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
        'ARC_version': ARC_VERSION, 'CR_version': CR_VERSION, 'R_image': R_IMAGE,
        'driver_sha256': sha(Path(__file__)), 'affinity': sorted(os.sched_getaffinity(0)),
        'secondary_analysis': True, 'BAM': False, 'cell_typing': False,
        'notes': ['Fresh Cell Ranger 9.0.1 and ARC 2.2.0 controls; no old counter or timing reuse.',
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
            # Use the supplied construct when available. The previous CR5 untethered search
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
        'policy':'Supplied feature construct where available; otherwise declared free search or TotalSeq-A start. Cell Ranger permits its own feature correction; native matching can differ.'}
    write(root/'plan.json',plan)
    return plan

