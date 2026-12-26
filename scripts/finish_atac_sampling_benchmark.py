#!/usr/bin/env python3
"""Compare a bounded-prior campaign with the preceding full-prior ATAC audit."""
import argparse
import json
from pathlib import Path
import re
import struct
import subprocess
import sys
import traceback


def save(path, value):
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(value, indent=2) + '\n')
    temp.replace(path)


def records(path):
    with path.open('rb') as stream:
        magic, version, width, _, _, _, count = struct.unpack('<4sIIIIIQ', stream.read(32))
    if (magic, version, width) != (b'AEV1', 1, 24) or path.stat().st_size != 32 + count * width:
        raise ValueError(f'Invalid fragment sidecar: {path}')
    return count


def abundance(log):
    match = re.search(r'Compute barcode abundance using (\d+) in ([0-9.eE+-]+)s', log)
    if not match:
        raise ValueError('Missing barcode learning measurement')
    return dict(observations=int(match[1]), seconds=float(match[2]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign', type=Path)
    parser.add_argument('--baseline-campaign', required=True, type=Path)
    args = parser.parse_args()
    root, baseline = args.campaign, args.baseline_campaign
    if json.loads((root / 'STATUS.json').read_text())['status'] != 'completed':
        raise RuntimeError('Timed queue must finish before comparison')
    out = root / 'atac_sampling'
    out.mkdir(exist_ok=False)
    state = dict(status='comparing', commands=[])
    save(out / 'STATUS.json', state)

    def run(label, argv):
        state['active_step'] = label
        state['commands'].append(dict(label=label, argv=[str(x) for x in argv]))
        save(out / 'STATUS.json', state)
        with (out / (label + '.log')).open('x') as log:
            subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT, check=True)

    def compare(label, before, after, cells=None):
        path = out / (label + '.json')
        argv = [sys.executable, root / 'tools/compare_full_mex.py', before, after, '--output', path]
        if cells:
            argv += ['--barcodes', cells]
        run(label, argv)
        return json.loads(path.read_text())

    try:
        report = {}
        previous = json.loads((baseline / 'validation/RESULTS.json').read_text())
        current = json.loads((root / 'validation/RESULTS.json').read_text())
        audit = baseline / 'atac_check_20260916'
        inputs = json.loads((audit / 'provenance/inputs.json').read_text())
        for name in ('catatac', 'dogma'):
            new = root / 'runs' / name
            old = baseline / 'runs' / name
            if name == 'catatac':
                new, old = new / 'star_run', old / 'star_run'
            historical = Path(inputs['datasets'][name]['inputs']['old']['root'])
            logfile = 'star_stdout.log' if name == 'catatac' else 'star_gene_stdout.log'
            newlog = (root / 'runs' / name / 'logs' / logfile).read_text()
            oldlog = (baseline / 'runs' / name / 'logs' / logfile).read_text()
            learned = abundance(newlog)
            if 'limit=20000000 exact whitelist observations' not in newlog:
                raise ValueError(f'{name}: explicit bounded learning not observed')
            if not 20000000 <= learned['observations'] < 21000000:
                raise ValueError(f'{name}: unexpected learned count: {learned}')
            # Confirm full ATAC input consumption independently of the GEX gate.
            read_pattern = r'Number of reads:\s*(\d+)'
            oldreads, newreads = re.findall(read_pattern, oldlog), re.findall(read_pattern, newlog)
            if not oldreads or oldreads != newreads:
                raise ValueError(f'{name}: ATAC input totals changed: {oldreads} -> {newreads}')
            item = dict(previous_timing=previous[name]['timing'], timing=current[name]['timing'],
                        runtime_speedup_vs_full_histogram=previous[name]['timing']['seconds'] / current[name]['timing']['seconds'],
                        previous_learning=abundance(oldlog), learning=learned, atac_read_totals=newreads,
                        fragment_records=dict(historical=records(historical / 'atac_fragments.bin'),
                                              full_histogram=records(old / 'atac_fragments.bin'),
                                              bounded=records(new / 'atac_fragments.bin')))
            item['native_vs_full_histogram'] = compare(name + '_native_vs_full', old / 'atac/peak_mex', new / 'atac/peak_mex')
            fixed = root / 'fixed_peaks' / name / 'peak_mex'
            cells = audit / name / 'historical_paper_cells.tsv'
            item['fixed_peaks'] = {}
            for reference, before in [('historical', audit / name / 'old/peak_mex'), ('full_histogram', audit / name / 'new/peak_mex')]:
                item['fixed_peaks'][reference] = {}
                for scope, selected in [('all_barcodes', None), ('paper_cells', cells)]:
                    label = f'{name}_fixed_{reference}_{scope}'
                    item['fixed_peaks'][reference][scope] = compare(label, before, fixed, selected)
            peaks = out / (name + '_peak_overlap')
            run(name + '_peak_overlap', [sys.executable, root / 'tools/compare_atac_peak_intervals.py',
                                        historical / 'atac/atac_peaks.narrowPeak', new / 'atac/atac_peaks.narrowPeak', '--out-dir', peaks])
            item['peak_overlap_historical'] = json.loads((peaks / 'results.json').read_text())
            item['mitochondrial_peaks'] = [line for line in (new / 'atac/atac_peaks.narrowPeak').read_text().splitlines()
                                           if line.startswith('chrM\t')]
            report[name] = item
            save(out / 'RESULTS.json', report)
        state.update(status='completed', active_step=None)
        save(out / 'STATUS.json', state)
    except BaseException as error:
        state.update(status='failed', error=repr(error))
        save(out / 'STATUS.json', state)
        (out / 'failure.txt').write_text(traceback.format_exc())
        raise


if __name__ == '__main__':
    main()
