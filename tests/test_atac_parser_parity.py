#!/usr/bin/env python3
"""Compare compiled options to the frozen STAR registrations, then exercise validation."""
import json
from pathlib import Path
import subprocess
import sys


def main():
    binary = sys.argv[1]
    fixture = json.loads((Path(__file__).parent / 'reference/atac_parameters_6e83853.json').read_text())
    added = json.loads((Path(__file__).parent / 'reference/atac_parameters_added.json').read_text())
    reference = {p['name']: p for p in fixture['parameters'] + added['parameters']}
    expected = len(fixture['parameters']) + len(added['parameters'])

    def probe(values=None, check=False):
        args = [binary] + (['--check'] if check else [])
        for key, value in (values or {}).items():
            args += [key, str(value)]
        return subprocess.run(args, text=True, capture_output=True)

    result = probe()
    assert result.returncode == 0, result.stderr
    actual = {name: (kind, value) for name, kind, value in
              (line.split('\t') for line in result.stdout.splitlines())}
    assert actual.keys() == reference.keys() and len(actual) == expected == 59
    for name, row in reference.items():
        kind, value = actual[name]
        assert kind == row['type'], name
        if kind == 'double':
            assert float(value) == float(row['default']), name
        else:
            assert value == row['default'], (name, value, row['default'])
        replacement = 'file with spaces' if kind == 'string' else '0.125' if kind == 'double' else '123'
        changed = probe({name: replacement})
        assert changed.returncode == 0, (name, changed.stderr)
        rows = dict((line.split('\t')[0], line.split('\t')[2]) for line in changed.stdout.splitlines())
        assert rows[name] == replacement, (name, rows[name])

    valid = dict(chromapAtacEnable=1, chromapAtacRead1='r1.fq', chromapAtacRead2='r2.fq',
                 chromapAtacBarcode='bc.fq', chromapAtacReferenceFasta='genome.fa', chromapAtacIndex='index',
                 chromapAtacBarcodeWhitelist='whitelist', chromapAtacOutputFragments='fragments',
                 chromapAtacMacs3FragPeaksOutput='peaks', chromapAtacMacs3FragSummitsOutput='summits')
    assert probe(check=True).returncode == 0
    assert probe(valid, check=True).returncode == 0
    invalid = [
        {'dynamicThreadTelemetryIntervalSec': -1}, {'dynamicThreadAtacFloor': -1},
        {'dynamicThreadAtacController': -1}, {'dynamicThreadAtacController': 3},
        {'dynamicThreadAtacController': 2},
        {'dynamicThreadAtacController': 2, 'permitTelemetry': 1, 'dynamicThreadTelemetryIntervalSec': 0},
        {'dynamicThreadAtacController': 2, 'permitTelemetry': 1, 'pfControllerMode': 'active'},
        {'bgzfHierarchy': 1, 'permitInterface': 1, 'pfControllerMode': 'off'},
        {'multiomeAtacPeakMexInline': 'invalid'}, {'multiomeAtacPeakBarcodeTranslateFromFirst': 'invalid'},
        {'multiomeAtacPeakThreads': -1}, {'chromapAtacThreads': 0}, {'chromapAtacHtsThreads': -1},
        {'chromapAtacStartMode': 'invalid'}, {'chromapAtacInputFormat': 'invalid'},
        {'chromapAtacTn5ShiftMode': 'invalid'}, {'chromapAtacOutputFormat': 'invalid'},
        {'chromapAtacSortBam': 1}, {'chromapAtacWriteIndex': 1}, {'chromapAtacEmitNoYBam': 1},
        {'chromapAtacEmitYBam': 1}, {'chromapAtacOutputFormat': 'sidecar'},
        {'chromapAtacOutputFormat': 'sidecar', 'chromapAtacSecondaryFragments': 'aev', 'chromapAtacOutputFragments': 'out'},
        {'chromapAtacSecondaryFragments': 'aev'}, {'multiomeAtacPeakMexInline': 'yes'},
        {'chromapAtacInputFormat': 'cbq'}, {'chromapAtacReadPairCbq': 'pairs.cbq'},
        {'chromapAtacBarcodeCbq': 'barcode.cbq'}, {'chromapAtacRead1': '-'},
        {'chromapAtacRead2': '-'}, {'chromapAtacBarcode': '-'}, {'chromapAtacRead1': 'a,b'},
        {'chromapAtacRead1': 'a,'}, {'batchMode': 1},
        {'chromapAtacCallMacs3FragPeaks': 1, 'chromapAtacMacs3FragPvalue': 0},
        {'chromapAtacCallMacs3FragPeaks': 1, 'chromapAtacMacs3FragPvalue': 2},
        {'chromapAtacCallMacs3FragPeaks': 1, 'chromapAtacMacs3FragQvalue': -0.1},
        {'chromapAtacCallMacs3FragPeaks': 1, 'chromapAtacMacs3FragQvalue': 1.1},
        {'chromapAtacCallMacs3FragPeaks': 1, 'chromapAtacMacs3FragQvalue': 0.1, 'chromapAtacMacs3FragPvalue': 0.1},
        {'chromapAtacLowMemFinalizeThreads': -1},
    ]
    for changes in invalid:
        result = probe(dict(valid, **changes), check=True)
        assert result.returncode == 1, (changes, result.returncode, result.stderr)
    accepted = [
        {'chromapAtacBarcodeSampleLimit': 0},
        {'chromapAtacLowMem': 1, 'chromapAtacLowMemFinalizeThreads': 1},
        {'chromapAtacOutputFormat': 'sidecar', 'chromapAtacSecondaryFragments': 'aev', 'chromapAtacOutputFragments': '-'},
        {'dynamicThreadAtacController': 2, 'permitTelemetry': 1},
        {'chromapAtacCallMacs3FragPeaks': 1, 'chromapAtacMacs3FragQvalue': 0},
        {'chromapAtacOutputFormat': 'BAM', 'chromapAtacSortBam': 1, 'chromapAtacWriteIndex': 1},
        {'chromapAtacInputFormat': 'cbq', 'chromapAtacRead1': '-', 'chromapAtacRead2': '-',
         'chromapAtacBarcode': '-', 'chromapAtacReadPairCbq': 'pairs.cbq', 'chromapAtacBarcodeCbq': 'bc.cbq'},
    ]
    for changes in accepted:
        result = probe(dict(valid, **changes), check=True)
        assert result.returncode == 0, (changes, result.stderr)
    assert probe({'unrecognizedAtacOption': 1}).returncode == 2
    print(f'PASS: {expected} names/types/defaults ({len(added["parameters"])} added after 6e83853), {expected} scalar assignments, {len(invalid)} rejected and {len(accepted)+2} accepted configurations')


if __name__ == '__main__':
    main()
