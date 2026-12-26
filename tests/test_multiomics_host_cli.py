#!/usr/bin/env python3
"""Exercise all host parameters, precedence and provenance through real STAR."""
import argparse
import json
import resource
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--fixture', type=Path, required=True, help='test_scrna_gex_counts.py outputs')
    args = parser.parse_args()
    binary = args.binary.resolve()
    fixture = args.fixture.resolve()
    root = Path(__file__).resolve().parents[1]
    parameters = (json.loads((root / 'tests/reference/atac_parameters_6e83853.json').read_text())['parameters'] +
                  json.loads((root / 'tests/reference/atac_parameters_added.json').read_text())['parameters'])
    common = ['--genomeDir', str(fixture / 'index'), '--readFilesIn',
              str(fixture / 'R2.gz'), str(fixture / 'R1.gz'), '--readFilesCommand', 'zcat',
              '--soloType', 'CB_UMI_Simple', '--soloCBwhitelist', str(fixture / 'whitelist.txt'),
              '--soloCBlen', '16', '--soloUMIlen', '12', '--soloUMIstart', '17',
              '--soloStrand', 'Forward', '--soloFeatures', 'Gene', 'GeneFull',
              '--soloCellFilter', 'CellRanger2.2', '4', '0.99', '1', '--runThreadN', '2']
    with tempfile.TemporaryDirectory(prefix='multiomics-host-cli-') as temporary:
        out = Path(temporary)

        def run(label, flags, preexec_fn=None):
            destination = out / label
            destination.mkdir()
            result = subprocess.run([str(binary), *common, '--outFileNamePrefix', str(destination) + '/', *flags],
                                    text=True, capture_output=True, cwd=out, preexec_fn=preexec_fn)
            log = (destination / 'Log.out').read_text() if (destination / 'Log.out').exists() else ''
            return result, log

        all_defaults = [token for p in parameters for token in ('--' + p['name'], p['default'])]
        result, log = run('defaults', all_defaults)
        assert result.returncode == 0, result.stderr
        effective = log.split('Final effective command line:')[1].split('\n', 2)[1]
        for p in parameters:
            assert '--' + p['name'] in effective, (p['name'], effective)
        report = json.loads(subprocess.check_output([str(binary), '--components'], text=True))
        assert report['input_digest'] in log
        parameter_file = out / 'parameters.txt'
        parameter_file.write_text('chromapAtacBarcodeSampleLimit 17\nchromapAtacSummary "file with spaces"\n')
        result, log = run('precedence', ['--parametersFiles', str(parameter_file),
            '--chromapAtacBarcodeSampleLimit', '29', '--chromapAtacSummary', 'override summary'])
        assert result.returncode == 0, result.stderr
        effective = log.split('Final effective command line:')[1].split('\n', 2)[1]
        assert '--chromapAtacBarcodeSampleLimit 29' in effective, effective
        assert 'override summary' in effective, effective
        # The processing command raises the open-file soft limit to the hard limit and logs it.
        _, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
        target = hard if hard != resource.RLIM_INFINITY else 4096
        result, log = run('nofile', [], preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_NOFILE, (256, target)))
        assert result.returncode == 0, result.stderr
        expected = f'Open-file soft limit raised from 256 to {target} (the hard limit)'
        assert expected in log and expected in result.stderr, (log[-2000:], result.stderr[-500:])
        for label, flags in [('duplicate', ['--chromapAtacThreads', '1', '--chromapAtacThreads', '2']),
                             ('unknown', ['--chromapUnknownOption', '1']),
                             ('invalid', ['--dynamicThreadAtacFloor', '-1'])]:
            result, log = run(label, flags)
            assert result.returncode == 102, (label, result.returncode, result.stderr, log[-1000:])
    print(f'PASS: all {len(parameters)} host flags retained in effective command, quoted strings, file/CLI precedence, duplicate/unknown/invalid rejection, input digest in Log.out, open-file soft limit raised from 256 and logged')


if __name__ == '__main__':
    main()
