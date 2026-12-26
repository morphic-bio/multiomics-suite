#!/usr/bin/env python3
"""Verify input identity and the executable's receipt before running Multiomics."""
from __future__ import annotations
import json
import os
from pathlib import Path
import subprocess
import sys

from multiomics_provenance import component_labels, components_report, input_digest, input_document, sha256
from run_star_composed import input_options, split_options

ROOT = Path(__file__).resolve().parents[1]


def validate_binary(manifest: dict, binary: Path, receipt: dict) -> dict:
    if receipt.get('status') != 'complete':
        raise ValueError('a completed Multiomics build receipt is required')
    inputs = receipt['inputs']
    expected = input_document(manifest, inputs['sources_lock'], inputs['build_script_commit'],
                              inputs['toolchain']['compiler_version'],
                              inputs['toolchain']['container_image_digest'],
                              inputs['toolchain']['c_compiler_version'],
                              inputs['toolchain']['boost_version'], inputs['toolchain'].get('cuda'))
    if expected != inputs or input_digest(inputs) != receipt['input_digest']:
        raise ValueError('receipt input digest differs from manifest inputs')
    actual_sha = sha256(binary)
    if actual_sha != receipt['binary_sha256']:
        raise ValueError('executable checksum differs from build receipt')
    report = json.loads(subprocess.check_output([str(binary), '--components'], text=True))
    if report != components_report(inputs):
        raise ValueError('compiled component/input identity differs from receipt')
    return {'input_digest': receipt['input_digest'], 'binary_sha256': actual_sha,
            'binary': str(binary), 'components': report['components'],
            'component_labels': component_labels(manifest),
            'build_component_labels': receipt['component_labels']}


def main() -> int:
    manifest_path = Path(os.environ.get('MULTIOMICS_MANIFEST', ROOT / 'compatibility_manifest.json'))
    receipt_path = Path(os.environ.get('MULTIOMICS_RECEIPT', ROOT / 'build/receipt.json'))
    binary = Path(os.environ.get('MULTIOMICS_BIN', ROOT / 'build/native/multiomics')).resolve()
    manifest = json.loads(manifest_path.read_text())
    receipt = json.loads(receipt_path.read_text())
    identity = validate_binary(manifest, binary, receipt)
    argv = sys.argv[1:]
    if argv == ['--runtime-check']:
        print(json.dumps(identity, indent=2))
        return 0
    if len(argv) == 2 and argv[0] == '--helper-check':
        print(json.dumps(validate_binary(manifest, Path(argv[1]).resolve(), receipt), indent=2))
        return 0
    informational = argv in (['--version'], ['--components'], ['--help'], ['--source-revision'])
    if informational:
        os.execv(str(binary), [str(binary), *argv])
    if argv and not argv[0].startswith('--'):
        # Helper subcommands own their argument syntax and output locations.
        # Callers may choose a per-helper record path; exclusive creation
        # prevents silently overwriting another command's provenance.
        record = Path(os.environ.get('MULTIOMICS_RUN_RECORD', 'multiomics_runtime.json'))
    else:
        argv = input_options(argv, os.environ)
        options = dict(split_options(argv))
        prefix = options.get('--outFileNamePrefix', ['./'])[0]
        record = Path(prefix + 'multiomics_runtime.json')
    identity['argv'] = [str(binary), *argv]
    identity['runner'] = 'scripts/run_multiomics.py'
    record.parent.mkdir(parents=True, exist_ok=True)
    with record.open('x') as stream:
        json.dump(identity, stream, indent=2)
        stream.write('\n')
    os.execv(str(binary), identity['argv'])
    return 0


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        raise SystemExit(2)
