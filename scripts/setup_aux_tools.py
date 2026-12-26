#!/usr/bin/env python3
"""Build test-only auxiliary tools from the pinned component commits.

Some moved tests and experimental helpers need programs that belong to the
component suites, not to the ``multiomics`` executable:

* ``cbq_ordered_encoder`` (STAR Suite, ``make cbq-ordered-encoder``): writes the
  CBQ inputs of ``tests/run_star_libchromap_cbq_contract_smoke.sh``;
* ``scrna_simpleed`` (STAR Suite libscrna, ``make tools``) and STAR's
  ``scripts/run_simpleed_fallback.sh``: the GEX EmptyDrops step of
  ``scripts/experimental/run_multiome_cell_call_external_gex_from_arc.sh``;
* ``chromap`` (Chromap Suite CLI): index building and the optional mapping step
  of the two CBQ smokes;
* ``bqtools`` (external BINSEQ tool, not built here): the CBQ encoder of
  ``tests/run_cbq_chromap_adapter_smoke.sh``. It is found on PATH or given with
  ``--bqtools``, and its checksum and version are recorded.

The component sources are exported with ``git archive`` from the verified
checkouts named in ``build/sources.lock.json`` (commit and tree checked), so the
source cache used by the release build is never built in or modified. HTSlib
1.23 is built separately from the same checksum-verified tarball. None of these
tools is part of the ``multiomics`` executable or its input digest.

``build/aux/tools.json`` records every tool's path, SHA-256 and source commit.
``--print NAME`` prints one recorded path (for shell tests) without building.
"""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

from multiomics_provenance import sha256, write_json

ROOT = Path(__file__).resolve().parents[1]


def git(path: Path, *args: str) -> str:
    return subprocess.check_output(['git', '-C', str(path), *args], text=True).strip()


def verify(path: Path, spec: dict) -> None:
    if git(path, 'rev-parse', 'HEAD') != spec['commit'] or git(path, 'rev-parse', 'HEAD^{tree}') != spec['tree']:
        raise ValueError(f'{path}: not the locked commit/tree')


def export(source: Path, commit: str, destination: Path) -> None:
    """Extract one commit's tracked files into a fresh directory."""
    if destination.exists():
        shutil.rmtree(destination)
    destination.mkdir(parents=True)
    archive = subprocess.Popen(['git', '-C', str(source), 'archive', '--format=tar', commit], stdout=subprocess.PIPE)
    subprocess.run(['tar', '-x', '-C', str(destination)], stdin=archive.stdout, check=True)
    if archive.wait() != 0:
        raise ValueError(f'git archive failed for {source} {commit}')


def print_path(tools_json: Path, name: str) -> int:
    try:
        record = json.loads(tools_json.read_text())
    except FileNotFoundError:
        print(f'{tools_json} not found; run scripts/setup_aux_tools.py', file=sys.stderr)
        return 2
    value = record['star_scripts_dir'] if name == 'star_scripts_dir' else record['tools'].get(name, {}).get('path')
    if not value or not Path(value).exists():
        print(f'auxiliary tool {name} is not recorded or missing; run scripts/setup_aux_tools.py', file=sys.stderr)
        return 2
    print(value)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--lock', type=Path, default=ROOT / 'build/sources.lock.json')
    parser.add_argument('--manifest', type=Path, default=ROOT / 'compatibility_manifest.json')
    parser.add_argument('--output', type=Path, default=ROOT / 'build/aux')
    parser.add_argument('--htslib-tarball', type=Path, default=ROOT / 'build/downloads/htslib-1.23.tar.bz2')
    parser.add_argument('--bqtools', help='bqtools executable (default: PATH)')
    parser.add_argument('--jobs', type=int, default=8)
    parser.add_argument('--print', dest='print_name', metavar='NAME',
                        help='print a recorded tool path (or star_scripts_dir) and exit')
    args = parser.parse_args()
    output = args.output.resolve()
    if args.print_name:
        return print_path(output / 'tools.json', args.print_name)

    os.nice(max(0, 10 - os.getpriority(os.PRIO_PROCESS, 0)))
    lock = json.loads(args.lock.read_text())
    manifest = json.loads(args.manifest.read_text())
    components = lock['components']
    for name, spec in components.items():
        wanted = manifest['components'][name]
        if (spec['commit'], spec['tree']) != (wanted['commit'], wanted['tree']):
            raise ValueError(f'{name}: sources lock differs from the manifest; rebuild first')
        verify(Path(spec['path']), spec)
    if sha256(args.htslib_tarball) != manifest['htslib']['tarball_sha256']:
        raise ValueError('HTSlib tarball checksum differs from the manifest')

    output.mkdir(parents=True, exist_ok=True)
    log_path = output / 'setup.log'
    with log_path.open('w') as log:
        def run(command, cwd):
            command = list(map(str, command))
            log.write(f'+ (cd {cwd}) {" ".join(command)}\n'); log.flush()
            subprocess.run(command, cwd=cwd, stdout=log, stderr=subprocess.STDOUT, check=True)

        jobs = f'-j{args.jobs}'
        star = output / 'star_suite' / components['star_suite']['commit']
        export(Path(components['star_suite']['path']), components['star_suite']['commit'], star)
        run(['make', 'cbq-ordered-encoder'], star / 'core/legacy/source')
        run(['make', jobs, 'tools'], star / 'core/features/libscrna')

        hts = output / 'htslib-1.23'
        if hts.exists():
            shutil.rmtree(hts)
        with tarfile.open(args.htslib_tarball) as archive:
            archive.extractall(output, filter='data')
        configure = manifest['build_flags']['htslib_configure']
        run(['./configure', *configure], hts)
        run(['make', jobs, 'lib-static'], hts)

        chromap = output / 'chromap_suite' / components['chromap_suite']['commit']
        export(Path(components['chromap_suite']['path']), components['chromap_suite']['commit'], chromap)
        rapidmacs = chromap / 'third_party/rapidmacs'
        gitlink = git(Path(components['chromap_suite']['path']), 'ls-tree', 'HEAD', 'third_party/rapidmacs').split()
        if gitlink[2] != components['rapidmacs']['commit']:
            raise ValueError('Chromap RapidMACS gitlink differs from the lock')
        rapidmacs.rmdir() if rapidmacs.exists() and not any(rapidmacs.iterdir()) else None
        export(Path(components['rapidmacs']['path']), components['rapidmacs']['commit'], rapidmacs)
        # The RapidMACS CLI links the static HTSlib, so its link line needs the
        # compression libraries (a command-line value reaches the sub-make).
        rapidmacs_link = f'-L{hts} -lhts -ldeflate -lbz2 -llzma -lm -lz -lpthread -fopenmp'
        run(['make', jobs, 'dir', 'chromap', 'HTSLIB_DIR=' + str(hts), 'LDFLAGS_LOCAL=' + rapidmacs_link], chromap)

    bqtools = args.bqtools or shutil.which('bqtools')
    tools = {
        'cbq_ordered_encoder': {'path': star / 'core/legacy/source/cbq_ordered_encoder', 'from': 'star_suite'},
        'scrna_simpleed': {'path': star / 'core/features/libscrna/bin/scrna_simpleed', 'from': 'star_suite'},
        'chromap': {'path': chromap / 'chromap', 'from': 'chromap_suite'},
    }
    record = {'aux_tools_version': 1,
              'scope': 'test-only auxiliary tools; not part of the multiomics executable or its input digest',
              'components': {name: {k: spec[k] for k in ('repository', 'tag', 'commit', 'tree')}
                             for name, spec in components.items()},
              'htslib': {'version': '1.23', 'tarball_sha256': manifest['htslib']['tarball_sha256'],
                         'configure': manifest['build_flags']['htslib_configure']},
              'star_scripts_dir': str(star / 'scripts'), 'tools': {}, 'setup_log': str(log_path)}
    for name, tool in tools.items():
        path = Path(tool['path'])
        if not os.access(path, os.X_OK):
            raise ValueError(f'{name} was not built at {path}')
        spec = components[tool['from']]
        record['tools'][name] = {'path': str(path), 'sha256': sha256(path), 'from': tool['from'],
                                 'commit': spec['commit'], 'tree': spec['tree']}
    if bqtools:
        version = subprocess.run([bqtools, '--version'], capture_output=True, text=True)
        record['tools']['bqtools'] = {'path': str(Path(bqtools).resolve()), 'sha256': sha256(Path(bqtools)),
                                      'from': 'external', 'version': (version.stdout or version.stderr).strip()}
    write_json(output / 'tools.json', record)
    print(json.dumps(record['tools'], indent=2))
    if not bqtools:
        print('bqtools not found: tests/run_cbq_chromap_adapter_smoke.sh will skip', file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
