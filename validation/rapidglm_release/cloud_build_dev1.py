#!/usr/bin/env python3
"""Build the approved composition twice and test it on the dedicated cloud host.

Run inside the pinned builder, under the host timing lock. Output is external to
the clean source checkout. No downloaded dependency is permitted to float.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import time


PIN = '9bc218b088081ee2813f832c7e9469445747b73e'
IMAGE = 'sha256:602e42f157e1fb8a505b35ae84d264cfe6bae42ec193018682f7c68a04dd636d'


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(8 << 20), b''):
            h.update(block)
    return h.hexdigest()


def write(path, data):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(data, indent=2) + '\n')
    temporary.replace(path)


def run(argv, cwd, name, logs, env):
    before = time.time()
    with (logs / (name + '.log')).open('w') as f:
        result = subprocess.run(list(map(str, argv)), cwd=cwd, env=env,
                                stdout=f, stderr=subprocess.STDOUT)
    write(logs / (name + '.execution.json'), {'argv': list(map(str, argv)),
        'cwd': str(cwd), 'started_unix': before, 'ended_unix': time.time(),
        'exit_code': result.returncode, 'affinity': sorted(os.sched_getaffinity(0))})
    if result.returncode:
        raise RuntimeError(name + ' failed; see ' + str(logs / (name + '.log')))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    assert sorted(os.sched_getaffinity(0)) == list(range(16))
    assert os.environ.get('MULTIOMICS_BUILD_CONTAINER_DIGEST') == IMAGE
    a.out.mkdir(parents=True, exist_ok=False)
    manifest = json.loads((a.source / 'compatibility_manifest.json').read_text())
    assert manifest['analysis_components']['rapidglm']['commit'] == PIN
    assert manifest['analysis_components']['rapidglm']['tag'] == 'v1.2.0-dev.1'
    manifest['toolchain']['container_image_digest'] = IMAGE
    write(a.out / 'manifest.json', manifest)
    env = dict(os.environ, OPENBLAS_NUM_THREADS='8', OMP_NUM_THREADS='8')
    env.pop('OPENBLAS_CORETYPE', None)
    summary = {'passed': False, 'pin': PIN, 'image': IMAGE,
        'hardware': json.loads(subprocess.check_output(['lscpu', '-J'], text=True)),
        'affinity': sorted(os.sched_getaffinity(0)), 'builds': {}}
    write(a.out / 'summary.json', summary)
    try:
        for name in ['build-a', 'build-b']:
            build = a.out / name
            print('START', name, flush=True)
            run(['python3', a.source / 'scripts/build_multiomics.py', '--manifest', a.out / 'manifest.json',
                 '--build-dir', build, '--jobs', '16'], a.source, name, a.out, env)
            receipt = json.loads((build / 'receipt.json').read_text())
            assert receipt['status'] == 'complete'
            assert receipt['inputs']['analysis_components']['rapidglm']['commit'] == PIN
            assert sha(build / 'native/multiomics') == receipt['binary_sha256']
            summary['builds'][name] = {'binary_sha256': receipt['binary_sha256'],
                'input_digest': receipt['input_digest'], 'receipt_sha256': sha(build / 'receipt.json')}
            write(a.out / 'summary.json', summary)
        left, right = [summary['builds'][name] for name in ['build-a', 'build-b']]
        assert left['binary_sha256'] == right['binary_sha256'], 'clean-build binary mismatch'
        assert left['input_digest'] == right['input_digest'], 'clean-build input mismatch'
        summary['reproducible'] = True
        build = a.out / 'build-a'
        native = build / 'native'
        # The composed build disables the upstream CLI target by default. Build
        # that existing target against the same pinned static numerical stack.
        run(['cmake', '--build', native, '--target', 'rapidglm_cli', '-j16'], a.source,
            'standalone-build', a.out, env)
        standalone = native / 'analysis/rapidglm/rapidglm'
        assert standalone.is_file(), str(standalone)
        summary['standalone'] = {'path': str(standalone), 'sha256': sha(standalone)}
        # Link the existing complete analysis unit suite to the actual candidate
        # archives, reusing its recorded compilation flags and link command.
        tests = a.out / 'unit'; tests.mkdir()
        commands = json.loads((native / 'compile_commands.json').read_text())
        template = next(x for x in commands if x['file'].endswith('/analysis/src/differential.cpp'))
        flags = shlex.split(template['command'])
        sources = sorted((a.source / 'analysis/tests/unit').glob('*.cpp'))
        def compile_one(source):
            argv = flags.copy()
            argv[argv.index('-c') + 1] = str(source)
            argv[argv.index('-o') + 1] = str(tests / (source.stem + '.o'))
            argv.append('-I' + str(source.parent))
            run(argv, Path(template['directory']), source.stem, tests, env)
        with ThreadPoolExecutor(max_workers=8) as pool:
            list(pool.map(compile_one, sources))
        link = shlex.split((native / 'CMakeFiles/multiomics.dir/link.txt').read_text())
        link = [x for x in link if not x.endswith('.o')]
        executable = tests / 'msa_unit_tests'
        link[link.index('-o') + 1] = str(executable)
        link[1:1] = [str(tests / (s.stem + '.o')) for s in sources]
        run(link, native, 'link', tests, env)
        run([executable], tests, 'unit', tests, env)
        assert '[ FAIL ]' not in (tests / 'unit.log').read_text()
        summary['unit'] = {'passed': True, 'sha256': sha(executable),
            'result': (tests / 'unit.log').read_text().splitlines()[-1]}
        assert sha(native / 'multiomics') == left['binary_sha256']
        summary['passed'] = True
    except Exception as e:
        summary['error'] = str(e)
        raise
    finally:
        write(a.out / 'summary.json', summary)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    main()
