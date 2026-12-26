#!/usr/bin/env python3
"""Link analysis probes and unit tests to the strict composed build's own archive.

Use the compiled driver's compile/link commands, retaining its pinned dependencies.
This creates test executables only; it does not reconfigure or rebuild the archive.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import shlex
import subprocess

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--source', type=Path, required=True)
p.add_argument('--build', type=Path, required=True)
p.add_argument('--out', type=Path, required=True)
p.add_argument('--jobs', type=int, default=4)
a = p.parse_args()
if a.jobs < 1:
    p.error('--jobs must be positive')
a.source, a.build, a.out = a.source.resolve(), a.build.resolve(), a.out.resolve()
a.out.mkdir(parents=True, exist_ok=False)
commands = json.loads((a.build / 'native/compile_commands.json').read_text())
entry = next(x for x in commands if x['file'].endswith('/native/run/tests/mrun_tests.cpp'))
compile_line = shlex.split(entry['command'])
link_line = shlex.split((a.build / 'native/CMakeFiles/mrun_tests.dir/link.txt').read_text())
targets = {
    'msa_scrublet_probe': [a.source / 'analysis/tests/scrublet_probe.cpp'],
    'msa_graph_compat_probe': [a.source / 'analysis/tests/graph_compat_probe.cpp'],
    'msa_doubletfinder_probe': [a.source / 'analysis/tests/doubletfinder_probe.cpp'],
    'msa_scanpy_compat_probe': [a.source / 'analysis/tests/scanpy_compat_probe.cpp'],
    'msa_snapatac2_compat_probe': [a.source / 'analysis/tests/snapatac2_compat_probe.cpp'],
    'msa_snapatac2_steps_probe': [a.source / 'analysis/tests/snapatac2_steps_probe.cpp'],
    'msa_unit_tests': sorted((a.source / 'analysis/tests/unit').glob('*.cpp')),
}
records = []
for target, sources in targets.items():
    folder = a.out / (target + '.build')
    folder.mkdir()

    def compile_one(source):
        obj = folder / (source.stem + '.o')
        cmd = compile_line.copy()
        cmd[cmd.index('-o') + 1] = str(obj)
        cmd[cmd.index('-c') + 1] = str(source)
        if target == 'msa_unit_tests':
            cmd += ['-DMSA_WITH_RAPIDGLM=1',
                    '-I' + str(a.source / 'analysis/tests/unit'),
                    '-I' + str(a.source / 'analysis/third_party/cwts_networkanalysis')]
        with (folder / (source.stem + '.compile.log')).open('w') as log:
            subprocess.run(cmd, cwd=entry['directory'], stdout=log, stderr=subprocess.STDOUT, check=True)
        return {'object': str(obj), 'compile': cmd}

    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        compiled = list(pool.map(compile_one, sources))
    cmd = []
    for token in link_line:
        cmd.extend([x['object'] for x in compiled] if token.endswith('/mrun_tests.cpp.o') else [token])
    cmd[cmd.index('-o') + 1] = str(a.out / target)
    with (a.out / (target + '.link.log')).open('w') as log:
        subprocess.run(cmd, cwd=a.build / 'native', stdout=log, stderr=subprocess.STDOUT, check=True)
    records.append({'target': target, 'compiled': compiled, 'link': cmd})
(a.out / 'commands.json').write_text(json.dumps(records, indent=2) + '\n')
