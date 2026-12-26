#!/usr/bin/env python3
"""Matched native Mixscape check on a frozen, adequately sequenced CAT cell subset."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time

import h5py
import numpy as np
import pandas as pd

from run_catatac_native_stages import sha, write


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fixture', type=Path, required=True)
    p.add_argument('--baseline', type=Path, required=True)
    p.add_argument('--candidate', type=Path, required=True)
    p.add_argument('--runtime-path', type=Path, required=True)
    a = p.parse_args()
    root = a.fixture
    selection = json.loads((root / 'selection.json').read_text())
    assert sha(root / 'input.h5mu') == selection['input_h5mu_sha256']
    assert sorted(os.sched_getaffinity(0)) == list(range(16))
    commands = {}
    for side, binary in [('baseline', a.baseline), ('candidate', a.candidate)]:
        assert not (root / side).exists(), 'a comparison must use fresh outputs'
        commands[side] = [str(binary), 'analyze', 'perturbation', '--input', str(root/'input.h5mu'),
            '--out-dir', str(root/side), '--target-column', 'guide_target', '--control', 'NT',
            '--perturbation-type', 'KD', '--threads', '8', '--seed', '0']
    write(root/'preflight.json', {'commands': commands, 'input_sha256': sha(root/'input.h5mu'),
        'binaries': {side: sha(Path(cmd[0])) for side, cmd in commands.items()},
        'runtime_PATH': str(a.runtime_path), 'affinity': sorted(os.sched_getaffinity(0)),
        'purpose': 'Matched correctness check, no comparative timing claim.'})
    execution = {}
    env = {k: v for k, v in os.environ.items() if k != 'OPENBLAS_CORETYPE'}
    env.update(PATH=str(a.runtime_path), OPENBLAS_NUM_THREADS='8')
    for side, cmd in commands.items():
        start = time.monotonic()
        with (root/(side+'.log')).open('w') as log:
            result = subprocess.run(['/usr/bin/time', '-v', '-o', str(root/(side+'.time.txt')),
                '/usr/bin/strace', '-f', '-s', '4096', '-e', 'trace=execve,execveat',
                '-o', str(root/(side+'.exec.trace')), *cmd], env=env, stdout=log, stderr=subprocess.STDOUT)
        execution[side] = {'exit': result.returncode, 'wall_seconds': time.monotonic()-start}
        write(root/'execution.json', execution)
        assert result.returncode == 0, side
    tables = {}
    old_tables = {p.name: p for p in (root/'baseline/tables').iterdir()}
    new_tables = {p.name: p for p in (root/'candidate/tables').iterdir()}
    assert set(old_tables) == set(new_tables)
    for name, old in old_tables.items():
        assert old.read_bytes() == new_tables[name].read_bytes(), name
        tables[name] = sha(old)
    models = pd.read_csv(root/'candidate/tables/mixscape_models.tsv', sep='\t')
    cells = pd.read_csv(root/'candidate/tables/cells.tsv', sep='\t')
    assert len(cells) == sum(selection['selected_by_target'].values())
    assert len(models) == 1 and models.target.iloc[0] == 'HIC2'
    assert models.status.iloc[0] == 'converged' and models.de_genes.iloc[0] >= 5, models.to_dict('records')
    assert models.em_iterations.iloc[0] > 0
    assert cells.loc[cells.guide_target.eq('NT'), 'mixscape_class.global'].eq('NT').all()
    targeted = cells.loc[cells.guide_target.eq('HIC2')]
    assert targeted['mixscape_class.global'].eq('KD').any(), targeted['mixscape_class.global'].value_counts().to_dict()
    assert targeted.mixscape_probability.between(0, 1).all()
    with h5py.File(root/'candidate/analysis.h5mu') as h, \
         h5py.File(root/'baseline/analysis.h5mu') as baseline:
        lda = h['mod/rna/obsm/X_mixscape_lda'][:]
        assert lda.shape[0] == len(cells) and lda.shape[1] > 0 and np.isfinite(lda).all()
        for key in ['obs/mixscape_probability', 'obs/mixscape_initial_projection',
                    'mod/rna/obsm/X_mixscape_lda']:
            assert np.array_equal(h[key][:], baseline[key][:], equal_nan=True), key
    for side, cmd in commands.items():
        lines = [line for line in (root/(side+'.exec.trace')).read_text().splitlines() if 'execve' in line]
        assert len(lines) == 1 and cmd[0] in lines[0], lines
    report = {'passed': True, 'cells': len(cells), 'selected_by_target': selection['selected_by_target'],
        'models': models.replace({np.nan: None}).to_dict('records'),
        'classifications': cells['mixscape_class.global'].value_counts().to_dict(),
        'target_probability_range': [float(targeted.mixscape_probability.min()), float(targeted.mixscape_probability.max())],
        'finite_lda_shape': list(lda.shape), 'all_tables_byte_identical_to_working_baseline': tables,
        'external_processes': [], 'scope': selection['scope']}
    write(root/'review.json', report)
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
