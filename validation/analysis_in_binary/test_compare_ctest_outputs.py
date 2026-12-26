"""Keep the full-suite comparator strict when normalizing run provenance."""
import ast
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).with_name('compare_ctest_outputs.py')
MODULE = ast.parse(SCRIPT.read_text())
SUITES = next(ast.literal_eval(node.value) for node in MODULE.body
              if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == 'SUITES'
                                                     for t in node.targets))


class ComparisonContract(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.a, self.b = self.root / 'a', self.root / 'b'
        self.executables = ('/declared/standalone', '/declared/composed')
        for root, executable, cpu in [(self.a, self.executables[0], 1), (self.b, self.executables[1], 2)]:
            for suite in SUITES:
                folder = root / suite
                folder.mkdir(parents=True)
                (folder / 'result.json').write_text(json.dumps({
                    'score': 0.5, 'seconds': cpu / 10, 'CPU_affinity': [cpu], 'binary': executable,
                }))

    def compare(self):
        report = self.root / 'report.json'
        report.unlink(missing_ok=True)
        result = subprocess.run([sys.executable, str(SCRIPT), str(self.a), str(self.b), str(report),
                                 '/unused/data', *self.executables], capture_output=True, text=True,
                                env=dict(os.environ, OPENBLAS_NUM_THREADS='1'))
        return result, json.loads(report.read_text()) if report.exists() else None

    def test_catalog_covers_every_output_suite(self):
        cmake = SCRIPT.parents[2] / 'analysis/CMakeLists.txt'
        names = set(re.findall(r'add_test\(\s*NAME\s+(\S+)', cmake.read_text())) - {'unit', 'resolved_sources'}
        aliases = {'python_roundtrip': 'roundtrip', 'doubletfinder_compat': 'doubletfinder'}
        self.assertEqual(set(SUITES), {aliases.get(name, name) for name in names})

    def test_declared_provenance_only(self):
        result, report = self.compare()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(report['all_identical'])
        self.assertEqual(report['normalization']['numerical_tolerance'], 0)

    def test_small_scientific_difference_fails(self):
        p = self.b / 'rna_compat/result.json'
        value = json.loads(p.read_text())
        value['score'] += 1e-14
        p.write_text(json.dumps(value))
        result, report = self.compare()
        self.assertEqual(result.returncode, 1)
        self.assertFalse(report['all_identical'])

    def test_missing_suite_fails(self):
        shutil.rmtree(self.a / 'association_promoters')
        result, report = self.compare()
        self.assertEqual(result.returncode, 1)
        self.assertTrue(report['suites']['association_promoters']['missing_outputs'])

    def test_undeclared_executable_fails(self):
        p = self.b / 'case_manifest/result.json'
        value = json.loads(p.read_text())
        value['binary'] = '/undeclared/executable'
        p.write_text(json.dumps(value))
        result, report = self.compare()
        self.assertEqual(result.returncode, 1)
        self.assertFalse(report['all_identical'])

    def test_verified_checkpoint_identity_only(self):
        for root, fingerprint, seconds in [(self.a, 'a' * 64, 0.01), (self.b, 'b' * 64, 0.02)]:
            folder = root / 'differential_pipeline'
            checkpoint = folder / 'checkpoint'
            checkpoint.mkdir()
            (checkpoint / 'plan.txt').write_text('rapidglm-tiles-1\nfingerprint ' + fingerprint + '\ntasks 1\n')
            (checkpoint / 'tile_000000.tsv').write_text(
                f'# rapidglm-tile-1 tasks=1 seconds={seconds} threads=1\n0\t0x1.0p-1\n')
            (folder / 'run_record.json').write_text(json.dumps({'score': 0.5, 'results': {'checkpoint': {
                'directory': str(checkpoint), 'fingerprint': fingerprint,
            }}}))
        result, report = self.compare()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(report['all_identical'])
        tile = self.b / 'differential_pipeline/checkpoint/tile_000000.tsv'
        original = tile.read_text()
        tile.write_text(original.replace('0x1.0p-1', '0x1.0000000000001p-1'))
        changed, changed_report = self.compare()
        self.assertEqual(changed.returncode, 1)
        self.assertFalse(changed_report['all_identical'])
        tile.write_text(original)
        p = self.b / 'differential_pipeline/run_record.json'
        value = json.loads(p.read_text())
        value['results']['checkpoint']['fingerprint'] = 'c' * 64
        p.write_text(json.dumps(value))
        result, _ = self.compare()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('checkpoint plan/record mismatch', result.stderr)


if __name__ == '__main__':
    unittest.main()
