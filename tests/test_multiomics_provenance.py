"""Input digests are portable and bind every declared build input."""
import copy
import json
from pathlib import Path
import sys
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from multiomics_provenance import (analysis_identities, build_identity_header, build_source_commit, canonical,
    component_identities, component_labels, components_report, input_digest, input_document,
    native_identities, validate_manifest)


class ProvenanceTests(unittest.TestCase):
    def setUp(self):
        self.manifest = json.loads((ROOT / 'compatibility_manifest.json').read_text())
        self.lock = {'lock_version': 1,
                     'components': {k: dict(v, path='/machine/one/' + k)
                                    for k, v in component_identities(self.manifest).items()},
                     'analysis_components': {k: dict(v, path='/machine/one/' + k)
                                             for k, v in analysis_identities(self.manifest).items()},
                     'native_dependencies': {k: dict(v, path='/machine/one/' + k)
                                             for k, v in native_identities(self.manifest).items()},
                     'htslib': dict(self.manifest['htslib'], path='/machine/one/htslib')}

    def inputs(self, manifest=None, lock=None, commit='1' * 40, cuda=None):
        manifest = manifest or self.manifest
        return input_document(manifest, lock or self.lock, commit,
                              manifest['toolchain']['compiler_version'],
                              manifest['toolchain']['container_image_digest'],
                              manifest['toolchain']['c_compiler_version'],
                              manifest['toolchain']['boost_version'], cuda)

    def test_cuda_identity(self):
        from multiomics_provenance import CUDA_FILES, CUDA_LIBRARIES
        cuda = {'version': '12.6.85', 'sha256': {k: 'e' * 64 for k in
                CUDA_FILES + CUDA_LIBRARIES + ('libcuda.so.1',)}}
        cpu = self.inputs()
        gpu = self.inputs(cuda=cuda)
        self.assertNotEqual(input_digest(cpu), input_digest(gpu))
        self.assertIn('-DMSA_WITH_CUDA=ON', gpu['build_flags']['cuda'])
        self.assertEqual(cpu, self.inputs())
        changed = copy.deepcopy(cuda)
        changed['sha256']['bin/nvcc'] = 'b' * 64
        self.assertNotEqual(input_digest(gpu), input_digest(self.inputs(cuda=changed)))
        del changed['sha256']['libnvrtc.so']
        with self.assertRaises(ValueError):
            self.inputs(cuda=changed)

    def test_libquadmath_symbols(self):
        from build_multiomics import libquadmath_symbols
        clean = ('0000000000401000 T quadmath_snprintf\n'
                 '                 w strtoflt128\n'
                 '0000000000402000 t _gfortrani_write_real\n')
        self.assertEqual(libquadmath_symbols(clean), [])
        linked = clean + '0000000000403000 R __quadmath_tens\n0000000000404000 t flt128_printf_fp\n'
        self.assertEqual(libquadmath_symbols(linked), ['__quadmath_tens', 'flt128_printf_fp'])

    def test_schema(self):
        validate_manifest(self.manifest)
        for field, value in [('binary_sha256', 'f' * 64), ('path', '/machine/source'),
                             ('validation', {'status': 'passed'})]:
            changed = copy.deepcopy(self.manifest)
            changed[field] = value
            with self.assertRaises(ValueError):
                validate_manifest(changed)
        for field in ('commit', 'tree', 'contract_version', 'repository', 'tag'):
            changed = copy.deepcopy(self.manifest)
            del changed['components']['star_suite'][field]
            with self.assertRaises(ValueError):
                validate_manifest(changed)

    def test_path_independence_and_canonical_order(self):
        expected = self.inputs()
        lock = copy.deepcopy(self.lock)
        for spec in lock['components'].values():
            spec['path'] = '/different/host/source'
        lock['htslib']['path'] = '/different/host/htslib'
        for group in ('analysis_components', 'native_dependencies'):
            for spec in lock[group].values():
                spec['path'] = '/different/host/dependency'
        lock['rapidmacs_target'] = '/different/build/target.cmake'
        self.assertEqual(expected, self.inputs(lock=lock))
        self.assertNotIn(b'/machine', canonical(expected))
        self.assertEqual(canonical(expected), canonical(dict(reversed(list(expected.items())))))

    def test_each_component_identity_field_binds_digest(self):
        original = input_digest(self.inputs())
        for component in self.manifest['components']:
            for key in ('repository', 'commit', 'tree', 'contract_version'):
                manifest = copy.deepcopy(self.manifest)
                lock = copy.deepcopy(self.lock)
                value = {'repository': 'https://example.org/component', 'tag': 'v99',
                         'commit': '2' * 40, 'tree': '3' * 40, 'contract_version': 99}[key]
                manifest['components'][component][key] = value
                lock['components'][component][key] = value
                self.assertNotEqual(original, input_digest(self.inputs(manifest, lock)), (component, key))

    def test_tag_labels_do_not_change_embedded_identity(self):
        original = self.inputs()
        stable = copy.deepcopy(self.manifest)
        stable['components']['star_suite']['tag'] = 'v1.10.0'
        rc = copy.deepcopy(self.manifest)
        rc['components']['star_suite']['tag'] = 'v1.10.0-rc2'
        for manifest in (stable, rc):
            lock = copy.deepcopy(self.lock)
            lock['components']['star_suite']['tag'] = manifest['components']['star_suite']['tag']
            document = self.inputs(manifest, lock)
            self.assertEqual(original, document)
            self.assertEqual(input_digest(original), input_digest(document))
            self.assertEqual(components_report(original), components_report(document))
            self.assertEqual(build_identity_header(original), build_identity_header(document))
            self.assertNotIn(b'"tag"', canonical(document))
        self.assertNotEqual(component_labels(rc), component_labels(stable))

    def test_label_only_git_commit_preserves_build_source_identity(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            def git(*args):
                return subprocess.check_output(['git', '-C', str(root), '-c', 'user.name=Test',
                    '-c', 'user.email=test@example.invalid', '-c', 'commit.gpgsign=false', *args],
                    text=True, stderr=subprocess.DEVNULL).strip()
            git('init')
            (root / 'native').mkdir()
            source = root / 'native/main.cpp'
            source.write_text('int main() { return 0; }\n')
            git('add', '.')
            git('commit', '-m', 'Build sources')
            first = build_source_commit(root)
            for label in ('v1.10.0-rc2', 'v1.10.0'):
                (root / 'compatibility_manifest.json').write_text(json.dumps({'tag': label}))
                git('add', '.')
                git('commit', '-m', 'Update release label')
                self.assertEqual(first, build_source_commit(root))
            source.write_text('int main() { return 1; }\n')
            git('add', '.')
            git('commit', '-m', 'Change native code')
            self.assertNotEqual(first, build_source_commit(root))

    def test_toolchain_flags_script_and_tarball_bind_digest(self):
        original = input_digest(self.inputs())
        self.assertNotEqual(original, input_digest(self.inputs(commit='2' * 40)))
        for key, value in [('compiler_version', 'another compiler'), ('c_compiler_version', 'another C compiler'),
                           ('container_image_digest', 'sha256:' + 'a' * 64)]:
            manifest = copy.deepcopy(self.manifest)
            manifest['toolchain'][key] = value
            self.assertNotEqual(original, input_digest(self.inputs(manifest)))
        manifest = copy.deepcopy(self.manifest)
        manifest['build_flags']['optimization'] = '-O2'
        self.assertNotEqual(original, input_digest(self.inputs(manifest)))
        manifest = copy.deepcopy(self.manifest)
        lock = copy.deepcopy(self.lock)
        manifest['htslib']['tarball_sha256'] = lock['htslib']['tarball_sha256'] = 'b' * 64
        self.assertNotEqual(original, input_digest(self.inputs(manifest, lock)))

    def test_analysis_pins_bind_digest(self):
        original = input_digest(self.inputs())
        for component in self.manifest['analysis_components']:
            for key in ('repository', 'commit', 'tree', 'contract_version'):
                manifest = copy.deepcopy(self.manifest)
                lock = copy.deepcopy(self.lock)
                value = {'repository': 'https://example.org/analysis', 'commit': '4' * 40,
                         'tree': '5' * 40, 'contract_version': 7}[key]
                manifest['analysis_components'][component][key] = value
                lock['analysis_components'][component][key] = value
                self.assertNotEqual(original, input_digest(self.inputs(manifest, lock)), (component, key))
        manifest = copy.deepcopy(self.manifest)
        lock = copy.deepcopy(self.lock)
        for spec in (manifest['analysis_components']['xgboost'], lock['analysis_components']['xgboost']):
            spec['submodules']['dmlc-core']['tree'] = '6' * 40
        self.assertNotEqual(original, input_digest(self.inputs(manifest, lock)))
        for key in ('vendored', 'data'):
            manifest = copy.deepcopy(self.manifest)
            manifest['analysis'][key]['tree'] = '7' * 40
            self.assertNotEqual(original, input_digest(self.inputs(manifest)))
        manifest = copy.deepcopy(self.manifest)
        name = 'motifs/JASPAR_HIC2_MA0738.1.jaspar'
        manifest['analysis']['data']['files'][name] = '8' * 64
        self.assertNotEqual(original, input_digest(self.inputs(manifest)))
        for name, key in (('hdf5', 'tarball_sha256'), ('openblas', 'package_sha256'), ('lapacke', 'package_sha256')):
            manifest = copy.deepcopy(self.manifest)
            lock = copy.deepcopy(self.lock)
            manifest['native_dependencies'][name][key] = lock['native_dependencies'][name][key] = '9' * 64
            self.assertNotEqual(original, input_digest(self.inputs(manifest, lock)), name)
        manifest = copy.deepcopy(self.manifest)
        manifest['build_flags']['cxx_standard']['xgboost'] = 'c++14'
        self.assertNotEqual(original, input_digest(self.inputs(manifest)))
        manifest = copy.deepcopy(self.manifest)
        manifest['toolchain']['boost_version'] = '1_83'
        self.assertNotEqual(original, input_digest(self.inputs(manifest)))

    def test_analysis_urls_and_labels_do_not_bind_digest(self):
        original = input_digest(self.inputs())
        manifest = copy.deepcopy(self.manifest)
        manifest['native_dependencies']['hdf5']['tarball_url'] = 'https://mirror.example.org/hdf5.tar.gz'
        manifest['native_dependencies']['openblas']['note'] = 'another note'
        manifest['analysis_components']['xgboost']['tag'] = 'v1.7.6-relabelled'
        self.assertEqual(original, input_digest(self.inputs(manifest)))

    def test_analysis_schema(self):
        for mutate in (lambda m: m['analysis_components'].pop('rapidglm'),
                       lambda m: m['analysis']['data']['files'].update({'motifs/x.jaspar': 'short'}),
                       lambda m: m['analysis']['motif_collections']['jaspar2026'].update(sha256='0' * 64),
                       lambda m: m['native_dependencies']['hdf5'].update(linkage='shared'),
                       lambda m: m['analysis_components']['xgboost'].update(dmlc_core_revision='1' * 40),
                       lambda m: m['build_flags'].update(cxx_standard='c++11')):
            manifest = copy.deepcopy(self.manifest)
            mutate(manifest)
            with self.assertRaises(ValueError):
                validate_manifest(manifest)
        manifest = copy.deepcopy(self.manifest)
        manifest['native_dependencies']['hdf5']['path'] = '/machine/hdf5'
        with self.assertRaises(ValueError):
            validate_manifest(manifest)

    def test_lock_and_toolchain_mismatch_rejected(self):
        lock = copy.deepcopy(self.lock)
        lock['components']['star_suite']['tree'] = '9' * 40
        with self.assertRaises(ValueError):
            self.inputs(lock=lock)
        with self.assertRaises(ValueError):
            input_document(self.manifest, self.lock, '1' * 40, 'wrong compiler', None)
        lock = copy.deepcopy(self.lock)
        lock['analysis_components']['rapidglm']['commit'] = '9' * 40
        with self.assertRaises(ValueError):
            self.inputs(lock=lock)
        lock = copy.deepcopy(self.lock)
        lock['native_dependencies']['openblas']['package_sha256'] = '9' * 64
        with self.assertRaises(ValueError):
            self.inputs(lock=lock)
        manifest = copy.deepcopy(self.manifest)
        manifest['toolchain']['boost_version'] = '1_83'
        with self.assertRaises(ValueError):
            input_document(self.manifest, self.lock, '1' * 40, self.manifest['toolchain']['compiler_version'],
                           None, self.manifest['toolchain']['c_compiler_version'], '1_83')


if __name__ == '__main__':
    unittest.main()
