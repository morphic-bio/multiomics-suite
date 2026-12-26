"""Portable input identity shared by the builder, runner and gate recorder.

Canonical format v1 is UTF-8 JSON, sorted keys, no insignificant whitespace,
no NaN/Infinity, and a trailing newline. The sources lock has local paths for
consumers; only its explicit identities participate in this serialization.
"""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import re
import subprocess

IDENTITY_KEYS = ('repository', 'commit', 'tree', 'contract_version')
# The analysis layer's build sources (the library, its CLI entry point, its
# vendored headers and its compiled-in data); its documents and tests are not.
ANALYSIS_BUILD_SOURCES = ('analysis/CMakeLists.txt', 'analysis/cmake', 'analysis/cli',
                          'analysis/include', 'analysis/src', 'analysis/third_party',
                          'analysis/data')
# Every tracked source that can change the executable or its build recipe.
# Manifest inputs are hashed separately; labels and documentation are not code.
BUILD_SOURCE_PATHS = ('native', 'scripts/build_multiomics.py',
                     'scripts/multiomics_provenance.py',
                     'scripts/build_multiomics_container.py', 'containers',
                     *ANALYSIS_BUILD_SOURCES)
ANALYSIS_COMPONENTS = ('rapidglm', 'xgboost')
NATIVE_DEPENDENCIES = ('hdf5', 'openblas', 'lapacke', 'fortran_runtime')
# Transport and commentary fields: checked or shown, never part of an identity.
NON_IDENTITY_KEYS = {'tarball_url', 'package_url', 'note'}
HEX40 = re.compile(r'[0-9a-f]{40}\Z')
HEX64 = re.compile(r'[0-9a-f]{64}\Z')


def canonical(value: object) -> bytes:
    return (json.dumps(value, sort_keys=True, ensure_ascii=False,
                       separators=(',', ':'), allow_nan=False) + '\n').encode('utf-8')


def sha256(path: Path) -> str:
    result = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            result.update(chunk)
    return result.hexdigest()


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_bytes(canonical(value))
    temporary.replace(path)


def component_identities(manifest: dict) -> dict:
    return {name: {key: spec[key] for key in IDENTITY_KEYS}
            for name, spec in manifest['components'].items()}


def component_labels(manifest: dict) -> dict:
    labels = {name: {'tag': spec['tag']} for name, spec in manifest['components'].items()}
    labels.update({name: {'tag': spec['tag']} for name, spec in manifest['analysis_components'].items()})
    return labels


def analysis_identities(manifest: dict) -> dict:
    """Repository, commit, tree and contract version of RapidGLM and XGBoost,
    with XGBoost's dmlc-core submodule."""
    identities = {}
    for name, spec in manifest['analysis_components'].items():
        identity = {key: spec[key] for key in IDENTITY_KEYS}
        if spec.get('submodules'):
            identity['submodules'] = {sub: {key: value[key] for key in ('repository', 'commit', 'tree')}
                                      for sub, value in spec['submodules'].items()}
        identities[name] = identity
    return identities


def native_identities(manifest: dict) -> dict:
    """Versions, checksums and linkage of the static native libraries; URLs excluded."""
    return {name: {key: value for key, value in spec.items() if key not in NON_IDENTITY_KEYS}
            for name, spec in manifest['native_dependencies'].items()}


def build_source_commit(root: Path) -> str:
    """Commit covering all build sources, stable across label-only commits."""
    commit = subprocess.check_output(
        ['git', '-C', str(root), 'log', '-1', '--format=%H', '--', *BUILD_SOURCE_PATHS],
        text=True).strip()
    if not HEX40.fullmatch(commit):
        raise ValueError('cannot resolve the build source commit')
    # Fail closed if history simplification selected an incomplete merge parent.
    subprocess.run(['git', '-C', str(root), 'diff', '--exit-code', '--quiet',
                    commit, 'HEAD', '--', *BUILD_SOURCE_PATHS], check=True)
    return commit


def build_identity_header(document: dict) -> str:
    report = components_report(document)
    return ('#pragma once\n'
            '#define MULTIOMICS_VERSION ' + json.dumps(report['multiomics_version']) + '\n' +
            '#define MULTIOMICS_INPUT_DIGEST ' + json.dumps(report['input_digest']) + '\n' +
            '#define MULTIOMICS_COMPONENTS_JSON ' + json.dumps(canonical(report).decode().strip()) + '\n')


def validate_manifest(manifest: dict) -> None:
    if manifest.get('manifest_version') != '3':
        raise ValueError('manifest_version must be 3')
    required = {'star_suite', 'chromap_suite', 'rapidmacs'}
    if set(manifest['components']) != required:
        raise ValueError('manifest must pin STAR, Chromap and the provided RapidMACS')
    for name, spec in manifest['components'].items():
        for field in (*IDENTITY_KEYS, 'tag'):
            if field not in spec:
                raise ValueError(f'{name} lacks {field}')
        if spec['tag'] is not None and (not isinstance(spec['tag'], str) or not spec['tag']):
            raise ValueError(f'{name}: tag must be a nonempty label or null')
        if not spec['repository'].startswith('https://'):
            raise ValueError(f'{name}: repository must be an HTTPS URL')
        if not HEX40.fullmatch(spec['commit']) or not HEX40.fullmatch(spec['tree']):
            raise ValueError(f'{name}: full commit and tree hashes required')
        if not isinstance(spec['contract_version'], int) or spec['contract_version'] < 1:
            raise ValueError(f'{name}: positive contract_version required')
    if manifest['components']['rapidmacs'].get('provided_by') != 'chromap_suite:third_party/rapidmacs':
        raise ValueError('RapidMACS must be provided by the Chromap submodule')
    hts = manifest['htslib']
    if hts['version'] != '1.23' or hts['linkage'] != 'static' or not HEX64.fullmatch(hts['tarball_sha256']):
        raise ValueError('static HTSlib 1.23 with a tarball SHA-256 is required')
    # 58 from STAR Suite 6e83853 plus chromapAtacLowMemFinalizeThreads (1.0.0).
    if manifest['integration']['atac_parameters'] != 59:
        raise ValueError('the ATAC contract has 59 parameters')
    validate_analysis(manifest)
    forbidden = {'path', 'binary_sha256', 'artifacts', 'receipt', 'validation',
                 'updated_at', 'created_utc', 'hostname', 'build_log'}

    def walk(value):
        if isinstance(value, dict):
            if forbidden.intersection(value):
                raise ValueError('manifest v3 must contain portable inputs only')
            for child in value.values():
                walk(child)
        elif isinstance(value, list):
            for child in value:
                walk(child)
        elif isinstance(value, str) and (value.startswith('/') or '/mnt/' in value or '/home/' in value):
            raise ValueError('manifest v3 contains a host path')
    walk(manifest)


def validate_analysis(manifest: dict) -> None:
    """Pins of the analysis layer: RapidGLM and XGBoost, the vendored headers,
    the compiled-in data and the static native libraries."""
    components = manifest.get('analysis_components', {})
    if set(components) != set(ANALYSIS_COMPONENTS):
        raise ValueError('manifest must pin the analysis components RapidGLM and XGBoost')
    for name, spec in components.items():
        for field in (*IDENTITY_KEYS, 'tag'):
            if field not in spec:
                raise ValueError(f'{name} lacks {field}')
        if not spec['repository'].startswith('https://'):
            raise ValueError(f'{name}: repository must be an HTTPS URL')
        if not HEX40.fullmatch(spec['commit']) or not HEX40.fullmatch(spec['tree']):
            raise ValueError(f'{name}: full commit and tree hashes required')
        for sub, value in spec.get('submodules', {}).items():
            if not value['repository'].startswith('https://') or not HEX40.fullmatch(value['commit']) \
                    or not HEX40.fullmatch(value['tree']):
                raise ValueError(f'{name}: submodule {sub} needs an HTTPS repository, commit and tree')
    xgboost = components['xgboost']
    if xgboost.get('dmlc_core_revision') != xgboost.get('submodules', {}).get('dmlc-core', {}).get('commit'):
        raise ValueError('xgboost dmlc_core_revision must equal its dmlc-core submodule pin')
    analysis = manifest['analysis']
    if tuple(analysis['build_sources']) != ANALYSIS_BUILD_SOURCES:
        raise ValueError('analysis build_sources differ from the builder\'s source set')
    if not HEX40.fullmatch(analysis['vendored']['tree']) or not HEX40.fullmatch(analysis['data']['tree']):
        raise ValueError('analysis vendored and data trees must be full hashes')
    files = analysis['data']['files']
    if not files or not all(HEX64.fullmatch(value) for value in files.values()):
        raise ValueError('every compiled-in data file needs a SHA-256')
    collections = analysis['motif_collections']
    for name, spec in collections.items():
        if name == 'default':
            continue
        if files.get(spec['file']) != spec['sha256']:
            raise ValueError(f'motif collection {name} differs from its data file pin')
    if collections['default'] not in collections:
        raise ValueError('the default motif collection must be pinned')
    native = manifest['native_dependencies']
    if set(native) != set(NATIVE_DEPENDENCIES):
        raise ValueError('manifest must pin HDF5, OpenBLAS, LAPACKE and the Fortran runtime')
    if not all(spec.get('linkage') == 'static' for spec in native.values()):
        raise ValueError('analysis native libraries must be linked statically')
    if not HEX64.fullmatch(native['hdf5']['tarball_sha256']):
        raise ValueError('HDF5 needs a tarball SHA-256')
    for name in ('openblas', 'lapacke'):
        if not HEX64.fullmatch(native[name]['package_sha256']):
            raise ValueError(f'{name} needs a package SHA-256')
    standards = manifest['build_flags']['cxx_standard']
    if not isinstance(standards, dict) or standards.get('integration') != 'c++11' \
            or standards.get('analysis') != 'c++17':
        raise ValueError('cxx_standard must record the integration (c++11) and analysis (c++17) standards')


CUDA_FLAGS = ('-DMSA_WITH_CUDA=ON', '-DCMAKE_CUDA_ARCHITECTURES=80;86;89;90',
              '-DRAPIDGLM_CUDA_TRIAL=ON', '-DRAPIDGLM_CUDA_C_API=ON', '-DRAPIDGLM_GPU_NEWTON=ON',
              '-DCMAKE_SKIP_RPATH=ON')
CUDA_LIBRARIES = ('libcudart.so', 'libnvrtc.so', 'libcublas.so', 'libcublasLt.so')
CUDA_FILES = ('bin/nvcc', 'bin/ptxas', 'bin/nvlink', 'bin/fatbinary', 'nvvm/bin/cicc',
              'nvvm/libdevice/libdevice.10.bc', 'include/cuda.h', 'include/cuda_runtime.h')


def input_document(manifest: dict, lock: dict, build_script_commit: str,
                   compiler_version: str, container_image_digest: str | None,
                   c_compiler_version: str | None = None, boost_version: str | None = None,
                   cuda: dict | None = None) -> dict:
    validate_manifest(manifest)
    identities = component_identities(manifest)
    locked = {name: {key: spec[key] for key in IDENTITY_KEYS}
              for name, spec in lock['components'].items()}
    if identities != locked or lock['htslib']['tarball_sha256'] != manifest['htslib']['tarball_sha256']:
        raise ValueError('sources lock differs from manifest inputs')
    analysis = analysis_identities(manifest)
    locked_analysis = {name: {key: value for key, value in spec.items() if key not in ('path', 'tag')}
                       for name, spec in lock.get('analysis_components', {}).items()}
    native = native_identities(manifest)
    locked_native = {name: {key: value for key, value in spec.items() if key != 'path'}
                     for name, spec in lock.get('native_dependencies', {}).items()}
    if analysis != locked_analysis or native != locked_native:
        raise ValueError('sources lock differs from the analysis inputs in the manifest')
    if not HEX40.fullmatch(build_script_commit):
        raise ValueError('build script commit must be a complete Git commit')
    expected = manifest['toolchain']
    if compiler_version != expected['compiler_version']:
        raise ValueError('compiler version differs from the manifest')
    if c_compiler_version != expected['c_compiler_version']:
        raise ValueError('C compiler version differs from the manifest')
    if boost_version != expected['boost_version']:
        raise ValueError('Boost header version differs from the manifest')
    if container_image_digest != expected['container_image_digest']:
        raise ValueError('container image digest differs from the manifest')
    if container_image_digest is not None and not re.fullmatch(r'sha256:[0-9a-f]{64}', container_image_digest):
        raise ValueError('container identity must be an immutable sha256 digest')
    flags = manifest['build_flags']
    extra = {}
    if cuda is not None:
        expected_files = set(CUDA_FILES + CUDA_LIBRARIES + ('libcuda.so.1',))
        if (not isinstance(cuda, dict) or set(cuda) != {'version', 'sha256'} or
                not re.fullmatch(r'12\.\d+\.\d+', str(cuda['version'])) or
                not isinstance(cuda['sha256'], dict) or set(cuda['sha256']) != expected_files or
                not all(HEX64.fullmatch(str(h)) for h in cuda['sha256'].values())):
            raise ValueError('incomplete CUDA 12 toolchain identity')
        flags = dict(flags, cuda=list(CUDA_FLAGS))
        extra['cuda'] = cuda
    return {
        'input_format_version': 3,
        'multiomics_suite': manifest['multiomics_suite'],
        'components': identities,
        'analysis_components': analysis,
        # The analysis layer's pins: vendored-header and data trees, each data
        # file's SHA-256 and the motif collections. The sources are also
        # covered by the build-source commit.
        'analysis': manifest['analysis'],
        'native_dependencies': native,
        'sources_lock': {'lock_version': lock['lock_version'], 'components': locked,
                         'analysis_components': locked_analysis, 'native_dependencies': locked_native,
                         'htslib': {k: lock['htslib'][k] for k in ('version', 'tarball_sha256')}},
        # This covers the complete native/build source set, not merely the
        # script. Later manifest label/documentation commits do not alter it.
        'build_script_commit': build_script_commit,
        'toolchain': {'compiler_version': compiler_version, 'c_compiler_version': c_compiler_version,
                      'container_image_digest': container_image_digest, 'boost_version': boost_version, **extra},
        'build_flags': flags,
        'integration': manifest['integration'],
        'htslib_tarball_sha256': manifest['htslib']['tarball_sha256'],
    }


def input_digest(document: dict) -> str:
    return hashlib.sha256(canonical(document)).hexdigest()


def components_report(document: dict) -> dict:
    analysis = document['analysis']
    native = document['native_dependencies']
    return {'multiomics_version': document['multiomics_suite']['version'],
            'input_digest': input_digest(document), 'components': document['components'],
            'htslib_version': document['sources_lock']['htslib']['version'],
            'analysis_components': document['analysis_components'],
            'analysis': {'library': analysis['library'] + ' ' + analysis['version'],
                         'cxx_standard': document['build_flags']['cxx_standard']['analysis'],
                         'vendored_tree': analysis['vendored']['tree'],
                         'data_tree': analysis['data']['tree'],
                         'data': analysis['data']['embedding'],
                         'motif_collections': {name: spec['sha256'] for name, spec
                                               in analysis['motif_collections'].items() if name != 'default'}},
            'native_dependencies': {'hdf5': native['hdf5']['version'],
                                    'openblas': native['openblas']['version'] + ' ' + native['openblas']['variant'],
                                    'lapacke': native['lapacke']['version'],
                                    'fortran_runtime': 'static'}}
