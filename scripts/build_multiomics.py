#!/usr/bin/env python3
"""Build the pinned Multiomics executable and separate input identity from receipts."""
from __future__ import annotations
import argparse
import base64
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tarfile
import urllib.request

from multiomics_provenance import (CUDA_FILES, CUDA_FLAGS, CUDA_LIBRARIES,
    analysis_identities, build_identity_header, build_source_commit,
    component_identities, component_labels, components_report, input_digest, input_document,
    native_identities, sha256, validate_manifest, write_json)

ROOT = Path(__file__).resolve().parents[1]
# Dynamic libraries the executable may need at run time: the 0.9.0 set. HDF5,
# OpenBLAS, LAPACKE and the Fortran runtime are static; glibc's merged
# libpthread/libdl stubs are tolerated.
ALLOWED_DYNAMIC = {'linux-vdso.so.1', 'libz.so.1', 'libbz2.so.1.0', 'liblzma.so.5', 'libdeflate.so.0',
                   'libcrypto.so.3', 'libm.so.6', 'libstdc++.so.6', 'libgomp.so.1', 'libgcc_s.so.1',
                   'libc.so.6', 'ld-linux-x86-64.so.2', 'libpthread.so.0', 'libdl.so.2'}


def cuda_toolchain(root: Path, driver: Path) -> tuple[dict, list[str], dict[str, Path]]:
    """Return path-independent inputs, configure arguments and expected runtime libraries."""
    root = root.resolve(strict=True)
    driver = driver.absolute()
    if driver.name != 'libcuda.so.1' or not driver.is_file():
        raise ValueError('specify the CUDA driver library libcuda.so.1')
    lib = next((root / d for d in ('lib64', 'lib', 'targets/x86_64-linux/lib')
                if all((root / d / f).is_file() for f in CUDA_LIBRARIES)), None)
    if lib is None:
        raise ValueError('CUDA toolkit needs shared cudart, NVRTC, cuBLAS and cuBLASLt libraries')
    nvcc = root / 'bin/nvcc'
    version = subprocess.check_output([nvcc, '--version'], text=True)
    match = re.search(r'\bV(12\.\d+\.\d+)\b', version)
    if not match:
        raise ValueError('this CUDA recipe supports toolkit 12.x')
    hashes = {name: sha256(root / name) for name in CUDA_FILES}
    links = {'libcuda.so.1': driver}
    hashes['libcuda.so.1'] = sha256(driver)
    for name in CUDA_LIBRARIES:
        hashes[name] = sha256(lib / name)
        links[name + '.12'] = lib / name
    options = [*CUDA_FLAGS, '-DCUDAToolkit_ROOT=' + str(root), '-DCMAKE_CUDA_COMPILER=' + str(nvcc),
               '-DCMAKE_CUDA_HOST_COMPILER=' + str(shutil.which('g++')),
               '-DCUDA_cuda_driver_LIBRARY=' + str(driver)]
    return {'version': match[1], 'sha256': hashes}, options, links


def git(path: Path, *args: str) -> str:
    return subprocess.check_output(['git', '-C', str(path), *args], text=True).strip()


def verify_checkout(path: Path, spec: dict) -> None:
    if git(path, 'rev-parse', 'HEAD') != spec['commit'] or git(path, 'rev-parse', 'HEAD^{tree}') != spec['tree']:
        raise ValueError(f'source identity mismatch: {path}')
    if git(path, 'status', '--porcelain', '--untracked-files=no', '--ignore-submodules=none'):
        raise ValueError(f'tracked source modifications: {path}')


def resolve_tag(repository: str, tag: str) -> str | None:
    """Peeled commit of refs/tags/<tag> in a repository, or None if it is absent."""
    try:
        output = subprocess.check_output(['git', 'ls-remote', repository,
            f'refs/tags/{tag}', f'refs/tags/{tag}^{{}}'], text=True, stderr=subprocess.DEVNULL)
    except subprocess.CalledProcessError:
        return None
    refs = dict((ref, commit) for commit, ref in (line.split() for line in output.splitlines()))
    return refs.get(f'refs/tags/{tag}^{{}}', refs.get(f'refs/tags/{tag}'))


def verify_tag(spec: dict, release: bool, override: Path | None = None) -> str:
    """Check the tag label against the pinned commit; return how it was verified.

    The published tag must resolve to the pinned commit wherever it exists; a
    tag that resolves elsewhere is always an error. Only a development build
    whose published repository lacks the tag may verify it in the local
    override checkout it builds from (a release refuses overrides). A
    component pinned without a tag (tag null) is identified by commit and
    tree alone.
    """
    tag = spec['tag']
    if tag is None:
        if spec.get('provided_by'):
            return 'provided_by:' + spec['provided_by']
        return 'untagged:' + spec['repository']
    published = resolve_tag(spec['repository'], tag)
    if published == spec['commit']:
        return 'published:' + spec['repository']
    if published is not None:
        raise ValueError(f'{spec["repository"]}: tag {tag} resolves to {published}, not {spec["commit"]}')
    if not release and override is not None and resolve_tag(str(override), tag) == spec['commit']:
        return 'local-override:' + str(override)
    raise ValueError(f'{spec["repository"]}: tag {tag} does not resolve to {spec["commit"]}')


def private_fetch_environment(spec: dict) -> tuple[dict, str]:
    """Git configuration that authenticates a fetch from a private repository.

    A token in MULTIOMICS_GIT_TOKEN_FILE (the container build mounts one as a
    BuildKit secret) is sent as an HTTP header; otherwise GitHub HTTPS URLs are
    fetched over SSH with the caller's key. The token is passed in the
    environment, never on a logged command line.
    """
    if spec.get('access') != 'private':
        return {}, 'public'
    token_file = os.environ.get('MULTIOMICS_GIT_TOKEN_FILE')
    if token_file and Path(token_file).is_file():
        token = Path(token_file).read_text().strip()
        header = 'AUTHORIZATION: basic ' + base64.b64encode(f'x-access-token:{token}'.encode()).decode()
        return ({'GIT_CONFIG_COUNT': '1', 'GIT_CONFIG_KEY_0': 'http.https://github.com/.extraheader',
                 'GIT_CONFIG_VALUE_0': header}, 'https-token')
    return ({'GIT_CONFIG_COUNT': '1', 'GIT_CONFIG_KEY_0': 'url.git@github.com:.insteadOf',
             'GIT_CONFIG_VALUE_0': 'https://github.com/'}, 'ssh')


def fetch_source(name: str, spec: dict, destination: Path, override: Path | None, run,
                 extra_env: dict | None = None) -> Path:
    if override:
        verify_checkout(override, spec)
    if not (destination / '.git').exists():
        destination.parent.mkdir(parents=True, exist_ok=True)
        run(['git', 'init', str(destination)])
        run(['git', '-C', str(destination), 'remote', 'add', 'origin',
             str(override) if override else spec['repository']])
        # Fetch only the pinned history boundary, not unrelated development
        # branches. A local override may be a shallow/shared checkout.
        run(['git', '-C', str(destination), 'fetch', '--depth=1', 'origin', spec['commit']], extra_env=extra_env)
        run(['git', '-C', str(destination), 'checkout', '--detach', spec['commit']])
    verify_checkout(destination, spec)
    return destination


def fetch_submodule(parent: Path, relative: str, spec: dict, run) -> Path:
    """Fetch a pinned submodule into its gitlink path after checking the gitlink."""
    gitlink = git(parent, 'ls-tree', 'HEAD', relative).split()
    if len(gitlink) < 3 or gitlink[0] != '160000' or gitlink[2] != spec['commit']:
        raise ValueError(f'{parent}: gitlink {relative} differs from the manifest')
    return fetch_source(relative, spec, parent / relative, None, run)


def download(url: str, destination: Path, expected_sha256: str) -> Path:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if not destination.exists():
        temporary = destination.with_suffix(destination.suffix + '.download')
        urllib.request.urlretrieve(url, temporary)
        temporary.replace(destination)
    if sha256(destination) != expected_sha256:
        raise ValueError(f'checksum mismatch: {destination}')
    return destination


def boost_version() -> str:
    """BOOST_LIB_VERSION of the Boost headers the compiler finds (the analysis layer's)."""
    output = subprocess.run(['g++', '-E', '-dM', '-x', 'c++', '-'], input='#include <boost/version.hpp>\n',
                            text=True, capture_output=True, check=True).stdout
    match = re.search(r'#define BOOST_LIB_VERSION "([^"]+)"', output)
    if not match:
        raise ValueError('Boost headers not found')
    return match.group(1)


def libquadmath_symbols(listing: str) -> list[str]:
    """Defined symbols in `nm` output that only libquadmath provides (the stub's name excepted)."""
    names = (line.split()[2] for line in listing.splitlines() if len(line.split()) == 3)
    return sorted({name for name in names
                   if name.startswith('__quadmath_') or re.fullmatch(r'flt128_\w+|strtoflt128', name)})


def observed_standards(compile_commands: Path, owners: dict) -> dict:
    """The -std flag of every compiled translation unit, grouped by owner.

    `owners` maps an owner name to its source directory; the longest matching
    directory owns a file.
    """
    observed = {}
    for entry in json.loads(compile_commands.read_text()):
        source = str(Path(entry['directory'], entry['file']).resolve())
        owner = max((name for name, directory in owners.items() if source.startswith(str(directory) + '/')),
                    key=lambda name: len(str(owners[name])), default='other')
        flags = re.findall(r'-std=(\S+)', entry['command'])
        standard = flags[-1] if flags else 'compiler-default'
        observed.setdefault(owner, set()).add(standard)
    return {name: sorted(values) for name, values in sorted(observed.items())}


def build(args) -> dict:
    manifest = json.loads(args.manifest.read_text())
    validate_manifest(manifest)
    if args.release and manifest['toolchain']['container_image_digest'] is None:
        raise ValueError('release build requires a pinned builder container digest')
    overrides = json.loads(args.local_sources.read_text()) if args.local_sources else {}
    if args.release and overrides:
        raise ValueError('release builds refuse local source overrides')
    if set(overrides) - set(manifest['components']) - set(manifest['analysis_components']):
        raise ValueError('unknown component in local_sources.json')
    output = args.build_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    log_path = output / 'build.log'
    commands = []
    env = os.environ.copy()
    cuda, cuda_options, cuda_links = None, [], {}
    if args.cuda:
        cuda, cuda_options, cuda_links = cuda_toolchain(args.cuda_root, args.cuda_driver_library)
        env['LD_LIBRARY_PATH'] = os.pathsep.join(dict.fromkeys(str(p.parent) for p in cuda_links.values()))
    # Every command gets one stable build environment. Build directory paths
    # are remapped separately; no date/time macros may enter compilation.
    env.update(SOURCE_DATE_EPOCH='0', LC_ALL='C', TZ='UTC', ZERO_AR_DATE='1')
    for variable in ('CFLAGS', 'CXXFLAGS', 'CPPFLAGS', 'LDFLAGS', 'CPATH', 'CPLUS_INCLUDE_PATH', 'LIBRARY_PATH',
                     'MULTIOMICS_GIT_TOKEN_FILE'):
        env.pop(variable, None)
    os.nice(max(0, 10 - os.getpriority(os.PRIO_PROCESS, 0)))

    with log_path.open('w') as log:
        def run(command, cwd=None, extra_env=None):
            command = list(map(str, command))
            commands.append({'argv': command, 'cwd': str(cwd or ROOT)})
            log.write('+ ' + shlex.join(command) + '\n'); log.flush()
            subprocess.run(command, cwd=cwd or ROOT, env=dict(env, **(extra_env or {})),
                           stdout=log, stderr=subprocess.STDOUT, check=True)

        def override_for(name):
            return Path(overrides[name]).resolve() if name in overrides else None

        components = manifest['components']
        analysis_components = manifest['analysis_components']
        tag_verification = {name: verify_tag(spec, args.release, override_for(name))
                            for name, spec in {**components, **analysis_components}.items()}
        sources = output / 'sources'
        paths = {}
        for name in ('star_suite', 'chromap_suite'):
            spec = components[name]
            paths[name] = fetch_source(name, spec, sources / name / spec['commit'], override_for(name), run)
        chromap = paths['chromap_suite']
        gitlink = git(chromap, 'ls-tree', 'HEAD', 'third_party/rapidmacs').split()
        if len(gitlink) < 3 or gitlink[0] != '160000' or gitlink[2] != components['rapidmacs']['commit']:
            raise ValueError('Chromap RapidMACS gitlink differs from the manifest')
        paths['rapidmacs'] = fetch_source('rapidmacs', components['rapidmacs'], chromap / 'third_party/rapidmacs',
                                          override_for('rapidmacs'), run)
        # Analysis components: RapidGLM (header-only) and XGBoost with
        # its dmlc-core submodule (the only submodule a CPU build uses).
        fetch_transport = {}
        analysis_paths = {}
        for name, spec in analysis_components.items():
            extra_env, fetch_transport[name] = private_fetch_environment(spec)
            analysis_paths[name] = fetch_source(name, spec, sources / name / spec['commit'], override_for(name),
                                                run, extra_env)
        xgboost = analysis_paths['xgboost']
        dmlc = fetch_submodule(xgboost, 'dmlc-core', analysis_components['xgboost']['submodules']['dmlc-core'], run)
        for name, path in paths.items():
            verify_checkout(path, components[name])
        for name, path in analysis_paths.items():
            verify_checkout(path, analysis_components[name])

        hts_spec = manifest['htslib']
        download(hts_spec['tarball_url'], output / 'downloads' / 'htslib-1.23.tar.bz2', hts_spec['tarball_sha256'])
        hts = sources / 'htslib-1.23'
        if not hts.exists():
            with tarfile.open(output / 'downloads' / 'htslib-1.23.tar.bz2') as archive:
                archive.extractall(sources, filter='data')
        # Static native libraries of the analysis layer.
        native = manifest['native_dependencies']
        hdf5_tarball = download(native['hdf5']['tarball_url'],
                                output / 'downloads' / Path(native['hdf5']['tarball_url']).name,
                                native['hdf5']['tarball_sha256'])
        packages = {}
        for name in ('openblas', 'lapacke'):
            package = download(native[name]['package_url'],
                               output / 'downloads' / Path(native[name]['package_url']).name,
                               native[name]['package_sha256'])
            extracted = sources / 'packages' / name
            if extracted.exists():
                shutil.rmtree(extracted)
            extracted.mkdir(parents=True)
            run(['dpkg-deb', '-x', str(package), str(extracted)])
            packages[name] = extracted
        openblas_archive = packages['openblas'] / native['openblas']['archive']
        lapacke_archive = packages['lapacke'] / native['lapacke']['archive']
        lapacke_include = packages['lapacke'] / native['lapacke']['headers']
        fortran = [Path(subprocess.check_output(['g++', '-print-file-name=' + library], text=True).strip())
                   for library in native['fortran_runtime']['libraries']]
        for path in (openblas_archive, lapacke_archive, lapacke_include / 'lapacke.h', *fortran):
            if not path.is_file():
                raise ValueError(f'missing static library or header: {path}')
        if len({path.parent for path in fortran}) != 1:
            raise ValueError('the Fortran runtime archives must come from one toolchain directory')
        # libgfortran names one libquadmath function, for printing 128-bit reals,
        # which no linked code has. This repository's stub takes its place, so
        # that no libquadmath code enters the executable (checked after linking).
        quadmath_stub = output / 'deps/quadmath_stub/libquadmath_stub.a'
        quadmath_stub.parent.mkdir(parents=True, exist_ok=True)
        quadmath_stub.unlink(missing_ok=True)
        stub_object = quadmath_stub.with_name('quadmath_stub.o')
        run(['gcc', '-std=c11', '-O2', '-Wall', '-Wextra', '-Werror', '-c',
             str(ROOT / 'native/src/quadmath_stub.c'), '-o', str(stub_object)])
        run(['ar', 'rcs', str(quadmath_stub), str(stub_object)])
        hdf5_prefix = output / 'deps' / 'hdf5'
        lock = {'lock_version': 1,
                'components': {name: dict(spec, **component_labels(manifest)[name], path=str(paths[name]))
                               for name, spec in component_identities(manifest).items()},
                'analysis_components': {name: dict(spec, path=str(analysis_paths[name]))
                                        for name, spec in analysis_identities(manifest).items()},
                'native_dependencies': {name: dict(spec, path=str({'hdf5': hdf5_prefix,
                                                                   'openblas': openblas_archive,
                                                                   'lapacke': lapacke_archive,
                                                                   'fortran_runtime': fortran[0].parent}[name]))
                                        for name, spec in native_identities(manifest).items()},
                'htslib': {'version': '1.23', 'tarball_sha256': hts_spec['tarball_sha256'], 'path': str(hts)},
                'rapidmacs_target': str(output / 'native/MultiomicsRapidMACS.cmake')}
        write_json(output / 'sources.lock.json', lock)
        if args.verify_only:
            print('Verified tags, commits, trees, sole RapidMACS gitlink, analysis components and '
                  'native dependency checksums.')
            return lock

        # Require a clean checkout, but do not hash tag-label-only HEAD changes.
        if git(ROOT, 'status', '--porcelain', '--untracked-files=normal'):
            raise ValueError('commit integration changes before building a verified input identity')
        build_commit = build_source_commit(ROOT)
        # The analysis layer's vendored headers and data must be the pinned trees.
        analysis = manifest['analysis']
        for key in ('vendored', 'data'):
            if git(ROOT, 'rev-parse', f'{build_commit}:{analysis[key]["directory"]}') != analysis[key]['tree']:
                raise ValueError(f'{analysis[key]["directory"]} differs from its manifest tree')
        for relative, expected in analysis['data']['files'].items():
            if sha256(ROOT / analysis['data']['directory'] / relative) != expected:
                raise ValueError(f'analysis data file differs from its pin: {relative}')
        compiler = subprocess.check_output(['g++', '--version'], text=True).splitlines()[0]
        c_compiler = subprocess.check_output(['gcc', '--version'], text=True).splitlines()[0]
        container = os.environ.get('MULTIOMICS_BUILD_CONTAINER_DIGEST')
        document = input_document(manifest, lock, build_commit, compiler, container, c_compiler, boost_version(), cuda)
        digest = input_digest(document)
        write_json(output / 'inputs.json', document)
        report = components_report(document)
        identity_dir = output / 'identity'
        identity_dir.mkdir(exist_ok=True)
        (identity_dir / 'build_identity.h').write_text(build_identity_header(document))
        receipt = {'status': 'building', 'input_digest': digest, 'inputs': document,
                   'component_labels': component_labels(manifest),
                   'integration_checkout_commit': git(ROOT, 'rev-parse', 'HEAD'),
                   'container_image_digest': container, 'build_log': str(log_path),
                   'local_source_overrides': overrides, 'tag_verification': tag_verification,
                   'fetch_transport': fetch_transport, 'commands': commands}
        write_json(output / 'receipt.json', receipt)
        try:
            # Inputs are fixed by this version of the builder; refuse a manifest
            # that claims flags we do not actually implement.
            flags = manifest['build_flags']
            expected = {'optimization': '-O3', 'chromap_simd': '-msse4.1',
                        'cxx_standard': {'integration': 'c++11', 'chromap_suite': 'c++11', 'rapidmacs': 'c++11',
                                         'analysis': 'c++17', 'run': 'c++17', 'star_suite': 'component-defined',
                                         'xgboost': 'component-defined', 'dmlc_core': 'component-defined'},
                        'analysis_build_type': 'Release',
                        'openmp': True, 'date_time_macros': 'error', 'source_date_epoch_policy': 'fixed-zero',
                        'prefix_map_policy': 'component-relative-v1',
                        'htslib_header_policy': 'single-vendored-with-legacy-layout-alias',
                        'htslib_config_vars_policy': 'component-relative-v1',
                        'htslib_configure': ['--disable-libcurl', '--disable-s3', '--disable-gcs', '--disable-plugins'],
                        'hdf5_configure': ['--disable-shared', '--enable-static', '--disable-fortran',
                                           '--disable-cxx', '--disable-hl', '--disable-java', '--disable-tests',
                                           '--disable-tools', '--disable-embedded-libinfo',
                                           '--enable-build-mode=production', '--enable-threadsafe',
                                           '--with-default-api-version=v18', '--enable-deprecated-symbols',
                                           '--with-zlib=yes', '--without-szlib', '--disable-ros3-vfd',
                                           '--disable-direct-vfd', '--disable-mirror-vfd', '--disable-parallel']}
            if flags != expected:
                raise ValueError('manifest build flags differ from implemented build recipe')
            hdf5 = sources / ('hdf5-' + native['hdf5']['version'])
            mapped = dict(paths, xgboost=xgboost, rapidglm=analysis_paths['rapidglm'], hdf5=hdf5)
            maps = f'-ffile-prefix-map={ROOT}=multiomics-suite -ffile-prefix-map={hts}=htslib '
            maps += ' '.join(f'-ffile-prefix-map={path}={name}' for name, path in mapped.items())
            common = '-O3 -Werror=date-time ' + maps
            cpp = '-std=' + flags['cxx_standard']['chromap_suite'] + ' -fopenmp -msse4.1 ' + common
            jobs = f'-j{args.jobs}'
            # Nested engine Makefiles own their CFLAGS/CXXFLAGS. A launcher
            # supplies these cross-cutting flags without replacing their
            # include directories, language standards or compile definitions.
            # The legacy spelling htslib/htslib/hfile.h resolves to the same
            # vendored headers as normal htslib/hfile.h, without source edits.
            tool_dir = output / 'compiler'
            tool_dir.mkdir(exist_ok=True)
            overlay = tool_dir / 'include'
            overlay.mkdir(exist_ok=True)
            alias = overlay / 'htslib'
            if alias.is_symlink():
                alias.unlink()
            alias.symlink_to(hts, target_is_directory=True)
            launch_flags = ['-Werror=date-time', *shlex.split(maps), '-I' + str(overlay), '-I' + str(hts)]
            launchers = {}
            for language, executable in [('cc', 'gcc'), ('cxx', 'g++')]:
                compiler_path = shutil.which(executable)
                if not compiler_path:
                    raise ValueError('missing compiler: ' + executable)
                launcher = tool_dir / language
                launcher.write_text('#!/bin/sh\nexec ' + shlex.join([compiler_path, *launch_flags]) + ' "$@"\n')
                launcher.chmod(0o755)
                launchers[language] = str(launcher)
            make_compilers = ['CC=' + launchers['cc'], 'CXX=' + launchers['cxx'],
                              'LEGACY_HTSLIB_INC=' + str(hts)]
            # Make does not track command-line flag changes. Clean every owned
            # component build before reusing these source caches.
            run(['make', 'clean'], hts)
            run(['make', 'clean'], paths['rapidmacs'])
            run(['make', 'clean'], chromap)
            run(['make', 'clean'], paths['star_suite'] / 'core/legacy/source')
            run(['./configure', *flags['htslib_configure'], 'CFLAGS=' + common, 'CC=' + launchers['cc']], hts)
            # HTSlib embeds its generated compiler/flag strings literally;
            # -ffile-prefix-map does not rewrite those string literals. Keep
            # the actual configuration in the receipt, and canonicalize only
            # paths in the generated diagnostic header before compilation.
            run(['make', 'config_vars.h', *make_compilers], hts)
            config_vars = hts / 'config_vars.h'
            original_config_vars = config_vars.read_text()
            normalized_config_vars = original_config_vars
            diagnostic_paths = {ROOT: 'multiomics-suite', hts: 'htslib',
                                **{path: name for name, path in mapped.items()},
                                tool_dir: 'compiler', output: 'build'}
            for path, name in sorted(diagnostic_paths.items(), key=lambda item: -len(str(item[0]))):
                normalized_config_vars = normalized_config_vars.replace(str(path), name)
            config_vars.write_text(normalized_config_vars)
            receipt['htslib_config_vars'] = {'policy': flags['htslib_config_vars_policy'],
                'original': original_config_vars, 'normalized': normalized_config_vars}
            write_json(output / 'receipt.json', receipt)
            run(['make', jobs, 'lib-static', *make_compilers], hts)
            # Compile exactly one RapidMACS library; the Chromap lib-only
            # target does not invoke its default submodule CLI build.
            run(['make', jobs, 'librapidmacs', *make_compilers, 'HTSLIB_DIR=' + str(hts), 'CXXFLAGS=' + cpp], paths['rapidmacs'])
            run(['make', jobs, 'libchromap.a', *make_compilers, 'HTSLIB_DIR=' + str(hts),
                 'CXXFLAGS=' + cpp + f' -I{hts} -I{paths["rapidmacs"]}/include'], chromap)
            star = paths['star_suite'] / 'core/legacy/source'
            htslibs = str(hts / 'libhts.a') + ' -lz -lbz2 -llzma -ldeflate -lm -pthread'
            run(['make', jobs, 'libstar_suite', *make_compilers, 'TRANSCRIPTVB=no', 'HTSLIB=external', 'HTSLIB_CFLAGS=-I' + str(hts),
                 'HTSLIB_LIBS=' + htslibs, 'STAR_SUITE_COMMIT_SHA=' + components['star_suite']['commit'],
                 'BUILD_PLACE=multiomics', 'CXXFLAGSextra=-Werror=date-time ' + maps], star)
            # HDF5 from its verified tarball, freshly extracted: static,
            # thread-safe, v1.8 API mapping (as the Ubuntu build the analysis
            # evidence used), without the embedded configure summary (it names
            # the build host and date).
            if hdf5.exists():
                shutil.rmtree(hdf5)
            if hdf5_prefix.exists():
                shutil.rmtree(hdf5_prefix)
            with tarfile.open(hdf5_tarball) as archive:
                archive.extractall(sources, filter='data')
            run(['./configure', *flags['hdf5_configure'], '--prefix=' + str(hdf5_prefix),
                 'CC=' + launchers['cc']], hdf5)
            run(['make', jobs], hdf5)
            run(['make', 'install'], hdf5)
            # A stale CMake compiler cache can discard the supplied source
            # paths during its implicit reconfigure. Always configure cleanly.
            if (output / 'native').exists():
                shutil.rmtree(output / 'native')
            run(['cmake', '-S', str(ROOT / 'native'), '-B', str(output / 'native'),
                 '-DSTAR_SUITE_DIR=' + str(paths['star_suite']), '-DCHROMAP_SUITE_DIR=' + str(chromap),
                 '-DHTSLIB_DIR=' + str(hts), '-DMULTIOMICS_IDENTITY_DIR=' + str(identity_dir),
                 '-DCMAKE_C_COMPILER=' + launchers['cc'], '-DCMAKE_CXX_COMPILER=' + launchers['cxx'],
                 '-DCMAKE_BUILD_TYPE=' + flags['analysis_build_type'], '-DCMAKE_EXPORT_COMPILE_COMMANDS=ON',
                 '-DMULTIOMICS_SOURCES_LOCK=' + str(output / 'sources.lock.json'),
                 '-DMULTIOMICS_BUILD_SOURCE_COMMIT=' + build_commit,
                 '-DMULTIOMICS_VERSION=' + manifest['multiomics_suite']['version'],
                 '-DMULTIOMICS_INPUT_DIGEST=' + digest,
                 '-DMULTIOMICS_HDF5_PREFIX=' + str(hdf5_prefix),
                 '-DMULTIOMICS_HDF5_VERSION=' + native['hdf5']['version'],
                 '-DMULTIOMICS_OPENBLAS_ARCHIVE=' + str(openblas_archive),
                 '-DMULTIOMICS_LAPACKE_ARCHIVE=' + str(lapacke_archive),
                 '-DMULTIOMICS_LAPACKE_INCLUDE_DIR=' + str(lapacke_include),
                 '-DMULTIOMICS_FORTRAN_RUNTIME=' + ';'.join(map(str, (*fortran, quadmath_stub))), *cuda_options])
            run(['cmake', '--build', str(output / 'native'), jobs])
            run(['ctest', '--test-dir', str(output / 'native'), '--output-on-failure'])
            binary = output / 'native/multiomics'
            actual_report = json.loads(subprocess.check_output([str(binary), '--components'], text=True, env=env))
            if actual_report != report:
                raise ValueError('compiled component identity differs from inputs')
            if libquadmath_symbols(subprocess.check_output(['nm', str(binary)], text=True, env=env)):
                raise ValueError('libquadmath code was linked into the executable')
            linkage = subprocess.check_output(['ldd', str(binary)], text=True, env=env)
            libraries = {Path(line.split()[0]).name for line in linkage.splitlines() if line.strip()}
            # CUDA 12 runtime and driver depend on the glibc realtime stub.
            allowed = ALLOWED_DYNAMIC | ({'librt.so.1'} if args.cuda else set())
            extra = libraries - allowed - set(cuda_links)
            if 'not found' in linkage or extra:
                raise ValueError('unexpected or missing dynamic library: ' + linkage)
            for name, path in cuda_links.items():
                match = re.search(r'^\s*' + re.escape(name) + r' => (.+?) \(0x', linkage, re.M)
                if not match or not path.samefile(match[1]):
                    raise ValueError('CUDA linkage differs from build inputs: ' + name)
            # Language standards: CMake-built translation units as compiled;
            # the Make-built components as passed (STAR's Makefile owns its own).
            standards = observed_standards(output / 'native/compile_commands.json', {
                'integration': ROOT / 'native', 'integration_tests': ROOT / 'tests', 'analysis': ROOT / 'analysis',
                'run': ROOT / 'native/run',
                'xgboost': xgboost, 'dmlc_core': dmlc, 'rapidglm': analysis_paths['rapidglm']})
            standards.update(chromap_suite=[flags['cxx_standard']['chromap_suite']],
                             rapidmacs=[flags['cxx_standard']['rapidmacs']], star_suite=['component-defined'])
            for owner in ('integration', 'analysis', 'run'):
                if standards.get(owner) != [flags['cxx_standard'][owner]]:
                    raise ValueError(f'{owner} compiled as {standards.get(owner)}, not {flags["cxx_standard"][owner]}')
            for name, path in paths.items():
                verify_checkout(path, components[name])
            for name, path in analysis_paths.items():
                verify_checkout(path, analysis_components[name])
            analysis_build = output / 'native/analysis'
            archives = [star / 'libstar_suite.a', chromap / 'libchromap.a',
                        paths['rapidmacs'] / 'lib/librapidmacs.a', hts / 'libhts.a',
                        analysis_build / 'libmsanalysis.a', analysis_build / 'libmsa_cli.a',
                        analysis_build / 'xgboost/lib/libxgboost.a', analysis_build / 'xgboost/dmlc-core/libdmlc.a',
                        hdf5_prefix / 'lib/libhdf5.a', openblas_archive, lapacke_archive, *fortran,
                        quadmath_stub]
            if args.cuda:
                archives.append(analysis_build / 'rapidglm/librapidglm_cuda_newton.a')
            receipt.update(status='complete', binary=str(binary), binary_sha256=sha256(binary),
                           components=actual_report, linkage=linkage, cxx_standards=standards,
                           cmake_version=subprocess.check_output(['cmake', '--version'], text=True).splitlines()[0],
                           archives={str(path): sha256(path) for path in archives})
        except BaseException:
            receipt['status'] = 'failed'
            raise
        finally:
            log.flush()
            receipt['build_log_sha256'] = sha256(log_path)
            write_json(output / 'receipt.json', receipt)
        print(f'Built {binary}\ninput_digest={digest}\nbinary_sha256={receipt["binary_sha256"]}')
        return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, default=ROOT / 'compatibility_manifest.json')
    parser.add_argument('--build-dir', type=Path, default=ROOT / 'build')
    parser.add_argument('--local-sources', type=Path)
    parser.add_argument('--jobs', type=int, default=12)
    parser.add_argument('--verify-only', action='store_true')
    parser.add_argument('--release', action='store_true')
    parser.add_argument('--cuda', action='store_true', help='build RapidGLM CUDA 12 support')
    parser.add_argument('--cuda-root', type=Path, default=Path('/usr/local/cuda'))
    parser.add_argument('--cuda-driver-library', type=Path, default=Path('/usr/lib/x86_64-linux-gnu/libcuda.so.1'))
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    build(args)


if __name__ == '__main__':
    main()
