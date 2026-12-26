"""Source resolution (cmake/ResolvedSources.cmake): manifest-path mode for standalone builds and
the Multiomics builder's sources lock (lock_version 1), in CMake script mode."""
import json
import pathlib
import subprocess
import sys
import tempfile

module = pathlib.Path(sys.argv[1]).resolve()


def git(repo, *args):
    return subprocess.run(['git', '-C', str(repo), *args], check=True, capture_output=True, text=True).stdout.strip()


def repo(path):
    path.mkdir(parents=True)
    git(path, 'init', '-q')
    (path / 'file.txt').write_text('pinned\n')
    git(path, 'add', 'file.txt')
    git(path, '-c', 'user.name=t', '-c', 'user.email=t@t', 'commit', '-q', '-m', 'pin')
    return git(path, 'rev-parse', 'HEAD'), git(path, 'rev-parse', 'HEAD^{tree}')


with tempfile.TemporaryDirectory() as work:
    p = pathlib.Path(work)
    macs, glm, glm_alt = p / 'chromap/third_party/rapidmacs', p / 'rapidglm', p / 'rapidglm_alt'
    macs_pin, glm_pin = repo(macs), repo(glm)
    glm_alt.mkdir()

    def manifest(version, with_paths):
        m = {'manifest_version': version,
             'components': {'rapidmacs': {'commit': macs_pin[0], 'tree': macs_pin[1]}},
             'analysis_components': {'rapidglm': {'revision': glm_pin[0], 'tree': glm_pin[1]}}}
        if with_paths:
            m['components']['rapidmacs']['path'] = str(macs)
            m['analysis_components']['rapidglm']['path'] = str(glm)
        return m

    def builder_lock(**changes):
        # The schema written by scripts/build_multiomics.py on feat/single-binary.
        lock = {'lock_version': 1,
                'components': {'rapidmacs': {'commit': macs_pin[0], 'tree': macs_pin[1], 'contract_version': 1,
                                             'repository': 'https://github.com/morphic-bio/rapidmacs',
                                             'tag': None, 'path': str(macs)}},
                'htslib': {'version': '1.23', 'tarball_sha256': '0' * 64, 'path': str(p / 'htslib')},
                'rapidmacs_target': str(p / 'MultiomicsRapidMACS.cmake')}
        lock.update(changes)
        return lock

    def probe(body, manifest_doc, lock_doc=None, defines=(), ok=True, expect=''):
        (p / 'manifest.json').write_text(json.dumps(manifest_doc))
        cmd = ['cmake', '-DMSA_MANIFEST=' + str(p / 'manifest.json')]
        if lock_doc is not None:
            (p / 'lock.json').write_text(json.dumps(lock_doc))
            cmd.append('-DMSA_SOURCES_LOCK=' + str(p / 'lock.json'))
        cmd += list(defines)
        (p / 'probe.cmake').write_text(f'include("{module}")\n' + body)
        r = subprocess.run(cmd + ['-P', str(p / 'probe.cmake')], capture_output=True, text=True)
        assert (r.returncode == 0) == ok, (body, r.stdout, r.stderr)
        assert expect in ' '.join((r.stderr + r.stdout).split()), (expect, r.stderr)
        return r

    resolve = '''
msa_source_pin(MACS components rapidmacs)
msa_source_path(MACS_PATH components rapidmacs RAPIDMACS_DIR TRUE)
msa_verify_lock_identity(components rapidmacs "${MACS}" "${MACS_TREE}")
msa_verify_checkout(RapidMACS "${MACS_PATH}" "${MACS}" "${MACS_TREE}")
msa_source_pin(GLM analysis_components rapidglm)
msa_source_path(GLM_PATH analysis_components rapidglm RAPIDGLM_DIR FALSE)
message(STATUS "MODE=${MSA_SOURCE_MODE}|MACS=${MACS_PATH}|${MACS_PATH_ORIGIN}|GLM=${GLM_PATH}|${GLM_PATH_ORIGIN}|PIN=${GLM}|TREE=${GLM_TREE}")
'''

    def fields(r):
        line = next(l for l in r.stdout.splitlines() if 'MODE=' in l)
        return line.split('-- ', 1)[1]

    # Standalone: manifest v2 paths; -D<NAME>_DIR overrides a manifest path; legacy revision key.
    r = probe(resolve, manifest('2', True))
    assert fields(r) == (f'MODE=manifest-paths|MACS={macs}|manifest path|GLM={glm}|manifest path|'
                         f'PIN={glm_pin[0]}|TREE={glm_pin[1]}'), fields(r)
    r = probe(resolve, manifest('2', True), defines=['-DRAPIDGLM_DIR=' + str(glm_alt)])
    assert f'GLM={glm_alt}|-DRAPIDGLM_DIR' in fields(r)
    # Builder lock v1 with a v3 manifest (no paths): RapidMACS from the lock; analysis components
    # absent from the lock fall back to -D<NAME>_DIR.
    r = probe(resolve, manifest('3', False), builder_lock(), defines=['-DRAPIDGLM_DIR=' + str(glm)])
    assert fields(r).startswith(f'MODE=sources-lock-v1|MACS={macs}|sources lock|GLM={glm}|-DRAPIDGLM_DIR'), fields(r)
    # A lock entry for an analysis component wins over -D.
    lock = builder_lock(analysis_components={'rapidglm': {'path': str(glm), 'commit': glm_pin[0], 'tree': glm_pin[1]}})
    r = probe(resolve, manifest('3', False), lock, defines=['-DRAPIDGLM_DIR=' + str(glm_alt)])
    assert f'GLM={glm}|sources lock' in fields(r)
    # Failures: no path at all; lock identity differs from the pin; lock lacks the RapidMACS path;
    # unsupported lock version; v3 without a lock or -D paths; missing lock file; dirty or moved
    # checkout.
    probe(resolve, manifest('3', False), builder_lock(), ok=False, expect='No absolute local path for analysis_components.rapidglm')
    bad = builder_lock()
    bad['components']['rapidmacs']['commit'] = 'f' * 40
    probe(resolve, manifest('3', False), bad, defines=['-DRAPIDGLM_DIR=' + str(glm)], ok=False, expect='differs from the manifest pin')
    bad = builder_lock()
    del bad['components']['rapidmacs']['path']
    probe(resolve, manifest('3', False), bad, ok=False, expect='Sources lock has no components.rapidmacs.path')
    probe(resolve, manifest('3', False), builder_lock(lock_version=2), ok=False, expect='need lock_version 1')
    probe(resolve, manifest('3', False), ok=False, expect='manifest v3 has no local paths')
    # Standalone from a v3 manifest: pins from the manifest, every path from -D<NAME>_DIR.
    r = probe(resolve, manifest('3', False), defines=['-DRAPIDMACS_DIR=' + str(macs), '-DRAPIDGLM_DIR=' + str(glm)])
    assert fields(r) == (f'MODE=manifest-paths|MACS={macs}|-DRAPIDMACS_DIR|GLM={glm}|-DRAPIDGLM_DIR|'
                         f'PIN={glm_pin[0]}|TREE={glm_pin[1]}'), fields(r)
    probe(resolve, manifest('2', True), defines=['-DMSA_SOURCES_LOCK=' + str(p / 'absent.json')], ok=False, expect='does not exist')
    (macs / 'file.txt').write_text('modified\n')
    probe(resolve, manifest('2', True), ok=False, expect='must be a clean checkout of the pinned commit')
    git(macs, 'checkout', '-q', 'file.txt')
    (macs / 'second.txt').write_text('x\n')
    git(macs, 'add', 'second.txt')
    git(macs, '-c', 'user.name=t', '-c', 'user.email=t@t', 'commit', '-q', '-m', 'moved')
    probe(resolve, manifest('2', True), ok=False, expect='must be a clean checkout of the pinned commit')
print('manifest-path, sources-lock v1, identity and checkout checks passed')
