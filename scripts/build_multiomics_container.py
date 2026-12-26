#!/usr/bin/env python3
"""Prepare a clean, reviewable container context and capture post-build artifacts."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile

from multiomics_provenance import sha256, write_json

ROOT = Path(__file__).resolve().parents[1]


def run(args):
    subprocess.run(list(map(str, args)), check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build-image', required=True, help='prebuilt toolchain image, whose immutable ID is pinned')
    parser.add_argument('--output', type=Path, required=True, help='new output/context directory')
    parser.add_argument('--image', required=True, help='local runtime image tag')
    parser.add_argument('--jobs', type=int, default=12)
    parser.add_argument('--release', action='store_true')
    parser.add_argument('--local-sources', type=Path, help='development-only verified source overrides')
    parser.add_argument('--download-cache', type=Path,
                        help='directory holding the pinned .deb packages; each is checked against its manifest SHA-256')
    parser.add_argument('--git-token-command', default='gh auth token',
                        help='command printing a token for private component repositories (BuildKit secret)')
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    if args.release and args.local_sources:
        parser.error('release containers refuse local source overrides')
    os.nice(max(0, 10 - os.getpriority(os.PRIO_PROCESS, 0)))
    dirty = subprocess.check_output(['git', '-C', str(ROOT), 'status', '--porcelain'], text=True)
    if dirty:
        raise ValueError('commit all source changes before a container build')
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    context = output / 'context'
    context.mkdir()
    commit = subprocess.check_output(['git', '-C', str(ROOT), 'rev-parse', 'HEAD'], text=True).strip()
    run(['git', 'clone', '--no-local', '--no-checkout', str(ROOT), context / 'source'])
    run(['git', '-C', context / 'source', 'checkout', '--detach', commit])
    image_id = subprocess.check_output(['docker', 'image', 'inspect', args.build_image,
                                       '--format', '{{.Id}}'], text=True).strip()
    manifest = json.loads((ROOT / 'compatibility_manifest.json').read_text())
    manifest['toolchain']['container_image_digest'] = image_id
    write_json(context / 'compatibility_manifest.json', manifest)
    (context / 'components').mkdir()
    overrides = {}
    if args.local_sources:
        from build_multiomics import verify_checkout
        local = json.loads(args.local_sources.read_text())
        for name, path in local.items():
            spec = manifest['components'][name]
            verify_checkout(Path(path), spec)
            destination = context / 'components' / name
            run(['git', 'init', destination])
            run(['git', '-C', destination, 'fetch', '--depth=1', path, spec['commit']])
            if spec.get('tag'):
                # Lets the builder verify a tag not yet published against this copy.
                run(['git', '-C', destination, 'fetch', '--depth=1', path,
                     f'refs/tags/{spec["tag"]}:refs/tags/{spec["tag"]}'])
            run(['git', '-C', destination, 'checkout', '--detach', spec['commit']])
            overrides[name] = '/components/' + name
    write_json(context / 'local_sources.json', overrides)
    # The pinned packages can come from a local copy: the builder checks the same SHA-256 either way.
    (context / 'downloads').mkdir()
    cached = []
    if args.download_cache:
        for name in ('openblas', 'lapacke'):
            spec = manifest['native_dependencies'][name]
            file_name = Path(spec['package_url']).name
            source = args.download_cache / file_name
            if not source.exists():
                continue
            if sha256(source) != spec['package_sha256']:
                raise ValueError(f'checksum mismatch: {source}')
            shutil.copy2(source, context / 'downloads' / file_name)
            cached.append(file_name)
    shutil.copy2(ROOT / 'containers/multiomics.Dockerfile', context / 'Dockerfile')
    # A private immutable tag binds the supplied local tag to the inspected ID
    # throughout this build, and is suitable for Docker's FROM syntax.
    pinned_tag = 'local/multiomics-build-input:' + image_id.split(':')[1]
    run(['docker', 'tag', image_id, pinned_tag])
    # A private component repository is fetched with a token passed as a
    # BuildKit secret: a file outside the context, removed after the build,
    # never in a layer, the build log or the receipt.
    private = [name for name, spec in manifest['analysis_components'].items() if spec.get('access') == 'private']
    secret = []
    token_path = None
    if private:
        token = subprocess.check_output(shlex.split(args.git_token_command), text=True).strip()
        handle, token_path = tempfile.mkstemp(prefix='multiomics-git-token-')
        with os.fdopen(handle, 'w') as stream:
            stream.write(token)
        os.chmod(token_path, 0o600)
        secret = ['--secret', 'id=github_token,src=' + token_path]
    try:
        run(['docker', 'build', '--no-cache', *secret, '--build-arg', 'BUILD_IMAGE=' + pinned_tag,
             '--build-arg', 'BUILD_IMAGE_DIGEST=' + image_id, '--build-arg', 'JOBS=' + str(args.jobs),
             '--build-arg', 'RELEASE=' + str(int(args.release)), '-t', args.image, context])
    finally:
        if token_path:
            os.unlink(token_path)
    runtime_id = subprocess.check_output(['docker', 'image', 'inspect', args.image,
                                         '--format', '{{.Id}}'], text=True).strip()
    container = subprocess.check_output(['docker', 'create', runtime_id], text=True).strip()
    try:
        for remote, local in [('build/native/multiomics', 'multiomics'), ('build/receipt.json', 'receipt.json'),
                              ('build/inputs.json', 'inputs.json'), ('build/build.log', 'build.log'),
                              ('compatibility_manifest.json', 'compatibility_manifest.json')]:
            run(['docker', 'cp', container + ':/opt/multiomics/' + remote, output / local])
    finally:
        run(['docker', 'rm', container])
    write_json(output / 'container.json', {'builder_image_digest': image_id,
        'runtime_image_digest': runtime_id, 'binary_sha256': sha256(output / 'multiomics'),
        'private_components_fetched_with_secret': private, 'pinned_packages_from_local_copy': cached})
    print(f'Container artifacts: {output}')


if __name__ == '__main__':
    main()
