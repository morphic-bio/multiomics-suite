#!/usr/bin/env python3
"""Check a publication tree and all reachable Git history against an external policy.

The policy stays outside the release tree. This read-only gate publishes nothing.
"""
import argparse
import fnmatch
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def git(repo, *args):
    return subprocess.check_output(['git', '-C', str(repo), *args])


def audit(repo, ref, policy):
    commit = git(repo, 'rev-parse', '--verify', ref + '^{commit}').decode().strip()
    tree = git(repo, 'rev-parse', commit + '^{tree}').decode().strip()
    paths = policy.get('forbidden_paths', [])
    needles = policy.get('forbidden_content', [])
    if not paths and not needles:
        raise ValueError('publication policy must contain an exclusion')
    if any(not isinstance(x, str) or not x for x in paths + needles):
        raise ValueError('exclusions must be nonempty strings')
    tokens = [x.encode('utf-8') for x in needles]
    findings = []
    commits = git(repo, 'rev-list', commit).decode().splitlines()
    seen_trees = set()
    checked_paths = 0
    for revision in commits:
        revision_tree = git(repo, 'rev-parse', revision + '^{tree}').decode().strip()
        if revision_tree in seen_trees:
            continue
        seen_trees.add(revision_tree)
        for line in git(repo, 'ls-tree', '-rz', '--full-tree', revision_tree).split(b'\0'):
            if not line:
                continue
            _, name = line.split(b'\t', 1)
            name = name.decode('utf-8', 'surrogateescape')
            checked_paths += 1
            if any(fnmatch.fnmatchcase(name, pattern) for pattern in paths):
                findings.append({'kind': 'path', 'commit': revision, 'path': name,
                                 'in_release_tree': revision_tree == tree})
    # Keep the original ref here: peeling it to the commit would omit an
    # annotated tag's own message and any intermediate tag objects.
    object_ids = sorted({line.split()[0] for line in git(repo, 'rev-list', '--objects', ref).decode().splitlines()})
    process = subprocess.Popen(['git', '-C', str(repo), 'cat-file', '--batch'], stdin=subprocess.PIPE,
                               stdout=subprocess.PIPE)
    objects_checked = 0
    try:
        for oid in object_ids:
            process.stdin.write((oid + '\n').encode()); process.stdin.flush()
            header = process.stdout.readline().decode().strip().split()
            if len(header) != 3 or header[0] != oid:
                raise RuntimeError('unexpected Git object response')
            _, kind, size = header
            size = int(size)
            remaining = size
            tail = b''
            matched = set()
            overlap = max([len(x) for x in tokens] + [1]) - 1
            while remaining:
                data = process.stdout.read(min(1024 * 1024, remaining))
                if not data:
                    raise RuntimeError('truncated Git object')
                remaining -= len(data)
                if kind in ('blob', 'commit', 'tag', 'tree'):
                    joined = tail + data
                    for i, token in enumerate(tokens):
                        if token in joined:
                            matched.add(i)
                    tail = joined[-overlap:] if overlap else b''
            if process.stdout.read(1) != b'\n':
                raise RuntimeError('unexpected Git object boundary')
            objects_checked += 1
            if matched:
                findings.append({'kind': 'content', 'object': oid, 'object_type': kind,
                                 'policy_indices': sorted(matched)})
        process.stdin.close()
        if process.wait() != 0:
            raise RuntimeError('Git object reader failed')
    finally:
        if process.poll() is None:
            process.terminate(); process.wait()
        if not process.stdin.closed:
            process.stdin.close()
        process.stdout.close()
    return {'pass': not findings, 'commit': commit, 'tree': tree,
            'reachable_commits_checked': len(commits), 'distinct_trees_checked': len(seen_trees),
            'paths_checked': checked_paths, 'reachable_objects_checked': objects_checked,
            'scope': 'Release tree and every reachable commit, path and object; no size-based skips',
            'findings': findings}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repository', type=Path, required=True)
    p.add_argument('--ref', required=True)
    p.add_argument('--policy', type=Path, required=True)
    p.add_argument('--report', type=Path, required=True)
    args = p.parse_args()
    raw = args.policy.read_bytes()
    report = audit(args.repository, args.ref, json.loads(raw))
    report['policy_sha256'] = hashlib.sha256(raw).hexdigest()
    args.report.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: report[k] for k in ['pass', 'commit', 'reachable_commits_checked',
                                             'reachable_objects_checked', 'policy_sha256']}))
    return 0 if report['pass'] else 1


if __name__ == '__main__':
    sys.exit(main())
