#!/usr/bin/env python3
"""Reproduce receipt discovery using the pinned STAR source, without modifying it.

The return value means the reproducer ran; bug_observed in result.json is the
finding. This is an issue reproducer, not an acceptance test for this behavior.
"""
import argparse
import gzip
import json
import os
from pathlib import Path
import subprocess

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--star-source', type=Path, required=True)
p.add_argument('--out', type=Path, required=True)
p.add_argument('--cc', default=os.environ.get('CC', 'cc'), help='C compiler (or the strict builder compiler wrapper)')
a = p.parse_args()
a.out = a.out.resolve()
a.out.mkdir(parents=True, exist_ok=False)
source = a.star_source.resolve() / 'core/features/process_features'
harness = a.out / 'finder.c'
harness.write_text('''#include <stdio.h>
#include <stdlib.h>
extern char **find_files_with_pattern(const char *, const char *, int *);
int main(int argc, char **argv) {
  if (argc != 3) return 2;
  int n = 0;
  char **paths = find_files_with_pattern(argv[1], argv[2], &n);
  printf("%d\\n", n);
  for (int i = 0; i < n; ++i) { puts(paths[i]); free(paths[i]); }
  free(paths);
  return 0;
}
''')
commands = [
    [a.cc, '-O0', '-ffunction-sections', '-fdata-sections', '-fopenmp',
     '-I' + str(source / 'include'), '-I' + str(source.parent / 'libscrna/include'),
     '-c', str(source / 'src/io.c'), '-o', str(a.out / 'io.o')],
    [a.cc, str(harness), str(a.out / 'io.o'), '-Wl,--gc-sections', '-o', str(a.out / 'finder')],
]
with (a.out / 'compile.log').open('w') as log:
    for cmd in commands:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
results = []
for case in ['receipt-only', 'fastq-and-receipt']:
    directory = a.out / case
    directory.mkdir()
    name = 'sample_R1_001.fastq.gz'
    (directory / (name + '.receipt.json')).write_text('{}\n')
    if case == 'fastq-and-receipt':
        with gzip.open(directory / name, 'wt') as f:
            f.write('@read\nA\n+\nI\n')
    cmd = [str(a.out / 'finder'), str(directory), '_R1_']
    proc = subprocess.run(cmd, text=True, capture_output=True, check=True)
    (a.out / (case + '.stdout')).write_text(proc.stdout)
    matched = [Path(x).name for x in proc.stdout.splitlines()[1:]]
    results.append({'case': case, 'matched': matched,
                    'bug_observed': name + '.receipt.json' in matched})
    commands.append(cmd)
(a.out / 'result.json').write_text(json.dumps({'commands': commands, 'cases': results}, indent=2) + '\n')
print(json.dumps(results, indent=2))
