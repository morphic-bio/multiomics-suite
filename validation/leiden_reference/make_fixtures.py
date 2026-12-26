"""Writes analysis/tests/unit/leiden_reference_fixtures.hpp: small graphs, the clusters the Java program
(nl.cwts:networkanalysis:1.3.0) returns on them after 1, 2 and 10 iterations for seeds 1 to 3, and values of
java.util.Random. usage: make_fixtures.py <networkanalysis-1.3.0.jar> <work dir> <out.hpp>
Needs java and javac (17 was used). Edge weights are sums of powers of two, so that single precision holds them."""
import os, random, subprocess, sys
jar, work, out = sys.argv[1], sys.argv[2], sys.argv[3]
here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(work + '/classes', exist_ok=True)
subprocess.run(['javac', '-cp', jar, '-d', work + '/classes', here + '/ReferenceLeiden.java', here + '/JavaRandomValues.java'], check=True)
cp = jar + os.pathsep + work + '/classes'
rnd = random.Random(20261013)
graphs = {}
graphs['two_cliques'] = (10, [(i, j) for i in range(5) for j in range(i)] + [(i, j) for i in range(5, 10) for j in range(5, i)] + [(4, 5)])
graphs['isolated'] = (7, [(0, 1), (1, 2), (0, 2), (4, 5)])
graphs['ring_of_cliques'] = (40, [(c * 5 + i, c * 5 + j) for c in range(8) for i in range(5) for j in range(i)] + [(c * 5 + 4, ((c + 1) % 8) * 5) for c in range(8)])
graphs['random_30'] = (30, [(i, j) for i in range(30) for j in range(i) if rnd.random() < 0.3])
blk = [rnd.randrange(3) for _ in range(60)]
graphs['planted_60'] = (60, [(i, j) for i in range(60) for j in range(i) if rnd.random() < (0.3 if blk[i] == blk[j] else 0.03)])
cases = []
for name, (n, e) in graphs.items():
    e = sorted({(min(i, j), max(i, j)) for i, j in e})
    cases.append((name, n, [(i, j, 1.0) for i, j in e], False))
    if name in ('ring_of_cliques', 'planted_60'): cases.append((name + '_weighted', n, [(i, j, rnd.randint(1, 16) / 16) for i, j in e], True))
L = ['// Written by validation/leiden_reference/make_fixtures.py; do not edit.',
     '// Clusters returned by the Leiden algorithm of the Java program nl.cwts:networkanalysis:1.3.0 (java.util.Random',
     '// with the seed, randomness 0.01, resolution 1 divided by the total vertex weight, vertex weight = weight of the',
     '// edges, plus 1 with self-edges), and values of java.util.Random.', '#pragma once', '#include <cstdint>', '#include <vector>', '',
     'namespace leiden_fixture {', 'struct Edge { int i, j; float w; };',
     'struct Run { bool self_loops; long seed; int iterations; std::vector<int> clusters; };',
     'struct Graph { const char* name; int n; bool weighted; std::vector<Edge> edges; std::vector<Run> runs; };', '',
     'inline const std::vector<Graph>& graphs() {', '  static const std::vector<Graph> g = {']
for name, n, e, weighted in cases:
    path = f'{work}/{name}.edges'
    with open(path, 'w') as f:
        for i, j, w in e: f.write(f'{i}\t{j}\t{w!r}\n')
    runs = []
    for mode in ('loops', 'noloops'):
        cmd = ['java', '-cp', cp, 'ReferenceLeiden', path, str(n), '1', '3', '10', '0.01', '1', mode, f'{work}/{name}_{mode}', 'trace'] + (['weighted'] if weighted else [])
        subprocess.run(cmd, check=True)
        rows = [l.rstrip('\n').split('\t') for l in open(f'{work}/{name}_{mode}.labels.tsv')]
        head = rows[0]; cols = list(zip(*rows[1:]))
        for seed in (1, 2, 3):
            for it in (1, 2, 10):
                runs.append((mode == 'loops', seed, it, cols[head.index(f's{seed}_it{it}')]))
    L.append(f'      {{"{name}", {n}, {"true" if weighted else "false"},')
    L.append('       {' + ', '.join(f'{{{i}, {j}, {w!r}f}}' for i, j, w in e) + '},')
    L.append('       {')
    for loops, seed, it, c in runs:
        L.append(f'           {{{"true" if loops else "false"}, {seed}, {it}, {{{", ".join(c)}}}}},')
    L.append('       }},')
L += ['  };', '  return g;', '}', '']
vals = subprocess.run(['java', '-cp', cp, 'JavaRandomValues'], check=True, capture_output=True, text=True).stdout.strip().split('\n')
L += ['// java.util.Random(seed): twice nextInt(b) for b = 10, 2^20, 1000003, 2147483647, 3, 1; then three nextDouble().',
      'struct RandomRow { long long seed; int ints[12]; double doubles[3]; };', 'inline const std::vector<RandomRow>& random_rows() {', '  static const std::vector<RandomRow> r = {']
for line in vals:
    p = line.split()
    L.append(f'      {{{p[0]}LL, {{{", ".join(p[1:13])}}}, {{{", ".join(p[13:16])}}}}},')
L += ['  };', '  return r;', '}', '}  // namespace leiden_fixture', '']
open(out, 'w').write('\n'.join(L))
print(len(cases), 'graphs written to', out)
