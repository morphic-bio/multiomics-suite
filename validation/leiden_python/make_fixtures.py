"""Writes analysis/tests/unit/leiden_python_fixtures.hpp from the graphs of make_graphs.py and the partitions
export_partitions.py wrote for them (partitions.tsv). usage: make_fixtures.py WORK_DIR OUT.hpp"""
import sys
work, out = sys.argv[1], sys.argv[2]
graphs = [l.split() for l in open(f'{work}/graphs.tsv')]
runs = {}
for l in open(f'{work}/partitions.tsv'):
    target, g, res, nit, seed, lab = l.rstrip('\n').split('\t'); runs.setdefault(g, []).append((target, res, nit, seed, lab))
versions = ', '.join(l.strip() for l in open(f'{work}/versions.txt'))
L = ['// Written by validation/leiden_python/make_fixtures.py; do not edit.',
     '// The label of every vertex returned by the Python packages on small graphs, through their public calls',
     '// (validation/leiden_python/export_partitions.py): scanpy.tl.leiden at its defaults (leidenalg), scanpy.tl.leiden',
     '// with flavor="igraph", and snapatac2.tl.leiden (igraph; -1 for clusters under 5 cells). Labels are the packages\'.',
     f'// {versions}',
     '#pragma once', '#include <vector>', '', 'namespace leiden_python_fixture {', 'struct Entry { int i, j; float value; };',
     'struct Run { const char* target; double resolution; int iterations; long seed; std::vector<int> labels; };',
     'struct Graph { const char* name; int n; bool symmetric; std::vector<Entry> entries; std::vector<Run> runs; };', '',
     'inline const std::vector<Graph>& graphs() {', '  static const std::vector<Graph> g = {']
for name, n, m, kind in graphs:
    e = [l.split() for l in open(f'{work}/{name}.entries')]
    L.append(f'      {{"{name}", {n}, {"true" if kind == "symmetric" else "false"},')
    L.append('       {' + ', '.join(f'{{{i}, {j}, {w}f}}' for i, j, w in e) + '},')
    L.append('       {')
    for target, res, nit, seed, lab in runs[name]: L.append(f'           {{"{target}", {res}, {nit}, {seed}, {{{lab}}}}},')
    L.append('       }},')
L += ['  };', '  return g;', '}', '}  // namespace leiden_python_fixture', '']
open(out, 'w').write('\n'.join(L)); print(len(graphs), 'graphs,', sum(len(v) for v in runs.values()), 'runs')
