"""Writes analysis/tests/unit/leiden_seurat5_fixtures.hpp from the graphs of make_graphs.py and the partitions
export_leidenbase_partitions.R wrote for them (small_partitions.tsv). usage: make_fixtures.py WORK_DIR OUT.hpp"""
import sys
work, out = sys.argv[1], sys.argv[2]
graphs = [l.split() for l in open(f'{work}/graphs.tsv')]
runs = {}
for l in open(f'{work}/small_partitions.tsv'):
    g, res, seed, lab = l.rstrip('\n').split('\t'); runs.setdefault(g, []).append((res, seed, lab))
L = ['// Written by validation/leiden_seurat5/make_fixtures.py; do not edit.',
     '// The cluster of every vertex returned by Seurat 5.3.0\'s Leiden call (leidenbase 0.1.35, leiden_find_partition with',
     '// RBConfigurationVertexPartition, no edge weights, 10 iterations) on small graphs handed over as Seurat does: both',
     '// directions of every edge and one self-edge per vertex. Labels are the library\'s (1 = largest cluster).',
     '#pragma once', '#include <vector>', '', 'namespace leiden_seurat5_fixture {', 'struct Edge { int i, j; };',
     'struct Run { double resolution; long seed; std::vector<int> labels; };',
     'struct Graph { const char* name; int n; std::vector<Edge> edges; std::vector<Run> runs; };', '',
     'inline const std::vector<Graph>& graphs() {', '  static const std::vector<Graph> g = {']
for name, n, m in graphs:
    e = [l.split() for l in open(f'{work}/{name}.edges')]
    L.append(f'      {{"{name}", {n},')
    L.append('       {' + ', '.join(f'{{{i}, {j}}}' for i, j in e) + '},')
    L.append('       {')
    for res, seed, lab in runs[name]: L.append(f'           {{{res}, {seed}, {{{lab}}}}},')
    L.append('       }},')
L += ['  };', '  return g;', '}', '}  // namespace leiden_seurat5_fixture', '']
open(out, 'w').write('\n'.join(L)); print(len(graphs), 'graphs,', sum(len(v) for v in runs.values()), 'runs')
