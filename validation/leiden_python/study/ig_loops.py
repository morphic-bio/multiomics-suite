"""Black box: does a self-loop change what igraph 1.0.0's Leiden does with a vertex? Three vertices under the
Constant Potts Model with given vertex weights and a given start: vertices 0 and 1 together, vertex 2 apart. The
edge 0-1 is too light to keep 0 and 1 together (weight 1 against 2 * 3 * resolution 0.5 = 3). With and without a
loop on vertex 0, and with an edge 1-2 that makes joining 2 better for vertex 1. Public interfaces only."""
import sys
import igraph as ig
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from igtools import Scripted, leiden

nw = [2.0, 3.0, 1.0]


def run(label, edges, weights, init, res=0.5, nit=1, seeds=range(6), node_weights=nw):
    out = set(); pats = set()
    for s in seeds:
        gen = Scripted(seed=s)
        p = leiden(ig.Graph(n=len(init), edges=edges), gen, objective_function='CPM', weights=weights, resolution=res, beta=0.01, n_iterations=nit,
                   initial_membership=init, node_weights=node_weights)
        out.add(tuple(p.membership)); pats.add(gen.pattern())
    print(f'{label}: edges {edges} weights {weights} start {init}: memberships over seeds {sorted(out)}; requests {sorted(pats)}')


run('no loop', [(0, 1)], [1.0], [0, 0, 1])
run('loop of weight 5 on vertex 0', [(0, 1), (0, 0)], [1.0, 5.0], [0, 0, 1])
run('loop of weight 0.9 on vertex 0', [(0, 1), (0, 0)], [1.0, 0.9], [0, 0, 1])
run('loop of weight 1.1 on vertex 0', [(0, 1), (0, 0)], [1.0, 1.1], [0, 0, 1])
run('loop of weight 2.1 on vertex 0', [(0, 1), (0, 0)], [1.0, 2.1], [0, 0, 1])
run('loops of weight 5 on vertices 0 and 1', [(0, 1), (0, 0), (1, 1)], [1.0, 5.0, 5.0], [0, 0, 1])
run('no loop, edge 1-2 of weight 2 (vertex 1 gains by joining 2: 2 - 3*1*0.5 = 0.5 against 1 - 3 = -2)', [(0, 1), (1, 2)], [1.0, 2.0], [0, 0, 1])
run('the same with a loop of weight 5 on vertex 1', [(0, 1), (1, 2), (1, 1)], [1.0, 2.0, 5.0], [0, 0, 1])
run('all apart at the start, edge 0-1 of weight 4 (joining gains 4 - 3 = 1)', [(0, 1)], [4.0], [0, 1, 2])
run('the same with loops of weight 5 on 0 and 1', [(0, 1), (0, 0), (1, 1)], [4.0, 5.0, 5.0], [0, 1, 2])
