"""Black box: the state after each iteration, igraph 1.0.0 against the model (same generator values), for chosen
cases of ig_fit2.py. usage: ig_iter1.py <NG> <NMAX> <graph index>..."""
import sys
import igraph as ig
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from igtools import Scripted, leiden
from igmodel import Rules, leiden_model
from igcases import cases2
from common import canon

NG, NMAX = int(sys.argv[1]), int(sys.argv[2]); wanted = [int(x) for x in sys.argv[3:]]
for c in cases2(NG, NMAX):
    if c['g'] not in wanted: continue
    G = ig.Graph(n=c['n'], edges=c['edges'])
    print('graph', c['g'], 'n', c['n'], c['kind'], 'weighted', c['weights'] is not None, 'resolution', c['res'])
    for k in (1, 2, 3):
        gen = Scripted(seed=c['g'])
        p = leiden(G, gen, objective_function='modularity', weights=c['weights'], resolution=c['res'], beta=0.01, n_iterations=k)
        gen2 = Scripted(seed=c['g'])
        got, it = leiden_model(c['n'], c['edges'], c['weights'], gen2, 'modularity', c['res'], 0.01, k, Rules(stop='moves'))
        print(f'  {k} iteration(s): igraph {len(set(p.membership))} clusters, quality {p.quality!r}, requests {len(gen.log)}; model {len(set(got))} clusters, requests {len(gen2.log)}; same partition {canon(got) == canon(p.membership)}; same labels {got == list(p.membership)}')
        if canon(got) != canon(p.membership):
            print('     igraph', list(p.membership)); print('     model ', got)
