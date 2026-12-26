"""Black box: the cases of ig_fit2.py in which a given rule set of the model disagrees with igraph 1.0.0.
usage: ig_fit3.py <NG> <NMAX> rule=value ..."""
import sys
import igraph as ig
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from igtools import Scripted, leiden
from igmodel import Rules, leiden_model
from igcases import cases2

NG, NMAX = int(sys.argv[1]), int(sys.argv[2])
kw = {}
for a in sys.argv[3:]:
    k, v = a.split('=')
    kw[k] = {'True': True, 'False': False}.get(v, v)
kw.setdefault('stop', 'moves')
R = Rules(**kw)
same = same_pat = tot = 0
for c in cases2(NG, NMAX):
    G = ig.Graph(n=c['n'], edges=c['edges'])
    gen = Scripted(seed=c['g'])
    p = leiden(G, gen, objective_function='modularity', weights=c['weights'], resolution=c['res'], beta=0.01, n_iterations=c['nit'])
    pat = gen.pattern()
    gen2 = Scripted(seed=c['g'])
    got, it = leiden_model(c['n'], c['edges'], c['weights'], gen2, 'modularity', c['res'], 0.01, c['nit'], R)
    mp = gen2.pattern()
    tot += 1; same += got == list(p.membership); same_pat += mp == pat
    if mp != pat or got != list(p.membership):
        k = next((i for i in range(min(len(mp), len(pat))) if mp[i] != pat[i]), min(len(mp), len(pat)))
        print(f"   graph {c['g']} n={c['n']} {c['kind']} weighted={c['weights'] is not None} res={c['res']} nit={c['nit']}: membership equal {got == list(p.membership)}; requests igraph {len(pat)} model {len(mp)}, first difference at {k}")
print(f'{kw}: membership equal {same} of {tot}; requests equal {same_pat}')
