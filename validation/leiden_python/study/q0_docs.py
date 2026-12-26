"""Versions and the documentation of the public interfaces used in this study: only what help() and
inspect.signature print. No file of leidenalg or igraph is opened by this script."""
import inspect, pydoc, sys
import igraph as ig, leidenalg as la
print('python', sys.version.split()[0], 'leidenalg', la.__version__, 'igraph', ig.__version__)
try:
    print('leidenalg.version', la.version)
except Exception as e:
    print('no la.version', e)
print('public names of leidenalg:', [n for n in dir(la) if not n.startswith('_')])


def doc(obj, name):
    print('=' * 100)
    print(name)
    try:
        print('signature:', inspect.signature(obj))
    except Exception as e:
        print('signature not available:', e)
    print(pydoc.render_doc(obj, renderer=pydoc.plaintext))


doc(la.find_partition, 'leidenalg.find_partition')
doc(la.Optimiser, 'leidenalg.Optimiser')
doc(la.RBConfigurationVertexPartition, 'leidenalg.RBConfigurationVertexPartition')
doc(la.ModularityVertexPartition, 'leidenalg.ModularityVertexPartition')
doc(la.CPMVertexPartition, 'leidenalg.CPMVertexPartition')
doc(ig.Graph.community_leiden, 'igraph.Graph.community_leiden')
doc(ig.set_random_number_generator, 'igraph.set_random_number_generator')
