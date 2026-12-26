"""A model of igraph 1.0.0's Graph.community_leiden for the black-box study: the Leiden algorithm of the
networkanalysis package (MIT; the C++ translation in analysis/third_party/cwts_networkanalysis, ported here to
Python) with a switch for each rule under study. The model draws from the same generator object as igraph and
records its requests, so that the two can be compared request by request. No source of igraph was read."""
import math

DEBUG = False


class Rules:
    def __init__(self, **kw):
        self.reject = True            # integers: multiply-shift with rejection (False: without)
        self.empty = 'last'           # local moving: the empty cluster 'first', 'last', 'none'
        self.single_cluster_draw = True   # refinement: a cluster of one vertex still draws a real
        self.exp = 'exact'            # 'exact' exp(), 'fast' the package's fastExp
        self.search = 'binary'        # how the drawn cluster is found in the cumulative sums: 'binary' (package), 'linear'
        self.scale = 1.0              # the gain is multiplied by this before exp(gain / beta)
        self.cluster_order = 'first'  # refinement: clusters in order of their first vertex ('first') or of their id ('id')
        self.agg_order = 'refined'    # numbering of aggregate vertices: 'refined' in the order the refined clusters are made
        self.stop_singletons = True   # an iteration ends when local moving leaves every vertex of the level alone
        self.well_node = True         # refinement: only well-connected vertices are moved
        self.well_cluster = True      # refinement: only well-connected clusters are candidates
        self.nonneg = 'ge'            # a candidate needs a gain 'ge' (>= 0) or 'gt' (> 0) to enter the draw
        self.stop = 'labels'          # until stable: 'moves' no vertex moved; 'labels' the label vector did not change
        self.empty_agg = 'same'       # local moving at aggregate levels: the empty cluster as at the first level ('same'), never ('none'),
                                      # or only a cluster emptied during the pass ('freed')
        self.empty_all = 'same'       # 'freed': at every level only numbers below the number of clusters at the start count as unused
        self.lost_counts = True       # a move that is dropped still counts as a move for 'until no vertex moves'
        self.alone_lost = 'no'        # when local moving leaves every vertex of a level alone, what it moved is dropped:
                                      # 'no', at 'aggregate' levels, at 'all' levels
        self.final = 'ids'            # final labels: 'ids' as the levels number them; 'first' by first appearance
        self.__dict__.update(kw)


class Source:
    """Integers and reals from the generator object (getrandbits(32), random()); records the requests."""

    def __init__(self, gen, reject=True):
        self.gen = gen; self.reject = reject

    def below(self, b):
        p = self.gen.getrandbits(32) * b
        if self.reject:
            l = p & 0xffffffff
            if l < b:
                t = (2 ** 32 - b) % b
                while l < t:
                    p = self.gen.getrandbits(32) * b; l = p & 0xffffffff
        return p >> 32

    def real(self):
        return self.gen.random()

    def shuffle(self, items):
        a = list(items)
        for i in range(len(a) - 1, 0, -1):
            j = self.below(i + 1); a[i], a[j] = a[j], a[i]
        return a


class Net:
    def __init__(self, n, nbrs, node_w, self_w=0.0):
        self.n = n; self.nbrs = nbrs; self.node_w = node_w; self.self_w = self_w

    @staticmethod
    def from_edges(n, edges, weights, objective):
        """Undirected edges (parallel edges add up); neighbours in increasing order. modularity: vertex weights are
        the strengths; CPM: 1."""
        acc = [dict() for _ in range(n)]
        for (u, v), w in zip(edges, weights):
            if u == v: continue
            acc[u][v] = acc[u].get(v, 0.0) + w
            acc[v][u] = acc[v].get(u, 0.0) + w
        nbrs = [sorted(a.items()) for a in acc]
        if objective == 'modularity': node_w = [sum(w for _, w in x) for x in nbrs]
        else: node_w = [1.0] * n
        return Net(n, nbrs, node_w)


def exact_exp(x):
    try:
        return math.exp(x)
    except OverflowError:
        return float('inf')


def fast_exp(x):
    if x < -256.0: return 0.0
    x = 1.0 + x / 256.0
    for _ in range(8): x *= x
    return x


def local_moving(net, clusters, res, src, R, trace=None, depth=0):
    n = net.n
    if n == 1: return False
    update = False
    cw = [0.0] * n; cn = [0] * n
    for i in range(n): cw[clusters[i]] += net.node_w[i]; cn[clusters[i]] += 1
    unused = [i for i in range(n - 1, -1, -1) if cn[i] == 0]
    if depth > 0 and R.empty_agg == 'freed': unused = []      # only clusters emptied during this pass
    if R.empty_all == 'freed': unused = [i for i in unused if i < max(clusters) + 1]
    order = src.shuffle(range(n))
    queue = list(order); head = 0
    stable = [False] * n
    while head < len(queue):
        j = queue[head]; head += 1
        cur = clusters[j]
        cw[cur] -= net.node_w[j]; cn[cur] -= 1
        if cn[cur] == 0: unused.append(cur)
        ew = {}; cand = []
        offer = bool(unused) and R.empty != "none" and (depth == 0 or R.empty_agg != "none")
        if R.empty == "first" and offer: cand.append(unused[-1]); ew[unused[-1]] = 0.0
        for u, w in net.nbrs[j]:
            l = clusters[u]
            if l not in ew: ew[l] = 0.0; cand.append(l)
            ew[l] += w
        if R.empty == "last" and offer and unused[-1] not in ew: cand.append(unused[-1]); ew[unused[-1]] = 0.0
        best = cur; mx = ew.get(cur, 0.0) - net.node_w[j] * cw[cur] * res
        for l in cand:
            q = ew[l] - net.node_w[j] * cw[l] * res
            if q > mx: best = l; mx = q
        if DEBUG and depth > 0:
            print(f'      move level {depth}: vertex {j} (weight {net.node_w[j]!r}) in cluster {cur}: stay {ew.get(cur, 0.0) - net.node_w[j] * cw[cur] * res!r} (edge weight {ew.get(cur, 0.0)!r}, cluster weight without it {cw[cur]!r}); '
                  + '; '.join(f'cluster {l}: {ew[l] - net.node_w[j] * cw[l] * res!r}' for l in cand) + f' -> {best}')
        cw[best] += net.node_w[j]; cn[best] += 1
        if unused and best == unused[-1]: unused.pop()
        stable[j] = True
        if best != cur:
            clusters[j] = best
            for u, w in net.nbrs[j]:
                if stable[u] and clusters[u] != best:
                    stable[u] = False; queue.append(u)
            update = True
    return update


def compact(clusters, how='id'):
    """Renumber without gaps: 'id' keeps the order of the ids, 'first' numbers by first appearance."""
    if how == 'id':
        ids = sorted(set(clusters)); m = {c: i for i, c in enumerate(ids)}
    else:
        m = {}
        for c in clusters:
            if c not in m: m[c] = len(m)
    return [m[c] for c in clusters], len(m)


def refine_cluster(net, clusters, cluster, nodes, refined, next_id, res, beta, src, R):
    """Local merging inside one cluster. refined: labels of the whole level (written here). Returns the next id."""
    k = len(nodes)
    idx = {v: i for i, v in enumerate(nodes)}
    for v in nodes: refined[v] = None
    sub = list(range(k))
    if k == 1:
        if R.single_cluster_draw: src.real()
        refined[nodes[0]] = next_id
        return next_id + 1
    total_w = sum(net.node_w[v] for v in nodes)
    cl = list(range(k))                    # refined cluster of each sub-vertex
    cw = [net.node_w[v] for v in nodes]
    nonsingle = [False] * k
    ext = []
    for v in nodes: ext.append(sum(w for u, w in net.nbrs[v] if u in idx))
    order = src.shuffle(sub)
    for j in order:
        v = nodes[j]
        if nonsingle[j]: continue
        if DEBUG: print(f'      refine: cluster {cluster} of {k} vertices, vertex {v}: weight to the rest {ext[j]!r}, threshold {cw[j] * (total_w - cw[j]) * res!r} (vertex weight {cw[j]!r}, cluster weight {total_w!r}, resolution {res!r})')
        if R.well_node and not (ext[j] >= cw[j] * (total_w - cw[j]) * res): continue
        cw[j] = 0.0; ext[j] = 0.0
        ew = {j: 0.0}; cand = [j]
        for u, w in net.nbrs[v]:
            if u not in idx: continue
            l = cl[idx[u]]
            if l not in ew: ew[l] = 0.0; cand.append(l)
            ew[l] += w
        best = j; mx = 0.0; tot = 0.0; cum = []
        for l in cand:
            if (not R.well_cluster) or ext[l] >= cw[l] * (total_w - cw[l]) * res:
                q = ew[l] - net.node_w[v] * cw[l] * res
                if q > mx: best = l; mx = q
                if (q >= 0 if R.nonneg == 'ge' else (q > 0 or l == j)):
                    x = q * R.scale / beta
                    tot += fast_exp(x) if R.exp == 'fast' else exact_exp(x)
            cum.append(tot)
        if tot < float('inf'):
            r = tot * src.real()
            if R.search == 'binary':
                lo = -1; hi = len(cand) + 1
                while lo < hi - 1:
                    mid = (lo + hi) // 2
                    if cum[mid] >= r: hi = mid
                    else: lo = mid
                chosen = cand[hi]
            else:
                chosen = cand[-1]
                for i, c in enumerate(cum):
                    if c >= r: chosen = cand[i]; break
        else:
            chosen = best          # the package draws nothing when the sum overflows
        cw[chosen] += net.node_w[v]
        for u, w in net.nbrs[v]:
            if u not in idx: continue
            if cl[idx[u]] == chosen: ext[chosen] -= w
            else: ext[chosen] += w
        if chosen != j:
            cl[j] = chosen; nonsingle[chosen] = True
    m = {}
    for j in range(k):
        if cl[j] not in m: m[cl[j]] = next_id + len(m)
        refined[nodes[j]] = m[cl[j]]
    return next_id + len(m)


def reduce(net, refined, nref):
    acc = [dict() for _ in range(nref)]
    node_w = [0.0] * nref
    for v in range(net.n):
        a = refined[v]; node_w[a] += net.node_w[v]
        for u, w in net.nbrs[v]:
            b = refined[u]
            if a != b: acc[a][b] = acc[a].get(b, 0.0) + w
    return Net(nref, [sorted(x.items()) for x in acc], node_w)


def one_iteration(net, clusters, res, beta, src, R, depth=0, trace=None):
    given = list(clusters)
    update = local_moving(net, clusters, res, src, R, None, depth)
    clusters[:], ncl = compact(clusters, 'first' if R.cluster_order == 'first' else 'id')
    if trace is not None: trace.append(('move', depth, list(clusters)))
    if ncl == net.n and R.stop_singletons:
        # every vertex of the level alone: the iteration ends
        if R.alone_lost == 'aggregate' and depth > 0: clusters[:] = given; return update if R.lost_counts else False
        if R.alone_lost == 'all': clusters[:] = given; return False
        return update
    members = [[] for _ in range(ncl)]
    for v in range(net.n): members[clusters[v]].append(v)
    refined = [None] * net.n; nref = 0
    for c in range(ncl):
        nref = refine_cluster(net, clusters, c, members[c], refined, nref, res, beta, src, R)
    if trace is not None: trace.append(('refine', depth, list(refined)))
    if nref < net.n:
        red = reduce(net, refined, nref)
        start = [0] * nref
        for v in range(net.n): start[refined[v]] = clusters[v]
        low = list(refined)
    else:
        red = reduce(net, clusters, ncl)
        start = list(range(ncl)); low = list(clusters)
    update |= one_iteration(red, start, res, beta, src, R, depth + 1, trace)
    for v in range(net.n): clusters[v] = start[low[v]]
    return update


def leiden_model(n, edges, weights, gen, objective='modularity', resolution=1.0, beta=0.01, n_iterations=2, rules=None, trace=None):
    R = rules or Rules()
    net = Net.from_edges(n, edges, weights if weights is not None else [1.0] * len(edges), objective)
    res = resolution
    if objective == 'modularity':
        tot = sum(net.node_w)
        res = resolution / tot if tot > 0 else resolution
    src = Source(gen, R.reject)
    clusters = list(range(n))
    it = 0
    while True:
        before = list(clusters)
        update = one_iteration(net, clusters, res, beta, src, R, 0, trace)
        it += 1
        if R.stop == 'labels': changed = clusters != before
        else: changed = update
        if (n_iterations > 0 and it >= n_iterations) or (n_iterations <= 0 and not changed): break
    if R.final == 'first': out, _ = compact(clusters, 'first')
    else: out = list(clusters)
    return out, it
