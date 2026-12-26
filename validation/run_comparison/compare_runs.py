#!/usr/bin/env python3
"""Compare the final results of two `multiomics count` analysis runs.

    compare_runs.py --a ANALYSIS_DIR --b ANALYSIS_DIR --out DIR [--label-a NAME] [--label-b NAME]
                    [--k 20] [--k-wide 50] [--graph-k 15] [--cluster-jaccard 0.8]
                    [--marker-groups COLUMN] [--top-markers 100] [--marker-pool 500]
                    [--top-motifs 20] [--motif-pool 50] [--top-variable-motifs 50] [--top-pairs 100]
                    [--bh-links 0.05] [--bh-effects 0.05] [--bh-association LEVEL]
                    [--detection-floor 10] [--min-group-cells 20] [--threads 4] [--expect-identity]

ANALYSIS_DIR is the `analysis` directory of a run: `run/` (cells, QC, doublets, embeddings,
clusters, peaks, markers, the object), `regulatory/` (motif activity, peak-gene links) and, for
perturbation screens, `association/` and `perturbation/`. The script only reads tables and HDF5
objects; nothing in the inputs is executed and no analysis is rerun.

What it reports, by stage, each measure beside the control or floor it should be read against:

1. run: final cells and doublet calls; cluster agreement (ARI) for every `<modality>_leiden`
   column; the peak set (identical intervals, overlap by at least 1 bp and by at least half,
   base-level Jaccard, the stronger half); results that do not use the peak set (gene activity
   and RNA matrices, RNA variable genes, RNA neighbours, RNA and gene-activity markers) as the
   controls for results that do (peak counts, ATAC neighbours, the joint graph, peak markers).
2. regulatory: motif activity per cell and per fixed cluster labelling, variable motifs, motif
   markers, peak-gene links.
3. association: tested pairs, discoveries and effect agreement for every association table.
4. perturbation: perturbation classes, and the effect tables. Two table formats are read.
   Earlier tables list every feature (Wilcoxon, BH over all features): for small target groups
   many of their discoveries rest on one or two cells, so they are reported as recorded and
   restricted to features detected in at least --detection-floor cells across the two arms
   (detection counted in the object's count matrices), and the restricted rows are the ones to
   read. Current tables list tested features only and carry pct_target, pct_control and
   padj_bonferroni: the rows name the test and rules of each run from the stage's run record,
   say when the two runs differ in them, report calls at BH and at Bonferroni, and keep the
   detection rows (from the table's own columns), which should read zero or near zero.

Cells are compared on the shared final barcodes. Clusters are matched by their cells (Jaccard,
mutual best match, --cluster-jaccard); clusters that cannot be matched are reported, not forced.
A stage, table or modality missing from either run is reported as not present and the script
continues. Intervals are zero-based and half-open. Protein outputs are compared when both runs
have them.

Writes DIR/comparison.json (every number unrounded, the definitions and the options),
DIR/comparison.md (one table) and small per-item TSVs. The output is deterministic. With
--expect-identity (a run compared with itself) every measure must sit at its identity value;
the script exits 1 if one does not. It exits 2 if a measure failed for a reason other than a
missing input.
"""
import argparse
import json
import math
import os
import sys
import traceback
import warnings


def _threads_from_argv(argv, default='4'):
    for i, a in enumerate(argv):
        if a == '--threads' and i + 1 < len(argv):
            return argv[i + 1]
        if a.startswith('--threads='):
            return a.split('=', 1)[1]
    return default


_THREADS = _threads_from_argv(sys.argv)
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_v] = _THREADS if _THREADS.isdigit() else '4'

import h5py  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from scipy.stats import rankdata  # noqa: E402

FORMAT_VERSION = 1
MODALITY_NAMES = {'rna': 'RNA', 'atac': 'ATAC', 'wnn': 'joint (WNN)', 'protein': 'protein',
                  'gene_activity': 'gene activity'}
EMBEDDINGS = (('rna', 'X_pca'), ('atac', 'X_lsi'), ('protein', 'X_pca'))

DEFINITIONS = {
    'shared cells': 'Barcodes in run/tables/cells.tsv of both runs. Every per-cell measure uses these cells only.',
    'doublet calls': 'predicted_doublet in run/tables/cells_doublet_scoring.tsv (the calls made before QC), on the '
                     'barcodes scored in both runs.',
    'ARI': 'Adjusted Rand index of the two labellings on the shared cells.',
    'cluster matching': 'Jaccard index of the cell sets of two clusters on the shared cells. A cluster of A and a '
                        'cluster of B are matched when each is the other\'s best match and the Jaccard index is at '
                        'least --cluster-jaccard. Marker comparisons use matched clusters only; the marker groups '
                        'are the --marker-groups column (default: wnn_leiden, else rna_leiden, atac_leiden, '
                        'protein_leiden).',
    'peak overlap': 'A peak has a counterpart when one peak of the other run overlaps it by at least 1 bp; "by at '
                    'least half" asks for one peak of the other run covering at least 50% of the queried peak. '
                    'Identical interval: the same chromosome, start and end. Each direction has its own denominator.',
    'base-level Jaccard': 'Bases covered by both peak sets divided by bases covered by either.',
    'stronger half': 'The top ceil(N/2) peaks of a run by neglog10_pvalue, ties broken by chromosome name, start '
                     'and end.',
    'peak mapping': 'For correlations over peaks: reciprocal best-overlap pairs (each is the other\'s '
                    'largest-overlap peak). For "found again" shares: any overlap of at least 1 bp.',
    'neighbour overlap': 'Exact Euclidean k nearest neighbours (self excluded) in the stored embedding, computed '
                         'among the shared cells in each run; per cell, neighbours in common divided by k. Chance '
                         'is k/(n-1). "Within the wider window": share of a cell\'s k neighbours in one run that '
                         'are among its --k-wide nearest in the other.',
    'stored-graph overlap': 'The --graph-k (or k) largest-weight neighbours of each cell in the stored connectivity '
                            'graph, restricted to the shared cells, ties by cell order; neighbours in common '
                            'divided by the number kept.',
    'top-N recovery': 'Share of the top N items of one run that are among the top N (or the stated larger pool) '
                      'of the other run. Marker rank is the rank column of the marker table.',
    'motif activity': 'X (z) and layers/deviations of regulatory/motif_scores.h5ad. Per-motif Pearson correlation '
                      'across the shared cells, over the motifs scored in both runs. Variability of a motif: the '
                      'standard deviation of its z across the shared cells.',
    'fixed labelling': 'One labelling (the marker-group clusters of one run, or the perturbation targets) applied '
                       'to the shared cells of both runs; group means of motif z are compared across motifs. No '
                       'cluster matching is involved. Groups with fewer than --min-group-cells cells are left out.',
    'link match': 'Among the links each run returned (status ok): the same gene and a peak overlapping by at least '
                  '1 bp. Ceiling: the link\'s peak has a counterpart. Floor: links on identical intervals.',
    'association discoveries': 'Valid tests with p_adj_bh at or below the level recorded by the stage '
                               '(association_summary.json alpha) or --bh-association, per family (kind). Effect: '
                               'mean_ratio_log2.',
    'perturbation classes': 'mixscape_class.global in perturbation/tables/cells.tsv on the cells present in both '
                            'runs. Perturbed-target cells: cells whose target is not the control label.',
    'perturbation effects': 'Rows of <modality>_perturbation_effects.tsv, in either of two formats. A table with '
                            'pct_target, pct_control and padj_bonferroni lists tested features only; a table '
                            'without them lists every feature. Discovery, or call at BH: padj at or below '
                            '--bh-effects (the stage records adjusted P values and no threshold); call at '
                            'Bonferroni: padj_bonferroni at or below it. Detection of a feature in a comparison: '
                            'the number of cells with a nonzero count among the target cells and the control '
                            'cells of that comparison; from pct_target * n_target and pct_control * n_control '
                            'where the table has them, otherwise from the count layer of the run object, for '
                            'stratum "all" comparisons whose arm sizes equal the table\'s n_target and '
                            'n_control. "With the detection floor": rows whose detection (target plus control) '
                            'is at least --detection-floor in their own run, keeping the recorded adjusted P. '
                            '"Re-adjusted" (every-feature tables only): Benjamini-Hochberg recomputed per '
                            'comparison over those rows; it is not computed for tables that list tested '
                            'features only, whose BH family includes features that are not listed. Test, '
                            'parameter set, rules and BH family of a run: perturbation/run_record.json.',
    'found again': 'A discovery of one run for which the other run has a discovery with the same target (and '
                   'stratum) on the same feature, or for peaks on an overlapping peak.',
}


# ---------------------------------------------------------------- small numerics
class Missing(Exception):
    """A stage, table, column or modality that a measure needs is not present in a run."""


def natural(x):
    x = str(x)
    return (0, int(x), '') if x.lstrip('-').isdigit() else (1, 0, x)


def truthy(series):
    return series.astype(str).str.strip().str.lower().isin(('true', '1')).values


def pearson(a, b):
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if a.size < 3:
        return None
    if np.array_equal(a, b):
        return 1.0 if np.ptp(a) > 0 else None
    a = a - a.mean()
    b = b - b.mean()
    den = math.sqrt(float((a * a).sum()) * float((b * b).sum()))
    return float((a * b).sum() / den) if den > 0 else None


def corr(a, b):
    """Pearson and Spearman correlation over the entries finite in both."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok], b[ok]
    out = {'n': int(ok.sum()), 'pearson': pearson(a, b), 'spearman': None}
    if out['pearson'] is not None:
        out['spearman'] = pearson(rankdata(a), rankdata(b))
    return out


def dist(x):
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return {'n': 0, 'mean': None, 'median': None, 'p10': None, 'p90': None, 'min': None, 'max': None}
    return {'n': int(x.size), 'mean': float(x.mean()), 'median': float(np.median(x)),
            'p10': float(np.quantile(x, 0.1)), 'p90': float(np.quantile(x, 0.9)),
            'min': float(x.min()), 'max': float(x.max())}


def share(num, den):
    return float(num) / float(den) if den else None


def adjusted_rand(a, b):
    ia = pd.factorize(np.asarray(a, dtype=object))[0]
    ib = pd.factorize(np.asarray(b, dtype=object))[0]
    n = len(ia)
    ct = sp.coo_matrix((np.ones(n, dtype=np.int64), (ia, ib))).tocsr()
    ct.sum_duplicates()

    def pairs(v):
        v = np.asarray(v, dtype=np.float64)
        return float((v * (v - 1) / 2).sum())
    both = pairs(ct.data)
    pa = pairs(np.asarray(ct.sum(axis=1)).ravel())
    pb = pairs(np.asarray(ct.sum(axis=0)).ravel())
    total = n * (n - 1) / 2
    expected = pa * pb / total if total else 0.0
    maximum = (pa + pb) / 2
    if maximum == expected:
        return 1.0
    return float((both - expected) / (maximum - expected))


def cohen_kappa(x, y):
    x = np.asarray(x, dtype=object)
    y = np.asarray(y, dtype=object)
    cats = sorted(set(x) | set(y))
    code = {c: i for i, c in enumerate(cats)}
    ix = np.array([code[v] for v in x])
    iy = np.array([code[v] for v in y])
    n = len(ix)
    m = np.zeros((len(cats), len(cats)))
    np.add.at(m, (ix, iy), 1)
    po = np.trace(m) / n
    pe = float((m.sum(1) * m.sum(0)).sum()) / (n * n)
    return 1.0 if pe == 1 else float((po - pe) / (1 - pe))


def benjamini_hochberg(p):
    p = np.asarray(p, dtype=np.float64)
    out = np.full(p.shape, np.nan)
    ok = np.flatnonzero(np.isfinite(p))
    if ok.size:
        o = ok[np.argsort(p[ok], kind='mergesort')]
        adj = p[o] * ok.size / np.arange(1, ok.size + 1)
        out[o] = np.minimum(np.minimum.accumulate(adj[::-1])[::-1], 1.0)
    return out


def column_pearson(a, b, min_n):
    """Per-column Pearson correlation of two dense arrays, over the rows finite in both."""
    ok = np.isfinite(a) & np.isfinite(b)
    n = ok.sum(0).astype(np.float64)
    a = np.where(ok, a, 0.0).astype(np.float64)
    b = np.where(ok, b, 0.0).astype(np.float64)
    with np.errstate(invalid='ignore', divide='ignore'):
        a = np.where(ok, a - a.sum(0) / n, 0.0)
        b = np.where(ok, b - b.sum(0) / n, 0.0)
        r = (a * b).sum(0) / np.sqrt((a * a).sum(0) * (b * b).sum(0))
    r[n < min_n] = np.nan
    return np.clip(r, -1.0, 1.0)


def sparse_column_pearson(a, b):
    a = a.tocsc().astype(np.float64)
    b = b.tocsc().astype(np.float64)
    n = a.shape[0]
    sa = np.asarray(a.sum(0)).ravel()
    sb = np.asarray(b.sum(0)).ravel()
    va = np.asarray(a.multiply(a).sum(0)).ravel() - sa * sa / n
    vb = np.asarray(b.multiply(b).sum(0)).ravel() - sb * sb / n
    cov = np.asarray(a.multiply(b).sum(0)).ravel() - sa * sb / n
    with np.errstate(invalid='ignore', divide='ignore'):
        r = cov / np.sqrt(va * vb)
    r[(va <= 0) | (vb <= 0)] = np.nan
    return np.clip(r, -1.0, 1.0)


# ---------------------------------------------------------------- formatting
def P(x, digits=1):
    return 'n/a' if x is None else '%.*f%%' % (digits, 100 * x)


def F(x, digits=3):
    return 'n/a' if x is None else '%.*f' % (digits, x)


def N(x):
    return 'n/a' if x is None else format(int(x), ',')


# ---------------------------------------------------------------- inputs
def h5_strings(dataset):
    try:
        values = dataset.asstr()[:]
    except TypeError:
        values = dataset[:]
    return np.array([v.decode() if isinstance(v, bytes) else str(v) for v in values], dtype=object)


def h5_sparse(h, path):
    g = h[path]
    if isinstance(g, h5py.Dataset):
        return sp.csr_matrix(g[:])
    enc = g.attrs['encoding-type']
    enc = enc.decode() if isinstance(enc, bytes) else enc
    shape = tuple(int(x) for x in g.attrs['shape'])
    cls = sp.csr_matrix if enc == 'csr_matrix' else sp.csc_matrix
    return cls((g['data'][:], g['indices'][:], g['indptr'][:]), shape=shape).tocsr()


class Run:
    def __init__(self, root, label):
        self.root = root
        self.label = label
        self._h5 = {}

    def find(self, rel):
        p = os.path.join(self.root, rel)
        for q in (p, p + '.gz', p[:-3] if p.endswith('.gz') else None):
            if q and os.path.isfile(q):
                return q
        return None

    def need(self, rel):
        p = self.find(rel)
        if p is None:
            raise Missing('%s is not present in %s' % (rel, self.label))
        return p

    def tsv(self, rel, **kw):
        return pd.read_csv(self.need(rel), sep='\t', **kw)

    def h5(self, rel='run/analysis.h5mu'):
        if rel not in self._h5:
            self._h5[rel] = h5py.File(self.need(rel), 'r')
        return self._h5[rel]

    def h5_need(self, path, rel='run/analysis.h5mu'):
        h = self.h5(rel)
        if path not in h:
            raise Missing('%s:%s is not present in %s' % (rel, path, self.label))
        return h[path]

    def json(self, rel):
        with open(self.need(rel)) as f:
            return json.load(f)

    def close(self):
        for h in self._h5.values():
            h.close()
        self._h5 = {}


# ---------------------------------------------------------------- intervals
class PeakSet:
    """Peaks of one run. Peaks of a run must not overlap one another (they may touch)."""

    def __init__(self, ids, chrom, start, end, score=None):
        self.ids = np.asarray(ids, dtype=object)
        self.chrom = np.asarray(chrom, dtype=object)
        self.s = np.asarray(start, dtype=np.int64)
        self.e = np.asarray(end, dtype=np.int64)
        self.score = None if score is None else np.asarray(score, dtype=np.float64)
        self.n = len(self.ids)
        self.index = {p: i for i, p in enumerate(self.ids)}
        codes, names = pd.factorize(self.chrom, sort=True)
        self.order = np.lexsort((self.e, self.s, codes))
        self.ss = self.s[self.order]
        self.ee = self.e[self.order]
        cc = codes[self.order]
        bounds = np.searchsorted(cc, np.arange(len(names) + 1))
        self.span = {c: (int(bounds[i]), int(bounds[i + 1])) for i, c in enumerate(names)}
        if self.n > 1 and np.any((cc[1:] == cc[:-1]) & (self.ss[1:] < self.ee[:-1])):
            raise ValueError('peaks overlap one another within a run')
        self.cumlen = np.concatenate([[0], np.cumsum(self.ee - self.ss)])
        self.bases = int(self.cumlen[-1])
        self.keys = pd.MultiIndex.from_arrays([self.chrom, self.s, self.e])

    @classmethod
    def from_table(cls, df):
        for c in ('peak', 'chrom', 'chromStart', 'chromEnd'):
            if c not in df.columns:
                raise Missing('column %s is not present in the peak table' % c)
        score = df['neglog10_pvalue'].values if 'neglog10_pvalue' in df.columns else None
        return cls(df['peak'].astype(str).values, df['chrom'].astype(str).values, df['chromStart'].values,
                   df['chromEnd'].values, score)

    def subset(self, mask):
        return PeakSet(self.ids[mask], self.chrom[mask], self.s[mask], self.e[mask],
                       None if self.score is None else self.score[mask])

    def stronger_half(self):
        if self.score is None:
            raise Missing('column neglog10_pvalue is not present in the peak table')
        df = pd.DataFrame({'score': self.score, 'chrom': self.chrom, 's': self.s, 'e': self.e})
        top = df.sort_values(['score', 'chrom', 's', 'e'], ascending=[False, True, True, True],
                             kind='mergesort').index[:math.ceil(self.n / 2)]
        mask = np.zeros(self.n, dtype=bool)
        mask[top] = True
        return mask


class Overlap:
    """Overlaps of every peak of `q` with the peaks of `ref`."""

    def __init__(self, q, ref):
        self.q, self.ref = q, ref
        lo = np.zeros(q.n, dtype=np.int64)
        hi = np.zeros(q.n, dtype=np.int64)
        codes, names = pd.factorize(q.chrom, sort=True)
        for ci, c in enumerate(names):
            if c not in ref.span:
                continue
            a, b = ref.span[c]
            m = np.flatnonzero(codes == ci)
            lo[m] = a + np.searchsorted(ref.ee[a:b], q.s[m], side='right')
            hi[m] = a + np.searchsorted(ref.ss[a:b], q.e[m], side='left')
        hi = np.maximum(hi, lo)
        self.lo, self.hi = lo, hi
        self.count = hi - lo
        has = self.count > 0
        self.any = has
        first = np.where(has, lo, 0)
        last = np.where(has, hi - 1, 0)
        if ref.n:
            ov_first = np.where(has, np.minimum(q.e, ref.ee[first]) - np.maximum(q.s, ref.ss[first]), 0)
            ov_last = np.where(has, np.minimum(q.e, ref.ee[last]) - np.maximum(q.s, ref.ss[last]), 0)
            total = np.where(has, ref.cumlen[hi] - ref.cumlen[lo] - np.maximum(q.s - ref.ss[first], 0)
                             - np.maximum(ref.ee[last] - q.e, 0), 0)
        else:
            ov_first = ov_last = total = np.zeros(q.n, dtype=np.int64)
        self.total_bp = total.astype(np.int64)
        best_pos = np.where(ov_last > ov_first, last, first)
        best_bp = np.maximum(ov_first, ov_last)
        for i in np.flatnonzero(self.count > 2):
            j = np.arange(lo[i], hi[i])
            ov = np.minimum(q.e[i], ref.ee[j]) - np.maximum(q.s[i], ref.ss[j])
            k = int(np.argmax(ov))
            best_pos[i], best_bp[i] = j[k], ov[k]
        self.best_bp = np.where(has, best_bp, 0).astype(np.int64)
        self.best = np.where(has, ref.order[best_pos] if ref.n else -1, -1).astype(np.int64)

    def half(self):
        return 2 * self.best_bp >= (self.q.e - self.q.s)

    def any_in(self, mask):
        """Per peak of q: does it overlap a peak of ref for which mask is True."""
        cs = np.concatenate([[0], np.cumsum(mask[self.ref.order].astype(np.int64))])
        return (cs[self.hi] - cs[self.lo]) > 0

    def candidates(self, i):
        """Indices in ref of the peaks overlapping peak i of q, the largest overlap first."""
        c = [int(x) for x in self.ref.order[self.lo[i]:self.hi[i]]]
        b = int(self.best[i])
        return sorted(c, key=lambda j: j != b)


def interval_jaccards(pa, pb, oab):
    exact = int(pa.keys.isin(pb.keys).sum())
    inter = int(oab.total_bp.sum())
    return {'identical_intervals': exact, 'identical_interval_jaccard': share(exact, pa.n + pb.n - exact),
            'bases': [pa.bases, pb.bases], 'bases_in_both': inter,
            'base_level_jaccard': share(inter, pa.bases + pb.bases - inter)}


# ---------------------------------------------------------------- neighbours and graphs
def knn(E, k, workers):
    E = np.ascontiguousarray(E, dtype=np.float64)
    n = E.shape[0]
    idx = cKDTree(E).query(E, k=k + 1, workers=workers)[1]
    own = idx == np.arange(n)[:, None]
    keep = ~own
    keep[~own.any(axis=1), -1] = False
    return idx[keep].reshape(n, k)


def indicator(idx, n):
    r = np.repeat(np.arange(idx.shape[0]), idx.shape[1])
    return sp.csr_matrix((np.ones(idx.size, dtype=np.int32), (r, idx.ravel())), shape=(idx.shape[0], n))


def graph_topk(G, k):
    """Indicator of the k largest-weight neighbours of each row (diagonal removed, ties by column)."""
    G = G.tocoo()
    m = (G.row != G.col) & (G.data != 0)
    row, col, data = G.row[m].astype(np.int64), G.col[m].astype(np.int64), G.data[m].astype(np.float64)
    n = G.shape[0]
    o = np.lexsort((col, -data, row))
    row, col = row[o], col[o]
    start = np.concatenate([[0], np.cumsum(np.bincount(row, minlength=n))])
    keep = (np.arange(row.size) - start[row]) < k
    A = sp.csr_matrix((np.ones(int(keep.sum()), dtype=np.int32), (row[keep], col[keep])), shape=G.shape)
    return A, np.bincount(row[keep], minlength=n)


def graph_overlap(Ga, Gb, k):
    a, ca = graph_topk(Ga, k)
    b, cb = graph_topk(Gb, k)
    inter = np.asarray(a.multiply(b).sum(axis=1)).ravel()
    return inter / np.maximum(np.minimum(np.maximum(ca, cb), k), 1)


# ---------------------------------------------------------------- report
class Report:
    def __init__(self):
        self.rows = []

    def add(self, stage, key, measure, ab, ba=None, against='', vals=None, expect=None):
        """vals: the numbers that must equal `expect` when a run is compared with itself."""
        self.rows.append({'stage': stage, 'id': key, 'measure': measure, 'a_to_b': ab, 'b_to_a': ba,
                          'read_against': against, 'status': 'measured',
                          'identity_values': None if vals is None else [None if v is None else float(v) for v in vals],
                          'identity_expected': expect})

    def unmeasured(self, stage, key, measure, reason, status='not_measured'):
        self.rows.append({'stage': stage, 'id': key, 'measure': measure, 'a_to_b': reason, 'b_to_a': None,
                          'read_against': '', 'status': status, 'identity_values': None, 'identity_expected': None})


class Context:
    def __init__(self, a, b, opt, out):
        self.A, self.B, self.opt, self.out = a, b, opt, out
        self.rep = Report()
        self.res = {'run': {}, 'regulatory': {}, 'association': {}, 'perturbation': {}}
        self.tsv_files = []
        self._c = {}

    def memo(self, key, fn):
        if key not in self._c:
            try:
                self._c[key] = ('ok', fn())
            except Missing as e:
                self._c[key] = ('missing', e)
        state, value = self._c[key]
        if state == 'missing':
            raise value
        return value

    # --- cells
    def cells(self, run):
        def load():
            t = run.tsv('run/tables/cells.tsv', dtype={'barcode': str})
            if t['barcode'].duplicated().any():
                raise ValueError('duplicated barcodes in run/tables/cells.tsv of ' + run.label)
            return t.set_index('barcode')
        return self.memo(('cells', run.label), load)

    @property
    def shared(self):
        def load():
            s = np.array(sorted(set(self.cells(self.A).index) & set(self.cells(self.B).index)), dtype=object)
            if s.size < 3:
                raise Missing('fewer than 3 final barcodes are shared by the two runs')
            return s
        return self.memo('shared', load)

    def rows(self, run, obs_path, cells=None, rel='run/analysis.h5mu'):
        """Positions of the shared cells (or `cells`) in an obs index of a run's object."""
        ix = pd.Index(h5_strings(run.h5_need(obs_path, rel))).get_indexer(self.shared if cells is None else cells)
        if (ix < 0).any():
            raise ValueError('%s of %s lacks %d of the requested cells' % (obs_path, run.label, int((ix < 0).sum())))
        return ix

    # --- peaks
    def peaks(self, run):
        return self.memo(('peaks', run.label), lambda: PeakSet.from_table(run.tsv('run/tables/peaks.tsv')))

    def overlap(self, q, r):
        return self.memo(('overlap', q.label, r.label), lambda: Overlap(self.peaks(q), self.peaks(r)))

    def identical(self, q, r):
        return self.memo(('identical', q.label, r.label), lambda: self.peaks(q).keys.isin(self.peaks(r).keys))

    def reciprocal(self):
        """Mask over A's peaks: A's best-overlap peak in B has this peak as its best overlap."""
        def load():
            ab, ba = self.overlap(self.A, self.B), self.overlap(self.B, self.A)
            return (ab.best >= 0) & (ba.best[np.maximum(ab.best, 0)] == np.arange(ab.q.n))
        return self.memo('reciprocal', load)

    def peak_index(self, run, features):
        ix = pd.Series(features).map(self.peaks(run).index)
        if ix.isna().any():
            raise ValueError('%d features of a table of %s are not peaks of run/tables/peaks.tsv'
                             % (int(ix.isna().sum()), run.label))
        return ix.astype(np.int64).values

    def counts(self, run, mod):
        def load():
            return h5_sparse(run.h5(), run.h5_need('mod/%s/layers/counts' % mod).name)
        return self.memo(('counts', run.label, mod), load)

    def drop_counts(self):
        for k in [k for k in self._c if isinstance(k, tuple) and k[0] == 'counts']:
            del self._c[k]

    # --- clusters
    def marker_column(self):
        def load():
            ca, cb = self.cells(self.A), self.cells(self.B)
            wanted = [self.opt.marker_groups] if self.opt.marker_groups else \
                ['wnn_leiden', 'rna_leiden', 'atac_leiden', 'protein_leiden']
            for c in wanted:
                if c in ca.columns and c in cb.columns:
                    return c
            raise Missing('no marker-group column (%s) is present in both runs' % ', '.join(wanted))
        return self.memo('marker_column', load)

    def matched(self):
        """Matched clusters of the marker-group column: list of (cluster of A, cluster of B, Jaccard)."""
        def load():
            col = self.marker_column()
            la = self.cells(self.A).loc[self.shared, col].astype(str).values
            lb = self.cells(self.B).loc[self.shared, col].astype(str).values
            return match_clusters(la, lb, self.opt.cluster_jaccard)[1]
        return self.memo('matched', load)

    # --- perturbation
    def pert_params(self, run):
        def load():
            p = {'target_column': 'guide_target', 'control': 'NT'}
            if run.find('perturbation/run_record.json'):
                params = run.json('perturbation/run_record.json').get('params', {})
                p['target_column'] = params.get('target-column', p['target_column'])
                p['control'] = params.get('control', p['control'])
            return p
        return self.memo(('pert_params', run.label), load)

    def pert_cells(self, run):
        def load():
            t = run.tsv('perturbation/tables/cells.tsv', dtype={'barcode': str}).set_index('barcode')
            col = self.pert_params(run)['target_column']
            if col not in t.columns:
                raise Missing('column %s is not present in perturbation/tables/cells.tsv of %s' % (col, run.label))
            return t
        return self.memo(('pert_cells', run.label), load)

    def write_tsv(self, name, frame):
        frame.to_csv(os.path.join(self.out, name), sep='\t', index=False, float_format='%.10g', na_rep='NA')
        self.tsv_files.append(name)


def match_clusters(la, lb, threshold):
    ct = pd.crosstab(pd.Series(la, name='a'), pd.Series(lb, name='b'))
    v = ct.values.astype(np.float64)
    na, nb = v.sum(1), v.sum(0)
    J = v / (na[:, None] + nb[None, :] - v)
    best_b, best_a = J.argmax(1), J.argmax(0)
    rows, pairs = [], []
    for i in sorted(range(len(ct.index)), key=lambda i: natural(ct.index[i])):
        j = int(best_b[i])
        mutual = int(best_a[j]) == i
        ok = bool(mutual and J[i, j] >= threshold)
        rows.append({'direction': 'a_to_b', 'cluster': str(ct.index[i]), 'cells': int(na[i]),
                     'best_match': str(ct.columns[j]), 'cells_best_match': int(nb[j]), 'cells_common': int(v[i, j]),
                     'jaccard': float(J[i, j]), 'mutual_best': bool(mutual), 'matched': ok})
        if ok:
            pairs.append((str(ct.index[i]), str(ct.columns[j]), float(J[i, j])))
    for j in sorted(range(len(ct.columns)), key=lambda j: natural(ct.columns[j])):
        i = int(best_a[j])
        mutual = int(best_b[i]) == j
        rows.append({'direction': 'b_to_a', 'cluster': str(ct.columns[j]), 'cells': int(nb[j]),
                     'best_match': str(ct.index[i]), 'cells_best_match': int(na[i]), 'cells_common': int(v[i, j]),
                     'jaccard': float(J[i, j]), 'mutual_best': bool(mutual),
                     'matched': bool(mutual and J[i, j] >= threshold)})
    return rows, pairs


# ---------------------------------------------------------------- stage: run
def block_cells(C):
    ca, cb = C.cells(C.A), C.cells(C.B)
    n = len(C.shared)
    only = [len(ca) - n, len(cb) - n]
    C.res['run']['cells'] = {'final_cells': [len(ca), len(cb)], 'shared': n, 'in_one_run_only': only}
    C.rep.add('run', 'cells', 'Final cells; shared; in one run only',
              '%s / %s; %s shared; %s / %s in one run only' % (N(len(ca)), N(len(cb)), N(n), N(only[0]), N(only[1])),
              against='identity: no cell in one run only', vals=only, expect=0)


def block_doublets(C):
    t = [r.tsv('run/tables/cells_doublet_scoring.tsv', dtype={'barcode': str}).set_index('barcode')
         for r in (C.A, C.B)]
    for x, r in zip(t, (C.A, C.B)):
        if 'predicted_doublet' not in x.columns:
            raise Missing('column predicted_doublet is not present in cells_doublet_scoring.tsv of ' + r.label)
    sh = np.array(sorted(set(t[0].index) & set(t[1].index)), dtype=object)
    a, b = truthy(t[0].loc[sh, 'predicted_doublet']), truthy(t[1].loc[sh, 'predicted_doublet'])
    changed = int((a != b).sum())
    o = {'scored_cells': [len(t[0]), len(t[1])], 'scored_in_both': int(len(sh)), 'calls_that_differ': changed,
         'doublets': [int(a.sum()), int(b.sum())], 'doublets_in_both': int((a & b).sum()),
         'share_of_calls_that_differ': share(changed, len(sh))}
    if 'doublet_score' in t[0].columns and 'doublet_score' in t[1].columns:
        o['score'] = corr(t[0].loc[sh, 'doublet_score'], t[1].loc[sh, 'doublet_score'])
    C.res['run']['doublets'] = o
    C.rep.add('run', 'doublets', 'Doublet calls before QC that differ, cells scored in both runs',
              '%s of %s; doublets %s / %s, %s in both' % (N(changed), N(len(sh)), N(a.sum()), N(b.sum()),
                                                         N((a & b).sum())),
              against='identity: none differ', vals=[changed], expect=0)


def block_clusters(C):
    ca, cb = C.cells(C.A), C.cells(C.B)
    cols = [c for c in ca.columns if c.endswith('_leiden') and c in cb.columns]
    cols.sort(key=lambda c: (['rna_leiden', 'atac_leiden', 'protein_leiden', 'wnn_leiden'] + [c]).index(c))
    if not cols:
        raise Missing('no <modality>_leiden column is present in run/tables/cells.tsv of both runs')
    out, table = {}, []
    marker_col = C.marker_column()
    for col in cols:
        la = ca.loc[C.shared, col].astype(str).values
        lb = cb.loc[C.shared, col].astype(str).values
        rows, pairs = match_clusters(la, lb, C.opt.cluster_jaccard)
        na, nb = int(ca[col].nunique()), int(cb[col].nunique())
        in_matched = sum(r['cells'] for r in rows if r['direction'] == 'a_to_b' and r['matched'])
        o = {'ari': adjusted_rand(la, lb), 'clusters': [na, nb], 'matched': len(pairs),
             'matched_pairs': [{'a': a, 'b': b, 'jaccard': j} for a, b, j in pairs],
             'share_of_shared_cells_in_matched_clusters_of_a': share(in_matched, len(C.shared)),
             'best_jaccard_per_cluster_of_a': [r['jaccard'] for r in rows if r['direction'] == 'a_to_b'],
             'unmatched_clusters': {d[0]: [r['cluster'] for r in rows if r['direction'] == d and not r['matched']] for d in ('a_to_b', 'b_to_a')}}
        out[col] = o
        for r in rows:
            table.append(dict({'labelling': col}, **r))
        name = MODALITY_NAMES.get(col[:-7], col[:-7])
        C.rep.add('run', 'ari_' + col[:-7], 'Cluster ARI, %s (clusters A / B)' % name,
                  '%s (%d / %d)' % (F(o['ari'], 4), na, nb), against='identity 1', vals=[o['ari']], expect=1)
    C.res['run']['clusters'] = out
    C.res['run']['marker_groups'] = marker_col
    C.write_tsv('clusters.tsv', pd.DataFrame(table))
    o = out[marker_col]
    js = [p['jaccard'] for p in o['matched_pairs']]
    un = o['unmatched_clusters']
    best = o['best_jaccard_per_cluster_of_a']
    C.rep.add('run', 'clusters_matched',
              'Clusters matched by their cells (%s, Jaccard >= %g): matched of A / of B'
              % (marker_col, C.opt.cluster_jaccard),
              '%d of %d / %d%s; %s of shared cells in matched clusters; not matched: A %s, B %s; best Jaccard per cluster of A %s-%s'
              % (o['matched'], o['clusters'][0], o['clusters'][1], ' (Jaccard %s-%s)' % (F(min(js), 2), F(max(js), 2)) if js else '',
                 P(o['share_of_shared_cells_in_matched_clusters_of_a']), ', '.join(un['a']) or 'none', ', '.join(un['b']) or 'none',
                 F(min(best), 2), F(max(best), 2)),
              against='marker rows below use matched clusters only',
              vals=[0.0 if un['a'] else 1.0, 0.0 if un['b'] else 1.0], expect=1)


def block_peaks(C):
    pa, pb = C.peaks(C.A), C.peaks(C.B)
    ab, ba = C.overlap(C.A, C.B), C.overlap(C.B, C.A)
    ia, ib = C.identical(C.A, C.B), C.identical(C.B, C.A)
    o = {'peaks': [pa.n, pb.n]}
    o.update(interval_jaccards(pa, pb, ab))

    def direction(ov, ident):
        n = ov.q.n
        return {'query_peaks': n, 'identical': int(ident.sum()), 'identical_share': share(ident.sum(), n),
                'overlap_1bp': int(ov.any.sum()), 'overlap_1bp_share': share(ov.any.sum(), n),
                'overlap_half': int(ov.half().sum()), 'overlap_half_share': share(ov.half().sum(), n),
                'shifted_share': share((ov.any & ~ident).sum(), n), 'absent_share': share((~ov.any).sum(), n)}
    o['a_to_b'], o['b_to_a'] = direction(ab, ia), direction(ba, ib)
    C.rep.add('run', 'peaks_identical', 'Peaks (A %s, B %s) with the identical interval in the other run'
              % (N(pa.n), N(pb.n)),
              '%s (%s)' % (N(ia.sum()), P(o['a_to_b']['identical_share'])),
              '%s (%s)' % (N(ib.sum()), P(o['b_to_a']['identical_share'])), against='identity 100%',
              vals=[o['a_to_b']['identical_share'], o['b_to_a']['identical_share']], expect=1)
    C.rep.add('run', 'peaks_overlap_1bp', 'Peaks overlapping a peak of the other run by at least 1 bp',
              P(o['a_to_b']['overlap_1bp_share'], 2), P(o['b_to_a']['overlap_1bp_share'], 2), against='identity 100%',
              vals=[o['a_to_b']['overlap_1bp_share'], o['b_to_a']['overlap_1bp_share']], expect=1)
    C.rep.add('run', 'peaks_overlap_half', 'Peaks overlapping a peak of the other run by at least half their length',
              P(o['a_to_b']['overlap_half_share'], 2), P(o['b_to_a']['overlap_half_share'], 2),
              against='identity 100%',
              vals=[o['a_to_b']['overlap_half_share'], o['b_to_a']['overlap_half_share']], expect=1)
    C.rep.add('run', 'peaks_jaccard', 'Jaccard of the two peak sets: bases / identical intervals',
              '%s / %s' % (F(o['base_level_jaccard'], 4), F(o['identical_interval_jaccard'], 4)), against='identity 1',
              vals=[o['base_level_jaccard'], o['identical_interval_jaccard']], expect=1)
    if pa.score is not None and pb.score is not None:
        ma, mb = pa.stronger_half(), pb.stronger_half()
        sa, sb = pa.subset(ma), pb.subset(mb)
        o['stronger_half'] = {'peaks': [sa.n, sb.n], 'minimum_included_score': [float(sa.score.min()), float(sb.score.min())]}
        full = {'a_to_b': {'overlap_1bp_share': share(ab.any[ma].sum(), sa.n), 'overlap_half_share': share(ab.half()[ma].sum(), sa.n)},
                'b_to_a': {'overlap_1bp_share': share(ba.any[mb].sum(), sb.n), 'overlap_half_share': share(ba.half()[mb].sum(), sb.n)}}
        sab, sba = Overlap(sa, sb), Overlap(sb, sa)
        strong = {'a_to_b': {'overlap_1bp_share': share(sab.any.sum(), sa.n), 'overlap_half_share': share(sab.half().sum(), sa.n)},
                  'b_to_a': {'overlap_1bp_share': share(sba.any.sum(), sb.n), 'overlap_half_share': share(sba.half().sum(), sb.n)}}
        strong.update(interval_jaccards(sa, sb, sab))
        o['stronger_half']['to_other_full_set'] = full
        o['stronger_half']['to_other_stronger_half'] = strong
        C.rep.add('run', 'peaks_strong_full', 'Stronger half of the peaks overlapping any peak of the other run: >= 1 bp / >= half',
                  '%s / %s' % (P(full['a_to_b']['overlap_1bp_share'], 2), P(full['a_to_b']['overlap_half_share'], 2)),
                  '%s / %s' % (P(full['b_to_a']['overlap_1bp_share'], 2), P(full['b_to_a']['overlap_half_share'], 2)),
                  against='all peaks: the two rows above',
                  vals=[full[d][k] for d in ('a_to_b', 'b_to_a') for k in ('overlap_1bp_share', 'overlap_half_share')], expect=1)
        C.rep.add('run', 'peaks_strong_strong', 'Stronger half overlapping the stronger half of the other run: >= 1 bp / >= half',
                  '%s / %s' % (P(strong['a_to_b']['overlap_1bp_share'], 2), P(strong['a_to_b']['overlap_half_share'], 2)),
                  '%s / %s' % (P(strong['b_to_a']['overlap_1bp_share'], 2), P(strong['b_to_a']['overlap_half_share'], 2)),
                  against='Jaccard of the stronger halves: bases %s, identical intervals %s'
                  % (F(strong['base_level_jaccard'], 4), F(strong['identical_interval_jaccard'], 4)),
                  vals=[strong[d][k] for d in ('a_to_b', 'b_to_a') for k in ('overlap_1bp_share', 'overlap_half_share')], expect=1)
        cat = np.where(ia, 'identical', np.where(ab.any, 'shifted', 'absent'))
        o['median_score_by_kind_of_a'] = {k: (float(np.median(pa.score[cat == k])) if (cat == k).any() else None)
                                         for k in ('identical', 'shifted', 'absent')}
    C.res['run']['peaks'] = o


def matrix_difference(C, mod, path):
    obs = 'mod/%s/obs/_index' % mod
    M, var = [], []
    for r in (C.A, C.B):
        r.h5_need('mod/%s/%s' % (mod, path))
        m = h5_sparse(r.h5(), 'mod/%s/%s' % (mod, path))[C.rows(r, obs)]
        M.append(m)
        var.append(pd.Index(h5_strings(r.h5_need('mod/%s/var/_index' % mod))))
    same = var[0].equals(var[1])
    if not same:
        common = var[0].intersection(var[1])
        M = [M[i][:, var[i].get_indexer(common)] for i in (0, 1)]
    d = (M[0] - M[1]).tocsr()
    bad = int(np.count_nonzero(d.data))
    return {'features': [len(var[0]), len(var[1])], 'same_features': bool(same), 'features_compared': int(M[0].shape[1]),
            'stored_values': [int(M[0].nnz), int(M[1].nnz)], 'values_that_differ': bad,
            'max_abs_difference': float(np.abs(d.data).max()) if d.nnz else 0.0}


def block_matrices(C):
    out = C.res['run'].setdefault('matrices', {})
    for mod, layers, why in (('gene_activity', (('counts', 'layers/counts'), ('normalised', 'X')), 'gene activity does not use the peak set'),
                             ('rna', (('normalised', 'X'),), 'same counts, same normalisation'),
                             ('protein', (('normalised', 'X'),), 'same counts, same normalisation')):
        name = MODALITY_NAMES[mod][0].upper() + MODALITY_NAMES[mod][1:]
        try:
            res = {lab: matrix_difference(C, mod, path) for lab, path in layers}
        except Missing as e:
            if mod != 'protein':
                C.rep.unmeasured('run', 'matrix_' + mod, '%s matrix on the shared cells' % name, 'not present: %s' % e)
            continue
        out[mod] = res
        C.rep.add('run', 'matrix_' + mod,
                  '%s matrix (%s) on the shared cells: stored values that differ' % (name, ', '.join(res)),
                  '; '.join('%s of %s' % (N(v['values_that_differ']), N(v['stored_values'][0])) for v in res.values()),
                  against='identity expected: ' + why, vals=[v['values_that_differ'] for v in res.values()], expect=0)


def block_variable_genes(C):
    g = [r.tsv('run/tables/rna_genes.tsv') for r in (C.A, C.B)]
    hv = [set(x.loc[truthy(x['highly_variable']), 'gene']) for x in g]
    common = len(hv[0] & hv[1])
    C.res['run']['rna_variable_genes'] = {'genes': [len(hv[0]), len(hv[1])], 'common': common}
    C.rep.add('run', 'rna_variable_genes', 'RNA variable genes in common',
              '%s of %s (%s)' % (N(common), N(len(hv[0])), P(share(common, len(hv[0])))),
              '%s of %s (%s)' % (N(common), N(len(hv[1])), P(share(common, len(hv[1])))),
              against='peak-independent; moves only with the cell set',
              vals=[share(common, len(hv[0])), share(common, len(hv[1]))], expect=1)


def block_neighbours(C):
    k, kw, n = C.opt.k, C.opt.k_wide, len(C.shared)
    if n <= kw + 1:
        raise Missing('too few shared cells for the neighbour windows')
    out = C.res['run'].setdefault('embedding_neighbours', {})
    rna_text = None
    for mod, key in EMBEDDINGS:
        name = MODALITY_NAMES[mod]
        path = 'mod/%s/obsm/%s' % (mod, key)
        try:
            E = [r.h5_need(path)[:][C.rows(r, 'mod/%s/obs/_index' % mod)] for r in (C.A, C.B)]
        except Missing as e:
            if mod != 'protein':
                C.rep.unmeasured('run', 'knn_' + mod, '%s embedding: overlap of the %d nearest neighbours' % (name, k), 'not present: %s' % e)
            continue
        nearest = [knn(e, kw, C.opt.threads) for e in E]  # sorted by distance: the first k are the k nearest
        near = [indicator(x[:, :k], n) for x in nearest]
        wide = [indicator(x, n) for x in nearest]
        ov = np.asarray(near[0].multiply(near[1]).sum(axis=1)).ravel() / k
        wab = np.asarray(near[0].multiply(wide[1]).sum(axis=1)).ravel() / k
        wba = np.asarray(near[1].multiply(wide[0]).sum(axis=1)).ravel() / k
        o = dict(dist(ov), k=k, dimensions=[int(E[0].shape[1]), int(E[1].shape[1])], chance=k / (n - 1),
                 within_wider_window={'k_wide': kw, 'a_to_b': dist(wab), 'b_to_a': dist(wba)})
        out[mod] = o
        text = '%s / %s / %s' % (F(o['mean']), F(o['median']), F(o['p10']))
        if mod == 'rna':
            rna_text = text
            against = 'chance %s; this row is the control for the ATAC and joint-graph rows' % F(o['chance'], 4)
        else:
            against = 'RNA row: %s' % rna_text if rna_text else 'chance %s' % F(o['chance'], 4)
        against += '; within the %d nearest of the other run: %s / %s' % (kw, P(o['within_wider_window']['a_to_b']['mean']),
                                                                      P(o['within_wider_window']['b_to_a']['mean']))
        C.rep.add('run', 'knn_' + mod, '%s embedding (%s): overlap of the %d nearest neighbours, mean / median / 10th pct'
                  % (name, key, k), text, against=against, vals=[o['mean'], o['median'], o['p10']], expect=1)


def block_graphs(C):
    out = C.res['run'].setdefault('stored_graphs', {})
    gk, k = C.opt.graph_k, C.opt.k
    texts = {}
    for mod in ('rna', 'atac', 'protein'):
        path = 'mod/%s/obsp/connectivities' % mod
        try:
            G = []
            for r in (C.A, C.B):
                r.h5_need(path)
                ix = C.rows(r, 'mod/%s/obs/_index' % mod)
                G.append(h5_sparse(r.h5(), path)[ix][:, ix])
        except Missing:
            continue
        o = dict(dist(graph_overlap(G[0], G[1], gk)), k=gk)
        out[mod] = o
        texts[mod] = '%s / %s' % (F(o['mean']), F(o['median']))
        C.rep.add('run', 'graph_' + mod, 'Stored %s graph: overlap of the %d strongest neighbours, mean / median'
                  % (MODALITY_NAMES[mod], gk), texts[mod],
                  against='control for the joint graph' if mod == 'rna' else 'RNA graph: %s' % texts.get('rna', 'n/a'),
                  vals=[o['mean'], o['median']], expect=1)
    path = 'obsp/wnn_connectivities'
    try:
        G = []
        for r in (C.A, C.B):
            r.h5_need(path)
            ix = C.rows(r, 'obs/_index')
            G.append(h5_sparse(r.h5(), path)[ix][:, ix])
    except Missing as e:
        C.rep.unmeasured('run', 'graph_joint', 'Joint (WNN) graph: overlap of the strongest neighbours', 'not present: %s' % e)
        return
    o = dict(dist(graph_overlap(G[0], G[1], k)), k=k)
    out['joint'] = o
    out['joint_graph_k'] = dict(dist(graph_overlap(G[0], G[1], gk)), k=gk)
    ca, cb = C.cells(C.A), C.cells(C.B)
    weights = {}
    for col in ('rna_weight', 'atac_weight', 'protein_weight'):
        if col in ca.columns and col in cb.columns:
            weights[col] = corr(ca.loc[C.shared, col], cb.loc[C.shared, col])
    out['modality_weights'] = weights
    w = weights.get('rna_weight', {}).get('pearson')
    C.rep.add('run', 'graph_joint', 'Joint (WNN) graph: overlap of the %d strongest neighbours, mean / median' % k,
              '%s / %s' % (F(o['mean']), F(o['median'])),
              against='stored graphs, %d strongest: %s; per-cell RNA weight r %s'
              % (gk, ', '.join('%s %s' % (MODALITY_NAMES[m], t) for m, t in texts.items()) or 'n/a', F(w)),
              vals=[o['mean'], o['median']], expect=1)


def block_peak_counts(C):
    pa, pb = C.peaks(C.A), C.peaks(C.B)
    ab = C.overlap(C.A, C.B)
    ia = C.identical(C.A, C.B)
    M, var = [], []
    for r in (C.A, C.B):
        m = C.counts(r, 'atac')
        v = pd.Index(h5_strings(r.h5_need('mod/atac/var/_index')))
        cols = v.get_indexer(C.peaks(r).ids)
        if (cols < 0).any():
            raise ValueError('peaks of run/tables/peaks.tsv are missing from the ATAC features of ' + r.label)
        M.append(m[C.rows(r, 'mod/atac/obs/_index')])
        var.append(cols)
    ja = np.flatnonzero(ia)
    jb = pd.Series(np.arange(pb.n), index=pb.keys).reindex(pa.keys[ja]).values.astype(np.int64)
    d = (M[0][:, var[0][ja]] - M[1][:, var[1][jb]]).tocsr()
    bad = int(np.count_nonzero(d.data))
    o = {'identical_intervals': int(ja.size), 'values_that_differ': bad,
         'stored_values': [int(M[0][:, var[0][ja]].nnz), int(M[1][:, var[1][jb]].nnz)]}
    C.rep.add('run', 'peak_counts_identical', 'Peak counts on identical intervals, shared cells: stored values that differ',
              '%s of %s (%s peaks)' % (N(bad), N(o['stored_values'][0]), N(ja.size)),
              against='identity expected: same fragments, same interval', vals=[bad], expect=0)
    shifted = np.flatnonzero(C.reciprocal() & ~ia)
    if shifted.size:
        r = sparse_column_pearson(M[0][:, var[0][shifted]], M[1][:, var[1][ab.best[shifted]]])
        o['shifted_reciprocal_peaks'] = dict(dist(r), peaks=int(shifted.size))
        C.rep.add('run', 'peak_counts_shifted', 'Peak counts on shifted counterparts (reciprocal best overlap): per-peak correlation across cells, median / 10th pct',
                  '%s / %s (%s peaks)' % (F(o['shifted_reciprocal_peaks']['median']), F(o['shifted_reciprocal_peaks']['p10']), N(shifted.size)),
                  against='identical intervals: the row above')
    C.res['run']['peak_counts'] = o
    ca, cb = C.cells(C.A), C.cells(C.B)
    if 'atac_frip' in ca.columns and 'atac_frip' in cb.columns:
        x, y = ca.loc[C.shared, 'atac_frip'].astype(float).values, cb.loc[C.shared, 'atac_frip'].astype(float).values
        f = dict(corr(x, y), mean=[float(np.nanmean(x)), float(np.nanmean(y))], mean_abs_difference=float(np.nanmean(np.abs(x - y))))
        C.res['run']['fraction_in_peaks'] = f
        C.rep.add('run', 'frip', 'Fraction of fragments in peaks, per cell: r; mean A vs B',
                  '%s; %s vs %s' % (F(f['pearson'], 4), F(f['mean'][0], 4), F(f['mean'][1], 4)), against='identity r 1',
                  vals=[f['pearson']], expect=1)


def marker_tables(run):
    d = os.path.join(run.root, 'run', 'tables')
    names = set()
    if os.path.isdir(d):
        for f in os.listdir(d):
            for ext in ('.tsv', '.tsv.gz'):
                if f.startswith('markers_') and f.endswith(ext) and not f.startswith('markers_atac'):
                    names.add(f[len('markers_'):-len(ext)])
    return names


def block_feature_markers(C):
    pairs = C.matched()
    top = C.opt.top_markers
    out = C.res['run'].setdefault('markers', {})
    names = sorted(marker_tables(C.A) | marker_tables(C.B) | {'rna', 'gene_activity'},
                   key=lambda m: (['rna', 'gene_activity', 'protein'] + [m]).index(m))
    table = []
    for mod in names:
        name = MODALITY_NAMES.get(mod, mod)
        title = '%s markers of matched clusters: top %d of one run in the top %d of the other' % (name[0].upper() + name[1:], top, top)
        try:
            t = [r.tsv('run/tables/markers_%s.tsv' % mod, dtype={'group': str}) for r in (C.A, C.B)]
        except Missing as e:
            if mod in ('rna', 'gene_activity'):
                C.rep.unmeasured('run', 'markers_' + mod, title, 'not present: %s' % e)
            continue
        if not pairs:
            C.rep.unmeasured('run', 'markers_' + mod, title, 'not measurable: no cluster is matched at Jaccard >= %g' % C.opt.cluster_jaccard)
            continue
        stored = min(int(x['rank'].max()) for x in t)
        per = []
        for a, b, j in pairs:
            x = set(t[0].loc[(t[0].group == a) & (t[0]['rank'] <= top), 'feature'])
            y = set(t[1].loc[(t[1].group == b) & (t[1]['rank'] <= top), 'feature'])
            per.append({'a': a, 'b': b, 'jaccard': j, 'top_a': len(x), 'top_b': len(y), 'common': len(x & y),
                        'a_to_b': share(len(x & y), len(x)), 'b_to_a': share(len(x & y), len(y))})
            table.append({'table': 'markers_' + mod, 'cluster_a': a, 'cluster_b': b, 'jaccard': j,
                          'measure': 'top %d in top %d' % (top, top), 'a_to_b': per[-1]['a_to_b'], 'b_to_a': per[-1]['b_to_a']})
        sab = [p['a_to_b'] for p in per if p['a_to_b'] is not None]
        sba = [p['b_to_a'] for p in per if p['b_to_a'] is not None]
        o = {'top': top, 'ranks_stored': stored, 'per_cluster': per,
             'a_to_b': {'mean': float(np.mean(sab)), 'min': float(np.min(sab))},
             'b_to_a': {'mean': float(np.mean(sba)), 'min': float(np.min(sba))}}
        out[mod] = o
        C.rep.add('run', 'markers_' + mod, title,
                  '%s (lowest cluster %s)' % (P(o['a_to_b']['mean']), P(o['a_to_b']['min'])),
                  '%s (lowest cluster %s)' % (P(o['b_to_a']['mean']), P(o['b_to_a']['min'])),
                  against=('peak-independent; control for the peak-marker rows' if mod == 'rna' else 'RNA markers: the row above')
                  + ('' if stored >= top else '; the table stores %d ranks only' % stored),
                  vals=[o['a_to_b']['mean'], o['b_to_a']['mean']], expect=1)
    C._c['marker_table_rows'] = ('ok', table)


def block_peak_markers(C):
    pairs = C.matched()
    top, pool = C.opt.top_markers, C.opt.marker_pool
    titles = {'tested': 'Peak markers of matched clusters: top %d overlapping a tested peak of the other run' % top,
              'pool': 'Peak markers of matched clusters: top %d overlapping a top-%d marker of the other run' % (top, pool),
              'top': 'Peak markers of matched clusters: top %d overlapping a top-%d marker of the other run' % (top, top)}
    full = C.A.find('run/tables/markers_atac_full.tsv.gz') and C.B.find('run/tables/markers_atac_full.tsv.gz')
    rel = 'run/tables/markers_atac_full.tsv.gz' if full else 'run/tables/markers_atac.tsv'
    try:
        t = [r.tsv(rel, dtype={'group': str}, usecols=lambda c: c in ('group', 'feature', 'rank', 'z', 'logfc', 'padj'))
             for r in (C.A, C.B)]
        ab, ba = C.overlap(C.A, C.B), C.overlap(C.B, C.A)
    except Missing as e:
        for k, title in titles.items():
            C.rep.unmeasured('run', 'peak_markers_' + k, title, 'not present: %s' % e)
        return
    if not pairs:
        for k, title in titles.items():
            C.rep.unmeasured('run', 'peak_markers_' + k, title, 'not measurable: no cluster is matched at Jaccard >= %g' % C.opt.cluster_jaccard)
        return
    for x, r in zip(t, (C.A, C.B)):
        x['pidx'] = C.peak_index(r, x['feature'])
    recip = C.reciprocal()
    n = [C.peaks(C.A).n, C.peaks(C.B).n]
    per, table = [], C.memo('marker_table_rows', list)
    for a, b, j in pairs:
        fa, fb = t[0][t[0].group == a], t[1][t[1].group == b]
        row = {'a': a, 'b': b, 'jaccard': j, 'rows': [int(len(fa)), int(len(fb))]}
        for qa, qb, ov, nb, tag in ((fa, fb, ab, n[1], 'a_to_b'), (fb, fa, ba, n[0], 'b_to_a')):
            qi = qa.loc[qa['rank'] <= top, 'pidx'].values
            masks = {'tested': qb.pidx.values, 'pool': qb.loc[qb['rank'] <= pool, 'pidx'].values,
                     'top': qb.loc[qb['rank'] <= top, 'pidx'].values}
            row[tag] = {'top': int(qi.size), 'any_peak': share(ov.any[qi].sum(), qi.size)}
            for k, idx in masks.items():
                m = np.zeros(nb, dtype=bool)
                m[idx] = True
                row[tag][k] = share(ov.any_in(m)[qi].sum(), qi.size)
        zb = pd.Series(fb.z.values, index=fb.pidx.values)
        zb = zb[~zb.index.duplicated()]
        other = ab.best[fa.pidx.values]
        both = recip[fa.pidx.values] & np.isin(other, zb.index.values)
        row['z_over_reciprocal_peaks_in_both'] = corr(fa.z.values[both], zb.reindex(other[both]).values)
        per.append(row)
        for k in ('tested', 'pool', 'top'):
            table.append({'table': 'markers_atac', 'cluster_a': a, 'cluster_b': b, 'jaccard': j,
                          'measure': 'top %d overlapping %s' % (top, {'tested': 'a tested peak', 'pool': 'a top-%d marker' % pool, 'top': 'a top-%d marker' % top}[k]),
                          'a_to_b': row['a_to_b'][k], 'b_to_a': row['b_to_a'][k]})
    o = {'table': rel, 'top': top, 'pool': pool, 'per_cluster': per}
    rna = C.res['run'].get('markers', {}).get('rna')
    rna_text = 'RNA markers, top %d in top %d: %s / %s' % (top, top, P(rna['a_to_b']['mean']), P(rna['b_to_a']['mean'])) if rna else 'RNA markers: not measured'
    stored = min(int(x['rank'].max()) for x in t)
    o['ranks_stored'] = stored
    for k in ('tested', 'pool', 'top'):
        if not full and (k == 'tested' or (k == 'pool' and stored < pool)):
            C.rep.unmeasured('run', 'peak_markers_' + k, titles[k],
                             'not present: run/tables/markers_atac_full.tsv.gz (the displayed table stores %d ranks per cluster)' % stored)
            continue
        va = [p['a_to_b'][k] for p in per]
        vb = [p['b_to_a'][k] for p in per]
        o[k] = {'a_to_b': {'mean': float(np.mean(va)), 'min': float(np.min(va))}, 'b_to_a': {'mean': float(np.mean(vb)), 'min': float(np.min(vb))}}
        C.rep.add('run', 'peak_markers_' + k, titles[k],
                  '%s (lowest cluster %s)' % (P(o[k]['a_to_b']['mean']), P(o[k]['a_to_b']['min'])),
                  '%s (lowest cluster %s)' % (P(o[k]['b_to_a']['mean']), P(o[k]['b_to_a']['min'])),
                  against={'tested': 'ceiling for the next two rows', 'pool': rna_text, 'top': rna_text + ' (the like-for-like row)'}[k],
                  vals=[o[k]['a_to_b']['mean'], o[k]['b_to_a']['mean']], expect=1)
    zs = [p['z_over_reciprocal_peaks_in_both']['pearson'] for p in per if p['z_over_reciprocal_peaks_in_both']['pearson'] is not None]
    if zs:
        o['z_pearson'] = {'mean': float(np.mean(zs)), 'min': float(np.min(zs))}
        C.rep.add('run', 'peak_markers_z', 'Peak markers of matched clusters: correlation of z over peaks in both tables (reciprocal best overlap), mean (lowest cluster)',
                  '%s (%s)' % (F(o['z_pearson']['mean']), F(o['z_pearson']['min'])),
                  against='identity 1' + ('' if full else '; over the displayed markers only (%d ranks per cluster)' % stored),
                  vals=[o['z_pearson']['mean']], expect=1)
    C.res['run'].setdefault('markers', {})['atac'] = o


# ---------------------------------------------------------------- stage: regulatory
def read_motifs(C, run):
    rel = 'regulatory/motif_scores.h5ad'
    run.need(rel)
    h = run.h5(rel)
    rows = C.rows(run, 'obs/_index', rel=rel)
    out = {'ids': h5_strings(run.h5_need('var/_index', rel))}
    out['names'] = h5_strings(h['var/motif_name']) if 'var/motif_name' in h else out['ids']
    for key, path in (('z', 'X'), ('deviation', 'layers/deviations')):
        if path not in h:
            out[key] = None
            continue
        m = h5_sparse(h, path).tocoo()
        d = np.full(m.shape, np.nan, dtype=np.float32)
        d[m.row, m.col] = m.data
        out[key] = d[rows]
    return out


def group_comparison(Za, Zb, labels, groups, top, pool):
    """Group means of motif z under one labelling applied to both runs, compared across motifs."""
    Ga = np.vstack([np.nanmean(Za[labels == g], axis=0) for g in groups])
    Gb = np.vstack([np.nanmean(Zb[labels == g], axis=0) for g in groups])
    return compare_group_means(Ga, Gb, groups, [int((labels == g).sum()) for g in groups], top, pool)


def compare_group_means(Ga, Gb, groups, sizes, top, pool):
    ok = np.isfinite(Ga).all(0) & np.isfinite(Gb).all(0)
    Ga, Gb = Ga[:, ok], Gb[:, ok]
    per = []
    for i, g in enumerate(groups):
        ta = np.argsort(-Ga[i], kind='mergesort')
        tb = np.argsort(-Gb[i], kind='mergesort')
        per.append({'group': str(g), 'cells': sizes[i], 'r_across_motifs': pearson(Ga[i], Gb[i]),
                    'top_in_top': len(set(ta[:top]) & set(tb[:top])) / top,
                    'top_in_pool': (len(set(ta[:top]) & set(tb[:pool])) + len(set(tb[:top]) & set(ta[:pool]))) / (2 * top),
                    'sd_of_group_mean': float(np.std(Ga[i]))})
    rs = [p['r_across_motifs'] for p in per if p['r_across_motifs'] is not None]
    return {'groups': len(groups), 'motifs': int(ok.sum()), 'top': top, 'pool': pool, 'per_group': per,
            'r_median': float(np.median(rs)) if rs else None, 'r_min': float(np.min(rs)) if rs else None,
            'r_max': float(np.max(rs)) if rs else None,
            'top_in_top_mean': float(np.mean([p['top_in_top'] for p in per])) if per else None,
            'top_in_pool_mean': float(np.mean([p['top_in_pool'] for p in per])) if per else None}


def block_motifs(C):
    M = [read_motifs(C, r) for r in (C.A, C.B)]
    ids = pd.Index(M[0]['ids'])
    common = ids.intersection(pd.Index(M[1]['ids']))
    ja, jb = ids.get_indexer(common), pd.Index(M[1]['ids']).get_indexer(common)
    n = len(C.shared)
    min_n = min(100, max(3, n // 2))
    Z = [M[0]['z'][:, ja], M[1]['z'][:, jb]]
    r_z = column_pearson(Z[0], Z[1], min_n)
    scored = [int(np.isfinite(z).any(0).sum()) for z in Z]
    ok = np.isfinite(r_z)
    o = {'motifs': [len(M[0]['ids']), len(M[1]['ids'])], 'motifs_in_both_tables': int(len(common)),
         'motifs_scored': scored, 'motifs_scored_in_both': int(ok.sum()), 'z_per_motif_pearson': dist(r_z[ok])}
    o['z_per_motif_pearson']['share_at_least_0.98'] = share((r_z[ok] >= 0.98).sum(), ok.sum())
    o['z_per_motif_pearson']['share_at_least_0.9'] = share((r_z[ok] >= 0.9).sum(), ok.sum())
    r_d = np.full(len(common), np.nan)
    if M[0]['deviation'] is not None and M[1]['deviation'] is not None:
        r_d = column_pearson(M[0]['deviation'][:, ja], M[1]['deviation'][:, jb], min_n)
        o['deviation_per_motif_pearson'] = dist(r_d[np.isfinite(r_d)])
    sd = [np.nanstd(z, axis=0) for z in Z]
    okv = ok & np.isfinite(sd[0]) & np.isfinite(sd[1])
    tv = C.opt.top_variable_motifs
    ta = set(np.argsort(-np.where(okv, sd[0], -np.inf), kind='mergesort')[:tv])
    tb = set(np.argsort(-np.where(okv, sd[1], -np.inf), kind='mergesort')[:tv])
    o['variability'] = dict(corr(sd[0][okv], sd[1][okv]), top=tv, top_in_common=len(ta & tb))
    C.write_tsv('motifs.tsv', pd.DataFrame({'motif': common.values, 'name': M[0]['names'][ja], 'sd_z_a': sd[0], 'sd_z_b': sd[1],
                                            'z_pearson_across_cells': r_z, 'deviation_pearson_across_cells': r_d}))
    dv = o.get('deviation_per_motif_pearson')
    C.rep.add('regulatory', 'motif_per_cell', 'Motif activity (z) per cell: per-motif correlation across the shared cells, median / 10th pct (%s motifs)' % N(ok.sum()),
              '%s / %s' % (F(o['z_per_motif_pearson']['median']), F(o['z_per_motif_pearson']['p10'])),
              against='identity 1; the floor is a repeat on one peak set with independently drawn backgrounds (not measured by this script)'
              + ('; raw deviations %s / %s' % (F(dv['median']), F(dv['p10'])) if dv else ''),
              vals=[o['z_per_motif_pearson']['median'], o['z_per_motif_pearson']['p10']], expect=1)
    C.rep.add('regulatory', 'motif_variable', 'Variable motifs: top %d by variability in common' % tv,
              '%d of %d' % (len(ta & tb), tv), against='identity %d; correlation of the variability over motifs %s' % (tv, F(o['variability']['pearson'])),
              vals=[len(ta & tb) / tv], expect=1)
    # one fixed labelling applied to both runs
    top, pool, groups_table = C.opt.top_motifs, C.opt.motif_pool, []
    col = C.marker_column()
    fixed = {}
    for run, tag in ((C.A, 'labels_of_a'), (C.B, 'labels_of_b')):
        lab = C.cells(run).loc[C.shared, col].astype(str).values
        groups = sorted([g for g, c in pd.Series(lab).value_counts().items() if c >= C.opt.min_group_cells], key=natural)
        fixed[tag] = group_comparison(Z[0], Z[1], lab, groups, top, pool) if groups else None
        for p in (fixed[tag] or {}).get('per_group', []):
            groups_table.append(dict({'labelling': '%s of %s' % (col, 'A' if run is C.A else 'B')}, **p))
    o['cluster_means_fixed_labelling'] = fixed
    if fixed['labels_of_a'] and fixed['labels_of_b']:
        fa, fb = fixed['labels_of_a'], fixed['labels_of_b']
        C.rep.add('regulatory', 'motif_cluster_means',
                  'Cluster-mean motif activity under one fixed labelling (%s of A; of B) applied to both runs: correlation across motifs, median over clusters (lowest)' % col,
                  '%s (%s)' % (F(fa['r_median']), F(fa['r_min'])), '%s (%s)' % (F(fb['r_median']), F(fb['r_min'])),
                  against='identity 1; no cluster matching involved', vals=[fa['r_median'], fa['r_min'], fb['r_median'], fb['r_min']], expect=1)
        C.rep.add('regulatory', 'motif_cluster_top', 'Cluster-mean motif activity, fixed labelling: top %d motifs per cluster in the other run\'s top %d / top %d' % (top, top, pool),
                  '%s / %s' % (P(fa['top_in_top_mean']), P(fa['top_in_pool_mean'])), '%s / %s' % (P(fb['top_in_top_mean']), P(fb['top_in_pool_mean'])),
                  against='identity 100%', vals=[fa['top_in_top_mean'], fa['top_in_pool_mean'], fb['top_in_top_mean'], fb['top_in_pool_mean']], expect=1)
    # targets against the control, when both runs have a perturbation stage
    try:
        pa, pb = C.pert_cells(C.A), C.pert_cells(C.B)
        ca, cb = C.pert_params(C.A), C.pert_params(C.B)
        sh = np.array(sorted(set(pa.index) & set(pb.index) & set(C.shared)), dtype=object)
        ta_, tb_ = pa.loc[sh, ca['target_column']].astype(str).values, pb.loc[sh, cb['target_column']].astype(str).values
        same = ta_ == tb_
        ix = pd.Index(C.shared).get_indexer(sh)[same]
        lab = ta_[same]
        control = ca['control']
        groups = sorted(g for g, c in pd.Series(lab).value_counts().items() if g != control and c >= C.opt.min_group_cells)
        if groups and (lab == control).any():
            G = []
            for z in Z:
                zs = z[ix]
                G.append(np.vstack([np.nanmean(zs[lab == g], axis=0) for g in groups]) - np.nanmean(zs[lab == control], axis=0)[None, :])
            t = compare_group_means(G[0], G[1], groups, [int((lab == g).sum()) for g in groups], top, pool)
            o['target_means_minus_control'] = t
            for p in t['per_group']:
                groups_table.append(dict({'labelling': 'target minus %s' % control}, **p))
            C.rep.add('regulatory', 'motif_target_means',
                      'Target-mean motif activity minus control cells: correlation across motifs, median over %d targets (range); top %d motifs the same' % (len(groups), top),
                      '%s (%s-%s); %s' % (F(t['r_median']), F(t['r_min']), F(t['r_max']), P(t['top_in_top_mean'])),
                      against='identity 1; small shifts are mostly noise in both runs', vals=[t['r_median'], t['r_min'], t['top_in_top_mean']], expect=1)
    except Missing:
        pass
    if groups_table:
        C.write_tsv('motif_groups.tsv', pd.DataFrame(groups_table))
    C.res['regulatory']['motif_activity'] = o


def block_motif_markers(C):
    title = 'Motif markers of matched clusters: correlation of marker z across motifs, mean (lowest cluster); top %d in top %d' % (C.opt.top_motifs, C.opt.motif_pool)
    t = [r.tsv('regulatory/tables/motif_markers.tsv', dtype={'group': str}) for r in (C.A, C.B)]
    pairs = C.matched()
    if not pairs:
        C.rep.unmeasured('regulatory', 'motif_markers', title, 'not measurable: no cluster is matched at Jaccard >= %g' % C.opt.cluster_jaccard)
        return
    top, pool, per = C.opt.top_motifs, C.opt.motif_pool, []
    table = C.memo('marker_table_rows', list)
    for a, b, j in pairs:
        x = t[0][t[0].group == a].drop_duplicates('feature').set_index('feature')
        y = t[1][t[1].group == b].drop_duplicates('feature').set_index('feature')
        com = x.index.intersection(y.index)
        c = corr(x.loc[com, 'z'], y.loc[com, 'z'])
        xs = x[np.isfinite(x.z)].sort_values('z', ascending=False, kind='mergesort').index
        ys = y[np.isfinite(y.z)].sort_values('z', ascending=False, kind='mergesort').index
        per.append({'a': a, 'b': b, 'jaccard': j, 'motifs': c['n'], 'z_pearson': c['pearson'], 'z_spearman': c['spearman'],
                    'a_to_b': len(set(xs[:top]) & set(ys[:pool])) / top, 'b_to_a': len(set(ys[:top]) & set(xs[:pool])) / top,
                    'top_in_top': len(set(xs[:top]) & set(ys[:top])) / top})
        table.append({'table': 'motif_markers', 'cluster_a': a, 'cluster_b': b, 'jaccard': j, 'measure': 'top %d in top %d' % (top, pool),
                      'a_to_b': per[-1]['a_to_b'], 'b_to_a': per[-1]['b_to_a']})
        table.append({'table': 'motif_markers', 'cluster_a': a, 'cluster_b': b, 'jaccard': j, 'measure': 'z correlation across motifs',
                      'a_to_b': c['pearson'], 'b_to_a': c['pearson']})
    zs = [p['z_pearson'] for p in per if p['z_pearson'] is not None]
    o = {'top': top, 'pool': pool, 'per_cluster': per, 'z_pearson_mean': float(np.mean(zs)) if zs else None,
         'z_pearson_min': float(np.min(zs)) if zs else None,
         'a_to_b_mean': float(np.mean([p['a_to_b'] for p in per])), 'b_to_a_mean': float(np.mean([p['b_to_a'] for p in per])),
         'top_in_top_mean': float(np.mean([p['top_in_top'] for p in per]))}
    C.res['regulatory']['motif_markers'] = o
    C.rep.add('regulatory', 'motif_markers', title,
              '%s (%s); %s' % (F(o['z_pearson_mean']), F(o['z_pearson_min']), P(o['a_to_b_mean'])),
              '%s (%s); %s' % (F(o['z_pearson_mean']), F(o['z_pearson_min']), P(o['b_to_a_mean'])),
              against='identity 1 and 100%', vals=[o['z_pearson_mean'], o['a_to_b_mean'], o['b_to_a_mean']], expect=1)


def block_links(C):
    L = []
    for r in (C.A, C.B):
        t = r.tsv('regulatory/tables/peak_gene_links.tsv')
        if 'status' in t.columns:
            t = t[t.status == 'ok']
        t = t.reset_index(drop=True)
        t['pidx'] = C.peak_index(r, t['peak'])
        L.append(t)
    ov = [C.overlap(C.A, C.B), C.overlap(C.B, C.A)]
    ident = [C.identical(C.A, C.B), C.identical(C.B, C.A)]
    level = C.opt.bh_links

    def one(a, b, sub_a=None, sub_b=None):
        la = L[a] if sub_a is None else L[a][sub_a]
        lb = L[b] if sub_b is None else L[b][sub_b]
        key = dict(zip(zip(lb.gene.values, lb.pidx.values), lb.correlation.values))
        n = len(la)
        has = matched = on_ident = on_ident_matched = on_shift = on_shift_matched = same_sign = 0
        ra, rb = [], []
        for g, p, r in zip(la.gene.values, la.pidx.values, la.correlation.values):
            cand = ov[a].candidates(p)
            has += bool(cand)
            is_ident = bool(ident[a][p])
            on_ident += is_ident
            on_shift += bool(cand) and not is_ident
            hit = next((key[(g, j)] for j in cand if (g, j) in key), None)
            if hit is not None:
                matched += 1
                ra.append(r)
                rb.append(hit)
                same_sign += int(np.sign(r) == np.sign(hit))
                on_ident_matched += is_ident
                on_shift_matched += not is_ident
        return {'links': int(n), 'peak_has_counterpart_share': share(has, n), 'found_again': int(matched),
                'found_again_share': share(matched, n), 'links_on_identical_intervals': int(on_ident),
                'found_again_share_on_identical_intervals': share(on_ident_matched, on_ident),
                'links_on_shifted_counterparts': int(on_shift),
                'found_again_share_on_shifted_counterparts': share(on_shift_matched, on_shift),
                'r_over_found_again': corr(ra, rb), 'same_sign_share': share(same_sign, matched)}
    o = {'returned': [len(L[0]), len(L[1])], 'a_to_b': one(0, 1), 'b_to_a': one(1, 0),
         'genes': {'a': int(L[0].gene.nunique()), 'b': int(L[1].gene.nunique()), 'common': int(len(set(L[0].gene) & set(L[1].gene)))}}
    if 'padj' in L[0].columns and 'padj' in L[1].columns:
        sa, sb = (L[0].padj <= level).values, (L[1].padj <= level).values
        o['bh'] = {'level': level, 'links': [int(sa.sum()), int(sb.sum())],
                   'a_to_b_among_all_links': one(0, 1, sa), 'b_to_a_among_all_links': one(1, 0, sb),
                   'a_to_b_among_bh_links': one(0, 1, sa, sb), 'b_to_a_among_bh_links': one(1, 0, sb, sa)}
    C.res['regulatory']['links'] = o
    x, y = o['a_to_b'], o['b_to_a']
    C.rep.add('regulatory', 'links_found_again', 'Peak-gene links (A %s, B %s) found again: the same gene and an overlapping peak' % (N(len(L[0])), N(len(L[1]))),
              P(x['found_again_share']), P(y['found_again_share']),
              against='ceiling (the peak has a counterpart) %s / %s; floor (links on identical intervals) %s / %s'
              % (P(x['peak_has_counterpart_share']), P(y['peak_has_counterpart_share']),
                 P(x['found_again_share_on_identical_intervals']), P(y['found_again_share_on_identical_intervals'])),
              vals=[x['found_again_share'], y['found_again_share']], expect=1)
    if 'bh' in o:
        xa, ya = o['bh']['a_to_b_among_bh_links'], o['bh']['b_to_a_among_bh_links']
        C.rep.add('regulatory', 'links_bh', 'Links at BH %g (A %s, B %s) found again among the other run\'s links at BH %g' % (level, N(xa['links']), N(ya['links']), level),
                  P(xa['found_again_share']), P(ya['found_again_share']),
                  against='on identical intervals %s / %s' % (P(xa['found_again_share_on_identical_intervals']), P(ya['found_again_share_on_identical_intervals'])),
                  vals=[xa['found_again_share'], ya['found_again_share']], expect=1)
    cx, cy = x['r_over_found_again'], y['r_over_found_again']
    C.rep.add('regulatory', 'links_strength', 'Links found in both: correlation of the link correlation (pairs); same sign',
              '%s (%s); %s' % (F(cx['pearson']), N(cx['n']), P(x['same_sign_share'])),
              '%s (%s); %s' % (F(cy['pearson']), N(cy['n']), P(y['same_sign_share'])), against='identity 1',
              vals=[cx['pearson'], x['same_sign_share'], cy['pearson'], y['same_sign_share']], expect=1)


# ---------------------------------------------------------------- stage: association
def association_names(run):
    d = os.path.join(run.root, 'association')
    out = set()
    if os.path.isdir(d):
        for f in sorted(os.listdir(d)):
            if f.startswith('association_') and os.path.isdir(os.path.join(d, f)):
                out.add(f[len('association_'):])
    return out


def block_association(C):
    for r in (C.A, C.B):
        if not os.path.isdir(os.path.join(r.root, 'association')):
            raise Missing('the association stage is not present in %s' % r.label)
    alpha = C.opt.bh_association
    recorded = []
    for r in (C.A, C.B):
        if r.find('association/association_summary.json'):
            recorded.append(r.json('association/association_summary.json').get('alpha'))
    if alpha is None:
        alpha = recorded[0] if recorded and recorded[0] is not None else 0.1
    out = C.res['association']
    out['level'] = alpha
    out['level_recorded_by_the_stage'] = recorded
    names = sorted(association_names(C.A) | association_names(C.B), key=lambda m: (['rna', 'rna_positive', 'atac'] + [m]).index(m))
    targets_table = []
    control_text = None
    for name in names:
        rel = 'association/association_%s/tables/association_%s.tsv' % (name, name)
        label = {'rna': 'RNA', 'atac': 'Accessibility', 'rna_positive': 'RNA positive controls'}.get(name, name.capitalize())
        try:
            T = [r.tsv(rel) for r in (C.A, C.B)]
        except Missing as e:
            C.rep.unmeasured('association', 'assoc_' + name, '%s association' % label, 'not present: %s' % e)
            continue
        effect = 'mean_ratio_log2' if all('mean_ratio_log2' in t.columns for t in T) else 'log2fc'
        keys = ['target'] + [c for c in ('guide', 'kind') if all(c in t.columns for t in T)]
        for t in T:
            t['valid'] = truthy(t['test_valid']) if 'test_valid' in t.columns else True
            t['disc'] = t['valid'] & (t['p_adj_bh'] <= alpha)
            with np.errstate(divide='ignore'):
                t['nlp'] = -np.log10(t['p_value'].astype(float))
            if 'kind' not in t.columns:
                t['kind'] = 'discovery'
        if name.endswith('_positive'):
            m = T[0].merge(T[1], on=['feature_id'] + keys, suffixes=('_a', '_b'))
            both = m.valid_a & m.valid_b
            o = {'pairs': [len(T[0]), len(T[1])], 'valid': [int(T[0].valid.sum()), int(T[1].valid.sum())], 'valid_in_both': int(both.sum()),
                 'discoveries': [int(T[0].disc.sum()), int(T[1].disc.sum())], 'discoveries_in_both': int((m.disc_a & m.disc_b).sum()),
                 'effect': corr(m.loc[both, effect + '_a'], m.loc[both, effect + '_b'])}
            out[name] = o
            C.rep.add('association', 'assoc_%s' % name, '%s: discoveries at BH %g (A / B; in both); valid tests' % (label, alpha),
                      '%d / %d; %d in both; %d / %d valid' % (o['discoveries'][0], o['discoveries'][1], o['discoveries_in_both'], o['valid'][0], o['valid'][1]),
                      against='identity: the same pairs',
                      vals=[share(o['discoveries_in_both'], o['discoveries'][0]) if o['discoveries'][0] else 1.0,
                            share(o['discoveries_in_both'], o['discoveries'][1]) if o['discoveries'][1] else 1.0], expect=1)
            continue
        T = [t[t.valid].reset_index(drop=True) for t in T]
        try:
            is_peak = all(all(f in C.peaks(r).index for f in t['feature_id'].unique()) for t, r in zip(T, (C.A, C.B)))
        except Missing:
            is_peak = False
        o = {'feature_kind': 'peak' if is_peak else 'named feature', 'effect_column': effect, 'tested': [len(T[0]), len(T[1])]}
        if is_peak:
            ab, ba = C.overlap(C.A, C.B), C.overlap(C.B, C.A)
            ia = C.identical(C.A, C.B)
            for t, r in zip(T, (C.A, C.B)):
                t['pidx'] = C.peak_index(r, t['feature_id'])
            left = T[0].assign(other=ab.best[T[0].pidx.values], recip=C.reciprocal()[T[0].pidx.values], ident=ia[T[0].pidx.values])
            o['tested_pairs_of_a_on_a_peak_with_a_counterpart'] = share(ab.any[T[0].pidx.values].sum(), len(T[0]))
            m = left[left.recip].merge(T[1], left_on=keys + ['other'], right_on=keys + ['pidx'], suffixes=('_a', '_b'))
            m['key_a'], m['key_b'] = m['pidx_a'], m['pidx_b']
        else:
            m = T[0].merge(T[1], on=['feature_id'] + keys, suffixes=('_a', '_b'))
            m['ident'] = True
            m['key_a'] = m['key_b'] = m['feature_id']
        o['tested_in_both'] = int(len(m))
        o['tested_in_both_share'] = [share(len(m), len(T[0])), share(len(m), len(T[1]))]
        kinds = sorted(set(T[0].kind) | set(T[1].kind), key=lambda k: (['discovery', 'negative'] + [k]).index(k))
        for kind in kinds:
            t0, t1, mk = T[0][T[0].kind == kind], T[1][T[1].kind == kind], m[m.kind == kind]
            d0, d1 = t0[t0.disc], t1[t1.disc]
            if is_peak:
                found = []
                for qa, qb, ovx, nb in ((d0, d1, ab, C.peaks(C.B).n), (d1, d0, ba, C.peaks(C.A).n)):
                    hit = 0
                    for tg, sa in qa.groupby('target'):
                        mask = np.zeros(nb, dtype=bool)
                        mask[qb.loc[qb.target == tg, 'pidx'].values] = True
                        hit += int(ovx.any_in(mask)[sa.pidx.values].sum())
                    found.append(hit)
            else:
                k0 = set(zip(d0.feature_id, d0.target))
                k1 = set(zip(d1.feature_id, d1.target))
                found = [len(k0 & k1), len(k0 & k1)]
            oo = {'tested': [int(len(t0)), int(len(t1))], 'tested_in_both': int(len(mk)), 'discoveries': [int(len(d0)), int(len(d1))],
                  'found_again': found, 'found_again_share': [share(found[0], len(d0)), share(found[1], len(d1))],
                  'effect': corr(mk[effect + '_a'], mk[effect + '_b']), 'neglog10_p': corr(mk.nlp_a, mk.nlp_b)}
            if is_peak:
                sub = mk[mk.ident]
                oo['identical_intervals'] = {'pairs': int(len(sub)), 'effect': corr(sub[effect + '_a'], sub[effect + '_b']), 'neglog10_p': corr(sub.nlp_a, sub.nlp_b)}
            topn = C.opt.top_pairs
            ta = mk.sort_values(['p_value_a', 'statistic_a'], ascending=[True, False], kind='mergesort').head(topn)
            tb = mk.sort_values(['p_value_b', 'statistic_b'], ascending=[True, False], kind='mergesort').head(topn)
            oo['top_pairs'] = {'top': topn, 'in_common': int(len(set(zip(ta.key_a, ta.target)) & set(zip(tb.key_a, tb.target)))),
                               'available': int(min(len(ta), len(tb)))}
            u = mk[mk.disc_a ^ mk.disc_b]
            if len(u):
                other = np.where(u.disc_a, u.p_adj_bh_b, u.p_adj_bh_a)
                oo['adjusted_p_in_the_other_run_of_discoveries_made_once'] = dist(other)
            o[kind] = oo
            pt = pd.DataFrame({'a': d0.target.value_counts(), 'b': d1.target.value_counts()}).fillna(0).astype(int)
            for tg in sorted(pt.index):
                targets_table.append({'table': name, 'kind': kind, 'target': tg, 'discoveries_a': int(pt.loc[tg, 'a']), 'discoveries_b': int(pt.loc[tg, 'b'])})
        out[name] = o
        C.rep.add('association', 'assoc_%s_tested' % name, '%s association: valid tests A / B; in both%s' % (label, ' (reciprocal best-overlap peaks)' if is_peak else ''),
                  '%s / %s; %s (%s of A)' % (N(len(T[0])), N(len(T[1])), N(len(m)), P(o['tested_in_both_share'][0])), against='identity: the same pairs',
                  vals=o['tested_in_both_share'], expect=1)
        d = o.get('discovery')
        if d:
            text = '%s / %s' % (P(d['found_again_share'][0]), P(d['found_again_share'][1]))
            C.rep.add('association', 'assoc_%s_discoveries' % name,
                      '%s association: discoveries at BH %g (A %s, B %s) found again%s' % (label, alpha, N(d['discoveries'][0]), N(d['discoveries'][1]), ' (same target, overlapping peak)' if is_peak else ''),
                      '%s of %s (%s)' % (N(d['found_again'][0]), N(d['discoveries'][0]), P(d['found_again_share'][0])),
                      '%s of %s (%s)' % (N(d['found_again'][1]), N(d['discoveries'][1]), P(d['found_again_share'][1])),
                      against=('RNA association: %s' % control_text if control_text and name != 'rna' else 'identity 100%; control for the accessibility row')
                      + ('; negative-control family %d / %d' % tuple(o['negative']['discoveries']) if 'negative' in o else ''),
                      vals=[v if v is not None else 1.0 for v in d['found_again_share']], expect=1)
            if name == 'rna':
                control_text = text
            ident_text = ''
            if is_peak:
                ident_text = '; identical intervals: %s / %s' % (F(d['identical_intervals']['effect']['pearson']), F(d['identical_intervals']['neglog10_p']['pearson']))
            C.rep.add('association', 'assoc_%s_effects' % name,
                      '%s association, discovery family, pairs tested in both: correlation of the effect / of -log10 P; top %d pairs by P in common' % (label, C.opt.top_pairs),
                      '%s / %s; %d' % (F(d['effect']['pearson']), F(d['neglog10_p']['pearson']), d['top_pairs']['in_common']),
                      against='identity 1 and %d%s' % (d['top_pairs']['available'], ident_text),
                      vals=[d['effect']['pearson'], d['neglog10_p']['pearson'], share(d['top_pairs']['in_common'], d['top_pairs']['available'])], expect=1)
    if targets_table:
        C.write_tsv('association_targets.tsv', pd.DataFrame(targets_table))


# ---------------------------------------------------------------- stage: perturbation
def block_classes(C):
    pa, pb = C.pert_cells(C.A), C.pert_cells(C.B)
    col = 'mixscape_class.global'
    for t, r in ((pa, C.A), (pb, C.B)):
        if col not in t.columns:
            raise Missing('column %s is not present in perturbation/tables/cells.tsv of %s' % (col, r.label))
    par = C.pert_params(C.A)
    tcol, control = par['target_column'], par['control']
    sh = np.array(sorted(set(pa.index) & set(pb.index)), dtype=object)
    a, b = pa.loc[sh], pb.loc[sh]
    x, y = a[col].astype(str).values, b[col].astype(str).values
    tg = a[tcol].astype(str).values
    targeted = tg != control
    perturbed = sorted((set(x) | set(y)) - {control, 'NP'})
    kx, ky = np.isin(x, perturbed), np.isin(y, perturbed)
    o = {'cells': [len(pa), len(pb)], 'shared': int(len(sh)), 'target_column': tcol, 'control': control, 'perturbed_classes': perturbed,
         'targets_agree_share': share((tg == b[C.pert_params(C.B)['target_column']].astype(str).values).sum(), len(sh)),
         'agreement': share((x == y).sum(), len(sh)), 'kappa': cohen_kappa(x, y),
         'perturbed_target_cells': int(targeted.sum()), 'perturbed_target_agreement': share((x[targeted] == y[targeted]).sum(), targeted.sum()),
         'perturbed_calls': [int(kx.sum()), int(ky.sum())], 'perturbed_calls_in_both': int((kx & ky).sum()),
         'crosstab': {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in pd.crosstab(pd.Series(x, name='a'), pd.Series(y, name='b')).to_dict().items()}}
    models = [None, None]
    try:
        models = [r.tsv('perturbation/tables/mixscape_models.tsv').drop_duplicates('target').set_index('target') for r in (C.A, C.B)]
    except Missing:
        pass
    genes = [None, None]
    try:
        mk = [r.tsv('perturbation/tables/mixscape_markers.tsv') for r in (C.A, C.B)]
        genes = [{t: set(g.gene) for t, g in m.assign(target=m.model.astype(str).str.split(':').str[-1]).groupby('target')} for m in mk]
    except Missing:
        pass
    rows = []
    for t in sorted(set(tg) - {control}):
        m = tg == t
        row = {'target': t, 'cells': int(m.sum()), 'perturbed_a': int((kx & m).sum()), 'perturbed_b': int((ky & m).sum()),
               'perturbed_in_both': int((kx & ky & m).sum()), 'class_agreement': share((x[m] == y[m]).sum(), m.sum())}
        if models[0] is not None:
            for i, s in enumerate('ab'):
                row['model_status_' + s] = str(models[i].status.get(t, 'absent')) if 'status' in models[i].columns else 'NA'
                row['de_genes_' + s] = int(models[i].de_genes.get(t, 0)) if 'de_genes' in models[i].columns else 0
        if genes[0] is not None:
            ga, gb = genes[0].get(t, set()), genes[1].get(t, set())
            row.update({'signature_genes_a': len(ga), 'signature_genes_b': len(gb), 'signature_genes_common': len(ga & gb)})
        rows.append(row)
    table = pd.DataFrame(rows)
    C.write_tsv('perturbation_targets.tsv', table)
    C.rep.add('perturbation', 'classes', 'Perturbation class (%s), cells in both runs: agreement; kappa' % ' / '.join(sorted(set(x) | set(y))),
              '%s of %s cells; %s' % (P(o['agreement']), N(len(sh)), F(o['kappa'])), against='peak-independent: the two runs differ here only through cells, clusters and seeds',
              vals=[o['agreement'], o['kappa']], expect=1)
    C.rep.add('perturbation', 'classes_targets', 'Perturbation class, perturbed-target cells: agreement; cells called perturbed A / B, in both',
              '%s of %s cells; %s / %s, %s in both' % (P(o['perturbed_target_agreement']), N(targeted.sum()), N(kx.sum()), N(ky.sum()), N((kx & ky).sum())),
              against='identity 100%', vals=[o['perturbed_target_agreement'], share((kx & ky).sum(), max(kx.sum(), ky.sum())) if max(kx.sum(), ky.sum()) else 1.0], expect=1)
    if 'model_status_a' in table.columns:
        conv = [set(table.target[table['model_status_' + s] == 'converged']) for s in 'ab']
        both, one = conv[0] & conv[1], conv[0] ^ conv[1]
        mb = np.isin(tg, sorted(both))
        o['models'] = {'targets_with_a_model': [len(conv[0]), len(conv[1])], 'in_both': sorted(both), 'in_one_run_only': sorted(one),
                       'cells_of_targets_with_a_model_in_both': int(mb.sum()), 'agreement_for_targets_with_a_model_in_both': share((x[mb] == y[mb]).sum(), mb.sum()),
                       'perturbed_calls_for_targets_with_a_model_in_both': {'a': int((kx & mb).sum()), 'b': int((ky & mb).sum()), 'both': int((kx & ky & mb).sum())},
                       'agreement_for_perturbed_target_cells_without_one_run_targets': share((x[targeted & ~np.isin(tg, sorted(one))] == y[targeted & ~np.isin(tg, sorted(one))]).sum(),
                                                                                             (targeted & ~np.isin(tg, sorted(one))).sum())}
        C.rep.add('perturbation', 'class_models', 'Targets with a class model A / B; in both; in one run only',
                  '%d / %d; %d; %s' % (len(conv[0]), len(conv[1]), len(both), ', '.join(sorted(one)) or 'none'),
                  against='class agreement for targets with a model in both: %s of %s cells' % (P(o['models']['agreement_for_targets_with_a_model_in_both']), N(mb.sum())),
                  vals=[share(len(both), len(conv[0])) if conv[0] else 1.0, share(len(both), len(conv[1])) if conv[1] else 1.0], expect=1)
        if 'signature_genes_a' in table.columns:
            sub = table[table.target.isin(both)]
            sg = [int(sub.signature_genes_a.sum()), int(sub.signature_genes_b.sum()), int(sub.signature_genes_common.sum())]
            o['models']['signature_genes_for_targets_with_a_model_in_both'] = {'a': sg[0], 'b': sg[1], 'common': sg[2]}
            C.rep.add('perturbation', 'class_genes', 'Signature (DE) genes of the targets with a model in both runs: common',
                      '%s of %s (%s)' % (N(sg[2]), N(sg[0]), P(share(sg[2], sg[0]))), '%s of %s (%s)' % (N(sg[2]), N(sg[1]), P(share(sg[2], sg[1]))),
                      against='identity 100%', vals=[share(sg[2], sg[0]) if sg[0] else 1.0, share(sg[2], sg[1]) if sg[1] else 1.0], expect=1)
    C.res['perturbation']['classes'] = o


def effect_modalities(run):
    d = os.path.join(run.root, 'perturbation', 'tables')
    out = set()
    if os.path.isdir(d):
        for f in os.listdir(d):
            for ext in ('_perturbation_effects.tsv', '_perturbation_effects.tsv.gz'):
                if f.endswith(ext):
                    out.add(f[:-len(ext)])
    return out


def add_detection(C, run, mod, T):
    """Adds det_target and det_control (cells with a nonzero count in each arm) to an effect table."""
    M = C.counts(run, mod)
    obs = pd.Index(h5_strings(run.h5_need('mod/%s/obs/_index' % mod)))
    var = pd.Index(h5_strings(run.h5_need('mod/%s/var/_index' % mod)))
    cells = C.pert_cells(run)
    labels = cells[C.pert_params(run)['target_column']].astype(str).values
    rows = obs.get_indexer(cells.index)
    fidx = var.get_indexer(T['feature'].astype(str))
    if (rows < 0).any() or (fidx < 0).any():
        raise Missing('cells or features of the %s effect table are not in the count layer of %s' % (mod, run.label))
    B = M.copy()
    B.data = (B.data > 0).astype(np.int32)
    groups = T.groupby(['stratum', 'target', 'control'], sort=True)[['n_target', 'n_control']].first().reset_index()
    names = sorted(set(groups.target.astype(str)) | set(groups.control.astype(str)))
    code = {g: i for i, g in enumerate(names)}
    D = np.zeros((len(names), M.shape[1]), dtype=np.int32)
    size = {}
    for g in names:
        m = rows[labels == g]
        size[g] = int(m.size)
        if m.size:
            D[code[g]] = np.asarray(B[m].sum(axis=0)).ravel()
    usable = {(r.stratum, r.target, r.control): (str(r.stratum) == 'all' and size[str(r.target)] == int(r.n_target) and size[str(r.control)] == int(r.n_control))
              for r in groups.itertuples()}
    ok = np.array([usable[k] for k in zip(T['stratum'], T['target'], T['control'])], dtype=bool)
    ti = T['target'].astype(str).map(code).values.astype(np.int64)
    ci = T['control'].astype(str).map(code).values.astype(np.int64)
    T['det_target'] = np.where(ok, D[ti, fidx], -1)
    T['det_control'] = np.where(ok, D[ci, fidx], -1)
    return {'comparisons': int(len(groups)), 'comparisons_with_detection': int(sum(usable.values()))}


EFFECT_FORMAT_COLUMNS = ('pct_target', 'pct_control', 'padj_bonferroni')  # tables that list tested features only
EFFECT_FIELDS = {'table_format': 'table format', 'test': 'test', 'effect': 'effect definition', 'min_pct': 'detection fraction',
                 'min_feature_cells': 'cell floor', 'logfc': 'fold-change threshold'}


def benjamini_hochberg_family(p, family):
    """BH in a family of `family` hypotheses of which p holds those at hand. The others count as
    P = 1, and so does a missing P value (a row without a test)."""
    p = np.asarray(p, dtype=np.float64)
    p = np.where(np.isfinite(p), p, 1.0)
    o = np.argsort(p, kind='mergesort')
    adj = p[o] * float(family) / np.arange(1, p.size + 1)
    out = np.empty(p.size)
    out[o] = np.minimum(np.minimum.accumulate(adj[::-1])[::-1], 1.0)
    return out


def effect_procedure(run, mod, T):
    """What the perturbation stage did for one effect table: the table format and, from the stage's
    run record, the test, the parameter set, the rules and the BH family of each comparison."""
    tested_only = all(c in T.columns for c in EFFECT_FORMAT_COLUMNS)
    d = {'table_format': 'tested features only' if tested_only else 'every feature', 'test': 'Wilcoxon', 'set': None,
         'effect': None, 'min_pct': None, 'min_feature_cells': None, 'logfc': None, 'run_record': False}
    family = {}
    if run.find('perturbation/run_record.json'):
        record = run.json('perturbation/run_record.json')
        params = record.get('params', {})
        m = record.get('results', {}).get('effects', {}).get(mod, {})
        m = m if isinstance(m, dict) else {}
        d['run_record'] = True
        d['set'] = params.get('effect_compat')
        d['effect'] = m.get('effect')
        if 'likelihood ratio' in str(m.get('test', '')):
            d['test'] = 'LR'
        number = lambda v: v if isinstance(v, (int, float)) and not isinstance(v, bool) else None
        d['min_pct'], d['min_feature_cells'] = number(m.get('min_pct')), number(m.get('min_feature_cells'))
        # the record gives a number for RNA, a sentence for protein (threshold in log2 units) and for accessibility (none)
        d['logfc'] = number(m.get('logfc')) if number(m.get('logfc')) is not None else (
            number(params.get('effect_logfc')) if str(m.get('logfc', '')).startswith('|effect|') else None)
        pc = m.get('per_comparison', {})
        if isinstance(pc, dict) and all(k in pc for k in ('stratum', 'target', 'bh_family')):
            family = {(str(a), str(b)): int(f) for a, b, f in zip(pc['stratum'], pc['target'], pc['bh_family'])}
    elif tested_only and 'fit_status' in T.columns and (T['fit_status'].astype(str) != 'ok').any():
        d['test'] = 'LR'
    return tested_only, d, family


def effect_label(d, short=False):
    """A run's test and rules in words, for the table."""
    if d['table_format'] == 'every feature':
        return 'as recorded (every feature tested)' if short else 'every feature listed; %s, BH over all features' % d['test']
    text = d['test'] + (', %s set' % d['set'] if d['set'] and d['test'] == 'Wilcoxon' else '')
    if short:
        return text
    rules = (['detection %g' % d['min_pct']] if d['min_pct'] is not None else []) + (
        ['%d cells' % d['min_feature_cells']] if d['min_feature_cells'] is not None else []) + (
        ['|log2 FC| %g' % d['logfc']] if d['logfc'] else [])
    return 'tested features listed; ' + text + (' (%s)' % ', '.join(rules) if rules else '') + (
        '' if d['run_record'] else '; no run record')


def detection_from_table(T):
    """det_target and det_control from the table's own detection fractions and arm sizes."""
    T['det_target'] = np.rint(T['pct_target'].values * T['n_target'].values).astype(np.int64)
    T['det_control'] = np.rint(T['pct_control'].values * T['n_control'].values).astype(np.int64)
    n = int(T.groupby(['stratum', 'target', 'control'], sort=True).ngroups)
    return {'comparisons': n, 'comparisons_with_detection': n, 'source': 'pct_target, pct_control, n_target and n_control of the table'}


def family_check(T, family, gkeys):
    """Largest difference between the recorded padj and BH over the recorded family, per comparison."""
    if not family:
        return None
    worst = 0.0
    for key, ix in T.groupby(gkeys, sort=True).indices.items():
        size = family.get((str(key[0]), str(key[1])))
        if size is None:
            return None
        diff = np.abs(benjamini_hochberg_family(T['pval'].values[ix], size) - T['padj'].values[ix])
        if np.isfinite(diff).any():
            worst = max(worst, float(np.nanmax(diff)))
    return worst


def block_effects(C):
    for r in (C.A, C.B):
        if not os.path.isdir(os.path.join(r.root, 'perturbation')):
            raise Missing('the perturbation stage is not present in %s' % r.label)
    mods = sorted(effect_modalities(C.A) | effect_modalities(C.B), key=lambda m: (['rna', 'protein', 'atac'] + [m]).index(m))
    if not mods:
        raise Missing('no <modality>_perturbation_effects table is present')
    level, floor = C.opt.bh_effects, C.opt.detection_floor
    out = C.res['perturbation'].setdefault('effects', {})
    targets_table = []
    control_text = {}
    for mod in mods:
        name = {'rna': 'RNA', 'atac': 'Accessibility', 'protein': 'Protein'}.get(mod, mod.capitalize())
        rel = 'perturbation/tables/%s_perturbation_effects.tsv' % mod
        try:
            T = [r.tsv(rel) for r in (C.A, C.B)]
        except Missing as e:
            C.rep.unmeasured('perturbation', 'effects_%s' % mod, '%s perturbation effects' % name, 'not present: %s' % e)
            continue
        is_peak = mod == 'atac'
        procedures = [effect_procedure(r, mod, t) for r, t in zip((C.A, C.B), T)]
        tested_only, desc, family = ([q[i] for q in procedures] for i in range(3))
        both_old = not any(tested_only)  # two every-feature tables: reported exactly as before
        o = {'rows': [len(T[0]), len(T[1])], 'level': level, 'detection_floor': floor, 'feature_kind': 'peak' if is_peak else 'named feature',
             'strata': sorted(set(T[0].stratum.astype(str)) | set(T[1].stratum.astype(str)))}
        have_detection = True
        try:
            o['detection'] = [detection_from_table(t) if n else add_detection(C, r, mod, t) for r, t, n in zip((C.A, C.B), T, tested_only)]
        except Missing as e:
            have_detection = False
            o['detection'] = 'not computed: %s' % e
        gkeys = ['stratum', 'target']
        for t, n in zip(T, tested_only):
            t['disc'] = (t['padj'] <= level).values
            if n:
                t['disc_bonferroni'] = (t['padj_bonferroni'] <= level).values
            t['group'] = t.groupby(gkeys, sort=True).ngroup()
            if have_detection:
                t['detected'] = np.where(t.det_target >= 0, t.det_target + t.det_control, -1)
                t['keep'] = t['detected'] >= floor
                t['disc_floor'] = t['disc'] & t['keep']
                if not n:  # re-adjusting within the floor needs every feature of the family in the table
                    readjusted = np.full(len(t), np.nan)
                    kept = np.flatnonzero(t['keep'].values)
                    for ix in t.iloc[kept].groupby('group').indices.values():
                        readjusted[kept[ix]] = benjamini_hochberg(t['pval'].values[kept[ix]])
                    t['padj_floor'] = readjusted
                    t['disc_refloor'] = readjusted <= level
        if not tested_only[0]:
            # the recorded adjusted P of an every-feature table is BH per comparison: checked on run A
            o['recorded_padj_is_bh_per_comparison_max_abs_difference'] = float(max(
                np.nanmax(np.abs(benjamini_hochberg(T[0]['pval'].values[ix]) - T[0]['padj'].values[ix]))
                for ix in T[0].groupby('group').indices.values()))
        if not both_old:
            # a table of tested features: BH over the family the stage recorded for each comparison
            o['recorded_padj_is_bh_over_recorded_family_max_abs_difference'] = [
                family_check(t, f, gkeys) if n else None for t, f, n in zip(T, family, tested_only)]
        if is_peak:
            ov = [C.overlap(C.A, C.B), C.overlap(C.B, C.A)]
            ident = [C.identical(C.A, C.B), C.identical(C.B, C.A)]
            for t, r in zip(T, (C.A, C.B)):
                t['pidx'] = C.peak_index(r, t['feature'])
            npk = [C.peaks(C.A).n, C.peaks(C.B).n]

        def found_again(a, b, col):
            """For the rows of T[a] with `col`: does T[b] have `col` for the same comparison and feature."""
            qa, qb = T[a], T[b]
            res = np.zeros(len(qa), dtype=bool)
            if is_peak:
                other = {k: v for k, v in qb.loc[qb[col].values, gkeys + ['pidx']].groupby(gkeys)['pidx']}
                for k, ix in qa.groupby(gkeys).indices.items():
                    ix = ix[qa[col].values[ix]]
                    if ix.size and k in other:
                        mask = np.zeros(npk[b], dtype=bool)
                        mask[other[k].values] = True
                        res[ix] = ov[a].any_in(mask)[qa['pidx'].values[ix]]
            else:
                key = set(zip(qb.loc[qb[col].values, 'stratum'], qb.loc[qb[col].values, 'target'], qb.loc[qb[col].values, 'feature']))
                sel = np.flatnonzero(qa[col].values)
                res[sel] = [k in key for k in zip(qa['stratum'].values[sel], qa['target'].values[sel], qa['feature'].values[sel])]
            return res
        variants = [('recorded', 'disc')] + ([('floor', 'disc_floor')] if have_detection else []) + (
            [('floor_readjusted', 'disc_refloor')] if have_detection and both_old else []) + (
            [('bonferroni', 'disc_bonferroni')] if all(tested_only) else [])
        for tag, col in variants:
            fa, fb = found_again(0, 1, col), found_again(1, 0, col)
            T[0]['again_' + tag], T[1]['again_' + tag] = fa, fb
            na, nb = int(T[0][col].sum()), int(T[1][col].sum())
            o[tag] = {'discoveries': [na, nb], 'found_again': [int(fa.sum()), int(fb.sum())], 'found_again_share': [share(fa.sum(), na), share(fb.sum(), nb)]}
            if is_peak:
                for i, s in ((0, 'a'), (1, 'b')):
                    d = T[i][col].values
                    kinds = np.where(ident[i][T[i].pidx.values], 'identical', np.where(ov[i].any[T[i].pidx.values], 'shifted', 'absent'))
                    again = T[i]['again_' + tag].values
                    o[tag]['by_kind_of_peak_' + s] = {k: {'discoveries': int((d & (kinds == k)).sum()), 'share_of_discoveries': share((d & (kinds == k)).sum(), d.sum()),
                                                          'found_again_share': share((again & (kinds == k)).sum(), (d & (kinds == k)).sum())}
                                                      for k in ('identical', 'shifted', 'absent')}
        if have_detection:
            prop = []
            for t in T:
                d = t['disc'].values & (t['det_target'].values >= 0)
                nd = int(d.sum())
                prop.append({'discoveries_with_detection_computed': nd,
                             'no_detection_in_control_arm': int((d & (t.det_control.values == 0)).sum()),
                             'no_detection_in_control_arm_share': share((d & (t.det_control.values == 0)).sum(), nd),
                             'detected_in_one_cell_only': int((d & (t.detected.values == 1)).sum()),
                             'detected_in_one_cell_only_share': share((d & (t.detected.values == 1)).sum(), nd),
                             'below_floor': int((d & ~t['keep'].values).sum()), 'below_floor_share': share((d & ~t['keep'].values).sum(), nd),
                             'positive_effect_share': share((t['disc'].values & (t['effect'].values > 0)).sum(), t['disc'].sum()),
                             'positive_effect_share_at_or_above_floor': share((t['disc_floor'].values & (t['effect'].values > 0)).sum(), t['disc_floor'].sum()),
                             'mean_control_is_zero_share': share((t['disc'].values & (t['mean_control'].values == 0)).sum(), t['disc'].sum()) if 'mean_control' in t.columns else None,
                             'rows_at_or_above_floor': int(t['keep'].sum()), 'rows_at_or_above_floor_share': share(t['keep'].sum(), len(t))})
            o['discoveries_as_recorded'] = prop
        # effects over features tested in both runs
        value_cols = ['effect', 'z'] + (['keep'] if have_detection else [])
        if is_peak:
            left = T[0][gkeys + value_cols].assign(other=ov[0].best[T[0].pidx.values], ident=ident[0][T[0].pidx.values])
            m = left[C.reciprocal()[T[0].pidx.values]].merge(T[1][gkeys + ['pidx'] + value_cols], left_on=gkeys + ['other'],
                                                              right_on=gkeys + ['pidx'], suffixes=('_a', '_b'))
        else:
            m = T[0][gkeys + ['feature'] + value_cols].merge(T[1][gkeys + ['feature'] + value_cols], on=gkeys + ['feature'], suffixes=('_a', '_b'))
            m['ident'] = True
        o['tested_in_both'] = int(len(m))
        o['effect'] = {'all': corr(m.effect_a, m.effect_b)}
        o['z'] = {'all': corr(m.z_a, m.z_b)}
        if is_peak:
            o['effect']['identical_intervals'] = corr(m.effect_a[m.ident], m.effect_b[m.ident])
        if have_detection:
            kk = (m.keep_a & m.keep_b).values
            o['effect']['at_or_above_floor_in_both'] = corr(m.effect_a[kk], m.effect_b[kk])
            o['z']['at_or_above_floor_in_both'] = corr(m.z_a[kk], m.z_b[kk])
            if is_peak:
                o['effect']['at_or_above_floor_in_both_identical_intervals'] = corr(m.effect_a[kk & m.ident.values], m.effect_b[kk & m.ident.values])
        # per target
        per_run = []
        for i, s in ((0, 'a'), (1, 'b')):
            t = T[i]
            g = t.groupby(gkeys, sort=True)
            cols = {'n_target': g['n_target'].first(), 'discoveries': g['disc'].sum(), 'found_again': g['again_recorded'].sum()}
            if have_detection:
                cols.update({'no_detection_in_control_arm': t[t.disc & (t.det_control == 0)].groupby(gkeys).size(),
                             'detected_in_one_cell_only': t[t.disc & (t.detected == 1)].groupby(gkeys).size(),
                             'discoveries_floor': g['disc_floor'].sum(), 'found_again_floor': g['again_floor'].sum()})
                if both_old:
                    cols['discoveries_floor_readjusted'] = g['disc_refloor'].sum()
            if all(tested_only):
                cols.update({'calls_bonferroni': g['disc_bonferroni'].sum(), 'found_again_bonferroni': g['again_bonferroni'].sum()})
            per_run.append(pd.DataFrame(cols).fillna(0).astype(int).add_suffix('_' + s))
        both = per_run[0].join(per_run[1], how='outer').fillna(0).astype(int).reset_index()
        both.insert(0, 'modality', mod)
        targets_table.append(both)
        out[mod] = o
        if both_old:
            # table rows
            rec = o['recorded']
            text = '%s / %s' % (P(rec['found_again_share'][0]), P(rec['found_again_share'][1]))
            C.rep.add('perturbation', 'effects_%s_recorded' % mod,
                      '%s perturbation effects as recorded (every feature tested): discoveries at BH %g (A %s, B %s) found again' % (name, level, N(rec['discoveries'][0]), N(rec['discoveries'][1])),
                      P(rec['found_again_share'][0]), P(rec['found_again_share'][1]),
                      against=('RNA effects as recorded: %s; ' % control_text['recorded'] if 'recorded' in control_text and mod != 'rna' else '')
                      + 'not a result on its own: see the two rows below',
                      vals=[v if v is not None else 1.0 for v in rec['found_again_share']], expect=1)
            if mod == 'rna':
                control_text['recorded'] = text
            if not have_detection:
                C.rep.unmeasured('perturbation', 'effects_%s_floor' % mod, '%s perturbation effects with the detection floor' % name, str(o['detection']))
                continue
            pr = o['discoveries_as_recorded']
            C.rep.add('perturbation', 'effects_%s_artefact' % mod,
                      '%s perturbation effects as recorded: discoveries with no detection in any control cell; detected in one cell only; below the floor of %d cells (A; B)' % (name, floor),
                      '; '.join('%s, %s, %s' % (P(p['no_detection_in_control_arm_share']), P(p['detected_in_one_cell_only_share']), P(p['below_floor_share'])) for p in pr),
                      against='a property of each run, not a difference; %s / %s of the table rows are at or above the floor' % (P(pr[0]['rows_at_or_above_floor_share']), P(pr[1]['rows_at_or_above_floor_share'])))
            fl, rf = o['floor'], o['floor_readjusted']
            text = '%s / %s' % (P(fl['found_again_share'][0]), P(fl['found_again_share'][1]))
            extra = ''
            if is_peak:
                ka = fl['by_kind_of_peak_a']
                extra = '; A discoveries on identical intervals %s found again, on shifted counterparts %s, %s on peaks without a counterpart' % (
                    P(ka['identical']['found_again_share']), P(ka['shifted']['found_again_share']), P(ka['absent']['share_of_discoveries']))
            C.rep.add('perturbation', 'effects_%s_floor' % mod,
                      '%s perturbation effects, features detected in >= %d cells across the two arms: discoveries at BH %g (A %s, B %s) found again' % (name, floor, level, N(fl['discoveries'][0]), N(fl['discoveries'][1])),
                      P(fl['found_again_share'][0]), P(fl['found_again_share'][1]),
                      against=('RNA effects with the floor: %s' % control_text['floor'] if 'floor' in control_text and mod != 'rna' else 'identity 100%; control for the accessibility row')
                      + '; BH re-adjusted within the floor: %s / %s discoveries, %s / %s found again' % (N(rf['discoveries'][0]), N(rf['discoveries'][1]), P(rf['found_again_share'][0]), P(rf['found_again_share'][1])) + extra,
                      vals=[v if v is not None else 1.0 for v in fl['found_again_share']], expect=1)
            if mod == 'rna':
                control_text['floor'] = text
            e = o['effect']
            C.rep.add('perturbation', 'effects_%s_r' % mod,
                      '%s perturbation effects, features tested in both%s: correlation of the effect, all rows / rows at or above the floor in both' % (name, ' (reciprocal best-overlap peaks)' if is_peak else ''),
                      '%s / %s' % (F(e['all']['pearson']), F(e['at_or_above_floor_in_both']['pearson'])),
                      against='identity 1' + ('; identical intervals %s / %s' % (F(e['identical_intervals']['pearson']), F(e['at_or_above_floor_in_both_identical_intervals']['pearson'])) if is_peak else ''),
                      vals=[e['all']['pearson'], e['at_or_above_floor_in_both']['pearson']], expect=1)
        else:
            # at least one table lists tested features only: say what each run did, then the calls
            differ = [EFFECT_FIELDS[k] for k in EFFECT_FIELDS if desc[0][k] != desc[1][k]]
            o['runs'] = [dict(d, label=effect_label(d)) for d in desc]
            o['runs_differ_in'] = differ
            short = [effect_label(d, short=True) for d in desc]
            what = short[0] if not differ else 'A %s, B %s' % tuple(short)
            differ_text = 'the runs differ in %s: not an identity' % ', '.join(differ) if differ else ''
            checks = o['recorded_padj_is_bh_over_recorded_family_max_abs_difference']
            check_text = '; '.join('%s %s' % (side, 'not checked (no BH family in the run record)' if v is None else '%.1e' % v)
                                   for side, v, n in zip('AB', checks, tested_only) if n)
            C.rep.add('perturbation', 'effects_%s_method' % mod,
                      '%s perturbation effects: what each run did (table format; test and rules from the run record of the stage)' % name,
                      'A: %s. B: %s' % (effect_label(desc[0]), effect_label(desc[1])),
                      against=('the same in both runs' if not differ else 'the runs differ in %s: the rows below compare different procedures' % ', '.join(differ))
                      + '; recorded padj against BH over the recorded family, largest difference: ' + check_text)
            rec = o['recorded']
            text = '%s / %s' % (P(rec['found_again_share'][0]), P(rec['found_again_share'][1]))
            C.rep.add('perturbation', 'effects_%s_recorded' % mod,
                      '%s perturbation effects, %s: calls at BH %g (A %s, B %s) found again' % (name, what, level, N(rec['discoveries'][0]), N(rec['discoveries'][1])),
                      P(rec['found_again_share'][0]), P(rec['found_again_share'][1]),
                      against='; '.join(x for x in ('RNA calls at BH: %s' % control_text['recorded'] if 'recorded' in control_text and mod != 'rna' else '',
                                                    differ_text or 'identity 100%') if x),
                      vals=[v if v is not None else 1.0 for v in rec['found_again_share']], expect=1)
            if mod == 'rna':
                control_text['recorded'] = text
            if all(tested_only):
                bf = o['bonferroni']
                C.rep.add('perturbation', 'effects_%s_bonferroni' % mod,
                          '%s perturbation effects, %s: calls at Bonferroni %g, P times all features of the modality (A %s, B %s) found again' % (
                              name, what, level, N(bf['discoveries'][0]), N(bf['discoveries'][1])),
                          P(bf['found_again_share'][0]), P(bf['found_again_share'][1]), against=differ_text or 'identity 100%',
                          vals=[v if v is not None else 1.0 for v in bf['found_again_share']], expect=1)
            else:
                o['bonferroni'] = {'discoveries': [int(t['disc_bonferroni'].sum()) if n else None for t, n in zip(T, tested_only)]}
                C.rep.add('perturbation', 'effects_%s_bonferroni' % mod,
                          '%s perturbation effects: calls at Bonferroni %g, P times all features of the modality (A; B)' % (name, level),
                          '; '.join('no padj_bonferroni column' if v is None else N(v) for v in o['bonferroni']['discoveries']),
                          against='the tables differ in format: no comparison')
            if not have_detection:
                C.rep.unmeasured('perturbation', 'effects_%s_floor' % mod, '%s perturbation effects with the detection floor' % name, str(o['detection']))
                continue
            pr = o['discoveries_as_recorded']
            C.rep.add('perturbation', 'effects_%s_artefact' % mod,
                      '%s perturbation effects, calls at BH %g: with no detection in any control cell; detected in one cell only; below the floor of %d cells (A; B)' % (name, level, floor),
                      '; '.join('%s, %s, %s' % (P(p['no_detection_in_control_arm_share']), P(p['detected_in_one_cell_only_share']), P(p['below_floor_share'])) for p in pr),
                      against='a property of each run, not a difference; %s / %s of the table rows are at or above the floor; detection from %s' % (
                          P(pr[0]['rows_at_or_above_floor_share']), P(pr[1]['rows_at_or_above_floor_share']),
                          ' / '.join('the table' if n else 'the count matrices' for n in tested_only)))
            fl = o['floor']
            text = '%s / %s' % (P(fl['found_again_share'][0]), P(fl['found_again_share'][1]))
            extra = ''
            if is_peak:
                ka = fl['by_kind_of_peak_a']
                extra = '; A calls on identical intervals %s found again, on shifted counterparts %s, %s on peaks without a counterpart' % (
                    P(ka['identical']['found_again_share']), P(ka['shifted']['found_again_share']), P(ka['absent']['share_of_discoveries']))
            C.rep.add('perturbation', 'effects_%s_floor' % mod,
                      '%s perturbation effects, features detected in >= %d cells across the two arms: calls at BH %g (A %s, B %s) found again' % (name, floor, level, N(fl['discoveries'][0]), N(fl['discoveries'][1])),
                      P(fl['found_again_share'][0]), P(fl['found_again_share'][1]),
                      against=('RNA calls with the floor: %s' % control_text['floor'] if 'floor' in control_text and mod != 'rna' else (differ_text or 'identity 100%') + '; control for the accessibility row')
                      + '; BH is not re-adjusted within the floor (tested features only are listed)' + extra,
                      vals=[v if v is not None else 1.0 for v in fl['found_again_share']], expect=1)
            if mod == 'rna':
                control_text['floor'] = text
            e = o['effect']
            C.rep.add('perturbation', 'effects_%s_r' % mod,
                      '%s perturbation effects, features tested in both%s: correlation of the effect, all rows / rows at or above the floor in both' % (name, ' (reciprocal best-overlap peaks)' if is_peak else ''),
                      '%s / %s' % (F(e['all']['pearson']), F(e['at_or_above_floor_in_both']['pearson'])),
                      against=(differ_text or 'identity 1') + ('; identical intervals %s / %s' % (F(e['identical_intervals']['pearson']), F(e['at_or_above_floor_in_both_identical_intervals']['pearson'])) if is_peak else ''),
                      vals=[e['all']['pearson'], e['at_or_above_floor_in_both']['pearson']], expect=1)
        C._c.pop(('counts', C.A.label, mod), None)
        C._c.pop(('counts', C.B.label, mod), None)
    if targets_table:
        C.write_tsv('perturbation_effects_targets.tsv', pd.concat(targets_table, ignore_index=True))


# ---------------------------------------------------------------- driver
BLOCKS = (
    ('run', 'cells', 'Final cells', block_cells),
    ('run', 'doublets', 'Doublet calls before QC', block_doublets),
    ('run', 'clusters', 'Cluster agreement', block_clusters),
    ('run', 'peaks', 'The peak set', block_peaks),
    ('run', 'matrices', 'Gene activity and RNA matrices', block_matrices),
    ('run', 'rna_variable_genes', 'RNA variable genes', block_variable_genes),
    ('run', 'neighbours', 'Embedding neighbours', block_neighbours),
    ('run', 'graphs', 'Stored neighbour graphs', block_graphs),
    ('run', 'feature_markers', 'RNA, gene-activity and protein markers', block_feature_markers),
    ('run', 'peak_counts', 'Peak counts', block_peak_counts),
    ('run', 'peak_markers', 'Peak markers', block_peak_markers),
    ('regulatory', 'motifs', 'Motif activity', block_motifs),
    ('regulatory', 'motif_markers', 'Motif markers', block_motif_markers),
    ('regulatory', 'links', 'Peak-gene links', block_links),
    ('association', 'association', 'Association tests', block_association),
    ('perturbation', 'classes', 'Perturbation classes', block_classes),
    ('perturbation', 'effects', 'Perturbation effects', block_effects),
)


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return float(o) if math.isfinite(float(o)) else None
    return o


def write_markdown(path, doc):
    a, b = doc['labels']['a'], doc['labels']['b']
    lines = ['# %s against %s' % (a, b), '',
             'A = %s (`%s`)  ' % (a, doc['inputs']['a']), 'B = %s (`%s`)' % (b, doc['inputs']['b']), '',
             'Stages present: ' + '; '.join('%s: %s' % (s, {(True, True): 'both', (True, False): 'A only', (False, True): 'B only', (False, False): 'neither'}[tuple(v)])
                                            for s, v in doc['stages_present'].items()) + '.', '',
             'Options: ' + ', '.join('%s=%s' % (k, v) for k, v in sorted(doc['options'].items())) + '.', '',
             'Where a measure has a direction, "A -> B" asks whether an item of A is found in B, with A\'s count as the denominator. '
             'Every number, unrounded, is in `comparison.json`.', '',
             '| Stage | Measure | A -> B, or the value | B -> A | Read against |', '|---|---|---|---|---|']
    for r in doc['table']:
        lines.append('| %s | %s | %s | %s | %s |' % (r['stage'], r['measure'], r['a_to_b'], r['b_to_a'] if r['b_to_a'] is not None else '-', r['read_against'] or '-'))
    lines += ['', '## Not measured', '']
    nm = [r for r in doc['table'] if r['status'] != 'measured']
    lines += ['- %s, %s: %s' % (r['stage'], r['measure'], r['a_to_b']) for r in nm] or ['Nothing: every measure was computed.']
    if doc.get('identity_check'):
        ic = doc['identity_check']
        lines += ['', '## Identity check', '', '%d of %d values at their identity value; %d not.' % (ic['passed'], ic['checked'], len(ic['failed']))]
        lines += ['- %s: %s' % (f['id'], f['values']) for f in ic['failed']]
    lines += ['', '## Per-item tables', ''] + ['- `%s`' % f for f in doc['per_item_tables']]
    lines += ['', '## Definitions', ''] + ['- **%s**: %s' % (k, v) for k, v in doc['definitions'].items()]
    with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n')


def main():
    ap = argparse.ArgumentParser(description='Compare the final results of two multiomics count analysis runs.')
    ap.add_argument('--a', required=True, help='analysis directory of run A')
    ap.add_argument('--b', required=True, help='analysis directory of run B')
    ap.add_argument('--label-a', default='A')
    ap.add_argument('--label-b', default='B')
    ap.add_argument('--out', required=True, help='output directory (created)')
    ap.add_argument('--k', type=int, default=20, help='neighbours compared per cell')
    ap.add_argument('--k-wide', type=int, default=50, help='wider neighbour window of the other run')
    ap.add_argument('--graph-k', type=int, default=15, help='strongest neighbours compared in the stored modality graphs')
    ap.add_argument('--cluster-jaccard', type=float, default=0.8, help='least Jaccard index for two clusters to be matched')
    ap.add_argument('--marker-groups', default=None, help='cells.tsv column the marker groups come from (default: wnn_leiden, else rna, atac, protein)')
    ap.add_argument('--top-markers', type=int, default=100)
    ap.add_argument('--marker-pool', type=int, default=500)
    ap.add_argument('--top-motifs', type=int, default=20)
    ap.add_argument('--motif-pool', type=int, default=50)
    ap.add_argument('--top-variable-motifs', type=int, default=50)
    ap.add_argument('--top-pairs', type=int, default=100, help='association pairs ranked by P')
    ap.add_argument('--bh-links', type=float, default=0.05)
    ap.add_argument('--bh-effects', type=float, default=0.05, help='BH level for the perturbation effect tables')
    ap.add_argument('--bh-association', type=float, default=None, help='BH level for association discoveries (default: the level the stage recorded)')
    ap.add_argument('--detection-floor', type=int, default=10, help='least number of cells with a nonzero count across the two arms')
    ap.add_argument('--min-group-cells', type=int, default=20, help='least cells for a group in the fixed-labelling motif comparisons')
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--expect-identity', action='store_true', help='fail unless every measure is at its identity value')
    opt = ap.parse_args()
    warnings.filterwarnings('ignore', category=RuntimeWarning)  # all-missing columns give NaN, handled below
    if opt.label_a == opt.label_b:
        opt.label_b = opt.label_b + ' (B)'
        opt.label_a = opt.label_a + ' (A)'
    os.makedirs(opt.out, exist_ok=True)
    A, B = Run(opt.a, opt.label_a), Run(opt.b, opt.label_b)
    for r in (A, B):
        if not os.path.isdir(r.root):
            sys.exit('not a directory: %s' % r.root)
    C = Context(A, B, opt, opt.out)
    failed = False
    present = {s: [os.path.isdir(os.path.join(r.root, s)) for r in (A, B)] for s in ('run', 'regulatory', 'association', 'perturbation')}
    for stage, have in present.items():
        if not all(have):
            C.rep.unmeasured(stage, 'stage_' + stage, 'The %s stage' % stage,
                             'not present in ' + ' and '.join(r.label for r, h in zip((A, B), have) if not h))
    for stage, key, title, fn in BLOCKS:
        if not all(present[stage]):
            continue
        print('[%s] %s' % (stage, title), flush=True)
        try:
            fn(C)
        except Missing as e:
            C.rep.unmeasured(stage, key, title, 'not present: %s' % e)
        except Exception as e:  # reported, and the remaining measures still run
            traceback.print_exc()
            failed = True
            C.rep.unmeasured(stage, key, title, 'failed: %s: %s' % (type(e).__name__, e), status='failed')
    marker_rows = C._c.get('marker_table_rows', ('ok', []))[1]
    if marker_rows:
        C.write_tsv('markers_per_cluster.tsv', pd.DataFrame(marker_rows))
    C.drop_counts()
    A.close()
    B.close()
    options = {k: v for k, v in vars(opt).items() if k not in ('a', 'b', 'out', 'label_a', 'label_b', 'threads', 'expect_identity')}
    options['marker_groups'] = C.res['run'].get('marker_groups', opt.marker_groups)
    doc = {'format_version': FORMAT_VERSION, 'labels': {'a': opt.label_a, 'b': opt.label_b}, 'inputs': {'a': opt.a, 'b': opt.b},
           'stages_present': present,
           'options': options, 'definitions': DEFINITIONS, 'table': C.rep.rows, 'results': C.res, 'per_item_tables': sorted(C.tsv_files)}
    if opt.expect_identity:
        bad, checked = [], 0
        for r in C.rep.rows:
            if r['identity_values'] is None:
                continue
            checked += len(r['identity_values'])
            if any(v is None or abs(v - r['identity_expected']) > 1e-9 for v in r['identity_values']):
                bad.append({'id': r['id'], 'values': r['identity_values'], 'expected': r['identity_expected']})
        unmeasured = [r['id'] for r in C.rep.rows if r['status'] != 'measured']
        doc['identity_check'] = {'checked': checked, 'passed': checked - sum(sum(1 for v in f['values'] if v is None or abs(v - f['expected']) > 1e-9) for f in bad),
                                 'failed': bad, 'rows_not_measured': unmeasured, 'tolerance': 1e-9}
    doc['table'].sort(key=lambda r: list(present).index(r['stage']))  # stable: rows keep their order within a stage
    doc = clean(doc)
    with open(os.path.join(opt.out, 'comparison.json'), 'w') as f:
        json.dump(doc, f, indent=1, sort_keys=False)
        f.write('\n')
    write_markdown(os.path.join(opt.out, 'comparison.md'), doc)
    print('wrote %s' % os.path.join(opt.out, 'comparison.json'))
    if opt.expect_identity:
        ic = doc['identity_check']
        print('identity check: %d of %d values at identity' % (ic['passed'], ic['checked']))
        for f in ic['failed']:
            print('  not at identity: %s %s' % (f['id'], f['values']))
        if ic['failed']:
            sys.exit(1)
    if failed:
        sys.exit(2)


if __name__ == '__main__':
    main()
