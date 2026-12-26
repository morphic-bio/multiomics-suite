#!/usr/bin/env python
"""Three behaviours of SnapATAC2 2.8.0 that its own source leaves to its dependencies, settled through
its public interface on small made-up inputs:
  (a) make_gene_matrix when two transcripts have the same region;
  (b) merge_peaks: are windows that touch without overlapping one cluster; which of two equal P values wins;
  (c) knn (k-d tree): which cells are kept when several are at exactly the same distance at the k-th place.
usage: blackbox_points.py OUT_DIR
"""
import gzip
import json
import os
import sys
from pathlib import Path

import numpy as np
import polars as pl
import scipy.sparse as sp
import snapatac2 as snap

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
res = {"snapatac2": snap.__version__}

# ---------------------------------------------------------------------------------------------------------
# (a) gene matrix: transcripts with identical regions
# ---------------------------------------------------------------------------------------------------------
chrom_sizes = {"chrA": 100000, "chrB": 50000}
gtf = out / "toy.gtf"
tx = [
    # chrom, start(1-based), end, strand, gene, transcript
    ("chrA", 10001, 12000, "+", "G1", "T1"),
    ("chrA", 10001, 12000, "+", "G2", "T2"),   # same region as T1, another gene
    ("chrA", 20001, 21000, "+", "G3", "T3"),
    ("chrA", 30001, 31000, "-", "G4", "T4"),
    ("chrA", 30001, 31000, "-", "G4", "T5"),   # same region, same gene
    ("chrA", 40001, 41000, "+", "G5", "T6"),
    ("chrA", 40501, 42000, "+", "G5", "T7"),   # overlapping transcript of the same gene
    ("chrB", 5001, 6000, "-", "G6", "T8"),
    ("chrA", 60001, 60001, "+", "G7", "T9"),   # one-base transcript
    ("chrA", 1001, 1500, "+", "G8", "T10"),    # upstream window cut at the sequence start
    ("chrA", 99001, 99900, "-", "G9", "T11"),  # upstream window past the sequence end
]
with open(gtf, "w") as f:
    for c, s, e, st, g, t in tx:
        f.write(f"{c}\ttoy\tgene\t{s}\t{e}\t.\t{st}\t.\tgene_id \"{g}_id\"; gene_name \"{g}\";\n")
        f.write(f"{c}\ttoy\ttranscript\t{s}\t{e}\t.\t{st}\t.\tgene_id \"{g}_id\"; transcript_id \"{t}\"; gene_name \"{g}\"; transcript_name \"{t}n\";\n")
frag = out / "toy_fragments.tsv.gz"
rows = []
def add(c, s, e, bc, n=1):
    rows.append((c, s, e, bc, n))
# cell c1: fragments placed to tell the regions apart
add("chrA", 10100, 10200, "c1")       # in T1/T2
add("chrA", 10300, 10400, "c1")       # in T1/T2
add("chrA", 20100, 20200, "c1")       # in T3
add("chrA", 30100, 30200, "c1")       # in T4/T5
add("chrA", 40100, 40200, "c1")       # T6 only
add("chrA", 41500, 41600, "c1")       # T7 only
add("chrA", 41600, 41700, "c1")       # T7 only
add("chrA", 40600, 40700, "c1")       # T6 and T7
add("chrB", 5100, 5200, "c1")         # T8
add("chrA", 7990, 8001, "c1")         # last base 8000 = T1 window start 10000-2000: start 7990 out, end-1 8000 in
add("chrA", 7900, 8000, "c1")         # end-1 = 7999: out
add("chrA", 11998, 12050, "c1")       # start 11998 in ( < 11999 ), end-1 out
add("chrA", 11999, 12050, "c1")       # start 11999: the last base of T1 (1-based 12000) is position 11999
add("chrA", 31000, 31050, "c1")       # T4 reverse: region end = 30999 + 2000 = 32999 (exclusive)
add("chrA", 32998, 33050, "c1")       # start 32998 in
add("chrA", 32999, 33050, "c1")       # start 32999 out if end is exclusive at 32999
add("chrA", 30000, 30050, "c1")       # start = left 30000 in
add("chrA", 29990, 30000, "c1")       # end-1 = 29999 out
add("chrA", 60000, 60010, "c1")       # T9: region [58000, 60000): start 60000 out
add("chrA", 59990, 60000, "c1")       # end-1 59999 in
add("chrA", 10, 20, "c1")             # T10 window [0, 1499)
add("chrA", 99950, 99990, "c1")       # T11: [99000, 99899+2000)
# cell c2: only T2-region fragments and T3
add("chrA", 10500, 10600, "c2")
add("chrA", 20300, 20400, "c2")
add("chrA", 20500, 20600, "c2")
rows.sort(key=lambda r: (r[0], r[1], r[2]))
with gzip.open(frag, "wt") as f:
    for r in rows:
        f.write("\t".join(str(x) for x in r) + "\n")
ad = snap.pp.import_fragments(str(frag), chrom_sizes=chrom_sizes, sorted_by_barcode=False, min_num_fragments=0)
gm = snap.pp.make_gene_matrix(ad, str(gtf))
X = sp.csr_matrix(gm.X).toarray()
res["gene_matrix"] = {"cells": list(ad.obs_names), "genes": list(gm.var_names), "X": X.tolist()}
tm = snap.pp.make_gene_matrix(ad, str(gtf), id_type="transcript")
res["transcript_matrix"] = {"transcripts": list(tm.var_names), "X": sp.csr_matrix(tm.X).toarray().tolist()}

# ---------------------------------------------------------------------------------------------------------
# (b) merge_peaks
# ---------------------------------------------------------------------------------------------------------
def peaks_df(rows):
    # rows: (chrom, start, end, p, summit_offset)
    return pl.DataFrame({
        "chrom": [r[0] for r in rows],
        "start": pl.Series([r[1] for r in rows], dtype=pl.UInt64),
        "end": pl.Series([r[2] for r in rows], dtype=pl.UInt64),
        "name": ["." for _ in rows],
        "score": pl.Series([100 for _ in rows], dtype=pl.UInt16),
        "strand": ["." for _ in rows],
        "signal_value": [5.0 for _ in rows],
        "p_value": [float(r[3]) for r in rows],
        "q_value": [1.0 for _ in rows],
        "peak": pl.Series([r[4] for r in rows], dtype=pl.UInt64),
    })

cs = {"chr1": 1000000, "chr10": 1000000, "chr2": 1000000, "chrX": 3000}
cases = {}
# touching windows: summits 501 apart; the left one has the lower P
cases["touching_left_lower"] = {"g": [("chr1", 10000, 10400, 3.0, 100), ("chr1", 10501, 10900, 9.0, 100)]}
# one base between the windows: summits 502 apart
cases["gap_one_base_left_lower"] = {"g": [("chr1", 10000, 10400, 3.0, 100), ("chr1", 10502, 10900, 9.0, 100)]}
# overlapping by one base: summits 500 apart
cases["overlap_one_base_left_lower"] = {"g": [("chr1", 10000, 10400, 3.0, 100), ("chr1", 10500, 10900, 9.0, 100)]}
# three windows A-B overlap, B-C overlap, A-C not; B best
cases["chain_middle_best"] = {"g": [("chr1", 10000, 10400, 3.0, 100), ("chr1", 10300, 10700, 9.0, 100), ("chr1", 10600, 11000, 5.0, 100)]}
# chain, B worst: A and C kept; order by decreasing P within the cluster?
cases["chain_middle_worst"] = {"g": [("chr1", 10000, 10400, 3.0, 100), ("chr1", 10300, 10700, 1.0, 100), ("chr1", 10600, 11000, 5.0, 100)]}
# equal P, overlapping: which is kept
cases["equal_p_overlap"] = {"g": [("chr1", 10000, 10400, 4.0, 100), ("chr1", 10100, 10500, 4.0, 100)]}
cases["equal_p_three"] = {"g": [("chr1", 10000, 10400, 4.0, 100), ("chr1", 10100, 10500, 4.0, 100), ("chr1", 10200, 10600, 4.0, 100)]}
# identical windows from two groups with different P
cases["two_groups_same_window"] = {"a": [("chr1", 10000, 10400, 4.0, 100)], "b": [("chr1", 10050, 10300, 6.0, 50)]}
# chromosome order and clipping; summit near the start and near the end of chrX (size 3000)
cases["order_and_clip"] = {"g": [("chr2", 500, 900, 4.0, 100), ("chr10", 500, 900, 4.0, 100), ("chr1", 500, 900, 4.0, 100),
                                 ("chrX", 0, 300, 4.0, 100), ("chrX", 2700, 3000, 4.0, 200), ("chr1", 100, 300, 2.0, 0)]}
# same start, different end cannot happen (fixed width); same window twice in one group with different P
cases["same_window_twice"] = {"g": [("chr1", 10000, 10400, 4.0, 100), ("chr1", 10050, 10400, 7.0, 50), ("chr1", 10300, 10700, 6.0, 100)]}
res["merge_peaks"] = {}
for name, groups in cases.items():
    dfs = {k: peaks_df(v) for k, v in groups.items()}
    m = snap.tl.merge_peaks(dfs, cs)
    res["merge_peaks"][name] = {"input": {k: [list(x) for x in v] for k, v in groups.items()},
                                "peaks": m["Peaks"].to_list(),
                                "columns": {c: m[c].to_list() for c in m.columns if c != "Peaks"}}

# ---------------------------------------------------------------------------------------------------------
# (c) k-d tree ties
# ---------------------------------------------------------------------------------------------------------
rng = np.random.RandomState(7)
tie_cases = {}
# integer lattice points in 2-D, many exact ties
pts = rng.randint(0, 6, size=(60, 2)).astype(np.float64)
tie_cases["lattice2d_60"] = pts
pts3 = rng.randint(0, 4, size=(200, 3)).astype(np.float64)
tie_cases["lattice3d_200"] = pts3
line = np.arange(21, dtype=np.float64).reshape(-1, 1)
tie_cases["line_21"] = line
shuf = rng.permutation(31).astype(np.float64).reshape(-1, 1)
tie_cases["line_shuffled_31"] = shuf
res["knn_ties"] = {}
for name, p in tie_cases.items():
    for k in (1, 2, 3, 5):
        adj = sp.csr_matrix(snap.pp.knn(p, n_neighbors=k, inplace=False))
        np.save(out / f"knn_{name}_k{k}_indptr.npy", adj.indptr)
        np.save(out / f"knn_{name}_k{k}_indices.npy", adj.indices)
        np.save(out / f"knn_{name}_k{k}_data.npy", adj.data)
    np.save(out / f"knn_{name}_points.npy", p)
    res["knn_ties"][name] = {"n": int(p.shape[0]), "d": int(p.shape[1])}
(out / "blackbox_points.json").write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps({k: res[k] for k in ("gene_matrix", "transcript_matrix", "merge_peaks")}, indent=1))
