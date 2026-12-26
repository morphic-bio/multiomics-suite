#!/usr/bin/env python
"""Writes analysis/tests/python/snapatac2_compat/: a small made-up fragment file with its annotation, and
what SnapATAC2 2.8.0 returns for it with every function at its defaults. The test `snapatac2_compat`
(analysis/tests/python/test_snapatac2_compat.py) runs the library on the same inputs.

Inputs (constructed here, seeded): three sequences (two chromosomes and chrM, listed out of byte order),
47 transcripts of 30 genes on both strands (two genes share a name across chromosomes, one transcript is on a
sequence outside the table), 76 barcodes: 64 with 1,120 to 1,320 fragments around transcript starts (three
groups of cells with their own open regions), 6 between 300 and 800 fragments, 4 below 200, 2 with fragments
spread evenly (low TSS enrichment); duplicate counts up to 4, mitochondrial fragments, fragments on a
sequence outside the table, three lines of zero length.

usage: make_reference.py OUT_DIR
"""
import gzip
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp
import snapatac2 as snap

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
rs = np.random.RandomState(20261013)

# ---- sequences and annotation -----------------------------------------------------------------------------
sizes = {"chr2": 100000, "chrM": 16000, "chr1": 150000}
with open(out / "chrom_sizes.tsv", "w") as f:
    for k, v in sizes.items():
        f.write(f"{k}\t{v}\n")
genes = []
tss_sites = []
with open(out / "genes.gtf", "w") as f:
    f.write("#!made-up annotation for the test snapatac2_compat\n")
    gid = 0
    for chrom, n_genes in (("chr1", 17), ("chr2", 11)):
        starts = np.sort(rs.choice(np.arange(3000, sizes[chrom] - 9000, 500), n_genes, replace=False))
        for s in starts:
            gid += 1
            strand = "+" if rs.rand() < 0.5 else "-"
            length = int(rs.randint(800, 6000))
            name = f"GENE{gid}" if gid != 25 else "GENE3"      # a name used on both chromosomes
            n_tx = int(rs.randint(1, 4))
            f.write(f"{chrom}\ttoy\tgene\t{s + 1}\t{s + length}\t.\t{strand}\t.\tgene_id \"ID{gid}\"; gene_name \"{name}\";\n")
            for t in range(n_tx):
                a = int(s + (0 if t == 0 else rs.randint(0, 3) * 150))
                b = int(s + length - (0 if t < 2 else rs.randint(0, 3) * 100))
                f.write(f"{chrom}\ttoy\ttranscript\t{a + 1}\t{b}\t.\t{strand}\t.\tgene_id \"ID{gid}\"; transcript_id \"TX{gid}.{t + 1}\"; gene_name \"{name}\";\n")
                tss_sites.append((chrom, a if strand == "+" else b - 1))
            genes.append(name)
    f.write("chrM\ttoy\tgene\t1001\t3000\t.\t+\t.\tgene_id \"IDM\"; gene_name \"GENEM\";\n")
    f.write("chrM\ttoy\ttranscript\t1001\t3000\t.\t+\t.\tgene_id \"IDM\"; transcript_id \"TXM.1\"; gene_name \"GENEM\";\n")
    f.write("chrUn\ttoy\tgene\t501\t2500\t.\t-\t.\tgene_id \"IDU\"; gene_name \"GENEU\";\n")
    f.write("chrUn\ttoy\ttranscript\t501\t2500\t.\t-\t.\tgene_id \"IDU\"; transcript_id \"TXU.1\"; gene_name \"GENEU\";\n")

# ---- fragments --------------------------------------------------------------------------------------------
sites = sorted(set(tss_sites))
site_group = rs.randint(0, 4, len(sites))     # 0: open in every group; 1-3: open in one group
rows = []
cells, group_of = [], {}


def fragment(chrom, centre, spread):
    start = int(max(0, centre + rs.normal(0, spread) - 60))
    length = int(rs.choice([45, 80, 120, 160, 190, 240, 380, 560], p=[0.1, 0.2, 0.2, 0.15, 0.1, 0.1, 0.1, 0.05]) + rs.randint(0, 20))
    end = min(start + length, sizes[chrom])
    return chrom, start, max(end, start + 1)


def add_cell(name, n, group, structured=True):
    cells.append(name)
    for _ in range(n):
        u = rs.rand()
        if u < 0.04:
            c, s, e = fragment("chrM", rs.randint(200, 15000), 50)
        elif u < 0.06:
            c, s, e = "chrUn", int(rs.randint(0, 4000)), 0
            e = s + 100
        elif structured and u < 0.72:
            while True:
                k = rs.randint(0, len(sites))
                if site_group[k] == 0 or site_group[k] == group:
                    break
            c, s, e = fragment(sites[k][0], sites[k][1], 70)
        else:
            chrom = "chr1" if rs.rand() < 0.6 else "chr2"
            c, s, e = fragment(chrom, rs.randint(100, sizes[chrom] - 700), 1)
        rows.append((c, s, e, name, int(rs.choice([1, 1, 1, 2, 3, 4]))))


i = 0
for g in (1, 2, 3):
    for _ in range(22 if g < 3 else 20):
        name = f"c{i:02d}"
        add_cell(name, int(rs.randint(1120, 1320)), g)
        group_of[name] = f"g{g}"
        i += 1
for _ in range(6):
    add_cell(f"c{i:02d}", int(rs.randint(300, 800)), 1); i += 1
for _ in range(4):
    add_cell(f"c{i:02d}", int(rs.randint(40, 190)), 2); i += 1
for _ in range(2):
    add_cell(f"c{i:02d}", int(rs.randint(1300, 1500)), 3, structured=False); i += 1
rows += [("chr1", 5000, 5000, "c00", 1), ("chr1", 7000, 7000, "c01", 1), ("chr2", 900, 900, "c02", 2)]   # zero length
rows.append(("chr1", 123, 400, "not_a_cell", 1))
rows.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
with gzip.open(out / "fragments.tsv.gz", "wt", compresslevel=9) as f:
    for r in rows:
        f.write("\t".join(str(x) for x in r) + "\n")
order = list(rs.permutation(len(cells)))
input_cells = [cells[k] for k in order] + ["c99"]          # the whitelist in another order, with a barcode that has no line
(out / "input_cells.txt").write_text("\n".join(input_cells) + "\n")

# ---- SnapATAC2 ---------------------------------------------------------------------------------------------
rec = {"snapatac2": snap.__version__, "fragment_lines": len(rows), "input_cells": len(input_cells)}
atac = snap.pp.import_fragments(str(out / "fragments.tsv.gz"), chrom_sizes=sizes, sorted_by_barcode=False, whitelist=input_cells, n_jobs=1)
snap.metrics.tsse(atac, str(out / "genes.gtf"), n_jobs=1)
snap.metrics.frag_size_distr(atac, n_jobs=1)
imported = list(atac.obs_names)
obs = atac.obs.copy()
np.savetxt(out / "tss_profile.tsv", np.asarray(atac.uns["TSS_profile"]), fmt="%d")
np.savetxt(out / "fragment_size_distribution.tsv", np.asarray(atac.uns["frag_size_distr"]), fmt="%d")
rec["library_tsse"] = repr(float(atac.uns["library_tsse"]))
rec["frac_overlap_TSS"] = repr(float(atac.uns["frac_overlap_TSS"]))
snap.pp.filter_cells(atac, n_jobs=1)
kept_set = set(atac.obs_names)
q = pd.DataFrame({"barcode": imported, "n_fragment": np.asarray(obs["n_fragment"]), "frac_dup": np.asarray(obs["frac_dup"]),
                  "frac_mito": np.asarray(obs["frac_mito"]), "tsse": np.asarray(obs["tsse"])})
q["pass"] = q["barcode"].isin(kept_set).astype(int)
q.to_csv(out / "qc.tsv", sep="\t", index=False, float_format="%.17g")
# the later steps on the kept cells in the order of the input cells, as the reference chain orders them
kept = [c for c in input_cells if c in kept_set]
atac = atac[kept].copy()
(out / "cells_kept.txt").write_text("\n".join(kept) + "\n")
rec["imported"] = len(imported)
rec["kept"] = len(kept)

snap.pp.add_tile_matrix(atac, n_jobs=1)
snap.pp.select_features(atac, n_jobs=1)
selected = np.asarray(atac.var["selected"]).astype(bool)
np.savetxt(out / "selected_tiles.txt", np.flatnonzero(selected), fmt="%d")
rec["tiles"] = int(atac.n_vars)
rec["tiles_selected"] = int(selected.sum())
snap.tl.spectral(atac, random_state=3)
emb = np.asarray(atac.obsm["X_spectral"], dtype=np.float64)
pd.DataFrame(emb).to_csv(out / "spectral_embedding.tsv", sep="\t", header=False, index=False, float_format="%.17g")
np.savetxt(out / "spectral_eigenvalues.tsv", np.asarray(atac.uns["spectral_eigenvalue"]), fmt="%.17g")
rec["spectral_components"] = int(emb.shape[1])
snap.pp.knn(atac)
adj = sp.csr_matrix(atac.obsp["distances"])
assert set(np.diff(adj.indptr).tolist()) == {50} and adj.has_sorted_indices
np.savetxt(out / "knn_indices.tsv", adj.indices.reshape(len(kept), 50), fmt="%d", delimiter="\t")
np.savetxt(out / "knn_dist.tsv", adj.data.reshape(len(kept), 50), fmt="%.17g", delimiter="\t")

gm = snap.pp.make_gene_matrix(atac, str(out / "genes.gtf"))
g = sp.coo_matrix(gm.X)
(out / "gene_names.txt").write_text("\n".join(gm.var_names) + "\n")
o = np.lexsort((g.col, g.row))
pd.DataFrame({"cell": g.row[o], "gene": g.col[o], "value": g.data[o]}).to_csv(out / "gene_matrix.tsv", sep="\t", index=False)

groups = [group_of[c] for c in kept]
pd.DataFrame({"barcode": kept, "cluster": groups}).to_csv(out / "groups.tsv", sep="\t", index=False)
peaks = snap.tl.macs3(atac, groupby=groups, n_jobs=1, inplace=False)
(out / "macs3").mkdir(exist_ok=True)
rec["macs3_calls"] = {}
for name, df in peaks.items():
    df = df if isinstance(df, pd.DataFrame) else df.to_pandas()
    df.to_csv(out / "macs3" / f"group_{name}.tsv", sep="\t", index=False, float_format="%.17g")
    rec["macs3_calls"][name] = int(len(df))
merged = snap.tl.merge_peaks({k: (v if isinstance(v, pl.DataFrame) else pl.from_pandas(v)) for k, v in peaks.items()}, sizes)
mp = merged.to_pandas()
mp[["Peaks"] + sorted(c for c in mp.columns if c != "Peaks")].to_csv(out / "merged_peaks.tsv", sep="\t", index=False)
rec["merged_peaks"] = int(len(mp))
pm = snap.pp.make_peak_matrix(atac, use_rep=merged["Peaks"])
p = sp.coo_matrix(pm.X)
o = np.lexsort((p.col, p.row))
pd.DataFrame({"cell": p.row[o], "peak": p.col[o], "value": p.data[o]}).to_csv(out / "peak_matrix.tsv", sep="\t", index=False)

# a second modality for multi_spectral: made-up log-normalized values, 64 cells x 40 features
other = np.zeros((len(kept), 40), dtype=np.float32)
for r_, c in enumerate(kept):
    gidx = int(group_of[c][1]) - 1
    lam = np.where((np.arange(40) % 3) == gidx, 2.5, 0.4)
    other[r_] = np.log1p(rs.poisson(lam)).astype(np.float32)
other[:, 39] = np.float32(0.5)      # a feature every cell has
other[:, 38] = 0                    # a feature no cell has
om = sp.coo_matrix(sp.csr_matrix(other))
o = np.lexsort((om.col, om.row))
pd.DataFrame({"cell": om.row[o], "feature": om.col[o], "value": om.data[o]}).to_csv(out / "other_modality.tsv", sep="\t", index=False, float_format="%.9g")
tile = sp.csr_matrix(atac.X)[:, selected].tocsr()
jev, jemb = snap.tl.multi_spectral([ad.AnnData(X=sp.csr_matrix(other)), ad.AnnData(X=tile)], features=None, random_state=3)
pd.DataFrame(np.asarray(jemb, dtype=np.float64)).to_csv(out / "joint_embedding.tsv", sep="\t", header=False, index=False, float_format="%.17g")
np.savetxt(out / "joint_eigenvalues.tsv", np.asarray(jev, dtype=np.float64), fmt="%.17g")
rec["joint_components"] = int(np.asarray(jemb).shape[1])
(out / "reference.json").write_text(json.dumps(rec, indent=1) + "\n")
print(json.dumps(rec, indent=1))
