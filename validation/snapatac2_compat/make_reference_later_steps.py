#!/usr/bin/env python
"""Writes analysis/tests/python/snapatac2_later_steps/: what SnapATAC2 2.8.0 returns, every function at its
defaults, for the steps the commands reach through --doublet-compat snapatac2 and --atac-marker-compat snapatac2
(run) and --enrichment-compat snapatac2 (regulatory). The test `snapatac2_later_steps`
(analysis/tests/python/test_snapatac2_later_steps.py) runs the commands on the same inputs with the same seed.

The run stage, on the inputs analysis/tests/python/snapatac2_later_inputs.py derives from the made-up fragment
file of analysis/tests/python/snapatac2_compat/ and the made-up RNA counts of analysis/tests/python/snapatac2_run/
(the same cells, and ten more that have the fragments and counts of two cells of different groups each: real
doublets, which the made-up file lacks), with its annotation, in the order of the Python reference chain:
import_fragments, metrics.tsse, filter_cells, the cells put in the order of the input, add_tile_matrix,
select_features, pp.scrublet(features = the selected tiles, random_state = seed), pp.filter_doublets; then on the
kept cells tl.spectral, pp.knn, tl.leiden, tl.macs3 per cluster, tl.merge_peaks, pp.make_peak_matrix, the joint
step (highly_variable_genes(seurat_v3), normalize_total(1e4), log1p, tl.multi_spectral, pp.knn, tl.leiden) and
tl.marker_regions for the joint clusters and for the ATAC clusters (at the default pvalue and at 0.2: with two or
three groups no z-score reaches the default). The doublet step once more with the cells in byte order of their
barcodes (the order of the object import_fragments makes). The gene matrix (pp.make_gene_matrix) prepared as the
reference chain prepares it for its marker table, scanpy's filter_genes(min_cells), normalize_total and log1p, and
rank_genes_groups by joint cluster; min_cells is chosen here so that the filter leaves genes out.

The regulatory command: made-up count matrices (motifs.jaspar), the conversion of the reference chain to a MEME
file with six-decimal probabilities, and tl.motif_enrichment of the region groups of
analysis/tests/python/snapatac2_steps/motifs/ on its genome; the same with the probabilities at full precision.

usage: make_reference_later_steps.py SNAPATAC2_COMPAT_DIR SNAPATAC2_RUN_DIR SNAPATAC2_STEPS_DIR OUT_DIR [SEED]
"""
import importlib.metadata as md
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import snapatac2 as snap

src, run_dir, steps_dir, out = (Path(a) for a in sys.argv[1:5])
SEED = int(sys.argv[5]) if len(sys.argv) > 5 else 1
out.mkdir(parents=True, exist_ok=True)
G17 = "%.17g"
run_reference = json.loads((run_dir / "reference.json").read_text())
N_GENES, N_TOP = run_reference["n_genes"], run_reference["n_top_genes"]

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "analysis" / "tests" / "python"))
from snapatac2_later_inputs import later_inputs  # noqa: E402

work = out / "_work"
cells, counts, doublet_pairs = later_inputs(src, run_dir, N_GENES, work)
sizes = {}
for line in (src / "chrom_sizes.tsv").read_text().splitlines():
    name, length = line.split("\t")
    sizes[name] = int(length)
genes = [f"gene{j}" for j in range(N_GENES)]

# ---- the chain up to the doublet step -------------------------------------------------------------------------------
atac = snap.pp.import_fragments(str(work / "fragments.tsv.gz"), chrom_sizes=sizes, sorted_by_barcode=False, whitelist=cells)
snap.metrics.tsse(atac, str(src / "genes.gtf"))
snap.pp.filter_cells(atac)
passing_set = set(atac.obs_names)
passing = [c for c in cells if c in passing_set]
(out / "cells_passing.txt").write_text("\n".join(passing) + "\n")
imported = atac.copy()                      # the object as import_fragments orders it: byte order of the barcodes
assert list(imported.obs_names) == sorted(passing)
atac = atac[passing].copy()
snap.pp.add_tile_matrix(atac)
snap.pp.select_features(atac)
selected = np.asarray(atac.var["selected"]).astype(bool)
np.savetxt(out / "selected_tiles.txt", np.flatnonzero(selected), fmt="%d")


def doublet_step(a, name):
    snap.pp.scrublet(a, features=selected, random_state=SEED)
    probability = np.asarray(a.obs["doublet_probability"])
    score = np.asarray(a.obs["doublet_score"])
    simulated = np.asarray(a.uns["scrublet_sim_doublet_score"])
    pd.DataFrame({"barcode": list(a.obs_names), "doublet_score": score, "doublet_probability": probability}).to_csv(
        out / f"doublets_{name}.tsv", sep="\t", index=False, float_format=G17)
    np.savetxt(out / f"doublets_{name}_simulated.tsv", simulated, fmt=G17)
    n = a.n_obs
    np.random.seed(SEED)
    pairs = np.random.randint(0, n, size=(int(n * 2.0), 2))
    called = [c for c, v in zip(a.obs_names, probability) if v > 0.5]
    return {"cells": int(n), "simulated": int(len(simulated)), "pairs_of_a_cell_with_itself": int((pairs[:, 0] == pairs[:, 1]).sum()),
            "calls": int((probability > 0.5).sum()), "calls_among_the_added_cells": int(sum(c.startswith("d") for c in called)),
            "closest_probability_to_the_threshold": float(np.abs(probability - 0.5).min()),
            "distinct_scores": int(len(np.unique(np.concatenate([score, simulated]))))}


record_input = doublet_step(atac, "input_order")
snap.pp.filter_doublets(atac)
kept = list(atac.obs_names)
(out / "cells_kept.txt").write_text("\n".join(kept) + "\n")
snap.pp.add_tile_matrix(imported)
snap.pp.select_features(imported)
assert np.array_equal(np.asarray(imported.var["selected"]).astype(bool), selected)
record_barcodes = doublet_step(imported, "barcode_order")
snap.pp.filter_doublets(imported)
(out / "cells_kept_barcode_order.txt").write_text("\n".join(c for c in passing if c in set(imported.obs_names)) + "\n")

# ---- the chain on the kept cells ------------------------------------------------------------------------------------
rna = ad.AnnData(X=counts, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes))[kept].copy()
tile = sp.csr_matrix(atac.X)
snap.tl.spectral(atac, random_state=SEED)
snap.pp.knn(atac, random_state=SEED)
lab = np.asarray(snap.tl.leiden(atac, random_state=SEED, inplace=False)).astype(str)
atac.obs["leiden"] = pd.Categorical(lab)
pd.DataFrame({"barcode": kept, "cluster": lab}).to_csv(out / "atac_clusters.tsv", sep="\t", index=False)
snap.tl.macs3(atac, groupby="leiden", n_jobs=1)
merged = snap.tl.merge_peaks(atac.uns["macs3"], sizes).to_pandas()
(out / "merged_peaks.txt").write_text("\n".join(merged["Peaks"]) + "\n")
peak_mat = snap.pp.make_peak_matrix(atac, use_rep=merged["Peaks"])
assert list(peak_mat.var_names) == list(merged["Peaks"]) and list(peak_mat.obs_names) == kept
rna_j = ad.AnnData(X=rna.X.copy(), obs=pd.DataFrame(index=kept), var=pd.DataFrame(index=genes))
sc.pp.highly_variable_genes(rna_j, flavor="seurat_v3", n_top_genes=N_TOP)
rna_j = rna_j[:, rna_j.var.highly_variable].copy()
sc.pp.normalize_total(rna_j, target_sum=1e4)
sc.pp.log1p(rna_j)
atac_j = ad.AnnData(X=tile[:, selected].copy(), obs=pd.DataFrame(index=kept))
evals, emb = snap.tl.multi_spectral([rna_j, atac_j], features=None, random_state=SEED)
joint = ad.AnnData(X=sp.csr_matrix((len(kept), 1), dtype=np.float32), obs=pd.DataFrame(index=kept))
joint.obsm["X_joint"] = np.asarray(emb)
snap.pp.knn(joint, use_rep="X_joint", random_state=SEED)
jlab = np.asarray(snap.tl.leiden(joint, random_state=SEED, inplace=False)).astype(str)
pd.DataFrame({"barcode": kept, "cluster": jlab}).to_csv(out / "joint_clusters.tsv", sep="\t", index=False)

# ---- the gene matrix as the chain prepares it, and its marker table ---------------------------------------------------
gene_matrix = snap.pp.make_gene_matrix(atac, str(src / "genes.gtf"))
cells_with = np.diff(sp.csc_matrix(gene_matrix.X).indptr)
# the smallest number of cells that leaves out a gene with counts as well, and keeps some genes
GENE_MIN_CELLS = next(int(c) for c in np.unique(cells_with) if c > 0 and 0 < (cells_with >= c).sum() < (cells_with > 0).sum())
sc.pp.filter_genes(gene_matrix, min_cells=GENE_MIN_CELLS)
assert 0 < gene_matrix.n_vars < len(cells_with)
sc.pp.normalize_total(gene_matrix)
sc.pp.log1p(gene_matrix)
(out / "gene_matrix_genes.txt").write_text("\n".join(gene_matrix.var_names) + "\n")
gene_matrix.obs["joint"] = pd.Categorical(jlab)
sc.tl.rank_genes_groups(gene_matrix, "joint", key_added="rank")
names = pd.DataFrame(gene_matrix.uns["rank"]["names"])
rows = []
for g in names.columns:
    d = pd.DataFrame({"group": g, "feature": names[g].to_numpy()})
    for f in ("scores", "logfoldchanges", "pvals", "pvals_adj"):
        d[f] = pd.DataFrame(gene_matrix.uns["rank"][f])[g].to_numpy()
    rows.append(d)
pd.concat(rows, ignore_index=True).to_csv(out / "gene_matrix_markers_by_joint.tsv", sep="\t", index=False, float_format="%.9g")

# ---- marker regions, both groupings ----------------------------------------------------------------------------------
peak_mat.obs["joint"] = jlab
peak_mat.obs["atac"] = lab
marker_rows = {}
for grouping in ("joint", "atac"):
    for pvalue, tag in ((0.01, "default"), (0.2, "p0.2")):
        mr = snap.tl.marker_regions(peak_mat, groupby=grouping, pvalue=pvalue)
        rows = [(str(g), str(p)) for g, ps in mr.items() for p in list(ps)]
        pd.DataFrame(rows, columns=["group", "peak"]).to_csv(out / f"marker_regions_by_{grouping}_{tag}.tsv", sep="\t", index=False)
        marker_rows[f"{grouping}_{tag}"] = len(rows)

# ---- the regulatory command: count matrices, the chain's conversion, tl.motif_enrichment ------------------------------
# Count matrices near the probabilities of the library test's motifs (whose sites its genome holds): every row
# times a number of sites, rounded; some matrices with unequal row sums, exact zeros kept. A motif found in no
# region would stop the function when it is first in the list (its table column then starts with an integer 0,
# which polars 1.44.2 refuses to continue with floats), so every motif here has sites.
rs = np.random.RandomState(20261015)
motif_dir = steps_dir / "motifs"
blocks = []
rows_of, name_of, current = {}, {}, None
for line in (motif_dir / "motifs.meme").read_text().splitlines():
    parts = line.split()
    if line.startswith("MOTIF"):
        current = parts[1]
        rows_of[current], name_of[current] = [], parts[2]
    elif current and len(parts) == 4 and parts[0][0].isdigit():
        rows_of[current].append([float(v) for v in parts])
with open(out / "motifs.jaspar", "w") as f:
    for i, (motif_id, rows) in enumerate(rows_of.items()):
        p = np.array(rows)
        sites = rs.randint(40, 900, size=len(p)) if i % 2 else np.full(len(p), int(rs.randint(40, 900)))
        c = np.round(p * sites[:, None])
        c[c.sum(1) == 0, 0] = 5
        f.write(f">J{motif_id} {name_of[motif_id]}\n")
        for k, letter in enumerate("ACGT"):
            f.write(f"{letter}  [ " + " ".join(str(int(v)) for v in c[:, k]) + " ]\n")
        blocks.append({"id": f"J{motif_id}", "name": name_of[motif_id], "counts": c.astype(float)})


def write_meme(path, fmt):
    # the conversion of the reference chain (scripts/py_chain.py): every row divided by its sum
    with open(path, "w") as o:
        o.write("MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\nBackground letter frequencies\nA 0.25 C 0.25 G 0.25 T 0.25\n\n")
        for b in blocks:
            m = b["counts"]
            p = m / m.sum(1, keepdims=True)
            o.write(f"MOTIF {b['id']} {b['name']}\n\nletter-probability matrix: alength= 4 w= {p.shape[0]} nsites= {int(round(m.sum(1).max()))} E= 0\n")
            for r in p:
                o.write(" ".join(fmt % v for v in r) + "\n")
            o.write("\n")


regions = pd.read_csv(motif_dir / "regions.tsv", sep="\t")
groups = {g: list(d["region"]) for g, d in regions.groupby("group", sort=False)}
# tl.macs3 leaves Python's temporary directory pointing at a directory it has removed; the FASTA index is
# written through a temporary file, so the default is restored first
import tempfile  # noqa: E402
tempfile.tempdir = None
enrichment_rows = {}
for tag, fmt in (("six_decimals", "%.6f"), ("exact", "%.17g")):
    meme = out / f"motifs_{tag}.meme"
    write_meme(meme, fmt)
    motifs = snap.read_motifs(str(meme))
    fasta = out / f"genome_{tag}.fa"          # a copy per call: the function leaves an index beside the file
    fasta.write_text((motif_dir / "genome.fa").read_text())
    res = snap.tl.motif_enrichment(motifs=motifs, regions=groups, genome_fasta=str(fasta))
    for g, df in res.items():
        df.to_pandas().to_csv(out / f"motif_enrichment_{tag}_{g}.tsv", sep="\t", index=False, float_format=G17)
    enrichment_rows[tag] = {g: int(len(df)) for g, df in res.items()}
    if tag == "exact":
        meme.unlink()
    fasta.unlink()
    Path(str(fasta) + ".fai").unlink(missing_ok=True)

import shutil  # noqa: E402
shutil.rmtree(work)
reference = {
    "seed": SEED, "n_genes": N_GENES, "n_top_genes": N_TOP, "input_cells": len(cells), "added_cells": len(doublet_pairs),
    "passing": len(passing), "kept": len(kept), "tiles_selected": int(selected.sum()),
    "versions": {p: md.version(p) for p in ("snapatac2", "scanpy", "scikit-learn", "igraph", "MACS3", "numpy", "scipy", "anndata")},
    "doublets_input_order": record_input, "doublets_barcode_order": record_barcodes,
    "atac_clusters": {str(v): int(c) for v, c in zip(*np.unique(lab, return_counts=True))},
    "joint_clusters": {str(v): int(c) for v, c in zip(*np.unique(jlab, return_counts=True))},
    "gene_min_cells": GENE_MIN_CELLS, "gene_matrix_genes": int(gene_matrix.n_vars), "gene_matrix_genes_before_the_filter": int(len(cells_with)),
    "merged_peaks": int(len(merged)), "marker_rows": marker_rows, "motifs": len(blocks), "motif_enrichment_rows": enrichment_rows,
}
(out / "reference.json").write_text(json.dumps(reference, indent=1) + "\n")
print(json.dumps(reference))
