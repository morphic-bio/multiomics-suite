"""Check perturbation --mixscape-compat seurat5 against Seurat's Mixscape and its LDA on constructed data.

500 cells (180 controls, targets A, B and C), 150 genes; 90 cells of A and 75 of B respond, C does not
(the generator below is that of validation/mixscape_compat/make_counts.py). The reference files in
mixscape_compat/ are what Seurat 5.3.0 returns with seed 2 when it is called as the reference chain
calls it: CalcPerturbSig (20 control neighbours in a given five-column embedding), RunMixscape (its
mixture fit is mixtools' normalmixEM), and PrepLDA + RunLDA on the perturbed cells and the controls.
validation/mixscape_compat/export_seurat_reference.R wrote them.
"""
import json
from pathlib import Path
import shutil
import subprocess
import sys

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse

exe, out = sys.argv[1], Path(sys.argv[2])
ref = Path(__file__).resolve().parent / "mixscape_compat"
if out.exists():
    shutil.rmtree(out)          # the stage wants a new output directory; a rerun starts clean
out.mkdir(parents=True)
md.set_options(pull_on_update=False)
N_GENES, SEED = 150, 2024
LABELS = ["NT"] * 180 + ["A"] * 140 + ["B"] * 120 + ["C"] * 60


def make_data():
    rng = np.random.RandomState(SEED)
    n = len(LABELS)
    depth = np.exp(rng.normal(0.0, 0.25, n))
    rate = np.tile(rng.gamma(2.0, 1.5, N_GENES) + 0.3, (n, 1))
    rate[180:270, 0:22] *= 0.35          # responders of A
    rate[320:395, 30:58] *= 0.4          # responders of B
    counts = rng.poisson(depth[:, None] * rate).astype(np.int64)
    counts[:, N_GENES - 1] += 1          # every cell has counts
    embedding = rng.normal(0.0, 1.0, (n, 5))
    return counts, embedding


counts, embedding = make_data()
cells = [f"cell{i}" for i in range(len(LABELS))]
obs = pd.DataFrame({"target": LABELS}, index=cells)
rna = ad.AnnData(sparse.csr_matrix(counts.astype(np.float32)), obs=obs.copy(), var=pd.DataFrame(index=[f"gene{j}" for j in range(N_GENES)]))
rna.layers["counts"] = rna.X.copy()
rna.obsm["X_emb"] = embedding
m = md.MuData({"rna": rna})
m.obs = obs.copy()
m.write_h5mu(out / "counts.h5mu")
r_cells = pd.read_csv(ref / "seurat_mixscape.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
r_lda = pd.read_csv(ref / "seurat_lda.tsv", sep="\t", float_precision="round_trip").set_index("barcode")
r_genes = pd.read_csv(ref / "seurat_lda_genes.tsv", sep="\t")
seed = dict(line.split(" ", 1) for line in (ref / "versions.txt").read_text().splitlines())["seed"]
base = [exe, "perturbation", "--input", str(out / "counts.h5mu"), "--target-column", "target", "--control", "NT", "--embedding", "X_emb",
        "--pcs", "5", "--neighbors", "20", "--perturbation-type", "KD", "--effects", "no", "--write-analysis", "no", "--threads", "1", "--seed", seed]


def run(name, extra):
    done = subprocess.run(base + ["--out-dir", str(out / name)] + extra, capture_output=True, text=True)
    assert done.returncode == 0, (name, done.stderr[-2000:])
    table = pd.read_csv(out / name / "tables/cells.tsv", sep="\t").set_index("barcode")
    record = json.loads((out / name / "run_record.json").read_text())
    with __import__("h5py").File(out / name / "perturbation_signature.h5ad", "r") as h:
        lda = h["obsm/X_mixscape_lda"][()].astype(float) if "X_mixscape_lda" in h["obsm"] else None
        index = [x.decode() if isinstance(x, bytes) else x for x in h["obs/_index"][()]]
    return table, record, pd.DataFrame(lda, index=index) if lda is not None else None


def cancor(a, b):
    qa, _ = np.linalg.qr(a - a.mean(0)); qb, _ = np.linalg.qr(b - b.mean(0))
    return np.linalg.svd(qa.T @ qb, compute_uv=False)


def against_r(table, lda):
    """Cells with Seurat's class, largest difference of the posterior probability, canonical correlations of the LDA axes."""
    same = int((table.loc[r_cells.index, "mixscape_class.global"] == r_cells["global"]).sum())
    perturbed = r_cells.index[r_cells.target != "NT"]
    gap = float(np.abs(table.loc[perturbed, "mixscape_probability"].fillna(0).to_numpy(float) - r_cells.loc[perturbed, "probability"].to_numpy(float)).max())
    axes = lda.loc[r_lda.index].to_numpy(float); axes = axes[:, np.abs(axes).sum(0) > 0]
    return same, gap, axes.shape[1], cancor(axes, r_lda.to_numpy(float))


# ---- The compatibility value: Seurat's classes cell for cell, its probabilities, its LDA gene sets and axes.
table, record, lda = run("seurat5", ["--mixscape-compat", "seurat5"])
same, gap, n_axes, cc = against_r(table, lda)
assert same == len(r_cells), (same, len(r_cells))
assert gap < 1e-5, gap
genes = pd.read_csv(out / "seurat5/tables/mixscape_lda_genes.tsv", sep="\t")
for target in sorted(set(r_genes.target)):
    assert set(genes.gene[genes.target == target]) == set(r_genes.gene[r_genes.target == target]), target
assert n_axes == r_lda.shape[1] and (1 - cc).max() < 1e-6, (n_axes, r_lda.shape[1], cc)
assert record["results"]["lda"]["component_classes"] == sorted(set(r_genes.target))
assert (r_cells["global"] == "KD").sum() > 150 and set(r_cells["global"][r_cells.target == "C"]) == {"NP"}   # the constructed case

# ---- The value alone, at Seurat's own defaults: CalcPerturbSig(reduction = "pca", ndims = 15, features = NULL). The
# object of a run holds the RNA PCA as X_pca and marks its variable genes. Here X_pca is the five columns above and
# ten columns of zeros, which leave every distance as it is, so the classes are still those of the reference; 40 genes
# are marked variable, ranked in reverse order.
VARIABLE = list(range(100, 140))
run_like = rna.copy()
run_like.obsm["X_pca"] = np.hstack([embedding, np.zeros((len(LABELS), 10))])
run_like.var["highly_variable"] = [j in VARIABLE for j in range(N_GENES)]
run_like.var["highly_variable_rank"] = np.array([139 - j if j in VARIABLE else -1 for j in range(N_GENES)], dtype=np.int64)
m2 = md.MuData({"rna": run_like})
m2.obs = obs.copy()
m2.write_h5mu(out / "run_like.h5mu")
alone = [exe, "perturbation", "--input", str(out / "run_like.h5mu"), "--target-column", "target", "--control", "NT", "--perturbation-type", "KD",
         "--effects", "no", "--write-analysis", "no", "--threads", "1", "--seed", seed]


def run_alone(name, extra, ok=True):
    done = subprocess.run(alone + ["--out-dir", str(out / name)] + extra, capture_output=True, text=True)
    assert (done.returncode == 0) == ok, (name, done.stderr[-2000:])
    if not ok:
        return done.stderr
    record = json.loads((out / name / "run_record.json").read_text())
    with __import__("h5py").File(out / name / "perturbation_signature.h5ad", "r") as h:
        features = [x.decode() if isinstance(x, bytes) else x for x in h["var/_index"][()]]
        lda = pd.DataFrame(h["obsm/X_mixscape_lda"][()].astype(float), index=[x.decode() if isinstance(x, bytes) else x for x in h["obs/_index"][()]])
    return pd.read_csv(out / name / "tables/cells.tsv", sep="\t").set_index("barcode"), record, lda, features


table_a, record_a, lda_a, features_a = run_alone("value_alone", ["--mixscape-compat", "seurat5"])
p = record_a["params"]
assert [p[k] for k in ("mixscape_compat", "embedding", "pcs", "neighbors", "signature_features", "mixscape_de_test", "mixscape_em_start",
                       "mixscape_em_at_cap", "mixscape_lda_genes", "lda_pcs")] == ["seurat5", "X_pca", 15, 20, "variable", "seurat5", "r", "classify", "class", 10]
assert not any("this run was given" in x for x in p["mixscape_compat_not_reproduced"]) and "ndims = 15" in p["mixscape_compat_reference"]
same_a, gap_a, n_axes_a, cc_a = against_r(table_a, lda_a)
assert same_a == len(r_cells) and gap_a < 1e-5 and n_axes_a == r_lda.shape[1] and (1 - cc_a).max() < 1e-6, (same_a, gap_a, cc_a)
assert table_a["mixscape_probability"].equals(table["mixscape_probability"])       # the same neighbours, the same values
# The signature object: the variable genes in the order of their rank, then the Mixscape genes outside them.
markers = set(pd.read_csv(out / "value_alone/tables/mixscape_markers.tsv", sep="\t").gene)
assert features_a[:40] == [f"gene{j}" for j in sorted(VARIABLE, reverse=True)]
assert set(features_a[40:]) == markers - set(features_a[:40]) and len(features_a[40:]) > 20 and len(set(features_a)) == len(features_a)
held = record_a["results"]["signature_features"]
assert held["variable_genes"] == 40 and held["features"] == len(features_a) and held["mixscape_genes_added"] == len(features_a) - 40
# The Mixscape genes only (the default of the stage) and every feature are single options; the classes do not move.
table_g, record_g, _, features_g = run_alone("de_features", ["--mixscape-compat", "seurat5", "--signature-features", "de"])
assert set(features_g) == markers and table_g["mixscape_class"].equals(table_a["mixscape_class"])
assert any("--signature-features de" in x for x in record_g["params"]["mixscape_compat_not_reproduced"])
table_f, _, _, features_f = run_alone("all_features", ["--mixscape-compat", "seurat5", "--signature-features", "all"])
assert features_f == [f"gene{j}" for j in range(N_GENES)] and table_f["mixscape_class"].equals(table_a["mixscape_class"])
# An object that marks no variable genes: every feature, as CalcPerturbSig does for an assay without variable features.
_, record_n, _, features_n = run_alone("no_variable_genes", ["--mixscape-compat", "seurat5", "--input", str(out / "counts.h5mu"), "--embedding", "X_emb", "--pcs", "5"])
assert features_n == [f"gene{j}" for j in range(N_GENES)] and "marks no variable genes" in record_n["results"]["signature_features"]["source"]
# Fewer components than the value asks for, or no RNA PCA in the object: the stage stops and says what it needs.
message = run_alone("no_pca", ["--mixscape-compat", "seurat5", "--input", str(out / "counts.h5mu")], ok=False)
assert "RNA PCA of the run" in message and "no X_pca" in message, message[-400:]
# The stage's own PCA under the value is a single option, and the record says so.
_, record_c, _, _ = run_alone("computed", ["--mixscape-compat", "seurat5", "--embedding", "computed", "--pcs", "8", "--hvg", "60"])
assert record_c["params"]["embedding"] == "computed" and sum("this run was given" in x for x in record_c["params"]["mixscape_compat_not_reproduced"]) == 2
assert record_c["results"]["signature_features"]["source"] == "the variable genes of the stage's own PCA"

# ---- The default fit (three starts, best likelihood): the same classes here, where every fit meets its tolerance.
table_d, record_d, lda_d = run("default", [])
same_d, gap_d, _, cc_d = against_r(table_d, lda_d)
assert same_d == len(r_cells) and gap_d < 1e-3
assert "mixscape_compat" not in record_d["params"] and not (out / "default/tables/mixscape_lda_genes.tsv").exists()
print("mixscape compat checks passed; cells with Seurat's class %d of %d; probability: largest difference %.1e (default fit %.1e); "
      "LDA axes %d, lowest canonical correlation %.9f (default gene sets %.4f)" % (same, len(r_cells), gap, gap_d, n_axes, cc.min(), cc_d.min()))
