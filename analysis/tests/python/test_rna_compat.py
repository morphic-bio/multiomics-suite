"""Check run --rna-compat seurat5 and its single options --rna-hvg-fit, --rna-pca-center,
--rna-pca-start and --rna-pca-extra-work.

The reference files in rna_compat/ are what Seurat 5.3.0 returns for the constructed counts in
counts.tsv (200 cells, 300 genes): the per-gene values and the ordered genes of
FindVariableFeatures(selection.method = "vst", nfeatures = 100), the embedding of
ScaleData(scale.max = 10) and RunPCA(npcs = 4, seed.use = 0), and the decomposition of the scaled
matrix by R's svd, as ScaleData left it and centred again. validation/rna_compat/ has the scripts
that wrote them.
"""
import json
from pathlib import Path
import subprocess
import sys

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

exe, out = sys.argv[1], Path(sys.argv[2])
ref = Path(__file__).resolve().parent / "rna_compat"
out.mkdir(parents=True, exist_ok=False)
n_cells, n_genes, n_hvg, npcs = 200, 300, 100, 4

t = np.loadtxt(ref / "counts.tsv", dtype=np.int64)
x = sparse.csr_matrix((t[:, 2].astype(np.float32), (t[:, 0], t[:, 1])), shape=(n_cells, n_genes))
ad.AnnData(x, obs=pd.DataFrame(index=[f"cell{i}" for i in range(n_cells)]),
           var=pd.DataFrame(index=[f"gene{j}" for j in range(n_genes)])).write_h5ad(out / "counts.h5ad")
base = [exe, "run", "--input-h5ad", out / "counts.h5ad", "--cell-filter", "none", "--doublets", "none", "--markers", "none",
        "--umap", "no", "--cluster", "none", "--threads", "2", "--rna-n-hvg", n_hvg, "--rna-n-pcs", npcs]


def run(name, extra, ok=True):
    p = subprocess.run([str(a) for a in base + extra + ["--out-dir", out / name]], capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (name, p.stderr[-2000:])
    if not ok:
        return None
    record = json.loads((out / name / "run_record.json").read_text())
    with h5py.File(out / name / "analysis.h5mu", "r") as f:
        var = f["mod/rna/var"]
        genes = [g.decode() for g in var[var.attrs["_index"]][()]]
        rank = var["highly_variable_rank"][()]
        result = {"record": record, "resolved": record["params"]["resolved"], "genes": genes, "rank": rank,
                  "ordered": [genes[j] for j in np.argsort(np.where(rank < 0, 10**9, rank), kind="stable")[: int((rank >= 0).sum())]],
                  "mean": var["means"][()], "variance": var["variances"][()], "standardized": var["variances_norm"][()],
                  "pca": f["mod/rna/obsm/X_pca"][()].astype(float)}
    return result


def worst(a, b):
    """Largest coordinate difference per component, each component given the sign of the reference."""
    s = np.sign((a * b).sum(axis=0))
    return np.abs(a * s - b).max(axis=0)


vst = pd.read_csv(ref / "seurat_vst.tsv", sep="\t", float_precision="round_trip")
seurat_genes = (ref / "seurat_hvg.txt").read_text().split()
seurat_pca = np.loadtxt(ref / "seurat_pca.tsv")
as_scaled = np.loadtxt(ref / "svd_as_scaled.tsv")
centred_again = np.loadtxt(ref / "svd_centred_again.tsv")
between = worst(as_scaled, centred_again)        # what the choice of centring moves: 1.5e-3 to 3.9e-2
assert between.min() > 1e-3, between
assert len(seurat_genes) == n_hvg

# ---- Defaults: the record has none of the new entries, the fit is evaluated at every gene.
default = run("default", [])
for key in ("rna_compat", "rna_hvg_fit", "rna_pca_center", "rna_pca_start", "rna_pca_extra_work", "rna_compat_reference",
            "rna_compat_not_reproduced"):
    assert key not in default["resolved"], key
assert "fit" not in default["record"]["results"]["rna"]["hvg"]
for key in ("center_after_clip", "start_vector", "extra_work"):
    assert key not in default["record"]["results"]["rna"]["pca"], key
expected_rel = np.abs(default["standardized"] - vst["standardized"].to_numpy()) / vst["standardized"].to_numpy()
assert expected_rel.max() > 1e-3, expected_rel.max()                        # not R's interpolated fit
assert default["ordered"] != seurat_genes and len(set(default["ordered"]) & set(seurat_genes)) >= n_hvg - 5

# ---- The compatibility value: Seurat's genes in Seurat's order, its values, its embedding.
compat = run("compat", ["--rna-compat", "seurat5"])
r = compat["resolved"]
assert r["rna_compat"] == "seurat5" and r["rna_hvg_fit"] == "interpolated" and r["rna_pca_center"] is False
assert r["rna_loess_arithmetic"] == "seurat5"
assert compat["record"]["results"]["rna"]["hvg"]["loess_arithmetic"] == "seurat5"
assert r["rna_pca_start"] == "r" and r["rna_pca_extra_work"] == 7
assert r["rna_compat_reference"].startswith("Seurat 5.3.0") and len(r["rna_compat_not_reproduced"]) >= 3
# The value sets the functions' own numbers (2,000 genes, 50 components); this command gives the numbers the
# reference files were written with (100 genes, 4 components), which the record names and nothing else.
given = [item for item in r["rna_compat_not_reproduced"] if "was given" in item]
assert len(given) == 1 and given[0].startswith("numbers:") and f"--rna-n-hvg {n_hvg}" in given[0] and f"--rna-n-pcs {npcs}" in given[0], given
assert (r["rna_n_hvg"], r["rna_n_pcs"], r["rna_pca_clip"], r["rna_target_sum"]) == (n_hvg, npcs, 10, 10000)
assert "nfeatures = 2000" in r["rna_compat_reference"] and "npcs = 50" in r["rna_compat_reference"]
assert compat["record"]["results"]["rna"]["hvg"]["fit"].startswith("interpolated")
pca_record = compat["record"]["results"]["rna"]["pca"]
assert pca_record["center_after_clip"] is False and pca_record["start_vector"] == "given" and pca_record["extra_work"] == 7
assert compat["ordered"] == seurat_genes, [(a, b) for a, b in zip(compat["ordered"], seurat_genes) if a != b][:5]
assert compat["genes"] == vst["gene"].tolist()
assert np.array_equal(compat["mean"], vst["mean"].to_numpy())
assert np.array_equal(compat["variance"], vst["variance"].to_numpy())
rel = np.abs(compat["standardized"] - vst["standardized"].to_numpy()) / vst["standardized"].to_numpy()
assert rel.max() < 1e-11, rel.max()
assert worst(compat["pca"], as_scaled).max() < 0.02 * between.min(), worst(compat["pca"], as_scaled)
assert worst(compat["pca"], seurat_pca).max() < 0.02 * between.min(), worst(compat["pca"], seurat_pca)
assert (worst(compat["pca"], centred_again) > 0.5 * between).all()
again = run("compat_again", ["--rna-compat", "seurat5", "--threads", "4"])
assert again["ordered"] == compat["ordered"] and np.array_equal(again["standardized"], compat["standardized"])
# The value by itself sets the functions' own numbers (all 300 genes of this matrix are then variable genes); a
# number given beside it overrides it and is named in the record.
numbers = [a for i, a in enumerate(base) if a not in ("--rna-n-hvg", "--rna-n-pcs") and (i == 0 or base[i - 1] not in ("--rna-n-hvg", "--rna-n-pcs"))]
p = subprocess.run([str(a) for a in numbers + ["--rna-compat", "seurat5", "--out-dir", out / "value"]], capture_output=True, text=True)
assert p.returncode == 0, p.stderr[-2000:]
value = json.loads((out / "value/run_record.json").read_text())["params"]["resolved"]
assert (value["rna_norm"], value["rna_target_sum"], value["rna_hvg"], value["rna_n_hvg"], value["rna_reduction"], value["rna_n_pcs"],
        value["rna_pca_clip"]) == ("shifted-log", 10000, "vst", 2000, "pca", 50, 10)
assert not any("was given" in item for item in value["rna_compat_not_reproduced"])
with h5py.File(out / "value/analysis.h5mu", "r") as f:
    assert f["mod/rna/obsm/X_pca"].shape == (n_cells, 50) and int(f["mod/rna/var/highly_variable"][()].sum()) == n_genes
p = subprocess.run([str(a) for a in numbers + ["--rna-compat", "seurat5", "--rna-target-sum", "1e6", "--out-dir", out / "value_other_sum"]],
                   capture_output=True, text=True)
assert p.returncode == 0, p.stderr[-2000:]
other = json.loads((out / "value_other_sum/run_record.json").read_text())["params"]["resolved"]
assert other["rna_target_sum"] == 1000000 and any("--rna-target-sum" in item for item in other["rna_compat_not_reproduced"])

# ---- Each single option alone, and a single option given against the value.
fit_only = run("fit_only", ["--rna-hvg-fit", "interpolated"])
assert fit_only["resolved"]["rna_compat"] == "none" and fit_only["resolved"]["rna_pca_center"] is True
assert fit_only["resolved"]["rna_pca_start"] == "suite" and fit_only["resolved"]["rna_pca_extra_work"] == "auto"
assert "rna_compat_not_reproduced" not in fit_only["resolved"]
assert fit_only["ordered"] == seurat_genes
assert "rna_loess_arithmetic" not in fit_only["resolved"]
arithmetic_only = run("arithmetic_only", ["--rna-hvg-fit", "interpolated", "--rna-loess-arithmetic", "seurat5"])
assert arithmetic_only["ordered"] == compat["ordered"]
assert np.array_equal(arithmetic_only["standardized"], compat["standardized"])
legacy_arithmetic = run("legacy_arithmetic", ["--rna-compat", "seurat5", "--rna-loess-arithmetic", "native"])
assert np.array_equal(legacy_arithmetic["standardized"], fit_only["standardized"])
assert any("--rna-loess-arithmetic native" in item for item in legacy_arithmetic["resolved"]["rna_compat_not_reproduced"])
assert worst(fit_only["pca"], centred_again).max() < 0.02 * between.min()   # the default centres again
assert (worst(fit_only["pca"], as_scaled) > 0.5 * between).all()
centre_only = run("centre_only", ["--rna-pca-center", "no"])
assert centre_only["resolved"]["rna_hvg_fit"] == "direct" and centre_only["resolved"]["rna_pca_center"] is False
assert centre_only["ordered"] == default["ordered"]
assert np.array_equal(centre_only["standardized"], default["standardized"])
overridden = run("compat_centre_yes", ["--rna-compat", "seurat5", "--rna-pca-center", "yes"])
assert overridden["resolved"]["rna_pca_center"] is True and overridden["resolved"]["rna_hvg_fit"] == "interpolated"
assert any("was given --rna-pca-center yes" in item for item in overridden["resolved"]["rna_compat_not_reproduced"])
assert overridden["ordered"] == seurat_genes
assert worst(overridden["pca"], centred_again).max() < 0.02 * between.min()
direct = run("compat_fit_direct", ["--rna-compat", "seurat5", "--rna-hvg-fit", "direct"])
assert any("--rna-hvg-fit direct" in item for item in direct["resolved"]["rna_compat_not_reproduced"])
assert direct["ordered"] == default["ordered"] and direct["resolved"]["rna_pca_center"] is False
# The start vector and the working dimension: R's draw depends on --seed and on nothing else; the
# components of this matrix are well separated, so every start reaches the same decomposition.
start_only = run("start_only", ["--rna-pca-start", "r", "--rna-pca-extra-work", "7"])
assert start_only["resolved"]["rna_pca_start"] == "r" and start_only["resolved"]["rna_pca_extra_work"] == 7
assert start_only["resolved"]["rna_hvg_fit"] == "direct" and start_only["ordered"] == default["ordered"]
assert start_only["record"]["results"]["rna"]["pca"]["start_vector"] == "given"
other_start = run("compat_start_suite", ["--rna-compat", "seurat5", "--rna-pca-start", "suite", "--rna-pca-extra-work", "auto"])
assert any("--rna-pca-start or --rna-pca-extra-work" in item for item in other_start["resolved"]["rna_compat_not_reproduced"])
assert "start_vector" not in other_start["record"]["results"]["rna"]["pca"]
assert worst(other_start["pca"], as_scaled).max() < 0.02 * between.min()
seed7 = run("compat_seed7", ["--rna-compat", "seurat5", "--seed", "7"])
seed7_again = run("compat_seed7_again", ["--rna-compat", "seurat5", "--seed", "7", "--threads", "1"])
assert np.array_equal(seed7["pca"], seed7_again["pca"])
assert worst(seed7["pca"], as_scaled).max() < 0.02 * between.min()

# ---- Values that are refused.
run("bad_compat", ["--rna-compat", "seurat4"], ok=False)
run("bad_fit", ["--rna-hvg-fit", "exact"], ok=False)
run("bad_loess_arithmetic", ["--rna-loess-arithmetic", "unknown"], ok=False)
run("loess_arithmetic_without_fit", ["--rna-loess-arithmetic", "seurat5"], ok=False)
run("bad_centre", ["--rna-pca-center", "maybe"], ok=False)
run("fit_without_vst", ["--rna-hvg", "none", "--rna-hvg-fit", "interpolated"], ok=False)
run("centre_without_clip", ["--rna-pca-center", "no", "--rna-pca-clip", "0"], ok=False)
run("bad_start", ["--rna-pca-start", "random"], ok=False)
run("bad_work", ["--rna-pca-extra-work", "0"], ok=False)
run("seed_beyond_r", ["--rna-compat", "seurat5", "--seed", "2147483648"], ok=False)
run("seed_beyond_r_suite_start", ["--rna-compat", "seurat5", "--rna-pca-start", "suite", "--seed", "2147483648"])
print("rna_compat: ok")
