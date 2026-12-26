"""Check run --protein-compat dsb and its single options --dsb-technical-scale, --dsb-background,
--dsb-empty-droplets, --protein-pca-start and --protein-pca-extra-work.

The raw protein matrix is constructed (60 proteins, four of them isotype controls, 300 cells and
1,500 empty droplets; the generator below is that of validation/protein_compat/make_counts.py). The
reference files in protein_compat/ are what dsb 2.0.1 and Seurat 5.3.0 return for it when they are
called as the reference chain calls them: DSBNormalizeProtein(denoise.counts = TRUE,
use.isotype.control = TRUE) with its per-cell statistics, and RunPCA(npcs = 10, seed.use = 3) on the
centred values of the proteins that are not isotype controls, beside R's svd of the same matrix.
validation/protein_compat/ has the scripts that wrote them.

The value also sets Seurat's own defaults for the two steps after the normalization (--protein-pca-scale
yes --protein-pca-clip 10 --protein-n-pcs 50). The files seurat_protein_pca_scaled*.tsv and
svd_protein_pca_scaled.tsv are what ScaleData() and RunPCA(npcs = 10 and npcs = 50, seed.use = 3)
return for the same dsb values (validation/protein_compat/export_scaled_pca_reference.R); the
comparison with the centred decomposition is kept with --protein-pca-scale no given beside the value.
"""
import gzip
import json
from pathlib import Path
import subprocess
import sys

import h5py
import numpy as np
import pandas as pd

exe, out = sys.argv[1], Path(sys.argv[2])
ref = Path(__file__).resolve().parent / "protein_compat"
out.mkdir(parents=True, exist_ok=True)
N_CELLS, N_EMPTY, N_PROTEINS, N_ISOTYPES, SEED = 300, 1500, 60, 4, 23
seed, npcs = 3, 10


def make_counts():
    rng = np.random.RandomState(SEED)
    names = [f"prot{j}" for j in range(N_PROTEINS - N_ISOTYPES)] + [f"IgG{j + 1}_isotype" for j in range(N_ISOTYPES)]
    ambient = rng.gamma(2.0, 1.5, N_PROTEINS)                      # mean ambient count of a protein in a droplet
    ambient[-N_ISOTYPES:] = rng.gamma(4.0, 0.6, N_ISOTYPES)
    empty = rng.poisson(ambient * np.exp(rng.normal(0.0, 0.35, (N_EMPTY, 1))))
    population = rng.randint(3, size=N_CELLS)
    technical = np.exp(rng.normal(0.0, 0.45, (N_CELLS, 1)))          # per cell: staining and capture
    level = np.tile(ambient * 4.0, (3, 1))
    for g in range(3):
        on = rng.choice(N_PROTEINS - N_ISOTYPES, 14, replace=False)
        level[g, on] *= rng.uniform(15.0, 60.0, 14)
    cells = rng.poisson(technical * level[population] * np.exp(rng.normal(0.0, 0.25, (N_CELLS, N_PROTEINS))))
    cells[:, 0] += 200                                              # every cell is above the empty-droplet range
    barcodes = [f"CELL{i:04d}-1" for i in range(N_CELLS)] + [f"EMPTY{i:05d}-1" for i in range(N_EMPTY)]
    return names, barcodes, np.vstack([cells, empty]).astype(np.int64)


names, barcodes, x = make_counts()
(out / "raw").mkdir(exist_ok=True)
with gzip.open(out / "raw/features.tsv.gz", "wt") as f:
    for n in names:
        f.write(f"{n}\t{n}\tAntibody Capture\n")
with gzip.open(out / "raw/barcodes.tsv.gz", "wt") as f:
    f.write("\n".join(barcodes) + "\n")
cell, protein = np.nonzero(x)
with gzip.open(out / "raw/matrix.mtx.gz", "wt") as f:
    f.write("%%MatrixMarket matrix coordinate integer general\n")
    f.write(f"{x.shape[1]} {x.shape[0]} {len(cell)}\n")
    for c, j in sorted(zip(cell, protein)):
        f.write(f"{j + 1} {c + 1} {x[c, j]}\n")
cells = barcodes[:N_CELLS]
(out / "cells.txt").write_text("\n".join(cells) + "\n")
base = [exe, "run", "--cells", str(out / "cells.txt"), "--protein-raw-mex", str(out / "raw"), "--cell-filter", "none",
        "--doublets", "none", "--cluster", "none", "--umap", "no", "--markers", "none", "--joint", "none",
        "--protein-n-pcs", str(npcs), "--seed", str(seed), "--threads", "2"]


def run(name, extra=(), ok=True, command=None):
    p = subprocess.run((command or base) + ["--out-dir", str(out / name)] + list(extra), capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (name, p.stderr[-2000:])
    if not ok:
        return p.stderr
    record = json.loads((out / name / "run_record.json").read_text())
    with h5py.File(out / name / "analysis.h5mu", "r") as f:
        g = f["mod/protein/X"]
        shape = tuple(int(v) for v in g.attrs["shape"])
        values = np.asarray(g["data"][()], dtype=float).reshape(shape)       # every entry is stored
        var = [v.decode() for v in f["mod/protein/var/_index"][()]]
        obs = [v.decode() for v in f["mod/protein/obs/_index"][()]]
        result = {"record": record, "resolved": record["params"]["resolved"], "protein": record["results"]["protein"],
                  "values": values, "pca": f["mod/protein/obsm/X_pca"][()].astype(float),
                  "technical": f["mod/protein/obs/protein_dsb_technical_component"][()].astype(float)}
    assert var == names and obs == cells
    return result


def worst(a, b):
    """Largest coordinate difference per component, each component given the sign of the reference."""
    s = np.sign((a * b).sum(axis=0))
    return np.abs(a * s - b).max(axis=0)


dsb = pd.read_csv(ref / "dsb_normalized.tsv", sep="\t", index_col=0, float_precision="round_trip").loc[names, cells].to_numpy().T
tech = pd.read_csv(ref / "dsb_technical.tsv", sep="\t", index_col=0, float_precision="round_trip").loc[cells]
seurat_pca = np.loadtxt(ref / "seurat_protein_pca.tsv")
full_pca = np.loadtxt(ref / "svd_protein_pca.tsv")
assert dsb.shape == (N_CELLS, N_PROTEINS) and seurat_pca.shape == (N_CELLS, npcs)
# RunPCA stops at its tolerance: its last component is not the full decomposition's.
assert worst(seurat_pca, full_pca)[:-2].max() < 1e-6 < 1e-4 < worst(seurat_pca, full_pca)[-1]


def technical_gap(run_technical):
    t = tech["technical_component"].to_numpy()
    return float(np.abs(np.sign((run_technical * t).sum()) * run_technical - t).max())


# ---- Defaults: no new entry in the record; another technical component than dsb's.
default = run("default")
for key in ("protein_compat", "dsb_technical_scale", "dsb_background", "dsb_empty_droplets", "protein_pca_start", "protein_pca_extra_work",
            "protein_compat_reference", "protein_compat_not_reproduced"):
    assert key not in default["resolved"], key
normalization = default["protein"]["normalization"]
assert normalization["n_empty_droplets"] == N_EMPTY and "technical_component_columns" not in normalization
assert "background_mean" not in normalization and "start_vector" not in default["protein"]["pca"]
gap_default = float(np.abs(default["values"] - dsb).max())
assert gap_default > 0.1 and technical_gap(default["technical"]) > 0.1, gap_default

# ---- The compatibility value with the decomposition of the centred values as an explicit option (what the value
# set before it took ScaleData's defaults): dsb's values, its technical component, Seurat's embedding of the
# centred values (the reference files of export_dsb_reference.R).
compat = run("compat", ["--protein-compat", "dsb", "--protein-pca-scale", "no"])
r = compat["resolved"]
assert (r["protein_compat"], r["dsb_technical_scale"], r["dsb_background"], r["protein_pca_start"], r["protein_pca_extra_work"]) == \
    ("dsb", True, "mclust", "r", 7)
assert r["dsb_empty_droplets"] == "not-kept" and compat["protein"]["empty_droplets_from_removed_cells"] == 0
assert "DSBNormalizeProtein" in r["protein_compat_reference"] and "RunPCA" in r["protein_compat_reference"]
given = [s for s in r["protein_compat_not_reproduced"] if "this run was given" in s]
assert len(given) == 1 and "--protein-pca-scale no" in given[0] and f"--protein-n-pcs {npcs}" in given[0], given
assert (r["protein_pca_scale"], r["protein_pca_clip"]) == (False, 0)
normalization = compat["protein"]["normalization"]
assert "prcomp(scale = TRUE)" in normalization["technical_component_columns"] and "Mclust" in normalization["background_mean"]
assert normalization["background_mean_cells_without_a_fit"] == 0
assert compat["protein"]["pca"]["start_vector"] == "given" and compat["protein"]["pca"]["extra_work"] == 7
gap = float(np.abs(compat["values"] - dsb).max())
assert gap < 1e-5, gap                                        # the object holds single precision
assert technical_gap(compat["technical"]) < 1e-9
pca_gap = worst(compat["pca"], seurat_pca)
assert pca_gap.max() < 1e-5, pca_gap
assert worst(compat["pca"], full_pca)[-1] > 1e-4              # RunPCA's last component, not the converged one

# ---- The compatibility value by itself: ScaleData and RunPCA at their own defaults (each protein divided by its
# standard deviation, values above 10 set to 10, 50 components bounded by the proteins less one). The reference
# files are those of validation/protein_compat/export_scaled_pca_reference.R.
scaled_pca = np.loadtxt(ref / "seurat_protein_pca_scaled.tsv")                   # RunPCA(npcs = 10)
scaled_default = np.loadtxt(ref / "seurat_protein_pca_scaled_default.tsv")       # RunPCA(npcs = 50)
scaled_full = np.loadtxt(ref / "svd_protein_pca_scaled.tsv")                     # R's svd of the scaled matrix
n_decomposed = N_PROTEINS - N_ISOTYPES
assert scaled_pca.shape == (N_CELLS, npcs) and scaled_default.shape == (N_CELLS, min(50, n_decomposed - 1))
without_npcs = [a for i, a in enumerate(base) if a != "--protein-n-pcs" and (i == 0 or base[i - 1] != "--protein-n-pcs")]
value = run("value", ["--protein-compat", "dsb"], command=without_npcs)
r = value["resolved"]
assert (r["protein_pca_scale"], r["protein_pca_clip"], r["protein_n_pcs"]) == (True, 10, 50)
assert not any("this run was given" in s for s in r["protein_compat_not_reproduced"])
assert "ScaleData(do.scale = TRUE, do.center = TRUE, scale.max = 10)" in r["protein_compat_reference"] and "npcs = 50" in r["protein_compat_reference"]
assert "divided by the standard deviation" in value["protein"]["pca"]["input"] and value["protein"]["pca"]["n_values_clipped"] == 0
assert value["protein"]["pca"]["n_comps_asked"] == 50 and value["pca"].shape == scaled_default.shape
assert np.array_equal(value["values"], compat["values"])       # the normalized values do not depend on the scaling
value_gap = worst(value["pca"], scaled_default)
ten = run("value_ten", ["--protein-compat", "dsb"])            # the same with 10 components asked for
given = [s for s in ten["resolved"]["protein_compat_not_reproduced"] if "this run was given" in s]
assert len(given) == 1 and "--protein-pca-scale yes" in given[0] and f"--protein-n-pcs {npcs}" in given[0], given
ten_gap = worst(ten["pca"], scaled_pca)
assert ten_gap.max() < 1e-5, ten_gap
assert worst(ten["pca"], seurat_pca).max() > 1e-2             # another matrix than the centred one
# With 50 of the 55 possible components RunPCA's decomposition (its library warns that a standard one would do)
# returns the converged components, and so does this command's.
assert worst(scaled_default, scaled_full).max() < 1e-6, worst(scaled_default, scaled_full)
assert value_gap.max() < 1e-5, value_gap
# The single options: the scaling alone, and a clip that takes effect, against the same arithmetic on this run's values.
alone = run("scale_alone", ["--protein-pca-scale", "yes", "--protein-pca-clip", "1.5"])
assert alone["resolved"]["protein_pca_scale"] is True and alone["resolved"]["protein_pca_clip"] == 1.5 and "protein_compat" not in alone["resolved"]
keep = [j for j, n in enumerate(names) if "IgG" not in n]
z = alone["values"][:, keep]
z = (z - z.mean(axis=0)) / z.std(axis=0, ddof=1)
n_clip = int((z > 1.5).sum())
assert n_clip > 100 and alone["protein"]["pca"]["n_values_clipped"] == n_clip
u, d, _ = np.linalg.svd(np.minimum(z, 1.5), full_matrices=False)
assert worst(alone["pca"][:, :5], (u * d)[:, :5]).max() < 1e-4, worst(alone["pca"][:, :5], (u * d)[:, :5])
assert "--protein-pca-clip clips z-scores" in run("bad_clip", ["--protein-pca-clip", "10"], ok=False)
assert "protein_pca_scale" not in default["resolved"] and "n_comps_asked" not in default["protein"]["pca"]

# ---- Each single option by itself; an option overrides the value.
scale = run("scale", ["--dsb-technical-scale", "yes"])
assert scale["resolved"]["protein_compat"] == "none" and "protein_compat_reference" not in scale["resolved"]
gap_scale = float(np.abs(scale["values"] - dsb).max())          # the suite's own background mean under dsb's scaling
assert gap < gap_scale < gap_default, (gap, gap_scale, gap_default)
background = run("background", ["--dsb-background", "mclust"])
assert float(np.abs(background["values"] - dsb).max()) > 0.1    # without the scaling the background mean hardly counts
both = run("both", ["--dsb-technical-scale", "yes", "--dsb-background", "mclust"])
assert np.array_equal(both["values"], compat["values"]) and np.array_equal(both["pca"], default["pca"]) is False
assert "start_vector" not in both["protein"]["pca"]
start = run("start", ["--protein-pca-start", "r", "--protein-pca-extra-work", "7"])
assert np.array_equal(start["values"], default["values"]) and start["protein"]["pca"]["start_vector"] == "given"
override = run("override", ["--protein-compat", "dsb", "--dsb-technical-scale", "no", "--protein-pca-start", "suite"])
assert any("--dsb-technical-scale no" in s for s in override["resolved"]["protein_compat_not_reproduced"])
assert any("--protein-pca-start" in s for s in override["resolved"]["protein_compat_not_reproduced"])
assert np.array_equal(override["values"], background["values"])

# ---- The background when the command removes cells: with not-kept a removed cell whose protein library size is in
# the range of the empty droplets joins them, so the values of the other cells are those of a run that was given the
# kept cells only (which is how the reference files were made: the background is every barcode that is not a cell).
low = [f"LOW{i:03d}-1" for i in range(20)]                      # 20 more called cells with few protein counts
rng = np.random.RandomState(4)
low_counts = rng.poisson(1.5, (len(low), N_PROTEINS)) + 1       # 60 to 300 counts per cell: inside the range
assert ((low_counts.sum(axis=1) >= 10 ** 1.5) & (low_counts.sum(axis=1) <= 1000)).all()
(out / "raw_low").mkdir(exist_ok=True)
x_low = np.vstack([x, low_counts])
with gzip.open(out / "raw_low/features.tsv.gz", "wt") as f:
    for n in names:
        f.write(f"{n}\t{n}\tAntibody Capture\n")
with gzip.open(out / "raw_low/barcodes.tsv.gz", "wt") as f:
    f.write("\n".join(barcodes + low) + "\n")
cell, protein = np.nonzero(x_low)
with gzip.open(out / "raw_low/matrix.mtx.gz", "wt") as f:
    f.write("%%MatrixMarket matrix coordinate integer general\n")
    f.write(f"{x_low.shape[1]} {x_low.shape[0]} {len(cell)}\n")
    for c, j in sorted(zip(cell, protein)):
        f.write(f"{j + 1} {c + 1} {x_low[c, j]}\n")
(out / "cells_with_low.txt").write_text("\n".join(cells + low) + "\n")
(out / "doublets.tsv").write_text("barcode\tclass\tscore\n" + "".join(f"{c}\tsinglet\t0\n" for c in cells) +
                                  "".join(f"{c}\tdoublet\t1\n" for c in low))
removing = [exe, "run", "--cells", str(out / "cells_with_low.txt"), "--protein-raw-mex", str(out / "raw_low"), "--cell-filter", "none",
            "--doublets", "supplied", "--doublet-calls", str(out / "doublets.tsv"), "--cluster", "none", "--umap", "no",
            "--markers", "none", "--joint", "none", "--protein-n-pcs", str(npcs), "--seed", str(seed), "--threads", "2"]


def run_removing(name, extra):
    p = subprocess.run(removing + ["--out-dir", str(out / name)] + list(extra), capture_output=True, text=True)
    assert p.returncode == 0, (name, p.stderr[-2000:])
    record = json.loads((out / name / "run_record.json").read_text())
    with h5py.File(out / name / "analysis.h5mu", "r") as f:
        g = f["mod/protein/X"]
        values = np.asarray(g["data"][()], dtype=float).reshape(tuple(int(v) for v in g.attrs["shape"]))
        assert [v.decode() for v in f["mod/protein/obs/_index"][()]] == cells
    return record, values


# Reference for this input: the same matrix with the 20 barcodes among the empty droplets, the kept cells given.
kept_only = subprocess.run(base[:3] + [str(out / "cells.txt"), "--protein-raw-mex", str(out / "raw_low")] + base[6:] +
                           ["--protein-compat", "dsb", "--out-dir", str(out / "kept_only")], capture_output=True, text=True)
assert kept_only.returncode == 0, kept_only.stderr[-2000:]
with h5py.File(out / "kept_only/analysis.h5mu", "r") as f:
    g = f["mod/protein/X"]
    want = np.asarray(g["data"][()], dtype=float).reshape(tuple(int(v) for v in g.attrs["shape"]))
assert json.loads((out / "kept_only/run_record.json").read_text())["results"]["protein"]["normalization"]["n_empty_droplets"] == N_EMPTY + 20
rec_kept, got_kept = run_removing("not_kept", ["--protein-compat", "dsb"])
assert rec_kept["results"]["protein"]["empty_droplets_from_removed_cells"] == 20
assert rec_kept["results"]["protein"]["normalization"]["n_empty_droplets"] == N_EMPTY + 20
assert "after the cell filter" in rec_kept["results"]["protein"]["empty_droplet_rule"]
assert np.abs(got_kept - want).max() < 1e-5, np.abs(got_kept - want).max()
rec_called, got_called = run_removing("not_called", ["--protein-compat", "dsb", "--dsb-empty-droplets", "not-called"])
assert rec_called["results"]["protein"]["normalization"]["n_empty_droplets"] == N_EMPTY
assert any("--dsb-empty-droplets not-called" in s for s in rec_called["params"]["resolved"]["protein_compat_not_reproduced"])
assert np.abs(got_called - want).max() > 1e-3 and np.abs(got_called - compat["values"]).max() < 1e-5

assert "--protein-compat must be none or dsb" in run("bad_compat", ["--protein-compat", "seurat"], ok=False)
assert "invalid value for --dsb-empty-droplets" in run("bad_empty", ["--dsb-empty-droplets", "all"], ok=False)
assert "invalid value for --dsb-background" in run("bad_background", ["--dsb-background", "kmeans"], ok=False)
assert "--protein-pca-extra-work must be auto or a whole number above 0" in run("bad_work", ["--protein-pca-extra-work", "0"], ok=False)
print(f"protein compat checks passed; largest difference from dsb {gap:.1e} (default {gap_default:.1e}, scaled only {gap_scale:.1e}); "
      "from RunPCA on the centred values per component: " + " ".join(f"{v:.1e}" for v in pca_gap) +
      f"; from ScaleData and RunPCA at their defaults: 10 components {ten_gap.max():.1e}, {value['pca'].shape[1]} components {value_gap.max():.1e}")
