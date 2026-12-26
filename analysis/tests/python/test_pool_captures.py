"""Pooling packaged captures with `run --samples` (an h5mu column) through the public CLI.

The pooled run must equal the run on the same cells given as one object with the capture as
batch key; protein dsb must be computed within each capture; labels and other modalities must
be carried; and a samplesheet without h5mu values must still be read as before.

The joined object also carries the checks of `--leiden-rounds` through `run`: the default
(restart until stable) against one round on the same graphs and seeds, the record, a repeat.
"""
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import sys

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import io, sparse

exe, out = sys.argv[1], Path(sys.argv[2])
if out.exists():
    shutil.rmtree(out)
out.mkdir(parents=True)
md.set_options(pull_on_update=False)
rng = np.random.default_rng(7)
GENES = [f"G{i}" for i in range(57)] + ["MT-CO1", "MT-ND1", "MT-CYB"]
PROTEINS = ["CD3", "CD4", "CD8", "CD19", "IgG1_isotype", "CD45"]
GUIDES = ["g1", "g2", "nt1"]
BASES = "ACGT"


def barcodes(n, seed):
    r = np.random.default_rng(seed)
    out_, seen = [], set()
    while len(out_) < n:
        b = "".join(BASES[k] for k in r.integers(0, 4, 12))
        if b not in seen:
            seen.add(b)
            out_.append(b)
    return out_


def capture(n, seed):
    """One capture: three cell types, RNA, protein and guide counts, per-cell labels."""
    r = np.random.default_rng(seed)
    kind = r.integers(0, 3, n)
    rates = np.full((3, len(GENES)), 0.5)
    for k in range(3):
        rates[k, k * 19:(k + 1) * 19] = 6.0
    rna = r.poisson(rates[kind]).astype(np.float32)
    protein = r.poisson(20 + 60 * np.eye(3)[kind][:, [0, 0, 1, 2, 0, 1]]).astype(np.float32)
    protein[:, 4] = r.poisson(3, n)
    # A high-MOI screen: most cells carry several guides, often of different targets. The full
    # guide list (guide_call) and the guide counts are the per-cell perturbation labels; the
    # single-target label is empty for a cell whose guides hit different targets.
    guide = np.zeros((n, 3), dtype=np.float32)
    target = r.integers(0, 3, n)
    guide[np.arange(n), target] = r.poisson(8, n) + 1
    extra = r.random((n, 3)) < 0.45
    guide[extra] += r.poisson(6, int(extra.sum())) + 1
    called = guide > 0
    labels = np.array(["A", "B", "NT"])
    cells = barcodes(n, seed + 100)
    obs = pd.DataFrame(index=cells)
    obs["guide_call"] = ["|".join(np.array(GUIDES)[row]) for row in called]
    obs["guide_count"] = called.sum(axis=1).astype(np.int64)
    obs["guide_target"] = pd.Categorical([labels[row][0] if row.sum() == 1 else "" for row in called], categories=["", "A", "B", "NT"])
    obs["guide_assignment_status"] = ["single_target" if row.sum() == 1 else "mixed_target" for row in called]
    obs["dose"] = r.integers(0, 4, n).astype(np.float64)
    obs["barcode_raw"] = cells

    def mod(x, names):
        a = ad.AnnData(sparse.csr_matrix(x), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=names))
        a.layers["counts"] = a.X.copy()
        return a

    m = md.MuData({"rna": mod(rna, GENES), "protein": mod(protein, PROTEINS), "guide": mod(guide, GUIDES)})
    m.obs = obs.copy()
    return m, protein


def write_mex(path, matrix, names, cells, feature_type):
    path.mkdir(parents=True)
    with gzip.open(path / "matrix.mtx.gz", "wb") as f:
        io.mmwrite(f, sparse.coo_matrix(matrix.T.astype(np.int64)), field="integer")
    with gzip.open(path / "barcodes.tsv.gz", "wt") as f:
        f.write("".join(c + "\n" for c in cells))
    with gzip.open(path / "features.tsv.gz", "wt") as f:
        f.write("".join(f"{n}\t{n}\t{feature_type}\n" for n in names))


captures = {}
for name, n, seed in (("L1", 150, 1), ("L2", 130, 2)):
    m, protein = capture(n, seed)
    m.write_h5mu(out / f"{name}.h5mu")
    # The raw matrix: the cells' protein counts and 400 empty droplets with ambient counts.
    empty = barcodes(400, seed + 200)
    ambient = np.random.default_rng(seed + 300).poisson(12, (400, len(PROTEINS)))
    write_mex(out / f"raw_{name}", np.vstack([protein, ambient]), PROTEINS, list(m.obs_names) + empty, "Antibody Capture")
    write_mex(out / f"rna_{name}", m["rna"].X.toarray(), GENES, list(m.obs_names), "Gene Expression")
    captures[name] = m

common = ["--min-rna-counts", "0", "--min-rna-genes", "0", "--doublets", "none", "--rna-n-hvg", "40", "--rna-n-pcs", "5",
          "--protein-n-pcs", "3", "--knn-k", "10", "--umap", "no", "--markers", "none", "--threads", "2"]


def run(name, args, check=True):
    dest = out / name
    p = subprocess.run([exe, "run", "--out-dir", str(dest)] + args + common, capture_output=True, text=True)
    if check:
        assert p.returncode == 0, p.stderr[-2000:]
        return json.loads((dest / "run_record.json").read_text()), md.read_h5mu(dest / "analysis.h5mu")
    return p


def sheet(name, columns, rows):
    path = out / name
    path.write_text("\t".join(columns) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    return str(path)


# 1. Pooled objects: prefixed barcodes in sheet order, the capture as batch key, labels and the
#    guide modality carried.
pooled_sheet = sheet("pooled.tsv", ["sample", "h5mu"], [["L1", str(out / "L1.h5mu")], ["L2", str(out / "L2.h5mu")]])
r, m = run("pooled", ["--samples", pooled_sheet])
expected = [f"{s}_{c}" for s in ("L1", "L2") for c in captures[s].obs_names]
assert set(m.obs_names) <= set(expected)
order = [c for c in expected if c in set(m.obs_names)]
assert list(m.obs_names) == order
assert r["results"]["n_cells_input"] == 280
assert r["results"]["batches"] == {"key": "sample", "n_batches": 2, "names": ["L1", "L2"], "harmony": True}
assert r["results"]["cell_filter"]["mitochondrial"]["sample_key"] == "samplesheet"
pc = r["results"]["pooled_captures"]
assert pc["n_objects"] == 2 and pc["n_cells"] == 280 and pc["modalities_pooled"] == ["rna", "protein", "guide"]
assert pc["modalities_left_out"] == [] and pc["obs_columns_left_out"] == []
assert pc["captures"]["L1"]["n_cells_input"] == 150 and pc["captures"]["L2"]["n_cells_input"] == 130
assert pc["captures"]["L1"]["n_cells_final"] + pc["captures"]["L2"]["n_cells_final"] == m.n_obs == pc["n_cells_final"]
assert r["results"]["samples"]["L2"]["n_cells"] == 130
assert list(m.obs["capture"]) == [c.split("_")[0] for c in m.obs_names] == list(m.obs["batch"])
truth = pd.concat([captures[s].obs.set_axis([f"{s}_{c}" for c in captures[s].obs_names]) for s in ("L1", "L2")]).loc[m.obs_names]
assert np.array_equal(m.obs["dose"], truth["dose"])
# Every cell's guides are carried whole: the full guide list, the count, the single-target label
# (missing where the cell's guides hit several targets), the status, and the guide counts.
assert (truth["guide_count"] > 1).mean() > 0.5 and (truth["guide_assignment_status"] == "mixed_target").mean() > 0.5
assert list(m.obs["guide_call"]) == list(truth["guide_call"]) and "|" in "".join(m.obs["guide_call"])
assert np.array_equal(m.obs["guide_count"], truth["guide_count"])
assert list(m.obs["guide_assignment_status"]) == list(truth["guide_assignment_status"])
assert [x if isinstance(x, str) else "" for x in m.obs["guide_target"]] == [str(x) for x in truth["guide_target"]]
assert pc["modalities_never_dropped"] == ["guide"] and pc["obs_column_prefixes_never_dropped"] == ["guide_"]
assert list(m.obs["barcode_raw"]) == [c.split("_")[1] for c in m.obs_names]
assert set(m.mod) >= {"rna", "protein", "guide"} and list(m["guide"].obs_names) == list(m.obs_names)
guide_truth = np.vstack([captures[s]["guide"].X.toarray() for s in ("L1", "L2")])
keep = [expected.index(c) for c in m.obs_names]
assert np.array_equal(m["guide"].layers["counts"].toarray(), guide_truth[keep])
assert r["results"]["protein"]["normalization_used"] == "clr"

# 2. The same cells as one object, with the capture as batch and QC key: the same analysis.
one = {}
for name in ("rna", "protein", "guide"):
    parts = []
    for s in ("L1", "L2"):
        a = captures[s][name].copy()
        a.obs_names = [f"{s}_{c}" for c in a.obs_names]
        parts.append(a)
    one[name] = ad.concat(parts)
    one[name].layers["counts"] = one[name].X.copy()
joined = md.MuData(one)
obs = pd.concat([captures[s].obs.set_axis([f"{s}_{c}" for c in captures[s].obs_names]) for s in ("L1", "L2")])
obs["capture"] = pd.Categorical([c.split("_")[0] for c in obs.index])
joined.obs = obs
joined.write_h5mu(out / "joined.h5mu")
r1, m1 = run("joined", ["--input-h5mu", str(out / "joined.h5mu"), "--batch-key", "obs:capture", "--qc-sample-key", "obs:capture"])
assert list(m1.obs_names) == list(m.obs_names)
for name in ("rna", "protein"):
    assert np.array_equal(m[name].X.toarray(), m1[name].X.toarray()), name
    assert np.array_equal(m[name].obsm["X_pca"], m1[name].obsm["X_pca"]), name
    assert np.array_equal(m[name].obsm["X_pca_harmony"], m1[name].obsm["X_pca_harmony"]), name
for column in ("rna_leiden", "protein_leiden", "wnn_leiden"):
    assert list(m.obs[column]) == list(m1.obs[column]), column

# 3. With each capture's raw matrix, dsb runs within the capture: a capture's values in the
#    pooled run equal those of that capture run alone.
raw_sheet = sheet("raw.tsv", ["sample", "h5mu", "protein_raw_mex"],
                  [[s, str(out / f"{s}.h5mu"), str(out / f"raw_{s}")] for s in ("L1", "L2")])
r3, m3 = run("pooled_dsb", ["--samples", raw_sheet, "--cell-filter", "none"])
norm = r3["results"]["protein"]["normalization"]
assert r3["results"]["protein"]["normalization_used"] == "dsb" and norm["method"] == "dsb"
assert norm["scope"].startswith("within each sample") and set(norm["per_sample"]) == {"L1", "L2"}
assert norm["per_sample"]["L1"]["n_empty_droplets"] == 400 and norm["per_sample"]["L2"]["n_cells"] == 130
assert r3["results"]["samples"]["L1"]["n_empty_droplets"] == 400 and r3["params"]["resolved"]["protein_norm"] == "dsb"
for s in ("L1", "L2"):
    _, alone = run(f"alone_{s}", ["--input-h5mu", str(out / f"{s}.h5mu"), "--protein-raw-mex", str(out / f"raw_{s}"),
                                  "--cell-filter", "none"])
    rows = [i for i, c in enumerate(m3.obs_names) if c.startswith(s + "_")]
    assert [c.split("_")[1] for c in m3.obs_names[rows]] == list(alone.obs_names)
    assert np.array_equal(m3["protein"].X.toarray()[rows], alone["protein"].X.toarray()), s
    assert np.array_equal(m3.obs["protein_dsb_technical_component"].to_numpy()[rows],
                          alone.obs["protein_dsb_technical_component"].to_numpy()), s
# Select the same panel before comparing packaged and raw counts. Each capture
# must retain the same DSB values as its direct-input replay with that panel.
panel = list(reversed(PROTEINS[1:]))
panel_file = out / "protein_panel.txt"
panel_file.write_text("\n".join(panel) + "\n")
_, panel_pool = run("pooled_panel", ["--samples", raw_sheet, "--cell-filter", "none",
                                    "--protein-features", str(panel_file)])
assert list(panel_pool["protein"].var_names) == panel
for s in ("L1", "L2"):
    _, panel_alone = run(f"panel_{s}", ["--input-h5mu", str(out / f"{s}.h5mu"),
        "--protein-raw-mex", str(out / f"raw_{s}"), "--cell-filter", "none",
        "--protein-features", str(panel_file)])
    rows = [i for i, c in enumerate(panel_pool.obs_names) if c.startswith(s + "_")]
    assert np.array_equal(panel_pool["protein"].X.toarray()[rows], panel_alone["protein"].X.toarray()), s
    assert np.array_equal(panel_pool.obs["protein_dsb_technical_component"].to_numpy()[rows],
                          panel_alone.obs["protein_dsb_technical_component"].to_numpy()), s
# An explicit --protein-norm still wins.
r4, _ = run("pooled_clr", ["--samples", raw_sheet, "--cell-filter", "none", "--protein-norm", "clr"])
assert r4["results"]["protein"]["normalization_used"] == "clr"

# 4. Refusals.
for name, columns, rows, message in [
    ("mixed", ["sample", "h5mu", "rna_mex"], [["L1", str(out / "L1.h5mu"), str(out / "rna_L1")], ["L2", str(out / "L2.h5mu"), ""]],
     "not used together with h5mu"),
    ("partial", ["sample", "h5mu"], [["L1", str(out / "L1.h5mu")], ["L2", ""]], "has no h5mu while others do"),
    ("twice", ["sample", "h5mu"], [["L1", str(out / "L1.h5mu")], ["L1", str(out / "L2.h5mu")]], "listed twice"),
    ("raw_only", ["sample", "rna_mex", "protein_raw_mex"], [["L1", str(out / "rna_L1"), str(out / "raw_L1")]],
     "protein_raw_mex is given together with h5mu"),
    ("raw_partial", ["sample", "h5mu", "protein_raw_mex"],
     [["L1", str(out / "L1.h5mu"), str(out / "raw_L1")], ["L2", str(out / "L2.h5mu"), ""]], "no protein_raw_mex while others do")]:
    p = run(name, ["--samples", sheet(name + ".tsv", columns, rows)], check=False)
    assert p.returncode != 0 and message in p.stderr, (name, p.stderr[-500:])
bare = captures["L2"].copy()
bare.obs = bare.obs.drop(columns=["guide_call"])
bare.write_h5mu(out / "bare.h5mu")
p = run("no_calls", ["--samples", sheet("no_calls.tsv", ["sample", "h5mu"], [["L1", str(out / "L1.h5mu")], ["L2", str(out / "bare.h5mu")]])],
        check=False)
assert p.returncode != 0 and "'guide_call' is not in every capture's object" in p.stderr, p.stderr[-500:]
other = captures["L2"].copy()
other.mod["rna"].var_names = ["X" + g for g in GENES]
other.write_h5mu(out / "other.h5mu")
p = run("features", ["--samples", sheet("features.tsv", ["sample", "h5mu"], [["L1", str(out / "L1.h5mu")], ["L2", str(out / "other.h5mu")]])],
        check=False)
assert p.returncode != 0 and "modality rna: features differ" in p.stderr, p.stderr[-500:]
p = run("global_raw", ["--samples", pooled_sheet, "--protein-raw-mex", str(out / "raw_L1")], check=False)
assert p.returncode != 0 and "samplesheet column protein_raw_mex" in p.stderr, p.stderr[-500:]

# 5. A samplesheet without h5mu values is read as before: matrices per sample, no pooling record.
old_sheet = sheet("old.tsv", ["sample", "rna_mex"], [["L1", str(out / "rna_L1")], ["L2", str(out / "rna_L2")]])
r5, m5 = run("old", ["--samples", old_sheet])
assert "pooled_captures" not in r5["results"] and "capture" not in m5.obs
assert r5["results"]["batches"]["key"] == "sample" and set(m5.obs_names) <= set(expected)
assert list(m5.obs_names) == list(m.obs_names) and set(m5.mod) == {"rna"}
assert np.array_equal(m5["rna"].X.toarray(), m["rna"].X.toarray())

# 6. Leiden rounds on the joined object (RNA, protein and WNN graphs). The default restarts until
#    stable and ends with a vertex sweep; `--leiden-rounds 1` is one call with the library's settings.
joined_args = ["--input-h5mu", str(out / "joined.h5mu"), "--batch-key", "obs:capture", "--qc-sample-key", "obs:capture"]
assert r1["params"]["resolved"]["leiden_rounds"] == "until-stable"
r6, m6 = run("joined_one_round", joined_args + ["--leiden-rounds", "1"])
assert r6["params"]["resolved"]["leiden_rounds"] == "1"
graphs = {"rna": lambda x: x["rna"].obsp["connectivities"], "protein": lambda x: x["protein"].obsp["connectivities"],
          "wnn": lambda x: x.obsp["wnn_connectivities"]}
for name, graph in graphs.items():
    # The same graph and seed in both runs: nothing before clustering depends on the option.
    assert (graph(m1) != graph(m6)).nnz == 0, name
    one, default = r6["results"][name]["clusters"], r1["results"][name]["clusters"]
    assert one["seed"] == default["seed"] and not default["parallel"] and default["deterministic"]
    assert one["rounds_mode"] == "1" and one["rounds"] == 1 and one["round_kept"] == 1
    assert one["round_modularity"] == [one["modularity"]] and one["settings"]["tolerance"] == 0.01
    assert one["settings"]["max_iterations"] == 20 and one["settings"]["max_passes"] == 10
    assert default["rounds_mode"] == "until-stable" and default["settings"]["tolerance"] == 0
    rounds = default["rounds"]
    assert rounds == len(default["round_modularity"]) == len(default["round_n_clusters"]) >= 2
    assert not default["restart_cap_hit"]
    # The last round is the one that brought no gain; the one before it is the best restarted round.
    restarted = default["round_modularity"][rounds - 2]
    assert restarted == max(default["round_modularity"][:-1]) and default["round_modularity"][-1] <= restarted + 1e-9
    # The one-round call is the floor: its partition is kept when it scores higher.
    assert default["one_round_modularity"] == one["modularity"] and default["one_round_n_clusters"] == one["n_clusters"]
    column = name + "_leiden"
    # The vertex sweep starts from the partition the rounds and the floor kept, and its partition is
    # kept only when it scores higher. One round makes no sweep.
    sweep = default["vertex_sweep"]
    assert "vertex_sweep" not in one
    assert set(sweep) == {"kept", "cells_moved", "modularity_before", "modularity_after", "n_clusters_before",
                          "n_clusters_after", "iterations"}
    if default["one_round_kept"]:
        assert one["modularity"] >= restarted and default["round_kept"] == 0
        assert sweep["modularity_before"] == one["modularity"] and sweep["n_clusters_before"] == one["n_clusters"]
    else:
        assert default["round_kept"] == rounds - 1 and sweep["modularity_before"] == restarted
        assert sweep["n_clusters_before"] == default["round_n_clusters"][rounds - 2]
    changed = sum(a != b for a, b in zip(m1.obs[column], m6.obs[column]))
    if sweep["kept"]:
        assert sweep["modularity_after"] > sweep["modularity_before"] and sweep["cells_moved"] > 0
        assert default["modularity"] == sweep["modularity_after"] and default["n_clusters"] == sweep["n_clusters_after"]
    else:
        assert default["modularity"] == sweep["modularity_before"] and default["n_clusters"] == sweep["n_clusters_before"]
        if default["one_round_kept"]:
            assert changed == 0, name
    assert sweep["n_clusters_after"] <= sweep["n_clusters_before"] and sweep["cells_moved"] >= 0
    assert default["modularity"] >= sweep["modularity_before"] >= one["modularity"], (name, default["modularity"], one["modularity"])
    for key in ("method", "objective", "resolution", "seed_role", "passes", "iterations", "seconds"):
        assert key in one and key in default, key
# A repeat of the default gives the same labels. (Thread counts are checked on the function in the
# unit tests: here the graphs themselves come from steps before clustering.)
_, m7 = run("joined_repeat", joined_args)
for column in ("rna_leiden", "protein_leiden", "wnn_leiden"):
    assert list(m1.obs[column]) == list(m7.obs[column]), column
p = run("bad_rounds", joined_args + ["--leiden-rounds", "2"], check=False)
assert p.returncode != 0 and "invalid value for --leiden-rounds" in p.stderr, p.stderr[-500:]
print("Pooled captures equal the joined object; dsb within each capture; refusals and the old samplesheet path checked; "
      "Leiden rounds checked")
