"""Check run --leiden-engine leidenalg and igraph, their options (--leiden-iterations,
--leiden-generator, --leiden-numbering, --leiden-min-cluster-size) and the clustering that
--cluster-compat scanpy sets, through the run stage.

The label files in scanpy_compat/ (leiden_run_labels.tsv, leiden_run_reference.tsv) were written by
scanpy 1.11.5 with leidenalg 0.12.0 and igraph 1.0.0, and by SnapATAC2 2.8.0, on the graph of
scanpy's own chain with scale() on the constructed counts of scanpy_compat_inputs.py
(validation/scanpy_compat/make_reference_leiden_run.py). The run stage is given the same counts
and --rna-pca-scale yes beside the scanpy values; its graph does not depend on the seed.

Two checks for every call and seed:
  1. the labels of the run stage are those the library interface returns on the run's own graph
     (msa_graph_compat_probe on the graph read from the output object): the run stage hands the
     graph over as the engines were checked;
  2. when the run's graph is scanpy's bit for bit (the digests of digests.tsv), the labels of the
     run stage are the package's, cell by cell, cluster numbers included. The run's embedding
     agrees with scanpy's to rounding only, so on another processor the graph could differ in a
     weight; the test then says so and check 1 stands alone.
"""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parent))
import scanpy_compat_inputs as inputs  # noqa: E402

exe, probe, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
ref = Path(__file__).resolve().parent / "scanpy_compat"
out.mkdir(parents=True, exist_ok=False)
digests = dict(line.split("\t") for line in (ref / "digests.tsv").read_text().splitlines())
reference = dict(line.split("\t") for line in (ref / "leiden_run_reference.tsv").read_text().splitlines())
theirs = pd.read_csv(ref / "leiden_run_labels.tsv", sep="\t", dtype=str)
N, G = inputs.N_CELLS, inputs.N_GENES
MIN_CLUSTER = int(reference["snap_min_cluster_size"])
assert reference["version:leidenalg"] == "0.12.0" and reference["version:igraph"] == "1.0.0"

counts, _ = inputs.counts()
cells = [f"cell{i}" for i in range(N)]
ad.AnnData(counts, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=[f"gene{j}" for j in range(G)])).write_h5ad(out / "counts.h5ad")
base = [exe, "run", "--input-h5ad", out / "counts.h5ad", "--cell-filter", "none", "--doublets", "none", "--umap", "no", "--threads", "1"]
# scanpy's chain with scale(); the constructed matrix is not filtered and needs fewer than 50 components
chain = ["--rna-compat", "scanpy", "--cluster-compat", "scanpy", "--rna-pca-scale", "yes", "--rna-gene-min-cells", "0",
         "--rna-n-pcs", inputs.N_COMPS]


def digest(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def run(name, extra, ok=True, markers=False):
    args = base + extra + ["--out-dir", out / name] + ([] if markers else ["--markers", "none"])
    p = subprocess.run([str(a) for a in args], capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (name, p.stderr[-2000:])
    if not ok:
        return p.stderr
    record = json.loads((out / name / "run_record.json").read_text())
    r = {"resolved": record["params"]["resolved"], "results": record["results"], "dir": out / name}
    with h5py.File(out / name / "analysis.h5mu", "r") as f:
        m = f["mod/rna"]
        g = m["obsp/connectivities"]
        conn = sparse.csr_matrix((g["data"][()], g["indices"][()], g["indptr"][()]), shape=tuple(g.attrs["shape"]))
        conn.sort_indices()
        r["connectivities"] = conn
        column = m["obs/leiden"]
        r["codes"] = column["codes"][()].astype(np.int64)
        r["categories"] = [c.decode() if isinstance(c, bytes) else c for c in column["categories"][()]]
    r["labels"] = np.array([r["categories"][c] if c >= 0 else "-1" for c in r["codes"]])
    table = pd.read_csv(out / name / "tables" / "cells.tsv", sep="\t", dtype=str, keep_default_na=False)
    r["cells_table"] = table["rna_leiden"].to_numpy()
    return r


def graph_is_scanpys(conn):
    return (digest(conn.indptr.astype(np.int64)) == digests["connectivities_indptr"]
            and digest(conn.indices.astype(np.int32)) == digests["connectivities_indices"]
            and digest(conn.data.astype(np.float32)) == digests["connectivities_data"])


def write_entries(conn, path):
    coo = conn.tocoo()
    with open(path, "w") as f:
        for i, j, w in zip(coo.row, coo.col, coo.data):
            f.write(f"{i}\t{j}\t{float(np.float32(w))!r}\n")


def probe_labels(name, mode, edges, seed, options):
    d = out / f"probe_{name}"
    p = subprocess.run([probe, f"mode={mode}", f"out={d}", f"n={N}", f"edges={edges}", f"seeds={seed}"] + options,
                       capture_output=True, text=True)
    assert p.returncode == 0, (name, p.stderr[-2000:])
    return pd.read_csv(d / "labels.tsv", sep="\t", dtype=str)[f"s{seed}"].to_numpy()


# name of the reference column -> the options beside the scanpy values, and the probe's call
CASES = {
    "leidenalg": ([], "graph", ["engine=leidenalg"]),
    "leidenalg_res2": (["--resolution", "2"], "graph", ["engine=leidenalg", "resolution=2"]),
    "leidenalg_iter2": (["--leiden-iterations", "2"], "graph", ["engine=leidenalg", "iterations=2"]),
    "leidenalg_unit": (["--cluster-weights", "unit"], "graph", ["engine=leidenalg", "weights=unit"]),
    "igraph2": (["--leiden-engine", "igraph", "--leiden-iterations", "2"], "entries",
                ["weights=graph", "iterations=2", "igraph_generator=numpy", "number=library"]),
    "igraph": (["--leiden-engine", "igraph"], "entries", ["weights=graph", "iterations=-1", "igraph_generator=numpy", "number=library"]),
    "igraph2_unit": (["--leiden-engine", "igraph", "--leiden-iterations", "2", "--cluster-weights", "unit"], "entries",
                     ["weights=unit", "iterations=2", "igraph_generator=numpy", "number=library"]),
    "snap": (["--leiden-engine", "igraph", "--cluster-weights", "unit", "--leiden-generator", "python", "--leiden-numbering", "size",
              "--leiden-min-cluster-size", MIN_CLUSTER], "entries",
             ["weights=unit", "iterations=-1", "igraph_generator=python", "number=size", f"min_cluster={MIN_CLUSTER}"]),
}
edges = None
runs = {}
same_graph, package_labels, probe_same = 0, 0, 0
for column in theirs.columns:
    name, seed = column.rsplit("_s", 1)
    options, mode, probe_options = CASES[name]
    r = run(column, chain + options + ["--seed", seed], markers=(column == "leidenalg_s1"))
    runs[column] = r
    conn = r["connectivities"]
    assert (conn != conn.T).nnz == 0 and conn.diagonal().sum() == 0, "the graph is symmetric and has no diagonal"
    if edges is None:
        edges = out / "run_graph_entries.tsv"
        write_entries(conn, edges)
        first = conn
    else:
        # the graph of the run stage does not depend on the seed or on the clustering options
        assert (conn != first).nnz == 0, column
    # 1. the run stage against the library interface on the run's own graph
    lib = probe_labels(column, mode, edges, seed, probe_options)
    assert np.array_equal(r["labels"], lib), (column, "the run stage's labels are not those of the engine on its graph")
    probe_same += 1
    # 2. against the package's labels, when the graph is the package's
    if graph_is_scanpys(conn):
        same_graph += 1
        assert np.array_equal(r["labels"], theirs[column].to_numpy()), (column, "labels differ from the package's on the same graph")
        package_labels += 1
    # the object, the table and the record agree
    assert np.array_equal(np.where(r["labels"] == "-1", "", r["labels"]), r["cells_table"]), column
    clusters = r["results"]["rna"]["clusters"]
    assert clusters["engine"] == ("leidenalg" if name.startswith("leidenalg") else "igraph")
    assert clusters["n_clusters"] == len(set(r["labels"]) - {"-1"}), column
    assert clusters["n_clusters"] == int(reference[f"clusters:{column}"]) or not graph_is_scanpys(conn), column
    assert r["categories"] == [str(k) for k in range(len(r["categories"]))]
    assert set(r["codes"][r["codes"] >= 0]) == set(range(clusters["n_clusters"])), (column, "numbers without a gap")

# ---- The record of the value and of the single options ----------------------------------------------
res = runs["leidenalg_s1"]["resolved"]
assert res["cluster_compat"] == "scanpy" and res["cluster"] == "leiden" and res["leiden_engine"] == "leidenalg"
assert res["leiden_iterations"] == "until-stable" and res["resolution"] == 1 and res["cluster_weights"] == "graph"
assert res["cluster_self_loops"] is False and res["cluster_singletons"] == "keep"
assert "leiden(resolution = 1" in res["cluster_compat_reference"] and "leidenalg 0.12.0" in res["cluster_compat_reference"]
assert "sc.tl.leiden(" in res["leiden_call"] and "leidenalg 0.12.0" in res["leiden_call"] and 'flavor = "leidenalg"' in res["leiden_call"]
assert not any(s.startswith("clustering:") for s in res["cluster_compat_not_reproduced"])   # the clustering is the value's
assert any(s.startswith("Leiden moves:") and "leidenalg 0.12.0" in s for s in res["cluster_compat_not_reproduced"])
assert not any(s.startswith("leiden() arguments") for s in res["cluster_compat_not_reproduced"])
for key in ("leiden_generator", "leiden_numbering", "leiden_min_cluster_size"):
    assert key not in res, key
clusters = runs["leidenalg_s1"]["results"]["rna"]["clusters"]
assert "leidenalg 0.12.0" in clusters["method"] and "sc.tl.leiden(" in clusters["call"] and clusters["iterations"] >= 1
assert clusters["seed"] == 1 and "4357" in clusters["seed_role"]
assert any(s.startswith("leiden() arguments") and "--resolution 2" in s for s in runs["leidenalg_res2_s1"]["resolved"]["cluster_compat_not_reproduced"])
assert any(s.startswith("leiden() arguments") and "--leiden-iterations 2" in s for s in runs["leidenalg_iter2_s1"]["resolved"]["cluster_compat_not_reproduced"])
assert "use_weights = False" in runs["leidenalg_unit_s1"]["resolved"]["leiden_call"]
tut = runs["igraph2_s1"]["resolved"]
assert tut["leiden_engine"] == "igraph" and tut["leiden_iterations"] == 2 and tut["leiden_generator"] == "numpy"
assert tut["leiden_numbering"] == "library" and tut["leiden_min_cluster_size"] == 0
assert 'flavor = "igraph"' in tut["leiden_call"] and "igraph 1.0.0" in tut["leiden_call"] and "n_iterations = 2" in tut["leiden_call"]
assert any(s.startswith("clustering:") and "igraph 1.0.0" in s for s in tut["cluster_compat_not_reproduced"])
assert runs["igraph2_s1"]["results"]["rna"]["clusters"]["iterations_asked"] == 2
snap = runs["snap_s1"]
assert "snap.tl.leiden(" in snap["resolved"]["leiden_call"] and "SnapATAC2 2.8.0" in snap["resolved"]["leiden_call"]
assert snap["resolved"]["leiden_min_cluster_size"] == MIN_CLUSTER and snap["resolved"]["leiden_numbering"] == "size"
sc_rec = snap["results"]["rna"]["clusters"]
assert sc_rec["min_cluster_size"] == MIN_CLUSTER and sc_rec["cells_in_small_clusters"] == int((snap["labels"] == "-1").sum()) > 0
# the kept clusters are numbered by decreasing size and every one has at least the smallest size
sizes = [int((snap["labels"] == str(k)).sum()) for k in range(sc_rec["n_clusters"])]
assert sizes == sorted(sizes, reverse=True) and min(sizes) >= MIN_CLUSTER

# ---- The marker groups are the run's own clusters under the library's numbers --------------------------
m = runs["leidenalg_s1"]
table = pd.read_csv(m["dir"] / "tables" / "markers_rna.tsv", sep="\t", dtype={"group": str})
assert m["results"]["markers"]["groups"] == "rna clusters"
assert list(dict.fromkeys(table["group"])) == [str(k) for k in range(len(m["categories"]))]
# a cell without a label is in no marker group
sm = run("snap_markers", chain + CASES["snap"][0] + ["--seed", "1", "--markers", "wilcoxon", "--marker-top", "5"], markers=True)
st = pd.read_csv(sm["dir"] / "tables" / "markers_rna.tsv", sep="\t", dtype={"group": str})
assert np.array_equal(sm["labels"], snap["labels"]) and "-1" not in set(st["group"])
assert sm["results"]["markers"]["n_groups"] == sm["results"]["rna"]["clusters"]["n_clusters"] == len(set(st["group"]))

# ---- The engines without the value: this command's own graph, the library's numbers ----------------------
own = run("own_graph", ["--rna-n-pcs", inputs.N_COMPS, "--leiden-engine", "leidenalg", "--seed", "2"])
write_entries(own["connectivities"], out / "own_graph_entries.tsv")
assert np.array_equal(own["labels"], probe_labels("own_graph", "graph", out / "own_graph_entries.tsv", 2, ["engine=leidenalg"]))
assert "cluster_compat_reference" not in own["resolved"] and own["resolved"]["leiden_engine"] == "leidenalg"
repeat = run("repeat", chain + ["--seed", "0", "--threads", "2"])   # a repeat, on two threads: the same labels
assert np.array_equal(repeat["labels"], runs["leidenalg_s0"]["labels"])
# the suite's own engine beside the value: its labels, numbered by size
gve = run("gve", chain + ["--leiden-engine", "gve", "--seed", "1"])
assert gve["resolved"]["leiden_engine"] == "gve" and "leiden_call" not in gve["resolved"]
assert any(s.startswith("clustering:") and "--leiden-engine gve" in s for s in gve["resolved"]["cluster_compat_not_reproduced"])
# defaults: none of the new entries
default = run("default", ["--rna-n-pcs", inputs.N_COMPS])
for key in ("leiden_engine", "leiden_iterations", "leiden_call", "leiden_labels", "leiden_generator", "cluster_compat"):
    assert key not in default["resolved"], key
assert "call" not in default["results"]["rna"]["clusters"]

# ---- Options that do not combine ---------------------------------------------------------------------------
assert "--leiden-iterations" in run("bad_iterations", ["--leiden-iterations", "2"], ok=False)
assert "needs --leiden-engine igraph" in run("bad_generator", chain + ["--leiden-generator", "python"], ok=False)
assert "--leiden-numbering size" in run("bad_min", ["--leiden-engine", "igraph", "--leiden-min-cluster-size", "5"], ok=False)
assert "no self-edges" in run("bad_loops", ["--leiden-engine", "igraph", "--cluster-self-loops", "yes"], ok=False)
assert "invalid value for --leiden-engine" in run("bad_engine", ["--leiden-engine", "leiden"], ok=False)
assert "RandomState" in run("bad_seed", ["--leiden-engine", "igraph", "--seed", "4294967296"], ok=False)
assert "leaves no cluster" in run("bad_size", chain + ["--leiden-engine", "igraph", "--leiden-numbering", "size",
                                                        "--leiden-min-cluster-size", N + 1], ok=False)

print("scanpy_leiden_run: all checks passed;", probe_same, "runs with the labels of the library interface on the run's graph;",
      same_graph, "of", len(theirs.columns), "runs on scanpy's graph bit for bit, of which", package_labels,
      "with the package's labels (leidenalg 0.12.0, igraph 1.0.0 through scanpy 1.11.5 and SnapATAC2 2.8.0)")
