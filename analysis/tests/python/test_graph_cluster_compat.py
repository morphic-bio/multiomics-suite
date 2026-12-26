"""Check run --cluster-compat seurat5, --joint-compat seurat5 and their single options.

The values set Seurat's own numbers (FindNeighbors(dims = 1:10, k.param = 20), FindClusters(resolution
= 0.8), FindMultiModalNeighbors(k.nn = 20, knn.range = 200)). The reference files were written with
k.param = 15, which the probe and the run-stage checks give explicitly (k=14, --knn-k 14).

The reference files in graph_cluster_compat/ are what Seurat 5.3.0 returns for the constructed
embeddings emb_a/b/c.tsv (150 cells) with exact neighbours: the SNN graph of
FindNeighbors(k.param = 15), the labels of FindClusters(algorithm = 4) on it with the modularity
the Leiden library reported, and the modality weights, bandwidths, weighted neighbours and wsnn
graph of FindMultiModalNeighbors(k.nn = 10, knn.range = 50) for two and for three modalities.
The annoy_* files are Seurat as shipped, with its approximate search (annoy), on emb_p/q.tsv (600
cells) and emb_t.tsv (a lattice with equal distances and identical cells): the neighbour lists of
FindNeighbors(k.param = 15) as returned, and for FindMultiModalNeighbors(k.nn = 10, knn.range =
40) the lists of its two searches, the modality weights, bandwidths, distances to the first
neighbour and weighted neighbours; annoy_summary.tsv has the sizes of the graphs.
validation/graph_cluster_compat/ has the scripts that wrote them.
"""
import json
from pathlib import Path
import subprocess
import sys

import mudata as md
import numpy as np

exe, probe, out = sys.argv[1], sys.argv[2], Path(sys.argv[3])
ref = Path(__file__).resolve().parent / "graph_cluster_compat"
out.mkdir(parents=True, exist_ok=False)
md.set_options(pull_on_update=False)


def call(args, ok=True):
    p = subprocess.run([str(a) for a in args], capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (args, p.stderr[-2000:])
    return p


def edges(path):
    g = {}
    for line in open(path):
        i, j, w = line.split()
        if i != j:
            g[(min(int(i), int(j)), max(int(i), int(j)))] = float(w)
    return g


def same_graph(a, b, what):
    assert set(a) == set(b), (what, len(a), len(b), len(set(a) ^ set(b)))
    worst = max(abs(a[k] - b[k]) for k in a)
    assert worst < 2e-6, (what, worst)


emb = {}
for name in "abcpqt":
    emb[name] = np.loadtxt(ref / f"emb_{name}.tsv")
    emb[name].astype("<f8").tofile(out / f"emb_{name}.bin")
n = emb["a"].shape[0]
arg = {name: f"emb={name}:{out / ('emb_' + name + '.bin')}:{emb[name].shape[1]}" for name in "abcpqt"}

# ---- FindNeighbors(k.param = 15): --knn-k 14 --graph snn gives Seurat's graph, edge for edge.
compat = ["k=14", "graph=snn", "weights=unit", "loops=yes", "singletons=merge"]
call([probe, "mode=cluster", f"out={out / 'snn'}", f"n={n}", arg["a"], "seeds=0,1,2,3,4"] + compat)
same_graph(edges(out / "snn/graph.tsv"), edges(ref / "snn_a.tsv"), "snn")
call([probe, "mode=cluster", f"out={out / 'snn15'}", f"n={n}", arg["a"], "k=15", "graph=snn"])
assert set(edges(out / "snn15/graph.tsv")) != set(edges(ref / "snn_a.tsv"))  # --knn-k does not count the cell

# ---- FindClusters(algorithm = 4): the objective. The modularity the Leiden library reported for
# Seurat's partition is that of the graph with every edge counted 1 and one self-edge per cell.
reported = float((ref / "leiden_a_modularity.txt").read_text())
score = [probe, "mode=graph", f"n={n}", f"edges={ref / 'snn_a.tsv'}", f"labels={ref / 'leiden_a_labels.tsv'}"]
q = {}
for name, options in {"seurat": ["weights=unit", "loops=yes"], "unit": ["weights=unit"], "loops": ["loops=yes"], "default": []}.items():
    call(score + [f"out={out / ('score_' + name)}"] + options)
    q[name] = json.loads((out / f"score_{name}/record.json").read_text())["supplied_labels_modularity"]
assert abs(q["seurat"] - reported) < 1e-9, (q, reported)  # the record prints ten digits
assert min(abs(q[k] - reported) for k in ("unit", "loops", "default")) > 1e-4, (q, reported)
# The suite's own Leiden on that objective: never below the library's partition by more than 1%,
# and the record names what it read.
runs = json.loads((out / "snn/record.json").read_text())["runs"]
for r in runs.values():
    assert r["edge_weights"] == "unit" and r["self_loops"] is True and r["rounds_mode"] == "until-stable"
    assert r["modularity"] > reported - 0.01, (r["modularity"], reported)
    assert r["clusters_of_one_cell"] == 0

# The second engine on the same objective: seeded with the seed itself, ten iterations, one result per seed.
call([probe, "mode=cluster", f"out={out / 'snn_reference'}", f"n={n}", arg["a"], "seeds=1,2,3,4,5", "engine=reference"] + compat)
call([probe, "mode=cluster", f"out={out / 'snn_reference_again'}", f"n={n}", arg["a"], "seeds=1,2,3,4,5", "engine=reference"] + compat)
assert (out / "snn_reference/labels.tsv").read_bytes() == (out / "snn_reference_again/labels.tsv").read_bytes()
for s, r in json.loads((out / "snn_reference/record.json").read_text())["runs"].items():
    assert r["engine"] == "reference" and r["edge_weights"] == "unit" and r["self_loops"] is True and r["iterations"] == 10
    assert r["seed"] == int(s[1:]) and r["modularity"] > reported - 0.01, (r["modularity"], reported)

# The third engine on the same graph: for Seurat's seed it returns Seurat's clusters (FindClusters(algorithm = 4,
# random.seed = 1) on this graph), cell for cell; Seurat numbers clusters from 1.
call([probe, "mode=graph", f"out={out / 'seurat5_a'}", f"n={n}", f"edges={ref / 'snn_a.tsv'}", "seeds=1", "engine=seurat5",
      "weights=unit", "loops=yes", "singletons=merge"])
got = np.loadtxt(out / "seurat5_a/labels.tsv", skiprows=1, dtype=int)
want = np.loadtxt(ref / "leiden_a_labels.tsv", dtype=int).reshape(-1)
assert (got + 1 == want).all() if want.min() == 1 else (got == want).all(), "seurat5 engine: labels differ from Seurat's"
# A neighbour graph of 400 cells (Seurat's FindNeighbors on a real embedding): the library's labels for seeds 1 to 10.
lib = Path(__file__).resolve().parent / "leiden_seurat5"
call([probe, "mode=graph", f"out={out / 'seurat5_pbmc400'}", "n=400", f"edges={lib / 'pbmc400_snn.tsv'}", "seeds=1,2,3,4,5,6,7,8,9,10",
      "engine=seurat5", "weights=unit", "loops=yes"])
got = np.loadtxt(out / "seurat5_pbmc400/labels.tsv", skiprows=1, dtype=int)
want = np.loadtxt(lib / "pbmc400_leiden_labels.tsv", dtype=int)
same_labels = 0
for s in range(10):
    pairs = set(zip(got[:, s].tolist(), want[:, s].tolist()))
    assert len(pairs) == len(set(got[:, s].tolist())) == len(set(want[:, s].tolist())), f"seurat5 engine: partition of seed {s + 1} differs"
    same_labels += int((got[:, s] + 1 == want[:, s]).all())
assert same_labels >= 8, same_labels  # clusters of equal size can be numbered in another order
runs = json.loads((out / "seurat5_pbmc400/record.json").read_text())["runs"]
assert all(r["engine"] == "seurat5" and r["iterations"] == 10 and "randomness" not in r for r in runs.values())

# ---- FindMultiModalNeighbors: weights, bandwidths, weighted neighbours and wsnn.
seurat = ["wnn_k=10", "wnn_krange=50", "bandwidth=snn-far", "scores=pairwise", "kself=yes", "wgraph=snn"]
for tag, mods in (("wnn2", "ab"), ("wnn3", "abc")):
    call([probe, "mode=wnn", f"out={out / tag}", f"n={n}"] + [arg[m] for m in mods] + seurat)
    got = np.loadtxt(out / tag / "weights.tsv", skiprows=1).reshape(n, len(mods), 3)  # weight, nearest, width
    want = np.loadtxt(ref / f"{tag}_weights.tsv").reshape(n, len(mods), 2)            # weight, bandwidth
    assert np.abs(got[:, :, 0] - want[:, :, 0]).max() < 1e-10, tag
    assert np.abs(got[:, :, 2] - want[:, :, 1]).max() < 1e-10, tag
    assert np.abs(got[:, :, 0].sum(axis=1) - 1).max() < 1e-12
    lists = np.fromfile(out / tag / "wnn_idx.bin", dtype="<i4").reshape(n, 10)
    assert (lists == np.loadtxt(ref / f"{tag}_neighbors.tsv", dtype=int)).all(), tag
    same_graph(edges(out / tag / "graph.tsv"), edges(ref / f"{tag}_wsnn.tsv"), tag)
    # Each single option is needed: without it the weights or the graph are not Seurat's.
    for drop in ("bandwidth=snn-far", "kself=yes", "wgraph=snn") + (("scores=pairwise",) if tag == "wnn3" else ()):
        name = f"{tag}_without_{drop.split('=')[0]}"
        call([probe, "mode=wnn", f"out={out / name}", f"n={n}"] + [arg[m] for m in mods] + [o for o in seurat if o != drop])
        other = np.loadtxt(out / name / "weights.tsv", skiprows=1)
        other = other.reshape(n, len(mods), -1)[:, :, 0]
        if drop == "wgraph=snn":
            assert np.abs(other - want[:, :, 0]).max() < 1e-10
            assert set(edges(out / name / "graph.tsv")) != set(edges(ref / f"{tag}_wsnn.tsv"))
        else:
            assert np.abs(other - want[:, :, 0]).max() > 1e-3, name

# ---- Seurat as shipped: annoy. The lists of FindNeighbors(k.param = 15), cell for cell.
summary = dict(line.rstrip("\n").split("\t") for line in open(ref / "annoy_summary.tsv"))


def snn_from_lists(lists):
    """Seurat's rule on neighbour lists as returned: shared / (2 k - shared), edges under 1/15 dropped."""
    k = lists.shape[1]
    member = np.zeros((lists.shape[0], lists.shape[0]), dtype=np.int32)
    member[np.repeat(np.arange(lists.shape[0]), k), lists.ravel()] = 1
    shared = member @ member.T
    weight = shared / (2.0 * k - shared)
    return {(i, j): weight[i, j] for i, j in zip(*np.nonzero(np.triu(weight >= 1 / 15, 1)))}


for name in "pt":
    cells = emb[name].shape[0]
    want = np.loadtxt(ref / f"annoy_{name}_neighbors.tsv", dtype=int)
    for threads in (1, 3):
        call([probe, "mode=lists", f"out={out / f'lists_{name}_{threads}'}", f"n={cells}", arg[name], "items=15", f"threads={threads}"])
        got = np.fromfile(out / f"lists_{name}_{threads}" / f"lists_{name}_idx.bin", dtype="<i4").reshape(cells, 15)
        assert (got == want).all(), (name, threads, int((got != want).any(axis=1).sum()))
    distances = np.fromfile(out / f"lists_{name}_1" / f"lists_{name}_dist.bin", dtype="<f8").reshape(cells, 15)
    assert (distances == distances.astype("<f4")).all() and (np.diff(distances, axis=1) >= 0).all()
    assert int(summary[f"{name}_rows_differing_from_exact"]) > 0  # the reference is not the exact lists
    # --knn-method annoy --knn-k 14 --graph snn: the graph of those lists, which is Seurat's.
    call([probe, "mode=cluster", f"out={out / f'annoy_{name}'}", f"n={cells}", arg[name], "knn=annoy", "k=14", "graph=snn"])
    graph = edges(out / f"annoy_{name}" / "graph.tsv")
    same_graph(graph, snn_from_lists(want), f"annoy {name} snn from Seurat's lists")
    assert len(graph) == int(summary[f"{name}_snn_edges"])
    assert abs(sum(graph.values()) - float(summary[f"{name}_snn_weight_sum"])) < 2e-3
    record = json.loads((out / f"annoy_{name}" / "record.json").read_text())
    assert record["knn_method"].startswith("approximate (annoy v1.17.3") and "search_k 750" in record["knn_method"]
# On p the exact search gives another graph (on the lattice it gives the same sets of cells).
call([probe, "mode=cluster", f"out={out / 'exact_p'}", "n=600", arg["p"], "knn=exact", "k=14", "graph=snn"])
assert set(edges(out / "exact_p/graph.tsv")) != set(edges(out / "annoy_p/graph.tsv"))
# Equal distances come in cell order; of identical cells the earlier one is first in both lists.
lattice = np.loadtxt(ref / "annoy_t_neighbors.tsv", dtype=int)
assert int(summary["t_rows_cell_not_first"]) == 2 and (lattice[125, 0], lattice[126, 0]) == (7, 60)
assert int(summary["t_rows_with_equal_distances"]) == lattice.shape[0]
same_graph(edges(out / "annoy_t/graph.tsv"), edges(ref / "annoy_t_snn.tsv"), "annoy lattice snn")
# Other trees or another search-k are other lists.
for extra in ("trees=10", "search_k=200"):
    call([probe, "mode=lists", f"out={out / ('lists_p_' + extra.split('=')[0])}", "n=600", arg["p"], "items=15", extra])
    other = np.fromfile(out / ("lists_p_" + extra.split("=")[0]) / "lists_p_idx.bin", dtype="<i4").reshape(600, 15)
    assert (other != np.loadtxt(ref / "annoy_p_neighbors.tsv", dtype=int)).any(), extra

# ---- Seurat as shipped: FindMultiModalNeighbors(k.nn = 10, knn.range = 40) with its two annoy searches.
seurat_annoy = ["knn=annoy", "wnn_k=10", "wnn_krange=40", "bandwidth=snn-far", "scores=pairwise", "kself=yes", "wgraph=snn"]
call([probe, "mode=wnn", f"out={out / 'annoy_wnn'}", "n=600", arg["p"], arg["q"], "threads=2"] + seurat_annoy)
for name, which, items in (("p", "first", 10), ("q", "first", 10), ("p", "second", 40)):
    got = np.fromfile(out / "annoy_wnn" / f"lists_{name}_{'pred' if which == 'first' else 'cand'}.bin", dtype="<i4").reshape(600, items)
    assert (got == np.loadtxt(ref / f"annoy_wnn_{name}_{which}.tsv", dtype=int)).all(), (name, which)
got = np.loadtxt(out / "annoy_wnn/weights.tsv", skiprows=1).reshape(600, 2, 3)  # weight, nearest, width
want = np.loadtxt(ref / "annoy_wnn_weights.tsv").reshape(600, 2, 3)            # weight, bandwidth, nearest
assert np.abs(got[:, :, 0] - want[:, :, 0]).max() < 1e-10
assert np.abs(got[:, :, 2] - want[:, :, 1]).max() < 1e-10
assert (got[:, :, 1] == want[:, :, 2]).all()  # annoy's own single-precision distance
lists = np.fromfile(out / "annoy_wnn/wnn_idx.bin", dtype="<i4").reshape(600, 10)
assert (lists == np.loadtxt(ref / "annoy_wnn_neighbors.tsv", dtype=int)).all()
graph = edges(out / "annoy_wnn/graph.tsv")
assert len(graph) == int(summary["wnn_wsnn_edges"]) and abs(sum(graph.values()) - float(summary["wnn_wsnn_weight_sum"])) < 2e-3
# With exact neighbours the weighted neighbours are not Seurat's in some cells.
call([probe, "mode=wnn", f"out={out / 'annoy_wnn_exact'}", "n=600", arg["p"], arg["q"]] + ["knn=exact"] + seurat_annoy[1:])
exact_lists = np.fromfile(out / "annoy_wnn_exact/wnn_idx.bin", dtype="<i4").reshape(600, 10)
assert int(summary["wnn_weighted_rows_differing_from_exact"]) > 0 and (exact_lists != lists).any()

# ---- The options of run, on a small synthetic multiome.
call([exe, "synth", "--out", out / "synth.h5mu", "--cells", "300", "--seed", "1"])
common = [exe, "run", "--input-h5mu", out / "synth.h5mu", "--cell-filter", "none", "--doublets", "none", "--markers", "none",
          "--atac-markers", "none", "--umap", "no", "--threads", "1", "--rna-n-pcs", "8", "--atac-n-comps", "8"]


def run(name, extra, ok=True):
    p = call(common + ["--out-dir", out / name] + extra, ok)
    return json.loads((out / name / "run_record.json").read_text()) if ok else p.stderr


new_keys = {"cluster_compat", "cluster_weights", "cluster_self_loops", "cluster_singletons", "leiden_engine", "joint_compat",
            "wnn_bandwidth", "wnn_scores", "wnn_k_counts_self", "wnn_graph"}
annoy_keys = {"annoy_trees", "annoy_search_k", "annoy_search_k_rule", "annoy_seed"}
d = run("default", [])
resolved = d["params"]["resolved"]
assert not (new_keys | annoy_keys) & set(resolved), sorted((new_keys | annoy_keys) & set(resolved))
assert resolved["knn_k"] == 15 and resolved["graph"] == "fuzzy" and resolved["knn_method"] == "auto"
assert "edge_weights" not in d["results"]["rna"]["clusters"] and "singletons" not in d["results"]["rna"]["clusters"]
assert "engine" not in d["results"]["rna"]["clusters"] and d["results"]["rna"]["clusters"]["rounds_mode"] == "until-stable"
assert d["results"]["wnn"]["graph"] == "fuzzy union of weighted affinities" and "scores" not in d["results"]["wnn"]
# The values that name the default give the default's tables and graphs.
e = run("explicit", ["--cluster-compat", "none", "--joint-compat", "none", "--cluster-weights", "graph", "--cluster-self-loops", "no",
                     "--cluster-singletons", "keep", "--wnn-bandwidth", "knn-mean", "--wnn-scores", "mean-cross",
                     "--wnn-k-counts-self", "no", "--wnn-graph", "fuzzy", "--knn-method", "auto"])
assert (out / "default/tables/cells.tsv").read_bytes() == (out / "explicit/tables/cells.tsv").read_bytes()
assert new_keys <= set(e["params"]["resolved"]) and e["params"]["resolved"]["cluster_weights"] == "graph"
assert "cluster_singleton_ties" not in e["params"]["resolved"]    # the tie rule belongs to --cluster-singletons merge
assert e["params"]["resolved"]["leiden_engine"] == "gve"
assert not annoy_keys & set(e["params"]["resolved"])
a, b = md.read_h5mu(out / "default/analysis.h5mu"), md.read_h5mu(out / "explicit/analysis.h5mu")
assert (a.obsp["wnn_connectivities"] != b.obsp["wnn_connectivities"]).nnz == 0
assert (a["rna"].obsp["connectivities"] != b["rna"].obsp["connectivities"]).nnz == 0

# The two values set Seurat's own numbers (k.param = 20, dims = 1:10, resolution 0.8). The checks below were
# written for k.param = 15 and resolution 1, which are given beside the values as explicit options (EARLIER).
V = ["--cluster-compat", "seurat5", "--joint-compat", "seurat5"]
EARLIER = ["--knn-k", "14", "--resolution", "1", "--neighbor-dims", "all"]
c = run("compat", V + EARLIER)
resolved = c["params"]["resolved"]
numbers = [s for s in resolved["cluster_compat_not_reproduced"] if s.startswith("numbers:")]
assert len(numbers) == 1 and "--knn-k 14" in numbers[0] and "--neighbor-dims all" in numbers[0] and "--resolution 1" in numbers[0], numbers
assert resolved["neighbor_dims"] == "all" and "k.param = 20" in resolved["cluster_compat_reference"]
want = {"cluster_compat": "seurat5", "knn_k": 14, "graph": "snn", "cluster": "leiden", "cluster_weights": "unit",
        "cluster_self_loops": True, "cluster_singletons": "merge", "cluster_singleton_ties": "r", "leiden_engine": "seurat5",
        "leiden_rounds": "until-stable", "resolution": 1.0,
        "joint_compat": "seurat5", "joint": "wnn", "wnn_bandwidth": "snn-far", "wnn_scores": "pairwise",
        "wnn_k_counts_self": True, "wnn_graph": "snn", "wnn_k": 20, "wnn_k_range": 200,
        "knn_method": "annoy", "annoy_trees": 50, "annoy_search_k": 0}
assert {k: resolved[k] for k in want} == want, {k: resolved[k] for k in want}
assert len(resolved["cluster_compat_not_reproduced"]) >= 4 and len(resolved["joint_compat_not_reproduced"]) >= 2
# The neighbour search is Seurat's now, so it is not among the points that are not reproduced.
assert not any(s.startswith("nearest neighbours") for s in resolved["cluster_compat_not_reproduced"] + resolved["joint_compat_not_reproduced"])
for name in ("rna", "atac", "wnn"):
    cl = c["results"][name]["clusters"]
    assert cl["edge_weights"] == "unit" and cl["self_loops"] is True and cl["singletons"]["rule"] == "merge", name
    # ties between clusters go to R's draw, and the record counts the cells that had one
    assert "set.seed(1)" in cl["singletons"]["ties"] and cl["singletons"]["cells_with_tied_clusters"] >= 0, name
    # The second engine, seeded with the run's seed itself (0 is read as 1), ten iterations.
    assert cl["engine"] == "seurat5" and cl["generator"] == "mt19937" and cl["iterations"] == 10 and cl["seed"] == 1, name
    assert "rounds_mode" not in cl, name
neighbors = c["results"]["rna"]["neighbors"]
assert neighbors["k"] == 14 and neighbors["graph"] == "snn"
assert neighbors["knn_method"].startswith("approximate (annoy v1.17.3") and "50 trees, search_k 750" in neighbors["knn_method"]
assert c["results"]["wnn"]["predicting_cells"] == 19 and c["results"]["wnn"]["candidates_per_modality"] == 199
assert c["results"]["wnn"]["predicting_search"].startswith("20 items, search_k 1000")
assert c["results"]["wnn"]["candidate_search"].startswith("200 items, search_k 10000")
# The graphs the run stored are those of the same steps on the stored embeddings.
m = md.read_h5mu(out / "compat/analysis.h5mu")
cells = m.n_obs
embeddings = {"rna": np.asarray(m["rna"].obsm["X_pca"], dtype="<f8"), "atac": np.asarray(m["atac"].obsm["X_lsi"], dtype="<f8")}
for name, x in embeddings.items():
    x.tofile(out / f"run_{name}.bin")
run_arg = {name: f"emb={name}:{out / ('run_' + name + '.bin')}:{x.shape[1]}" for name, x in embeddings.items()}


def stored(graph):
    g = graph.tocoo()
    return {(int(i), int(j)): float(w) for i, j, w in zip(g.row, g.col, g.data) if i < j}


# Annoy reads single precision, and the stored embeddings are the run's rounded to single precision,
# so the modality graph of the stored embedding is the stored graph. It is the same at 3 threads.
call([probe, "mode=cluster", f"out={out / 'run_snn'}", f"n={cells}", run_arg["rna"], "knn=annoy"] + compat)
same_graph(stored(m["rna"].obsp["connectivities"]), edges(out / "run_snn/graph.tsv"), "run rna graph")
run("compat_threads", V + EARLIER + ["--threads", "3"])
m3 = md.read_h5mu(out / "compat_threads/analysis.h5mu")
for name in ("rna", "atac"):
    assert (m[name].obsp["connectivities"] != m3[name].obsp["connectivities"]).nnz == 0, name
assert (m.obsp["wnn_connectivities"] != m3.obsp["wnn_connectivities"]).nnz == 0
# With --knn-method exact beside the two values the search is the exact one, the record says so,
# and the stored graphs are those of the same steps on the stored embeddings.
x = run("compat_exact", V + EARLIER + ["--knn-method", "exact"])
resolved = x["params"]["resolved"]
assert resolved["knn_method"] == "exact" and not annoy_keys & set(resolved)
assert any(s.startswith("nearest neighbours") for s in resolved["cluster_compat_not_reproduced"])
assert any(s.startswith("nearest neighbours") for s in resolved["joint_compat_not_reproduced"])
assert x["results"]["rna"]["neighbors"] == {"components_read": 8, "components_computed": 8, "knn_method": "exact (vantage-point tree)",
                                            "k": 14, "graph": "snn"}
assert "predicting_search" not in x["results"]["wnn"]
mx = md.read_h5mu(out / "compat_exact/analysis.h5mu")
for name, key in (("rna", "X_pca"), ("atac", "X_lsi")):
    np.asarray(mx[name].obsm[key], dtype="<f8").tofile(out / f"run_exact_{name}.bin")
exact_arg = [f"emb={name}:{out / ('run_exact_' + name + '.bin')}:{embeddings[name].shape[1]}" for name in ("rna", "atac")]
call([probe, "mode=cluster", f"out={out / 'run_exact_snn'}", f"n={cells}", exact_arg[0]] + compat)
same_graph(stored(mx["rna"].obsp["connectivities"]), edges(out / "run_exact_snn/graph.tsv"), "run rna graph, exact")
call([probe, "mode=wnn", f"out={out / 'run_wnn'}", f"n={cells}"] + exact_arg + ["bandwidth=snn-far", "scores=pairwise", "kself=yes",
     "wgraph=snn"])
same_graph(stored(mx.obsp["wnn_connectivities"]), edges(out / "run_wnn/graph.tsv"), "run joint graph, exact")
weights = np.loadtxt(out / "run_wnn/weights.tsv", skiprows=1)
assert np.abs(weights[:, 0] - mx.obs["rna_weight"].to_numpy()).max() < 1e-6  # stored embeddings are single precision
# --knn-method annoy by itself, with its two options; the options need the method.
a1 = run("annoy_only", ["--knn-method", "annoy", "--annoy-trees", "10", "--annoy-search-k", "3000"])
resolved = a1["params"]["resolved"]
assert (resolved["knn_method"], resolved["annoy_trees"], resolved["annoy_search_k"], resolved["knn_k"]) == ("annoy", 10, 3000, 15)
assert not new_keys & set(resolved) and "10 trees, search_k 3000," in a1["results"]["rna"]["neighbors"]["knn_method"]
assert a1["results"]["wnn"]["graph"] == "fuzzy union of weighted affinities"
# A search that cannot return the items asked for stops the run (here 201 items for the joint analysis).
assert "fewer than 201 items back" in run("annoy_short", ["--knn-method", "annoy", "--annoy-trees", "10", "--annoy-search-k", "300"], ok=False)
t1 = run("annoy_trees", ["--cluster-compat", "seurat5", "--annoy-trees", "20"] + EARLIER)
assert t1["params"]["resolved"]["annoy_trees"] == 20 and "20 trees, search_k 300 " in t1["results"]["rna"]["neighbors"]["knn_method"]
assert any(s.startswith("nearest neighbours") for s in t1["params"]["resolved"]["cluster_compat_not_reproduced"])

# A single option given beside a compatibility value overrides it; the others stay.
o = run("override", ["--cluster-compat", "seurat5", "--joint-compat", "seurat5", "--knn-k", "20", "--cluster-weights", "graph",
                     "--cluster-singletons", "keep", "--wnn-graph", "fuzzy", "--wnn-k-counts-self", "no"])
resolved = o["params"]["resolved"]
want = {"knn_k": 20, "graph": "snn", "cluster_weights": "graph", "cluster_self_loops": True, "cluster_singletons": "keep",
        "wnn_bandwidth": "snn-far", "wnn_scores": "pairwise", "wnn_k_counts_self": False, "wnn_graph": "fuzzy"}
assert {k: resolved[k] for k in want} == want, {k: resolved[k] for k in want}
cl = o["results"]["rna"]["clusters"]
assert cl["edge_weights"] == "graph" and cl["self_loops"] is True and "singletons" not in cl
assert o["results"]["wnn"]["predicting_cells"] == 20 and o["results"]["wnn"]["graph"] == "fuzzy union of weighted affinities"
# The tie rule of one-cell clusters: set by the cluster value, a single option, and overridden by one.
t = run("ties_largest", V + EARLIER + ["--cluster-singleton-ties", "largest"])
assert t["params"]["resolved"]["cluster_singleton_ties"] == "largest"
assert any("--cluster-singleton-ties largest" in x for x in t["params"]["resolved"]["cluster_compat_not_reproduced"])
assert not any("--cluster-singleton-ties largest" in x for x in c["params"]["resolved"]["cluster_compat_not_reproduced"])
assert "ties" not in t["results"]["rna"]["clusters"]["singletons"]
t = run("ties_r", ["--cluster-singletons", "merge", "--cluster-singleton-ties", "r"])
assert t["params"]["resolved"]["cluster_compat"] == "none" and t["params"]["resolved"]["cluster_singleton_ties"] == "r"
assert "set.seed(1)" in t["results"]["rna"]["clusters"]["singletons"]["ties"]
t = run("merge_only", ["--cluster-singletons", "merge"])
assert t["params"]["resolved"]["cluster_singleton_ties"] == "largest" and "ties" not in t["results"]["rna"]["clusters"]["singletons"]
# The engine alone, and the compatibility value with the first engine.
r = run("engine", ["--leiden-engine", "reference", "--seed", "5"])
assert r["params"]["resolved"]["leiden_engine"] == "reference" and r["params"]["resolved"]["cluster_compat"] == "none"
for name in ("rna", "atac", "wnn"):
    cl = r["results"][name]["clusters"]
    assert cl["engine"] == "reference" and cl["seed"] == 5 and "edge_weights" not in cl and "singletons" not in cl, name
assert (out / "engine/tables/cells.tsv").read_bytes() != (out / "default/tables/cells.tsv").read_bytes()
r2 = run("engine_again", ["--leiden-engine", "reference", "--seed", "5", "--threads", "1"])
assert (out / "engine/tables/cells.tsv").read_bytes() == (out / "engine_again/tables/cells.tsv").read_bytes()
g = run("compat_gve", V + EARLIER + ["--leiden-engine", "gve"])
assert g["params"]["resolved"]["leiden_engine"] == "gve"
assert g["results"]["rna"]["clusters"]["rounds_mode"] == "until-stable" and "engine" not in g["results"]["rna"]["clusters"]
assert any("its own vertex order" in s for s in g["params"]["resolved"]["cluster_compat_not_reproduced"])
assert any("Seurat 5.3.0's Leiden call" in s for s in c["params"]["resolved"]["cluster_compat_not_reproduced"])
k = run("compat_reference", V + EARLIER + ["--leiden-engine", "reference"])
assert k["results"]["rna"]["clusters"]["engine"] == "reference" and "randomness" in k["results"]["rna"]["clusters"]
assert any("networkanalysis" in s for s in k["params"]["resolved"]["cluster_compat_not_reproduced"])
assert "randomness" not in c["results"]["rna"]["clusters"]
# ---- The values by themselves: Seurat's own numbers. The command computes 8 RNA components, fewer than the
# ten that FindNeighbors(dims = 1:10) reads, so all are read.
v = run("value", V)
resolved = v["params"]["resolved"]
assert (resolved["knn_k"], resolved["resolution"], resolved["neighbor_dims"], resolved["wnn_k"], resolved["wnn_k_range"]) == (19, 0.8, 10, 20, 200)
assert not any(s.startswith("numbers:") for s in resolved["cluster_compat_not_reproduced"] + resolved["joint_compat_not_reproduced"])
neighbors = v["results"]["rna"]["neighbors"]
assert (neighbors["k"], neighbors["components_read"], neighbors["components_computed"]) == (19, 8, 8)
assert "50 trees, search_k 1000" in neighbors["knn_method"]              # 20 items x 50 trees
mv = md.read_h5mu(out / "value/analysis.h5mu")
np.asarray(mv["rna"].obsm["X_pca"], dtype="<f8").tofile(out / "value_rna.bin")
call([probe, "mode=cluster", f"out={out / 'value_snn'}", f"n={cells}", f"emb=rna:{out / 'value_rna.bin'}:8", "knn=annoy", "k=19", "graph=snn",
      "weights=unit", "loops=yes", "singletons=merge"])
same_graph(stored(mv["rna"].obsp["connectivities"]), edges(out / "value_snn/graph.tsv"), "run rna graph at k.param = 20")
other = run("value_other_numbers", V + ["--knn-k", "9", "--wnn-k", "10", "--wnn-k-range", "50"])
assert any("--knn-k 9" in s for s in other["params"]["resolved"]["cluster_compat_not_reproduced"])
assert any("--wnn-k 10 and --wnn-k-range 50" in s for s in other["params"]["resolved"]["joint_compat_not_reproduced"])
# ---- --neighbor-dims: the RNA neighbours, graph and clusters read the first N components (Seurat's
# FindNeighbors(dims = 1:N)); the ATAC neighbours and the joint step do not change.
dims = V + ["--knn-method", "exact", "--neighbor-dims", "3"]
d3 = run("dims3", dims)
assert d3["params"]["resolved"]["neighbor_dims"] == 3 and any("--neighbor-dims 3" in s for s in d3["params"]["resolved"]["cluster_compat_not_reproduced"])
neighbors = d3["results"]["rna"]["neighbors"]
assert (neighbors["components_read"], neighbors["components_computed"]) == (3, 8)
run("dims_all", V + ["--knn-method", "exact", "--neighbor-dims", "all"])
m3d, mall = md.read_h5mu(out / "dims3/analysis.h5mu"), md.read_h5mu(out / "dims_all/analysis.h5mu")
assert m3d["rna"].obsm["X_pca"].shape[1] == 8 and np.array_equal(m3d["rna"].obsm["X_pca"], mall["rna"].obsm["X_pca"])
np.asarray(m3d["rna"].obsm["X_pca"][:, :3], dtype="<f8").tofile(out / "dims3_rna.bin")
call([probe, "mode=cluster", f"out={out / 'dims3_snn'}", f"n={cells}", f"emb=rna:{out / 'dims3_rna.bin'}:3", "k=19", "graph=snn", "weights=unit",
      "loops=yes", "singletons=merge"])
same_graph(stored(m3d["rna"].obsp["connectivities"]), edges(out / "dims3_snn/graph.tsv"), "run rna graph on three components")
assert (m3d["rna"].obsp["connectivities"] != mall["rna"].obsp["connectivities"]).nnz > 0
assert (m3d["atac"].obsp["connectivities"] != mall["atac"].obsp["connectivities"]).nnz == 0
assert np.array_equal(m3d.obs["rna_weight"].to_numpy(), mall.obs["rna_weight"].to_numpy())      # the joint step reads every component
assert (m3d.obsp["wnn_connectivities"] != mall.obsp["wnn_connectivities"]).nnz == 0
alone = run("dims_alone", ["--neighbor-dims", "3"])
assert alone["params"]["resolved"]["neighbor_dims"] == 3 and "cluster_compat" not in alone["params"]["resolved"]
assert alone["results"]["rna"]["neighbors"]["components_read"] == 3 and "neighbor_dims" not in d["params"]["resolved"]
assert "components_read" not in d["results"]["rna"]["neighbors"]
# One option alone, and Louvain with the cluster options.
s = run("single", ["--cluster-weights", "unit", "--cluster", "louvain"])
assert s["params"]["resolved"]["cluster_compat"] == "none" and "joint_compat" not in s["params"]["resolved"]
assert s["results"]["atac"]["clusters"]["edge_weights"] == "unit" and s["results"]["atac"]["clusters"]["self_loops"] is False
for extra, message in ((["--annoy-trees", "20"], "need --knn-method annoy"),
                       (["--cluster-compat", "seurat5", "--knn-method", "hnsw", "--annoy-search-k", "100"], "need --knn-method annoy"),
                       (["--knn-method", "annoy", "--annoy-trees", "0"], "--annoy-trees must be"),
                       (["--knn-method", "annoy", "--annoy-search-k", "-1"], "--annoy-search-k must be"),
                       (["--knn-method", "kdtree"], "unknown kNN method"),
                       (["--cluster-compat", "seurat4"], "--cluster-compat must be none, seurat5 or scanpy"),
                       (["--joint-compat", "seurat"], "--joint-compat must be none, seurat5 or snapatac2"),
                       (["--cluster-weights", "none"], "invalid value for --cluster-weights"),
                       (["--neighbor-dims", "0"], "--neighbor-dims must be all or a whole number above 0"),
                       (["--leiden-engine", "java"], "invalid value for --leiden-engine"),
                       (["--leiden-engine", "seurat5", "--cluster-parallel", "yes"], "--cluster-parallel yes needs --leiden-engine gve"),
                       (["--leiden-engine", "reference", "--cluster-parallel", "yes"], "--cluster-parallel yes needs --leiden-engine gve"),
                       (["--cluster-compat", "seurat5", "--cluster-parallel", "yes"], "--cluster-parallel yes needs --leiden-engine gve"),
                       (["--cluster-singletons", "drop"], "invalid value for --cluster-singletons"),
                       (["--cluster-singletons", "merge", "--cluster-singleton-ties", "random"], "invalid value for --cluster-singleton-ties"),
                       (["--cluster-singleton-ties", "r"], "--cluster-singleton-ties needs --cluster-singletons merge"),
                       (["--wnn-bandwidth", "jaccard"], "unknown WNN bandwidth"),
                       (["--wnn-graph", "knn"], "unknown WNN graph"),
                       (["--wnn-scores", "softmax"], "unknown WNN score rule")):
    assert message in run("bad", extra, ok=False), (extra, message)
print("graph, clustering and joint-analysis compatibility: Seurat's graphs and weights reproduced with exact and with "
      "annoy neighbours; options resolved")
