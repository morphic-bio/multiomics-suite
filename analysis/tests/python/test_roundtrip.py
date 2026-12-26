#!/usr/bin/env python3
"""G0 round-trip test: files written by multiomics-analyze load in anndata, mudata, scanpy and
snapatac2, and files written by anndata/mudata are read back by multiomics-analyze.

Usage: test_roundtrip.py /path/to/multiomics-analyze OUTDIR
Runs in the comparator environment only; nothing here is linked into the binary.
"""
import json
import os
import subprocess
import sys

import numpy as np


def main():
    exe, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)
    h5mu = os.path.join(outdir, "synthetic.h5mu")
    h5ad_dir = os.path.join(outdir, "h5ad")
    subprocess.run([exe, "synth", "--out", h5mu, "--h5ad-dir", h5ad_dir, "--cells", "60",
                    "--genes", "40", "--peaks", "30", "--seed", "3"], check=True)
    results = {}

    import anndata as ad
    import mudata as md
    md.set_options(pull_on_update=False)
    mdata = md.read_h5mu(h5mu)
    assert list(mdata.mod.keys()) == ["rna", "atac"], mdata.mod.keys()
    assert mdata.n_obs == 60
    rna = mdata["rna"]
    assert rna.shape == (60, 40)
    assert rna.layers["counts"].nnz > 0
    assert rna.obs["cell_type"].dtype.name == "category"
    assert list(rna.obs["cell_type"].cat.categories) == ["type_0", "type_1", "type_2"]
    assert rna.obs["pass_qc"].dtype == bool
    assert rna.obsm["X_pca"].shape == (60, 5)
    assert rna.varm["PCs"].shape == (40, 5)
    assert rna.obsp["connectivities"].shape == (60, 60)
    # Index dtypes must agree, or scipy cannot convert (e.g. to COO for igraph).
    for m_ in (rna.X, rna.layers["counts"], rna.obsp["connectivities"]):
        assert m_.indices.dtype == m_.indptr.dtype, (m_.indices.dtype, m_.indptr.dtype)
        m_.tocoo()
    assert rna.uns["analysis"]["rna_norm"]["method"] == "shifted-log"
    assert float(rna.uns["analysis"]["rna_norm"]["target_sum"]) == 10000.0
    assert mdata.obsm["X_umap"].shape == (60, 2)
    assert mdata.obs["leiden"].dtype.name == "category"
    atac = mdata["atac"]
    assert atac.var["chromStart"].dtype.kind == "i"
    results["mudata"] = {"version": md.__version__, "mods": list(mdata.mod.keys()), "shape": list(mdata.shape)}

    for mod in ("rna", "atac"):
        a = ad.read_h5ad(os.path.join(h5ad_dir, mod + ".h5ad"))
        assert a.n_obs == 60
        results.setdefault("anndata", {"version": ad.__version__})[mod] = list(a.shape)

    import scanpy as sc
    a = sc.read_h5ad(os.path.join(h5ad_dir, "rna.h5ad"))
    sc.pp.neighbors(a, use_rep="X_pca", n_neighbors=5)
    results["scanpy"] = {"version": sc.__version__, "neighbors_ok": True}

    import snapatac2 as snap
    for mod in ("rna", "atac"):
        path = os.path.join(h5ad_dir, mod + ".h5ad")
        s_mem = snap.read(path, backed=None)
        assert s_mem.shape[0] == 60
        s_backed = snap.read(path, backed="r")
        assert s_backed.n_obs == 60
        x = s_backed.X[:]
        assert x.shape[0] == 60
        s_backed.close()
        results.setdefault("snapatac2", {"version": snap.__version__})[mod] = list(s_mem.shape)

    # Reverse direction: anndata/mudata write, multiomics-analyze reads.
    import pandas as pd
    import scipy.sparse as sp
    rng = np.random.default_rng(0)
    X = sp.random(20, 10, density=0.3, format="csr", dtype=np.float32, random_state=1)
    a = ad.AnnData(X=X, obs=pd.DataFrame({
        "n": np.arange(20), "f": rng.normal(size=20), "b": rng.random(20) > 0.5,
        "c": pd.Categorical(rng.choice(["x", "y", "z"], 20)), "s": [f"s{i}" for i in range(20)]},
        index=[f"c{i}" for i in range(20)]), var=pd.DataFrame(index=[f"g{i}" for i in range(10)]))
    a.obsm["X_pca"] = rng.normal(size=(20, 3)).astype(np.float32)
    a.layers["counts"] = X.copy()
    a.uns["nested"] = {"k": 1, "s": "v"}
    p_ad = os.path.join(outdir, "py_written.h5ad")
    a.write_h5ad(p_ad)
    b = ad.AnnData(X=sp.csc_matrix(X), obs=pd.DataFrame(index=a.obs_names), var=pd.DataFrame(index=[f"p{i}" for i in range(10)]))
    p_mu = os.path.join(outdir, "py_written.h5mu")
    md.MuData({"rna": a, "atac": b}).write(p_mu)
    out = json.loads(subprocess.run([exe, "inspect", p_ad], check=True, capture_output=True, text=True).stdout)
    assert out["n_obs"] == 20 and out["n_vars"] == 10
    assert out["X_nnz"] == X.nnz
    assert abs(out["X_sum"] - float(X.sum())) < 1e-3
    assert out["obs_columns"] == ["n", "f", "b", "c", "s"], out["obs_columns"]
    assert out["categories"]["c"] == list(a.obs["c"].cat.categories)
    assert out["obsm"] == ["X_pca"] and out["layers"] == ["counts"]
    assert out["uns"]["nested"]["s"] == "v"
    out = json.loads(subprocess.run([exe, "inspect", p_mu], check=True, capture_output=True, text=True).stdout)
    assert out["mod_order"] == ["rna", "atac"]
    assert out["mod"]["atac"]["X_nnz"] == X.nnz  # CSC input converted to CSR
    results["read_back"] = {"h5ad": True, "h5mu": True}

    with open(os.path.join(outdir, "roundtrip_result.json"), "w") as fh:
        json.dump(results, fh, indent=2)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
