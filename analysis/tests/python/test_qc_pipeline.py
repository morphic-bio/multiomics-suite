"""Check sample grouping, categorical gene symbols and recorded QC through the public CLI."""
import json
from pathlib import Path
import subprocess
import sys

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse

exe, out = sys.argv[1], Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
md.set_options(pull_on_update=False)
pct = np.array([1, 2, 3, 4, 5, 6, 7, 30, 20, 21, 22, 23, 24, 25, 26, 60])
a = ad.AnnData(sparse.csr_matrix(np.c_[pct, 100 - pct], dtype=np.float32),
               obs=pd.DataFrame({"sample": pd.Categorical(["a"] * 8 + ["b"] * 8)},
                                index=[f"c{i}" for i in range(16)]),
               var=pd.DataFrame({"gene_symbols": pd.Categorical(["MT-CO1", "ACTB"])},
                                index=["ENSG1", "ENSG2"]))
path = out / "input.h5ad"
a.write_h5ad(path)
common = [exe, "run", "--input-h5ad", str(path), "--min-rna-counts", "0", "--min-rna-genes", "0",
          "--doublets", "none", "--rna-hvg", "none", "--rna-reduction", "none", "--markers", "none",
          "--umap", "no", "--threads", "1"]


def run(name, extra=()):
    dest = out / name
    subprocess.run(common + ["--out-dir", str(dest)] + list(extra), check=True, capture_output=True)
    return json.loads((dest / "run_record.json").read_text()), md.read_h5mu(dest / "analysis.h5mu")


r, m = run("native")
q = r["results"]["cell_filter"]["mitochondrial"]
assert q["sample_key"] == "obs:sample" and q["n_above_threshold"] == 2
assert q["per_sample"]["a"]["median"] == 4.5 and q["per_sample"]["b"]["median"] == 23.5
assert np.isclose(q["per_sample"]["a"]["threshold"], 4.5 + 3 * 1.4826 * 2)
assert set(m.obs_names) == set(a.obs_names) - {"c7", "c15"}
assert list(m["rna"].var_names) == ["MT-CO1", "ACTB"]
assert m.uns["analysis"]["results"]["cell_filter"]["mitochondrial"]["method"] == "median-plus-3mad"
before = pd.read_csv(out / "native/tables/cells_before_qc.tsv", sep="\t")
assert len(before) == 16 and before.pass_qc.sum() == 14
assert np.allclose(before.rna_pct_mito, pct)
r, m = run("disabled", ["--cell-filter", "none"])
assert m.n_obs == 16
r, m = run("fixed", ["--dialect", "seurat", "--max-rna-pct-mito", "25"])
assert m.n_obs == 13 and r["results"]["cell_filter"]["mitochondrial"]["method"] == "fixed"
bad = subprocess.run(common + ["--out-dir", str(out / "invalid"), "--max-rna-pct-mito", "20"], capture_output=True)
assert bad.returncode != 0 and b"requires --dialect" in bad.stderr
bad = subprocess.run(common + ["--out-dir", str(out / "missing"), "--qc-sample-key", "obs:missing"], capture_output=True)
assert bad.returncode != 0 and b"QC sample column not found" in bad.stderr
print("QC pipeline checks passed")
