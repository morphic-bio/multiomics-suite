"""Synthetic high-MOI screen. CUDA refusal is tested without reserving a GPU."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse

exe, base = sys.argv[1:3]
Path(base).mkdir(parents=True, exist_ok=True)
md.set_options(pull_on_update=False)
rng = np.random.default_rng(103)
with tempfile.TemporaryDirectory(dir=base) as tmp:
    root = Path(tmp)
    cells = [f"c{i}" for i in range(200)]
    ids = ["target", "n2", "n0", "n3", "n1"]
    g = (rng.random((len(cells), len(ids))) < .36).astype(np.float32)
    y = rng.poisson(1.4 + 1.1 * g[:, :1] + 1.3 * g[:, 1:2] + 1.3 * g[:, 2:3], (len(cells), 3)).astype(np.float32)

    def assay(x, features):
        a = ad.AnnData(sparse.csr_matrix(x), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=features))
        a.layers["counts"] = a.X.copy()
        return a

    m = md.MuData({"rna": assay(y, ["X", "Y", "Z"]), "guide": assay(g, ids)})
    m.obs = pd.DataFrame({"dose": rng.normal(size=len(cells)), "batch": ["a", "b"] * 100,
                          "guide_call": ["|".join(k for k, v in zip(ids, row) if v) for row in g]}, index=cells)
    m.write_h5mu(root / "data.h5mu")
    (root / "guides.tsv").write_text("id\ttarget\tnon_targeting\ntarget\tT\t0\n" +
                                     "".join(f"{i}\tpooled\t1\n" for i in ids[1:]))
    (root / "targets.tsv").write_text("target\tkind\nT\tdiscovery\n")
    (root / "pairs.tsv").write_text("feature\ttarget\tkind\nX\tT\tdiscovery\nY\tT\tdiscovery\n")

    def run(name, *, expected="", **kwargs):
        out = root / name
        options = dict(input=root / "data.h5mu", out_dir=out, targets=root / "targets.tsv",
                       guides=root / "guides.tsv", pairs=root / "pairs.tsv", modalities="rna",
                       moi="high", covariates="dose", factor_covariates="batch", log_depth="no",
                       null_model="sceptre", approximation="no", sequential_screen="no", early_stop_p=0,
                       confirm_draws=0, budgets=19999, screen=0, threads=1, seed=7,
                       tail_calibration="non-targeting", calibration_folds=2)
        options.update(kwargs)
        args = [exe, "association"]
        for k, v in options.items():
            if v is not None:
                args += ["--" + k.replace("_", "-"), str(v)]
        proc = subprocess.run(args, capture_output=True, text=True, env=dict(os.environ, CUDA_VISIBLE_DEVICES=""))
        assert (proc.returncode != 0) == bool(expected), proc.stderr
        assert expected in proc.stderr, proc.stderr
        return out / "association_rna"

    run("low", moi="low", expected="high-MOI")
    run("one", calibration_folds=1, expected="two folds")
    run("too_many", calibration_folds=5, expected="one non-targeting guide per fold")
    run("gpu", device="cuda", expected="--device cuda")
    run("empty", budgets=9, expected="no usable Pareto tails")
    serial = run("serial")
    parallel = run("parallel", threads=2)
    for f in ["association_rna.tsv", "tail_controls.tsv", "tail_grid.tsv", "tail_counts.tsv"]:
        assert (serial / "tables" / f).read_bytes() == (parallel / "tables" / f).read_bytes()
    result = json.loads((serial / "run_record.json").read_text())["results"]["tail_calibration"]
    assert result["fold_by_guide"] == {"n0": 0, "n1": 1, "n2": 0, "n3": 1}
    assert result["controls"]["all"]["before"]["valid"] == 8
    assert result["requested"] == 8 and len(result["training"]) == 3
    uncal = run("baseline", tail_calibration=None, calibration_folds=None)
    explicit = run("explicit", tail_calibration="none", calibration_folds=None, device="cpu")
    assert (uncal / "tables/association_rna.tsv").read_bytes() == (explicit / "tables/association_rna.tsv").read_bytes()
    before = pd.read_table(uncal / "tables/association_rna.tsv")
    after = pd.read_table(serial / "tables/association_rna.tsv")
    assert "tail_status" not in before and "tail_status" in after
    np.testing.assert_array_equal(before.p_value, after.native_p_value)
