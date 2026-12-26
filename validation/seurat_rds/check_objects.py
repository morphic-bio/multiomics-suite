#!/usr/bin/env python3
"""Compare what multiomics-analyze reads from each Seurat .rds of make_objects.R with what R reported for it.

    python check_objects.py OBJECT_DIR path/to/multiomics-analyze

Each object is converted to .h5mu, read with mudata, and compared with <name>.expected/ field by field: cells,
every metadata column with its type and missing values, identities, and per assay its cells, features, counts,
normalised values, feature metadata, region coordinates and variable features; and the cell embeddings.
Matrices and embeddings must be equal value for value. The suite holds matrix values, and writes embeddings, in
single precision, so R's values are rounded to single precision before the comparison; metadata is compared in
double precision. Exit status 1 if anything differs.
"""
import json
import math
import subprocess
import sys
from pathlib import Path

import h5py
import mudata
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.experimental import read_elem

mudata.set_options(pull_on_update=False)


def same_column(got: pd.Series, exp: dict, label: str, problems: list) -> None:
    kind, values = exp["kind"], exp.get("values")
    n_missing = sum(v is None for v in values)

    def bad(why):
        problems.append(f"{label}: {why}")

    if kind == "factor":
        if not isinstance(got.dtype, pd.CategoricalDtype):
            return bad(f"factor read as {got.dtype}")
        if list(got.cat.categories) != exp["levels"]:
            return bad(f"levels {list(got.cat.categories)} != {exp['levels']}")
        if [None if pd.isna(v) else v for v in got] != values:
            return bad("factor values differ")
    elif kind in ("logical", "integer"):
        if n_missing == 0:
            want = np.bool_ if kind == "logical" else np.int64
            if got.dtype != want:
                return bad(f"{kind} read as {got.dtype}")
            if list(got) != values:
                return bad("values differ")
        else:
            if got.dtype != np.float64:
                return bad(f"{kind} with NA read as {got.dtype}")
            if [None if math.isnan(v) else (bool(v) if kind == "logical" else int(v)) for v in got] != values:
                return bad("values differ")
    elif kind == "double":
        if got.dtype != np.float64:
            return bad(f"double read as {got.dtype}")
        want = np.array([np.nan if v is None else float(v) for v in values])   # NA and NaN are both NaN
        if not np.array_equal(got.to_numpy(), want, equal_nan=True):
            return bad("values differ")
    elif kind == "character":
        if n_missing == 0:
            if list(got) != values:
                return bad("values differ")
        else:
            if not isinstance(got.dtype, pd.CategoricalDtype):
                return bad(f"character with NA read as {got.dtype}")
            if [None if pd.isna(v) else v for v in got] != values:
                return bad("values differ")
    else:
        bad(f"unexpected kind {kind}")


def expected_matrix(prefix: Path, dim) -> sp.csr_matrix:
    p = np.fromfile(f"{prefix}.p.bin", dtype="<i4")
    i = np.fromfile(f"{prefix}.i.bin", dtype="<i4")
    x = np.fromfile(f"{prefix}.x.bin", dtype="<f8")
    m = sp.csc_matrix((x.astype(np.float32), i, p), shape=tuple(dim))          # features x cells
    return m.T.tocsr()                                                           # cells x features


def same_matrix(got, exp: sp.csr_matrix, label: str, problems: list) -> None:
    got = sp.csr_matrix(got)
    if got.shape != exp.shape:
        return problems.append(f"{label}: shape {got.shape} != {exp.shape}")
    got.sort_indices()
    exp.sort_indices()
    exp.eliminate_zeros()
    kept = sp.csr_matrix(got)
    kept.eliminate_zeros()
    if kept.nnz != exp.nnz or not np.array_equal(kept.indptr, exp.indptr) or not np.array_equal(kept.indices, exp.indices) \
            or not np.array_equal(kept.data.astype(np.float32), exp.data):
        problems.append(f"{label}: values differ ({kept.nnz} stored values against {exp.nnz})")


def check(name: str, root: Path, exe: str) -> list:
    problems: list = []
    out = root / f"{name}.h5mu"
    run = subprocess.run([exe, "convert", "--input", str(root / f"{name}.rds"), "--out", str(out)], capture_output=True, text=True)
    if run.returncode != 0:
        return [f"convert failed: {run.stderr.strip()}"]
    record = json.loads(run.stdout)["seurat_rds"]
    exp_dir = root / f"{name}.expected"
    exp = json.loads((exp_dir / "expected.json").read_text())
    m = mudata.read_h5mu(out)
    with h5py.File(out, "r") as f:
        obs = read_elem(f["obs"])      # the table as written: mudata changes column types when it reads a file

    if list(m.obs_names) != exp["cells"] or list(obs.index) != exp["cells"]:
        problems.append("cells differ")
    left_out = []
    for col, e in (exp["obs"] or {}).items():
        if col in obs:
            same_column(obs[col], e, f"obs[{col}]", problems)
        elif col in exp.get("may_be_left_out", []) and any(f"column '{col}' not read" in note for note in record["notes"]):
            left_out.append(col)        # left out, and the record says so
        else:
            problems.append(f"obs column {col} missing")
    ident = dict(exp["ident"])
    order = {c: k for k, c in enumerate(exp["ident_names"])}
    ident["values"] = [ident["values"][order[c]] for c in exp["cells"]]
    same_column(obs["active_ident"], ident, "active_ident", problems)
    if record["project"] != exp["project"] or record["active_assay"] != exp["active_assay"]:
        problems.append("project or active assay differ")

    if sorted(m.mod) != sorted(a["modality"] for a in exp["assays"].values()):
        problems.append(f"modalities {sorted(m.mod)}")
    for assay, e in exp["assays"].items():
        a = m.mod[e["modality"]]
        label = f"{assay}"
        if list(a.obs_names) != e["cells"]:
            problems.append(f"{label}: cells differ")
        if list(a.var_names) != e["features"]:
            problems.append(f"{label}: features differ")
        if ("counts" in e) != ("counts" in a.layers):
            problems.append(f"{label}: counts present {'counts' in a.layers}, expected {'counts' in e}")
        elif "counts" in e:
            same_matrix(a.layers["counts"], expected_matrix(exp_dir / f"{assay}.counts", e["counts"]), f"{label} counts", problems)
        if ("data" in e) != (a.X is not None):
            problems.append(f"{label}: X present {a.X is not None}, expected {'data' in e}")
        elif "data" in e:
            same_matrix(a.X, expected_matrix(exp_dir / f"{assay}.data", e["data"]), f"{label} data", problems)
        for col, ce in (e.get("var") or {}).items():
            if ce["kind"] == "other":
                continue
            if col not in a.var:
                problems.append(f"{label}: var column {col} missing")
            else:
                same_column(a.var[col], ce, f"{label} var[{col}]", problems)
        if e.get("regions"):
            r = e["regions"]
            if not {"chrom", "chromStart", "chromEnd"} <= set(a.var.columns):
                problems.append(f"{label}: region columns missing")
            elif list(a.var["chrom"]) != r["chrom"] or list(a.var["chromStart"]) != r["start"] or list(a.var["chromEnd"]) != r["end"]:
                problems.append(f"{label}: regions differ")
        elif "chrom" in a.var:
            problems.append(f"{label}: region columns not expected")
        if e.get("variable") is not None:
            got = set(a.var_names[a.var["highly_variable"].to_numpy()]) if "highly_variable" in a.var else None
            if got != set(e["variable"]):
                problems.append(f"{label}: variable features differ")

    for red, e in (exp["reductions"] or {}).items():     # jsonlite writes an empty list as []
        emb = np.fromfile(exp_dir / f"{red}.bin", dtype="<f8").reshape(tuple(e["dim"]), order="F")
        key = f"X_{red}"
        if set(e["cells"]) == set(exp["cells"]):
            holder, names = m, list(m.obs_names)
        else:
            holder = m.mod["protein" if e["assay"] == "ADT" else e["assay"].lower()]
            names = list(holder.obs_names)
        if key not in holder.obsm:
            problems.append(f"reduction {red}: not where expected")
            continue
        rows = {c: k for k, c in enumerate(e["cells"])}
        # the .h5mu holds embeddings in single precision, as the suite writes every embedding
        if not np.array_equal(np.asarray(holder.obsm[key]), emb[[rows[c] for c in names], :].astype(np.float32)):
            problems.append(f"reduction {red}: values differ")
    if left_out:
        print(f"       ({name}: left out as recorded: {', '.join(left_out)})")
    return problems


def main() -> int:
    root, exe = Path(sys.argv[1]), sys.argv[2]
    names = sorted(p.stem for p in root.glob("*.rds"))
    failed = 0
    for name in names:
        problems = check(name, root, exe)
        failed += bool(problems)
        print(f"{'FAIL' if problems else 'ok  '} {name}" + "".join(f"\n       {p}" for p in problems))
    print(f"{len(names) - failed} of {len(names)} objects read as R reports them")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
