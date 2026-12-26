#!/usr/bin/env python3
"""Compare the suite with the pinned standalone RapidGLM on controlled associations."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd
from scipy import io, sparse


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def compare(suite, engine, feature_ids):
    """Require identical scientific records, with only the documented schema mapping."""
    a = pd.read_csv(suite, sep="\t", keep_default_na=False, na_values=["NA"])
    b = pd.read_csv(engine, sep="\t", keep_default_na=False, na_values=["NA"])
    b["feature_id"] = [feature_ids[int(i)] for i in b.response]
    b["kind"] = b.kind.map({0: "discovery", 1: "negative", 2: "positive"})
    b = b.rename(columns={"status": "fit_status", "cells": "n_cells", "adjusted_p": "p_adj_bh"})
    keys = ["feature_id", "target", "guide", "kind"]
    values = ["fit_status", "n_cells", "nonzero_treatment", "nonzero_control", "draws", "approximation",
              "statistic", "p_value", "p_adj_bh", "log2fc", "log2fc_se", "sceptre_mean_ratio", "mean_ratio_log2"]
    # Parse decimal round trips identically; no tolerance or rounding allowance.
    a = a.set_index(keys).sort_index()[values]
    b = b.set_index(keys).sort_index()[values]
    pd.testing.assert_frame_equal(a, b, check_exact=True, check_dtype=False)
    return len(a)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--multiomics", type=Path, required=True)
    p.add_argument("--rapidglm", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    md.set_options(pull_on_update=False)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1")
    results = {}
    for moi in ("low", "high"):
        root = a.out / moi
        root.mkdir()
        rng = np.random.default_rng(61006)
        n = 384
        z = rng.normal(size=n)
        if moi == "low":
            group = np.arange(n) % 3
            assignment = np.column_stack([group == k for k in range(3)])
        else:
            assignment = rng.random((n, 3)) < np.array([.35, .3, .25])
        counts = rng.poisson(np.exp(2 + .1 * z[:, None]) * np.ones((n, 6))).astype(np.int32)
        counts[:, 0] = rng.poisson(np.exp(2 + .1*z - 1.5*assignment[:, 0]))
        counts[:, 1] = 0
        cells, features = [f"c{i}" for i in range(n)], [f"f{i}" for i in range(6)]
        guides, targets = ["g1", "g2", "nt1"], ["A", "B", "NTC"]
        obs = pd.DataFrame({"z": z}, index=cells)
        rna = ad.AnnData(sparse.csr_matrix(counts, dtype=np.float32), obs=obs.copy(),
                         var=pd.DataFrame(index=features))
        rna.layers["counts"] = rna.X.copy()
        gobs = pd.DataFrame({"feature_call": ["|".join(np.array(guides)[row]) for row in assignment]}, index=cells)
        guide = ad.AnnData(sparse.csr_matrix(assignment, dtype=np.float32), obs=gobs,
                           var=pd.DataFrame({"target_gene": targets}, index=guides))
        mu = md.MuData({"rna": rna, "guide": guide}); mu.obs = obs.copy()
        mu.write_h5mu(root / "input.h5mu")
        io.mmwrite(root / "responses.mtx", sparse.coo_matrix(counts.T), field="integer")
        io.mmwrite(root / "assignments.mtx", sparse.coo_matrix(assignment.T.astype(np.int32)), field="integer")
        np.savetxt(root / "design.tsv", np.column_stack([np.ones(n), z]), delimiter="\t", fmt="%.17g")
        pd.DataFrame({"id": guides, "target": targets, "non_targeting": [0, 0, 1]}).to_csv(root / "guides.tsv", sep="\t", index=False)
        pairs = [(0, "A", "positive"), (1, "A", "discovery"), (2, "NTC", "negative")]
        pairs += [(j, target, "discovery") for j in (0, 2, 3, 4, 5) for target in ("A", "B")]
        pd.DataFrame(pairs, columns=["response", "target", "kind"]).to_csv(root / "engine_pairs.tsv", sep="\t", index=False)
        pd.DataFrame([(features[j], t, k) for j, t, k in pairs], columns=["feature", "target", "kind"]).to_csv(root / "pairs.tsv", sep="\t", index=False)
        config = {"responses": str(root / "responses.mtx"), "design": str(root / "design.tsv"),
                  "assignments": str(root / "assignments.mtx"), "guides": str(root / "guides.tsv"),
                  "pairs": str(root / "engine_pairs.tsv"), "family": "poisson", "null_model": "direct",
                  "moi": moi, "control_group": "nt_cells" if moi == "low" else "complement",
                  "resampling_mechanism": "permutations" if moi == "low" else "crt", "cell_qc": False,
                  "assignment_qc": True, "integration": "union", "seed": 5, "budgets": [99, 499],
                  "approximation": "skew_normal", "fit_check": "strict", "confirm_draws": 4999,
                  "screen": .02, "sequential_screen": True, "early_stop_p": .002, "crt_draw": "hazard",
                  "effect_fits": "all", "sampler_cache_mb": 4096, "min_nonzero": 7, "alpha": .1,
                  "side": "both", "adjustment": "BH"}
        common = [str(a.multiomics), "analyze", "differential", "--input", str(root / "input.h5mu"),
                  "--method", "sceptre", "--modality", "rna", "--pairs", str(root / "pairs.tsv"),
                  "--moi", moi, "--non-targeting-prefix", "NTC", "--family", "poisson", "--null-model", "direct",
                  "--log-depth", "no", "--covariates", "z", "--seed", "5", "--budgets", "99,499",
                  "--effect-fits", "all"]
        cases = {}
        for threads in (1, 4, 16):
            out = root / f"t{threads}"; out.mkdir()
            cfg = dict(config, threads=threads, output=str(out / "engine"))
            (out / "engine.json").write_text(json.dumps(cfg, indent=2)+"\n")
            commands = [[str(a.rapidglm), "sceptre", str(out / "engine.json")],
                        common + ["--threads", str(threads), "--out-dir", str(out / "suite")]]
            (out / "preflight.json").write_text(json.dumps({"purpose": "same data, cell order, design, guides, pairs and resolved options", "commands": commands,
                "inputs": {p.name: sha(p) for p in root.iterdir() if p.is_file()},
                "executables": {str(p): sha(p) for p in (a.multiomics, a.rapidglm)}}, indent=2)+"\n")
            for name, cmd in zip(("engine", "suite"), commands):
                with (out / (name+".log")).open("w") as f: subprocess.run(cmd, env=env, stdout=f, stderr=subprocess.STDOUT, check=True)
            rows = compare(out / "suite/tables/sceptre.tsv", out / "engine.tsv", features)
            if threads != 1:
                assert (out / "suite/tables/sceptre.tsv").read_bytes() == (root / "t1/suite/tables/sceptre.tsv").read_bytes()
            rec = json.loads((out / "suite/run_record.json").read_text())
            resolved = rec["params"]["resolved"]["sceptre"]
            assert resolved["confirm_draws"] == 4999 and resolved["fit_check"] == "strict"
            assert resolved["sequential_screen"] and resolved["early_stop_p"] == .002
            assert not resolved["reuse_draws"] and not resolved["shared_screen"]
            cases[str(threads)] = {"rows": rows, "passed": True, "crt_draw_used": resolved["crt_draw_used"]}
        results[moi] = cases
        (a.out / "result.json").write_text(json.dumps({"passed": True, "cases": results}, indent=2)+"\n")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
