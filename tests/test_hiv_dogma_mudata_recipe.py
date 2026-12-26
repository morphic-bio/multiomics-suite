from __future__ import annotations

import os
import subprocess
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
RECIPE = REPO_ROOT / "recipes" / "build_hiv_dogma_star_four_arm_mudata.sh"


def touch_required_inputs(star_run: Path, protein_ref: Path, state_ref: Path) -> None:
    for mex in (
        star_run / "outs" / "filtered_feature_bc_matrix",
        star_run / "atac" / "peak_mex",
    ):
        mex.mkdir(parents=True)
        for name in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"):
            (mex / name).write_text("", encoding="utf-8")
    (star_run / "atac").mkdir(parents=True, exist_ok=True)
    (star_run / "atac" / "atac_metrics.tsv").write_text("barcode\n", encoding="utf-8")
    protein_ref.write_text("id,name,feature_type\n", encoding="utf-8")
    state_ref.write_text("id,name,feature_type\n", encoding="utf-8")


def recipe_env(tmp_path: Path) -> tuple[dict[str, str], Path]:
    star_run = tmp_path / "star_run"
    output_root = tmp_path / "mudata"
    protein_ref = tmp_path / "protein_ref.csv"
    state_ref = tmp_path / "state_ref.csv"
    touch_required_inputs(star_run, protein_ref, state_ref)

    env = os.environ.copy()
    env.update(
        {
            "HIV_DOGMA_STAR_RUN_DIR": str(star_run),
            "HIV_DOGMA_MUDATA_OUTPUT_ROOT": str(output_root),
            "HIV_DOGMA_PROTEIN_FEATURE_REF": str(protein_ref),
            "HIV_DOGMA_STATE_FEATURE_REF": str(state_ref),
        }
    )
    return env, output_root


def run_recipe(tmp_path: Path, *args: str) -> subprocess.CompletedProcess[str]:
    env, _ = recipe_env(tmp_path)
    return subprocess.run(
        ["bash", str(RECIPE), *args],
        cwd=REPO_ROOT,
        env=env,
        text=True,
        capture_output=True,
        check=False,
    )


def test_demux_hash_dry_run_uses_distinct_default_output(tmp_path: Path) -> None:
    env, output_root = recipe_env(tmp_path)
    output_root.mkdir(parents=True)
    (output_root / "hiv_dogma_yw8_star_four_arm.h5mu").write_text("old non-demux output", encoding="utf-8")

    result = subprocess.run(
        ["bash", str(RECIPE), "--demux-hash", "--dry-run", "--skip-qc"],
        cwd=REPO_ROOT,
        env=env,
        text=True,
        capture_output=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    assert "Building MuData" in result.stdout
    assert "Reusing MuData" not in result.stdout
    assert "hiv_dogma_yw8_star_four_arm_hash_demux.h5mu" in result.stdout


def test_demux_hash_singlets_dry_run_uses_singlet_output_and_filter(tmp_path: Path) -> None:
    result = run_recipe(tmp_path, "--demux-hash", "--subset-to-hash-singlets", "--dry-run", "--skip-qc")

    assert result.returncode == 0, result.stderr
    assert "hiv_dogma_yw8_star_four_arm_hash_singlets.h5mu" in result.stdout
    assert "--filtered-barcodes" in result.stdout
    assert "--subset-to-filtered-barcodes" in result.stdout


def test_explicit_existing_demux_output_requires_force(tmp_path: Path) -> None:
    env, output_root = recipe_env(tmp_path)
    output_root.mkdir(parents=True)
    explicit = output_root / "explicit.h5mu"
    explicit.write_text("existing output", encoding="utf-8")

    result = subprocess.run(
        [
            "bash",
            str(RECIPE),
            "--demux-hash",
            "--output-h5mu",
            str(explicit),
            "--dry-run",
            "--skip-qc",
        ],
        cwd=REPO_ROOT,
        env=env,
        text=True,
        capture_output=True,
        check=False,
    )

    assert result.returncode != 0
    assert "explicit demux output already exists" in result.stderr
