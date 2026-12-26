from __future__ import annotations

import subprocess
from pathlib import Path

from mcp_server.registry import get_spec, render_command, validate_params


REPO_ROOT = Path(__file__).resolve().parents[1]
CAT_RECIPE = REPO_ROOT / "recipes" / "run_catatac_trimodal_downsample_smoke.sh"
DOGMA_RECIPE = REPO_ROOT / "recipes" / "run_hiv_dogma_four_arm_downsample_smoke.sh"
DOGMA_FULL_RECIPE = REPO_ROOT / "recipes" / "run_hiv_dogma_star_four_arm_gene_benchmark.sh"
CAT_FULL_RECIPE = REPO_ROOT / "recipes" / "run_catatac_trimodal_full_benchmark.sh"


def run_recipe(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        list(args),
        cwd=REPO_ROOT,
        text=True,
        capture_output=True,
        check=False,
    )


def test_catatac_recipe_dry_run_renders_star_smoke() -> None:
    result = run_recipe(
        "bash",
        str(CAT_RECIPE),
        "--dry-run",
        "--run-id",
        "pytest_cat",
        "--skip-signac-profile",
    )

    assert result.returncode == 0, result.stderr
    assert "CAT-ATAC trimodal downsample smoke dry run" in result.stdout
    assert "CATATAC_TRIMODAL_SMOKE_OUT=" in result.stdout
    assert "test_catatac_trimodal_downsample_smoke.sh" in result.stdout
    assert "--macs-profile" not in result.stdout


def test_catatac_recipe_dry_run_accepts_dataset_root_and_reference_overrides() -> None:
    result = run_recipe(
        "bash",
        str(CAT_RECIPE),
        "--dry-run",
        "--dataset-root",
        "/tmp/catatac-trimodal",
        "--genome-dir",
        "/refs/star-index",
        "--chromap-fasta",
        "/refs/genome.fa",
        "--chromap-index",
        "/refs/genome.chromap.idx",
        "--skip-signac-profile",
    )

    assert result.returncode == 0, result.stderr
    assert "DATASET_ROOT=/tmp/catatac-trimodal" in result.stdout
    assert "GEX_R1=/tmp/catatac-trimodal/fastq/GEX/GEX_R1.fastq.gz" in result.stdout
    assert "ATAC_R1=/tmp/catatac-trimodal/fastq/ATAC/ATAC_R1.fastq.gz" in result.stdout
    assert "ATAC2GEX=/tmp/catatac-trimodal/contracts/atac2gex.tsv" in result.stdout
    assert "CATATAC_TRIMODAL_GENOME_DIR=/refs/star-index" in result.stdout
    assert "CATATAC_TRIMODAL_CHROMAP_INDEX=/refs/genome.chromap.idx" in result.stdout


def test_catatac_native_schema_renders_dataset_root_without_exact_overrides() -> None:
    spec = get_spec("multiomics:catatac-trimodal-e2e-smoke")
    assert spec is not None

    rendered = render_command(
        spec,
        {
            "dataset_root": "/tmp/catatac-trimodal",
            "output_root": "/tmp/catatac-output",
            "genome_dir": "/refs/star-index",
            "chromap_fasta": "/refs/genome.fa",
            "chromap_index": "/refs/genome.chromap.idx",
        },
    )

    argv = rendered["argv"]
    assert "--dataset-root" in argv
    assert argv[argv.index("--dataset-root") + 1] == "/tmp/catatac-trimodal"
    assert "--genome-dir" in argv
    assert "--chromap-index" in argv
    assert "--gex-r1" not in argv
    assert "--atac-r1" not in argv


def test_dogma_recipe_dry_run_renders_four_arm_smoke() -> None:
    result = run_recipe(
        "bash",
        str(DOGMA_RECIPE),
        "--dry-run",
        "--run-id",
        "pytest_dogma",
        "--skip-signac-profile",
    )

    assert result.returncode == 0, result.stderr
    assert "DOGMA-HIV four-arm downsample smoke dry run" in result.stdout
    assert "HIV_DOGMA_FASTQ_ROOT=" in result.stdout
    assert "test_hiv_dogma_four_arm_table_smoke.sh" in result.stdout
    assert "HIV_DOGMA_MATERIALIZE_HIV_TABLE=0" in result.stdout


def test_recipe_shell_syntax() -> None:
    result = run_recipe("bash", "-n", str(CAT_RECIPE))
    assert result.returncode == 0, result.stderr

    result = run_recipe("bash", "-n", str(DOGMA_RECIPE))
    assert result.returncode == 0, result.stderr

    result = run_recipe("bash", "-n", str(DOGMA_FULL_RECIPE))
    assert result.returncode == 0, result.stderr

    result = run_recipe("bash", "-n", str(CAT_FULL_RECIPE))
    assert result.returncode == 0, result.stderr


def test_dogma_full_gene_benchmark_recipe_renders_defaults() -> None:
    spec = get_spec("multiomics:dogma-hiv-star-four-arm-gene-benchmark")
    assert spec is not None

    preflight = validate_params(spec, {}, check_paths=False)
    assert preflight["valid"], preflight["errors"]

    rendered = render_command(spec, {})
    assert rendered["source"] == "multiomics"
    assert rendered["output_root"] == "/data/hiv_dogma_gse239916/star_four_arm_gene_benchmark"
    assert "run_hiv_dogma_star_four_arm_gene_benchmark.sh" in rendered["entry_script"]
    assert Path(rendered["entry_script"]).exists()

    argv = rendered["argv"]
    assert "--dry-run" in argv
    assert "--source-fastq" in argv
    assert "/data/hiv_dogma_gse239916/star_four_arm_full/fastq" in argv
    assert "--macs3-qvalue" in argv
    assert "0.05" in argv
    assert "--dogma-refs" in argv
    assert "/data/hiv_dogma_gse239916/refs" in argv

    outputs = {output["name"]: output["path_template"] for output in spec["outputs"]}
    assert outputs["gene_filtered_mex"] == "{output_root}/{run_id}/Solo.out/Gene/filtered"
    assert outputs["genefull_filtered_mex"] == "{output_root}/{run_id}/Solo.out/GeneFull/filtered"
    assert outputs["merged_filtered_feature_mex"] == "{output_root}/{run_id}/outs/filtered_feature_bc_matrix"
    assert outputs["atac_peak_mex"] == "{output_root}/{run_id}/atac/peak_mex"


def test_catatac_full_trimodal_benchmark_recipe_renders_defaults() -> None:
    spec = get_spec("multiomics:catatac-trimodal-full-benchmark")
    assert spec is not None

    preflight = validate_params(spec, {}, check_paths=False)
    assert preflight["valid"], preflight["errors"]

    rendered = render_command(spec, {})
    assert rendered["source"] == "multiomics"
    assert rendered["output_root"] == "/data/catatac_gse288996/full_bench"
    assert "run_catatac_trimodal_full_benchmark.sh" in rendered["entry_script"]
    assert Path(rendered["entry_script"]).exists()

    argv = rendered["argv"]
    assert "--dry-run" in argv
    assert "--run-id" in argv
    assert "launchpad_catatac_trimodal_full" in argv
    assert "--macs3-qvalue" in argv
    assert "0.05" in argv
    assert "--guide-dir" in argv
    assert "/data/catatac_gse288996/guide_redump/full_rnamed" in argv
    assert "--run-signac-profile" not in argv

    outputs = {output["name"]: output["path_template"] for output in spec["outputs"]}
    assert outputs["genefull_filtered_mex"] == "{output_root}/{run_id}/star_run/Solo.out/GeneFull/filtered"
    assert outputs["merged_filtered_feature_mex"] == "{output_root}/{run_id}/star_run/outs/filtered_feature_bc_matrix"
    assert outputs["guide_mex"] == "{output_root}/{run_id}/star_run/cr_assign/CRISPR_Guide_Capture/catatac_guide_dmso1/sample"
    assert outputs["atac_peak_mex"] == "{output_root}/{run_id}/star_run/atac/peak_mex"


def test_single_binary_recipe_entrypoints():
    for recipe in (CAT_RECIPE, DOGMA_RECIPE):
        result = run_recipe("bash", str(recipe), "--dry-run", "--run-id", "single_binary_check")
        assert result.returncode == 0, result.stderr
        assert "run_multiomics.py" in result.stdout
        assert "build/native/multiomics" in result.stdout
        if recipe == CAT_RECIPE:  # HIV's preview prints only the mapping smoke.
            assert "atac-peak-mex" in result.stdout
        assert "core/legacy/source/STAR" not in result.stdout
        assert "core/features/libchromap_contract" not in result.stdout


def test_morphic_multiome_is_owned_by_this_worktree():
    spec = get_spec("multiomics:morphic-multiome")
    assert spec is not None
    assert spec["source_repo"] == str(REPO_ROOT)
    assert spec["entry_script"] == str(REPO_ROOT / "recipes/run_star_multiome_lane_smoke.sh")


def test_multiomics_count_recipe_renders_the_count_command():
    spec = get_spec("multiomics:multiomics-count")
    assert spec is not None
    assert spec["entry_script"] == str(REPO_ROOT / "build/native/multiomics")
    rendered = render_command(spec, {"experiment": "/in/experiment.csv", "out_dir": "/out/run"})
    assert rendered["argv"][1:] == ["count", "--experiment", "/in/experiment.csv", "--out-dir", "/out/run",
                                    "--dry-run"]
    rendered = render_command(spec, {"experiment": "/in/experiment.csv", "out_dir": "/out/run", "dry_run": False,
                                     "resume": True, "stop_after": "package", "threads": 8})
    assert rendered["argv"][1:] == ["count", "--experiment", "/in/experiment.csv", "--out-dir", "/out/run",
                                    "--threads", "8", "--stop-after", "package", "--resume"]
    assert not validate_params(spec, {"experiment": "/in/e.csv", "out_dir": "/o", "stop_after": "fragments"})["valid"]
