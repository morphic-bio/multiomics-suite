from __future__ import annotations

from pathlib import Path

import pytest
from starlette.testclient import TestClient

from mcp_server.app import build_http_app
from mcp_server.registry import component_root, get_spec, list_recipe_summaries, render_command

RECIPES_ROOT = component_root("recipes")
STAR_ROOT = component_root("star")
CHROMAP_ROOT = component_root("chromap")
HAVE_RECIPES = (RECIPES_ROOT / "catalog.yaml").is_file()
HAVE_STAR = (STAR_ROOT / "mcp_server" / "config.yaml").is_file()
HAVE_CHROMAP = (CHROMAP_ROOT / "mcp_server" / "recipes" / "registry.yaml").is_file()
needs_recipes = pytest.mark.skipif(
    not HAVE_RECIPES, reason="set MORPHIC_RECIPES_ROOT to a checkout of morphic-recipes")
needs_components = pytest.mark.skipif(
    not (HAVE_RECIPES and HAVE_STAR and HAVE_CHROMAP),
    reason="set MORPHIC_RECIPES_ROOT, STAR_SUITE_ROOT and CHROMAP_SUITE_ROOT to checkouts of the three repositories")
needs_suites = pytest.mark.skipif(
    not (HAVE_STAR and HAVE_CHROMAP),
    reason="set STAR_SUITE_ROOT and CHROMAP_SUITE_ROOT to checkouts of the two suites")


def test_native_recipes_are_listed_without_component_checkouts(monkeypatch, tmp_path) -> None:
    for name in ("MORPHIC_RECIPES_ROOT", "STAR_SUITE_ROOT", "CHROMAP_SUITE_ROOT"):
        monkeypatch.setenv(name, str(tmp_path / name))
    ids = {recipe["id"] for recipe in list_recipe_summaries(include_components=True)}
    assert "multiomics:catatac-trimodal-e2e-smoke" in ids
    assert ids and all(recipe_id.startswith("multiomics:") for recipe_id in ids)


@needs_components
def test_aggregated_registry_contains_native_recipes_and_component_imports() -> None:
    ids = {recipe["id"] for recipe in list_recipe_summaries(include_components=True)}

    assert "multiomics:catatac-trimodal-e2e-smoke" in ids
    assert "multiomics:catatac-trimodal-full-benchmark" in ids
    assert "multiomics:dogma-hiv-four-arm-e2e-smoke" in ids
    assert "recipes:four-factor-qc-report" in ids
    assert "recipes:trimodal-qc-report" in ids
    assert "recipes:multiome-mudata-builder" in ids
    assert "star:star_scrna_solo_droplet" in ids
    assert "chromap:chromap_atac_bam_fragments" in ids


def test_native_downsample_recipe_renders_dry_run_defaults() -> None:
    spec = get_spec("multiomics:catatac-trimodal-e2e-smoke")
    assert spec is not None
    rendered = render_command(spec, {})

    assert rendered["recipe_id"] == "multiomics:catatac-trimodal-e2e-smoke"
    assert rendered["source"] == "multiomics"
    assert "--dry-run" in rendered["argv"]
    assert "--max-reads" in rendered["argv"]
    assert "run_catatac_trimodal_downsample_smoke.sh" in rendered["shell_preview"]


@needs_recipes
def test_morphic_report_recipe_renders_from_recipes_repo() -> None:
    spec = get_spec("recipes:four-factor-qc-report")
    assert spec is not None
    rendered = render_command(
        spec,
        {
            "mudata": "/tmp/dogma.h5mu",
            "output_prefix": "/tmp/dogma_four_factor_qc",
            "protein_marker": "CD4",
        },
    )

    assert rendered["source"] == "recipes"
    assert str(RECIPES_ROOT / "scripts" / "generate_four_factor_qc.py") in rendered["argv"]
    assert "--mudata" in rendered["argv"]
    assert "--protein-marker" in rendered["argv"]
    assert rendered["source_metadata"]["local_id"] == "four-factor-qc-report"


@needs_suites
def test_star_and_chromap_imports_render_without_component_servers() -> None:
    star_spec = get_spec("star:star_scrna_solo_droplet")
    chromap_spec = get_spec("chromap:chromap_atac_bam_fragments")
    assert star_spec is not None
    assert chromap_spec is not None

    star_rendered = render_command(
        star_spec,
        {
            "genome_dir": "/tmp/genome",
            "read_files_cdna": "/tmp/cdna.fastq.gz",
            "read_files_cb_umi": "/tmp/barcodes.fastq.gz",
            "solo_cb_whitelist": "/tmp/whitelist.txt",
            "solo_strand": "Forward",
            "out_file_name_prefix": "/tmp/star-output/",
        },
    )
    assert star_rendered["source"] == "star"
    argv = star_rendered["argv"]
    assert argv[0].endswith("/core/legacy/source/STAR")
    assert argv.count("--readFilesIn") == 1
    reads = argv.index("--readFilesIn")
    assert argv[reads + 1:reads + 3] == ["/tmp/cdna.fastq.gz", "/tmp/barcodes.fastq.gz"]
    assert argv[argv.index("--genomeDir") + 1] == "/tmp/genome"
    assert argv[argv.index("--soloCBwhitelist") + 1] == "/tmp/whitelist.txt"
    assert argv[argv.index("--soloStrand") + 1] == "Forward"

    chromap_rendered = render_command(
        chromap_spec,
        {
            "reference": "/tmp/ref.fa",
            "index": "/tmp/ref.index",
            "read1": "/tmp/r1.fastq.gz",
            "read2": "/tmp/r2.fastq.gz",
            "barcode": "/tmp/barcode.fastq.gz",
            "output": "/tmp/out.bam",
            "atac_fragments": "/tmp/fragments.tsv.gz",
            "call_macs3_frag_peaks": True,
            "macs3_frag_qvalue": 0.05,
        },
    )
    assert chromap_rendered["source"] == "chromap"
    assert "--barcode" in chromap_rendered["argv"]
    assert "--call-macs3-frag-peaks" in chromap_rendered["argv"]
    assert "--macs3-frag-qvalue" in chromap_rendered["argv"]


@needs_recipes
def test_launchpad_api_lists_schema_renders_and_writes_manifest() -> None:
    with TestClient(build_http_app()) as client:
        page = client.get("/launchpad/")
        assert page.status_code == 200
        assert 'id="recipe-select"' in page.text
        listed = client.get("/launchpad/api/recipes")
        assert listed.status_code == 200
        ids = {recipe["id"] for recipe in listed.json()["recipes"]}
        assert "multiomics:dogma-hiv-four-arm-e2e-smoke" in ids

        schema = client.get(
            "/launchpad/api/recipes/recipes%3Afour-factor-qc-report/schema"
        )
        assert schema.status_code == 200
        names = [param["name"] for param in schema.json()["parameters"]]
        assert names[:2] == ["mudata", "output_prefix"]

        payload = {
            "params": {
                "mudata": "/tmp/dogma.h5mu",
                "output_prefix": "/tmp/dogma_four_factor_qc",
            }
        }
        rendered = client.post(
            "/launchpad/api/recipes/recipes%3Afour-factor-qc-report/render",
            json=payload,
        )
        assert rendered.status_code == 200
        assert rendered.json()["source"] == "recipes"
        assert "generate_four_factor_qc.py" in rendered.json()["shell_preview"]

        manifest = client.post(
            "/launchpad/api/recipes/recipes%3Afour-factor-qc-report/manifest",
            json=payload,
        )
        assert manifest.status_code == 200
        manifest_path = Path(manifest.json()["manifest_path"])
        assert manifest_path.exists()
        assert manifest.json()["manifest"]["source"] == "recipes"
