from __future__ import annotations

from pathlib import Path

from mcp_server.registry import (
    get_spec,
    list_recipe_summaries,
    render_command,
    validate_params,
)


REPORTS = {
    "multiomics:catatac-dmso1-biological-parity-report": {
        "script": "catatac_dmso1_biological_parity.py",
        "default_output": "/data/catatac_gse288996/biological_parity/dmso1_20260616",
        "default_flags": [
            "--suite-h5mu",
            "--paper-arc-h5",
            "--paper-signac-mex",
            "--paper-guide-calls",
            "--guide-ref",
            "--gtf",
            "--window-bp",
            "--effect-min-rel-change",
            "--output-dir",
        ],
        "output_paths": {
            "{output_dir}/catatac_dmso1_biological_parity_report.md",
            "{output_dir}/provenance.json",
            "{output_dir}/biological_scatter.html",
            "{output_dir}/biological_scatter.png",
            "{output_dir}/summary_metrics.tsv",
            "{output_dir}/target_gene_expression_knockdown.tsv",
            "{output_dir}/target_locus_accessibility_summary.tsv",
        },
    },
    "multiomics:dogma-hiv-yw8-biological-parity-report": {
        "script": "hiv_dogma_yw8_biological_parity.py",
        "default_output": "/data/hiv_dogma_gse239916/biological_parity/yw8_20260616",
        "default_flags": [
            "--paper-cr5-mex",
            "--paper-cells",
            "--star-rna-mex",
            "--star-protein-mex",
            "--star-state-mex",
            "--star-singlet-barcodes",
            "--hiv-dna-table",
            "--hiv-rna-table",
            "--sample-id",
            "--output-dir",
        ],
        "output_paths": {
            "{output_dir}/biological_parity_report.md",
            "{output_dir}/biological_scatter.html",
            "{output_dir}/biological_scatter.png",
            "{output_dir}/inputs.json",
            "{output_dir}/summary.tsv",
            "{output_dir}/rna_program_summary.tsv",
            "{output_dir}/protein_marker_summary.tsv",
        },
    },
    "multiomics:dogma-hiv-yw8-chromatin-regulator-parity-report": {
        "script": "hiv_dogma_yw8_chromatin_regulator_parity.R",
        "default_output": "/data/hiv_dogma_gse239916/biological_parity/yw8_chromatin_20260616",
        "default_flags": [
            "--paper-macs3-matrix",
            "--paper-macs3-peaks",
            "--star-atac-mex",
            "--star-singlets",
            "--hiv-dna-table",
            "--hiv-rna-table",
            "--gtf",
            "--sample-id",
            "--window-bp",
            "--effect-min-rel-change",
            "--output-dir",
        ],
        "output_paths": {
            "{output_dir}/chromatin_regulator_parity_report.md",
            "{output_dir}/regulator_locus_scatter.png",
            "{output_dir}/summary.tsv",
            "{output_dir}/inputs.tsv",
            "{output_dir}/regulator_locus_program_summary.tsv",
            "{output_dir}/peak_overlap_summary.tsv",
        },
    },
}


def _output_paths(spec: dict) -> set[str]:
    return {output["path_template"] for output in spec["outputs"]}


def test_biological_report_recipes_are_default_visible() -> None:
    ids = {
        summary["id"]
        for summary in list_recipe_summaries(include_components=False, default_only=True)
    }

    assert set(REPORTS).issubset(ids)


def test_biological_report_recipes_preflight_and_render_defaults() -> None:
    for recipe_id, expected in REPORTS.items():
        spec = get_spec(recipe_id)
        assert spec is not None

        preflight = validate_params(spec, {}, check_paths=False)
        assert preflight["valid"], preflight["errors"]

        rendered = render_command(spec, {})
        assert rendered["source"] == "multiomics"
        assert rendered["output_root"] == expected["default_output"]
        assert expected["script"] in rendered["entry_script"]
        assert Path(rendered["entry_script"]).exists()
        assert expected["script"] in rendered["shell_preview"]
        assert expected["default_output"] in rendered["argv"]

        for flag in expected["default_flags"]:
            assert flag in rendered["argv"]

        assert expected["output_paths"].issubset(_output_paths(spec))


def test_biological_report_recipes_render_placeholder_overrides() -> None:
    cat_spec = get_spec("multiomics:catatac-dmso1-biological-parity-report")
    assert cat_spec is not None
    cat_rendered = render_command(
        cat_spec,
        {
            "suite_atac_mex": "/tmp/catatac_alt_peak_mex",
            "output_dir": "/tmp/catatac_biological_parity",
            "window_bp": "25000",
            "effect_min_rel_change": "0.2",
        },
    )
    assert cat_rendered["output_root"] == "/tmp/catatac_biological_parity"
    assert "--suite-atac-mex" in cat_rendered["argv"]
    assert "/tmp/catatac_alt_peak_mex" in cat_rendered["argv"]
    assert "25000" in cat_rendered["argv"]
    assert "0.2" in cat_rendered["argv"]

    chromatin_spec = get_spec("multiomics:dogma-hiv-yw8-chromatin-regulator-parity-report")
    assert chromatin_spec is not None
    chromatin_rendered = render_command(
        chromatin_spec,
        {
            "star_atac_mex": "/tmp/dogma_star_peak_mex",
            "output_dir": "/tmp/dogma_chromatin_parity",
        },
    )
    assert chromatin_rendered["output_root"] == "/tmp/dogma_chromatin_parity"
    assert "--star-atac-mex" in chromatin_rendered["argv"]
    assert "/tmp/dogma_star_peak_mex" in chromatin_rendered["argv"]


def test_biological_scatter_outputs_are_registered() -> None:
    cat_spec = get_spec("multiomics:catatac-dmso1-biological-parity-report")
    chromatin_spec = get_spec("multiomics:dogma-hiv-yw8-chromatin-regulator-parity-report")
    assert cat_spec is not None
    assert chromatin_spec is not None

    cat_outputs = {output["name"]: output for output in cat_spec["outputs"]}
    chromatin_outputs = {output["name"]: output for output in chromatin_spec["outputs"]}

    assert cat_outputs["biological_scatter_html"]["artifact_type"] == "html"
    assert cat_outputs["biological_scatter_html"]["path_template"] == "{output_dir}/biological_scatter.html"
    assert cat_outputs["biological_scatter_png"]["artifact_type"] == "png"
    assert cat_outputs["biological_scatter_png"]["path_template"] == "{output_dir}/biological_scatter.png"
    dogma_spec = get_spec("multiomics:dogma-hiv-yw8-biological-parity-report")
    assert dogma_spec is not None
    dogma_outputs = {output["name"]: output for output in dogma_spec["outputs"]}
    assert dogma_outputs["biological_scatter_html"]["artifact_type"] == "html"
    assert dogma_outputs["biological_scatter_html"]["path_template"] == "{output_dir}/biological_scatter.html"
    assert dogma_outputs["biological_scatter_png"]["artifact_type"] == "png"
    assert dogma_outputs["biological_scatter_png"]["path_template"] == "{output_dir}/biological_scatter.png"
    assert chromatin_outputs["regulator_locus_scatter_png"]["artifact_type"] == "png"
    assert chromatin_outputs["regulator_locus_scatter_png"]["path_template"] == "{output_dir}/regulator_locus_scatter.png"
