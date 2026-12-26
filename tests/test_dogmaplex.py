from __future__ import annotations
import csv
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from convert_dogmaplex_feature_refs import convert_reference, REFERENCES
from fetch_sra_10x_fastqs import map_read_roles, select_runs
from demux_hash_pairs_oracle import classify, load_pairs
from decode_dogmaplex_conditions import decode, read_rows
from render_four_factor_manifest import (
    validate_manifest,
    render_build_command,
    render_qc_command,
)
from build_multiome_mudata import attach_obs_table, attach_celltag_qvalues

MAPS = ROOT / "manifests/dogmaplex"


@pytest.mark.parametrize(
    "lib,lengths,roles",
    [
        ("GEX", [10, 10, 28, 90], ["I1", "I2", "R1", "R2"]),
        ("ATAC", [8, 50, 24, 50], ["I1", "R1", "R2", "R3"]),
        ("ADT", [90, 8, 28], ["R2", "I1", "R1"]),
        ("HTO", [8, 28, 90], ["I1", "R1", "R2"]),
        ("CT", [8, 28, 90], ["I1", "R1", "R2"]),
    ],
)
def test_roles(lib, lengths, roles):
    assert map_read_roles(lib, lengths) == roles


@pytest.mark.parametrize(
    "lib,lengths", [("ATAC", [50, 8, 24, 50]), ("GEX", [28, 90]), ("CT", [8, 26, 90])]
)
def test_roles_reject_unexpected_or_ambiguous(lib, lengths):
    with pytest.raises(ValueError):
        map_read_roles(lib, lengths)


def test_reference_conversion_preserves_typo_and_anchor(tmp_path):
    source = tmp_path / "source.csv"
    source.write_bytes(
        b"Feature Barcode name,Feature Barcode sequence\r\nCeltag159,GTACGCCCTATCGGAAT\r\n,\r\n"
    )
    out = tmp_path / "out.csv"
    assert convert_reference(source, out, "celltag", 1) == ["Celtag159"]
    assert b"\r" not in out.read_bytes()
    row = list(csv.DictReader(out.open()))[0]
    assert row["pattern"] == "GACGAGCTGTACAAGTAAAT(BC)" and all(row.values())
    assert row["feature_type"] == "CellTag"


def test_committed_references_complete():
    for kind, (_, ftype, count, length) in REFERENCES.items():
        path = MAPS / "refs" / f"{kind}_feature_ref.csv"
        rows = read_rows(path, ",")
        assert len(rows) == count and b"\r" not in path.read_bytes()
        assert all(
            all(r.values())
            and len(r["sequence"]) == length
            and r["feature_type"] == ftype
            for r in rows
        )
    hto = [r["id"] for r in read_rows(MAPS / "refs/hto_feature_ref.csv", ",")]
    assert len(load_pairs(MAPS / "hash_pair_samples.tsv", hto)) == 40


@pytest.mark.parametrize(
    "counts,status,sample",
    [
        ([40, 40, 0, 0], "singlet", "P"),
        ([90, 10, 4, 0], "singlet", "P"),
        ([10, 8, 6, 0], "multiplet", ""),
        ([0, 0, 0, 0], "negative", ""),
        ([10, 0, 9, 0], "unknown_pair", ""),
        ([20, 10, 5, 0], "singlet", "P"),
        ([20, 9, 5, 0], "multiplet", ""),
        ([50, 0, 0, 0], "negative", ""),
    ],
)
def test_pair_rules(counts, status, sample):
    r = classify(counts, ["A", "B", "C", "D"], {("A", "B"): "P"})
    assert (r["hash_classification"], r["hash_sample"]) == (status, sample)


def fixtures():
    plates = read_rows(MAPS / "hto_pair_plate_map.tsv")
    compounds = read_rows(MAPS / "celltag_compound_map.tsv")
    ids = {r["id"] for r in read_rows(MAPS / "refs/celltag_feature_ref.csv", ",")}
    return plates, compounds, ids


def call(plate, tag, bc="ACGT", n=1):
    h = {
        "barcode": bc + "-1",
        "hash_classification": "singlet",
        "hash_pair": "|".join(sorted([plate["hto_a"], plate["hto_b"]])),
        "hash_sample": f"plate{int(plate['plate']):02d}",
    }
    c = {"cell_barcode": bc, "feature_call": tag, "num_features": str(n)}
    return h, c


def test_decode_controls_swap_and_plate_set_compounds():
    plates, compounds, ids = fixtures()
    for tag in ("Celltag241", "Celltag242"):
        result = []
        for donor in ("Donor1", "Donor2"):
            plate = next(p for p in plates if p["donor"] == donor)
            h, c = call(plate, tag)
            result.append(decode([h], [c], plates, compounds, ids, 1)[0])
        assert {r["condition_class"] for r in result} == {
            "vehicle_stim",
            "unstimulated",
        }
        assert all(r["condition_status"] == "assigned" for r in result)
    for plate in plates[:1] + plates[4:5]:
        h, c = call(plate, "Celltag001")
        decoded = decode([h], [c], plates, compounds, ids, 1)[0]
        expected = next(
            r
            for r in compounds
            if r["plate_set"] == plate["plate_set"] and r["celltag"] == "Celltag001"
        )
        assert decoded["compound"] == expected["compound"]


def test_decoder_decoy_unknown_and_missing():
    plates, compounds, ids = fixtures()
    unused = next(iter(ids - {r["celltag"] for r in compounds}))
    h, c = call(plates[0], unused)
    assert (
        decode([h], [c], plates, compounds, ids, 1)[0]["condition_status"]
        == "unused_celltag"
    )
    h["hash_classification"] = "unknown_pair"
    assert (
        decode([h], [c], plates, compounds, ids, 1)[0]["condition_status"] == "no_plate"
    )
    h, c = call(plates[0], "Celltag001", n=2)
    assert (
        decode([h], [c], plates, compounds, ids, 1)[0]["condition_status"]
        == "celltag_multiplet"
    )
    assert (
        decode([h], [], plates, compounds, ids, 1)[0]["condition_status"]
        == "no_celltag"
    )
    with pytest.raises(ValueError):
        decode([h, h], [c], plates, compounds, ids, 1)


def test_obs_table_duplicate_and_conflict(tmp_path):
    import pandas as pd

    path = tmp_path / "obs.tsv"
    obs = pd.DataFrame({"compound": ["A"]}, index=["AA"])
    path.write_text("barcode\tcompound\nAA-1\tB\n")
    with pytest.raises(ValueError, match="Conflicting"):
        attach_obs_table(obs, path, True, pd)
    path.write_text("barcode\tplate\nAA\t1\nAA-1\t2\n")
    with pytest.raises(ValueError, match="Duplicate"):
        attach_obs_table(obs, path, True, pd)


def test_decoder_final_cell_universe():
    plates, compounds, ids = fixtures()
    h, c = call(plates[0], "Celltag001")
    rows = decode([h], [c], plates, compounds, ids, 1, ["ACGT-1", "TTTT"])
    assert [r["barcode"] for r in rows] == ["ACGT", "TTTT"]
    assert rows[1]["condition_status"] == "no_plate"
    assert len(decode([h], [c], plates, compounds, ids, 1, ["TTTT"])) == 1


def test_fragment_counts_distinguish_unique_and_support(tmp_path):
    from compare_dogmaplex_counts import fragment_totals, compare_fragments

    a, b = tmp_path / "suite.tsv", tmp_path / "author.tsv"
    a.write_text("chr1\t1\t10\tATAC\t3\nchr1\t2\t11\tATAC\t2\n")
    b.write_text("chr1\t1\t10\tGEX-1\t5\n")
    assert fragment_totals(a) == {"ATAC": 2}
    report = compare_fragments(a, b, {"ATAC": "GEX"})
    assert report["unique_fragments"]["suite_total"] == 2
    assert report["read_support"]["suite_total"] == 5


def test_dogmaplex_registry_render():
    from mcp_server.registry import get_spec, render_command

    spec = get_spec("multiomics:dogmaplex-five-arm-benchmark")
    rendered = render_command(
        spec, {"lane": 1, "fastq_root": "/tmp/f", "run_id": "lane1"}
    )
    assert "--dry-run" in rendered["argv"]
    assert "ambient-fdr" in rendered["argv"]
    assert all("path_template" in o for o in spec["outputs"])


def test_qvalues_missing_is_one_and_axes_align(tmp_path):
    import anndata as ad
    import pandas as pd
    from scipy.io import mmread

    a = ad.AnnData(
        np.array([[9, 0], [0, 0]]),
        obs=pd.DataFrame(index=["AA", "BB"]),
        var=pd.DataFrame(index=["tag1", "tag2"]),
    )
    (tmp_path / "feature_qvalues_barcodes.tsv").write_text("AA-1\n")
    (tmp_path / "feature_qvalues_features.tsv").write_text(
        "tag2\ttag2\tCellTag\ntag1\ttag1\tCellTag\n"
    )
    (tmp_path / "feature_qvalues.mtx").write_text(
        "%%MatrixMarket matrix coordinate real general\n1 2 1\n1 2 0\n"
    )
    attach_celltag_qvalues(a, tmp_path, True, pd, np, mmread)
    assert a.layers["qvalue"].tolist() == [[0, 1], [1, 1]]


def test_dry_run_five_arm_and_smoke(tmp_path):
    for recipe in (
        "run_dogmaplex_star_five_arm_benchmark.sh",
        "run_dogmaplex_five_arm_downsample_smoke.sh",
    ):
        subprocess.run(
            [
                "bash",
                str(ROOT / "recipes" / recipe),
                "--lane",
                "1",
                "--fastq-root",
                "/no/fastqs",
                "--output-root",
                str(tmp_path),
                "--run-id",
                recipe,
                "--dry-run",
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        run = tmp_path / recipe
        with (run / "pf_multi_config_five_arm.csv").open() as handle:
            next(handle)
            rows = list(csv.DictReader(handle))
        assert len(rows) == 4
        ct = rows[-1]
        hto = rows[-2]
        assert (
            ct["feature_types"] == "CellTag"
            and ct["star_max_hamming"] == "0"
            and ct["star_feature_caller"] == "ambient-fdr"
        )
        assert hto["star_hash_demux_method"] == "pair"
        assert all(r["star_chemistry"] == "TRU" for r in rows)
        cmd = (run / "rendered_star_command.txt").read_text()
        assert (
            "--chromapAtacReadFormat bc:8:23:-" in cmd
            and "--chromapAtacBarcodeSampleLimit 20000000" in cmd
        )
        assert (
            "CT_S1_L001_R1" not in cmd
        )  # CT is a pf-multi arm, never the GEX barcode input.


def test_multiple_identity_manifest():
    m = json.loads(
        (
            ROOT / "manifests/examples/star_adt_protein_mex_four_factor_manifest.json"
        ).read_text()
    )
    m["identity"] = [
        {
            "modality": mod,
            "mex_dir": "/data/" + mod,
            "feature_ref": "/refs/" + mod,
            "source": "synthetic",
        }
        for mod in ("hash", "celltag")
    ]
    m["condition_table"] = "/data/conditions.tsv"
    m["qc"] = {"condition_obs_column": "compound", "dose_obs_column": "dose"}
    validate_manifest(m, True)
    cmd = render_build_command(m, "/out.h5mu")
    assert (
        "--hash-mex-dir" in cmd and "--celltag-mex-dir" in cmd and "--obs-table" in cmd
    )
    qc = render_qc_command(m, "/out.h5mu", "/qc")
    assert (
        qc[qc.index("--identity-mod") + 1] == "celltag"
        and "--condition-obs-column" in qc
    )
    m["identity"].append(m["identity"][0])
    with pytest.raises(ValueError, match="Repeated"):
        validate_manifest(m, True)


def test_assignment_comparison_preserves_lane_and_unassigned():
    import pandas as pd
    from compare_dogmaplex_assignments import compare

    suite = pd.DataFrame(
        [
            dict(
                barcode="ACGT-1",
                lane=1,
                plate="1",
                dose="10uM",
                donor="Donor1",
                compound="A",
                condition_status="assigned",
            ),
            dict(
                barcode="ACGT-1",
                lane=2,
                plate="2",
                dose="1uM",
                donor="Donor1",
                compound="B",
                condition_status="assigned",
            ),
            dict(
                barcode="AAAA",
                lane=1,
                plate="",
                dose="",
                donor="",
                compound="",
                condition_status="no_plate",
            ),
        ]
    )
    authors = pd.DataFrame(
        [
            dict(plate=1.0, dosage="10uM", Donor="Donor1", ct_label="A"),
            dict(plate=2.0, dosage="1uM", Donor="Donor1", ct_label="C"),
            dict(plate=1.0, dosage="10uM", Donor="Donor1", ct_label="A"),
            dict(plate=1.0, dosage="10uM", Donor="Donor1", ct_label="A"),
        ],
        index=["all#ACGT-1", "all#ACGT-2", "all#AAAA-1", "all#TTTT-1"],
    )
    report = compare(suite, authors)
    assert report["agreement"]["plate"]["fraction"] == 1.0
    assert report["agreement"]["compound"]["fraction"] == 0.5
    assert report["authors_assigned_suite_unassigned_or_absent"][
        "condition_status"
    ] == {"no_plate": 1, "absent_from_suite": 1}


def test_arc_h5_intake(tmp_path):
    import h5py
    from scipy import sparse
    from compare_dogmaplex_counts import read_arc_h5

    path = tmp_path / "arc.h5"
    x = sparse.csc_matrix([[4, 0], [0, 9]])
    with h5py.File(path, "w") as h:
        g = h.create_group("matrix")
        for key, data in [
            ("data", x.data),
            ("indices", x.indices),
            ("indptr", x.indptr),
            ("shape", x.shape),
        ]:
            g[key] = data
        g["barcodes"] = np.array([b"AA-1", b"CC-1"])
        f = g.create_group("features")
        f["id"] = np.array([b"g1", b"p1"])
        f["name"] = np.array([b"Gene1", b"chr1:1-9"])
        f["feature_type"] = np.array([b"Gene Expression", b"Peaks"])
    mex = read_arc_h5(path, "Gene Expression")
    assert mex.barcodes == ["AA", "CC"] and mex.feature_ids == ["g1"]
    assert mex.matrix.toarray().tolist() == [[4, 0]]


def test_sorted_sidecar_merge_and_validation(tmp_path):
    from build_dogmaplex_screen import HEADER, RECORD, merge_sidecars, sidecar_records

    paths = []
    for i, starts in enumerate(([1, 9], [2, 7])):
        path = tmp_path / f"{i}.bin"
        paths.append(path)
        path.write_bytes(
            HEADER.pack(b"AEV1", 1, 24, 16, 1, 0, 2)
            + b"".join(RECORD.pack(0, s, s + 5, 1, i) for s in starts)
        )
        Path(str(path) + ".chroms.tsv").write_text("0\tchr1\n")
    target = tmp_path / "merged.bin"
    merge_sidecars(paths, target)
    assert [r[1] for r in sidecar_records(target)] == [1, 2, 7, 9]
    Path(str(paths[1]) + ".chroms.tsv").write_text("0\tchr2\n")
    with pytest.raises(ValueError, match="dictionaries"):
        merge_sidecars(paths, tmp_path / "bad.bin")


def test_screen_requires_common_peaks_and_prefixes_cells(tmp_path):
    import anndata as ad
    import mudata as md
    import pandas as pd
    from scipy import sparse
    from build_dogmaplex_screen import assemble
    from test_build_multiome_mudata_feature_library import write_mex

    peaks = tmp_path / "peaks.bed"
    peaks.write_text("chr1\t1\t10\n")
    lanes = []
    for n in (1, 2):
        parts = {}
        for mod in ("rna", "atac", "protein", "hash", "celltag"):
            a = ad.AnnData(
                sparse.csr_matrix([[n]]),
                obs=pd.DataFrame(index=["ACGT-1"]),
                var=pd.DataFrame(index=[mod]),
            )
            a.layers["counts"] = a.X.copy()
            if mod == "celltag":
                a.layers["qvalue"] = np.array([[0.001 * n]])
            parts[mod] = a
        m = md.MuData(parts)
        m.obs["condition_status"] = "assigned"
        m.obs["compound"] = "A"
        m.obs["lane"] = n
        m.obs["atac_peak_region_cutsites"] = 999
        m.mod["atac"].obs["atac_peak_region_cutsites"] = 999
        path = tmp_path / f"{n}.h5mu"
        m.write_h5mu(path)
        mex = tmp_path / f"{n}_atac"
        write_mex(
            mex, [["chr1:1-10", "chr1:1-10", "Peaks"]], ["ACGT-1"], [(1, 1, n * 5)]
        )
        metrics = tmp_path / f"{n}_metrics.tsv"
        metrics.write_text(
            f"barcode\tatac_peak_region_cutsites\tatac_peak_fraction\nACGT\t{n*10}\t0.5\n"
        )
        lanes.append(
            dict(lane=n, h5mu=str(path), atac_mex=str(mex), atac_metrics=str(metrics))
        )
    assemble(lanes, peaks, tmp_path / "screen.h5mu")
    result = md.read_h5mu(tmp_path / "screen.h5mu")
    assert result.obs_names.tolist() == ["L01_ACGT", "L02_ACGT"]
    assert result.mod["atac"].X.toarray().tolist() == [[5], [10]]
    assert result.mod["celltag"].layers["qvalue"].ravel().tolist() == [0.001, 0.002]
    assert result.obs["atac_peak_region_cutsites"].tolist() == [10, 20]
    assert result.mod["atac"].obs["atac_frip"].tolist() == [0.5, 0.5]
    peaks.write_text("chr2\t1\t10\n")
    with pytest.raises(ValueError, match="peak set"):
        assemble(lanes, peaks, tmp_path / "wrong.h5mu")
    peaks.write_text("chr1\t1\t10\n")
    changed = md.read_h5mu(lanes[1]["h5mu"])
    del changed.mod["celltag"].layers["qvalue"]
    changed.write_h5mu(lanes[1]["h5mu"])
    with pytest.raises(ValueError, match="layer set"):
        assemble(lanes, peaks, tmp_path / "mixed_callers.h5mu")


def test_celltag_builder_and_condition_qc(tmp_path):
    from test_build_multiome_mudata_feature_library import (
        make_fixture,
        write_mex,
        run_builder,
    )
    from generate_four_factor_qc import compute_qc
    from argparse import Namespace
    import mudata as md

    make_fixture(tmp_path)
    write_mex(
        tmp_path / "celltag",
        [["Celltag001", "Celltag001", "CellTag"]],
        ["AAAC-1", "GGGT-1"],
        [(1, 1, 8)],
    )
    (tmp_path / "conditions.tsv").write_text(
        "barcode\tcompound\tdose\tplate\tcondition_status\tcelltag_status\nAAAC\tDrug\t10uM\t1\tassigned\tsinglet\nGGGT\t\t\t\tno_plate\tunused_celltag\n"
    )
    result = md.read_h5mu(
        run_builder(
            tmp_path,
            "--celltag-mex-dir",
            str(tmp_path / "celltag"),
            "--hash-mex-dir",
            str(tmp_path / "hash"),
            "--obs-table",
            str(tmp_path / "conditions.tsv"),
        )
    )
    assert result.mod["celltag"].n_vars == 1 and result.obs[
        "condition_status"
    ].tolist() == ["assigned", "no_plate"]
    result.obs["condition_status"] = result.obs["condition_status"].astype("category")
    args = Namespace(
        rna_mod="rna",
        atac_mod="atac",
        protein_mod="protein",
        identity_mod=None,
        condition_obs_column="compound",
        dose_obs_column="dose",
        frip_column="atac_frip",
        atac_metrics=None,
    )
    qc, summary = compute_qc(result, args)
    assert qc["identity_status"].tolist() == ["singlet", "no_plate"]
    assert summary["conditions"]["celltag_decoy_rate"] == 0.5


def test_filtered_cell_join_retains_cells_without_atac(tmp_path):
    from test_build_multiome_mudata_feature_library import make_fixture, run_builder
    import mudata as md

    make_fixture(tmp_path)
    (tmp_path / "cells.tsv").write_text("AAAC-1\nTTTC-1\n")
    result = md.read_h5mu(run_builder(tmp_path, "--cell-join", "filtered"))
    assert result.obs_names.tolist() == ["AAAC", "TTTC"]
    assert result.mod["atac"].X[1].sum() == 0
    assert result.mod["rna"].X[1].sum() == 1
    assert result.mod["atac"].obs["atac_barcode_present"].tolist() == [True, False]


def test_biological_effects_and_dose_trends():
    from dogmaplex_biological_parity import effect, dose_trends
    import pandas as pd

    lfc, treated, control = effect(
        np.array([10, 20, 5, 10]),
        np.array([100, 200, 100, 200]),
        np.array([True, True, False, False]),
        np.array([False, False, True, True]),
    )
    assert 0.99 < lfc < 1.01 and treated == 100000 and control == 50000
    frame = pd.DataFrame(
        {
            "dose": ["10uM"] * 3,
            "feature": ["IL2RA"] * 3,
            "condition": ["A", "B", "C"],
            "rna_lfc": [-1, 0, 1],
            "atac_lfc": [-2, 0, 2],
            "protein_lfc": [-3, 0, 3],
        }
    )
    values, medians = dose_trends(frame)
    assert values.r2.tolist() == [1, 1] and medians.r2.tolist() == [1, 1]


def test_lane_atac_output_modes(tmp_path):
    from run_dogmaplex_lane import star_args, STAR_ARGS

    assert star_args("bam", chromap_summary=True) == STAR_ARGS
    sidecar = star_args("sidecar", chromap_summary=True)
    assert "--chromapAtacOutputFragments" not in sidecar
    assert "--chromapAtacSortBam" not in sidecar
    assert not any("atac_possorted.bam" in part for part in sidecar)
    fmt = sidecar.index("--chromapAtacOutputFormat")
    assert sidecar[fmt + 1] == "sidecar"
    # Everything else, including the sidecar, low-memory and inline peak/MEX
    # options, is unchanged and in the same order.
    removed = {"--chromapAtacOutputFragments", "{run_dir}/atac_possorted.bam",
               "--chromapAtacSortBam"}
    kept = [p for i, p in enumerate(STAR_ARGS)
            if p not in removed
            and not (STAR_ARGS[i - 1] == "--chromapAtacSortBam" and p == "1")]
    kept[kept.index("--chromapAtacOutputFormat") + 1] = "sidecar"
    assert sidecar == kept
    for option in ("--chromapAtacSecondaryFragments", "--chromapAtacLowMem",
                   "--chromapAtacMacs3FragLowMem", "--multiomeAtacPeakMexInline"):
        assert option in sidecar
    with pytest.raises(ValueError):
        star_args("cram")

    for mode in ("bam", "sidecar"):
        subprocess.run(
            [sys.executable, str(ROOT / "scripts/run_dogmaplex_lane.py"),
             "--lane", "1", "--fastq-root", "/no/fastqs",
             "--output-root", str(tmp_path), "--run-id", mode,
             "--atac-output", mode, "--dry-run"],
            check=True, capture_output=True, text=True,
        )
        record = json.loads((tmp_path / mode / "run_record.json").read_text())
        assert record["atac_output"] == mode
        assert (record["atac_bam"] is None) == (mode == "sidecar")
        assert record["atac_sidecar"].endswith("/atac_fragments.bin")
        cmd = (tmp_path / mode / "rendered_star_command.txt").read_text()
        assert ("atac_possorted.bam" in cmd) == (mode == "bam")


def test_lane_chromap_summary_opt_in(tmp_path):
    """chromap_summary.csv is written only with --chromap-summary."""
    from run_dogmaplex_lane import star_args, CHROMAP_SUMMARY

    for atac_output in ("bam", "sidecar"):
        kept = star_args(atac_output, chromap_summary=True)
        i = kept.index("--chromapAtacSummary")
        assert tuple(kept[i : i + 2]) == CHROMAP_SUMMARY
        assert star_args(atac_output) == kept[:i] + kept[i + 2 :]
    benchmark = (ROOT / "recipes/run_dogmaplex_star_five_arm_benchmark.sh").read_text()
    assert "run_dogmaplex_lane.py\" --chromap-summary" in benchmark
    for run_id, extra in (("default", []), ("summary", ["--chromap-summary"])):
        subprocess.run(
            [sys.executable, str(ROOT / "scripts/run_dogmaplex_lane.py"),
             "--lane", "1", "--fastq-root", "/no/fastqs",
             "--output-root", str(tmp_path), "--run-id", run_id,
             "--atac-output", "sidecar", "--dry-run", *extra],
            check=True, capture_output=True, text=True,
        )
        cmd = (tmp_path / run_id / "rendered_star_command.txt").read_text()
        assert ("--chromapAtacSummary" in cmd) == bool(extra)


def test_lane_solo_features_option(tmp_path):
    """--solo-features genefull drops only Gene from --soloFeatures."""
    from run_dogmaplex_lane import star_args, STAR_ARGS

    assert star_args("sidecar") == star_args("sidecar", "gene-genefull")
    for atac_output in ("bam", "sidecar"):
        default = star_args(atac_output)
        genefull = star_args(atac_output, "genefull")
        i = default.index("--soloFeatures")
        assert default[i + 1 : i + 3] == ["Gene", "GeneFull"]
        assert genefull == default[: i + 1] + default[i + 2 :]
        assert genefull[genefull.index("--soloCrGexFeature") + 1] == "genefull"
    with pytest.raises(ValueError):
        star_args("sidecar", "gene")
    for choice in ("gene-genefull", "genefull"):
        subprocess.run(
            [sys.executable, str(ROOT / "scripts/run_dogmaplex_lane.py"),
             "--lane", "1", "--fastq-root", "/no/fastqs",
             "--output-root", str(tmp_path), "--run-id", choice,
             "--atac-output", "sidecar", "--solo-features", choice, "--dry-run"],
            check=True, capture_output=True, text=True,
        )
        record = json.loads((tmp_path / choice / "run_record.json").read_text())
        argv = record["argv"]
        i = argv.index("--soloFeatures")
        expected = ["Gene", "GeneFull"] if choice == "gene-genefull" else ["GeneFull"]
        assert argv[i + 1 : i + 1 + len(expected)] == expected
        assert argv[i + 1 + len(expected)].startswith("--")
        assert "solo_features" not in record  # the argv records it; run_record keys unchanged
