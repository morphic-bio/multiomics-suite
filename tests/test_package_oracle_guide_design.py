"""The packaging oracle must derive guide labels from declared calls and design."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("guide_design_oracle", ROOT / "validation/single_run/guide_design_oracle.py")
ORACLE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ORACLE)


def fixture(tmp_path):
    reference = tmp_path / "guide=reference.csv"
    reference.write_text("id,sequence\ng1,AAAA\ng2,CCCC\ng3,GGGG\nn1,TTTT\nn2,ACGT\nu1,TATA\ng1,AAAA\n")
    design = tmp_path / "design.tsv"
    design.write_text(
        "guide_id\tsequence\ttarget\tnon_targeting\tanalysis_control_label\teligible_for_tests\n"
        "g1\tAAAA\tA\tfalse\t\ttrue\ng2\tCCCC\tA\tfalse\t\ttrue\n"
        "g3\tGGGG\tB\tfalse\t\ttrue\nn1\tTTTT\tNTC98\ttrue\tNT\ttrue\n"
        "n2\tACGT\tNTC22\ttrue\tNT\ttrue\nu1\tTATA\t\tfalse\t\tfalse\n"
    )
    calls = tmp_path / "calls.csv"
    calls.write_text(
        "cell_barcode,num_features,feature_call,caller,default_fdr\n"
        "a-1,0,None,ambient-fdr,0.01\nb-1,2,g1|g2,ambient-fdr,0.01\n"
        "c-1,2,n1|n2,ambient-fdr,0.01\nd-1,2,g1|g3,ambient-fdr,0.01\n"
        "e-1,2,g1|u1,ambient-fdr,0.01\nf-1,1,u1,ambient-fdr,0.01\n"
    )
    return design, reference, calls


def test_preserves_order_calls_and_unresolved_cocalls(tmp_path):
    design, reference, calls = fixture(tmp_path)
    output = tmp_path / "observations.tsv"
    record = ORACLE.decode_guide_design(design, reference, calls, ["e", "a-1", "c", "b", "d", "f"], output)
    assert output.read_text() == (
        "barcode\tguide_call\tguide_count\tguide_target\tguide_assignment_status\n"
        "e\tg1|u1\t2\t\tunresolved_guide\na\t\t0\t\tno_call\n"
        "c\tn1|n2\t2\tNT\tnon_targeting\nb\tg1|g2\t2\tA\tsingle_target\n"
        "d\tg1|g3\t2\t\tmixed_target\nf\tu1\t1\t\tunresolved_guide\n"
    )
    assert record["assignment_counts"] == {"mixed_target": 1, "no_call": 1, "non_targeting": 1,
                                            "single_target": 1, "unresolved_guide": 2}
    assert record["cells"] == 6 and record["ineligible_guides"] == 1 and record["control"] == "NT"
    for key, path in [("guide_to_target", design), ("feature_reference", reference), ("own_calls", calls)]:
        assert record[key + "_sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()


def test_name_reference_and_omitted_eligibility(tmp_path):
    design, reference, calls = fixture(tmp_path)
    reference.write_text(reference.read_text().replace("id,sequence", "name,sequence"))
    lines = [line.split("\t")[:-1] for line in design.read_text().splitlines()]
    lines[-1][2] = "C"
    design.write_text("\n".join("\t".join(row) for row in lines) + "\n")
    output = tmp_path / "out.tsv"
    record = ORACLE.decode_guide_design(design, reference, calls, ["e", "f"], output)
    assert "ineligible_guides" not in record
    assert output.read_text().endswith("e\tg1|u1\t2\t\tmixed_target\nf\tu1\t1\tC\tsingle_target\n")


@pytest.mark.parametrize("change", [
    "missing_reference_guide", "conflicting_sequence", "wrong_design_sequence", "invalid_eligibility",
    "ineligible_target", "inconsistent_control", "negative_target_collision", "unknown_call",
    "duplicate_call", "incorrect_count", "different_caller", "inconsistent_fdr", "nonfinite_fdr",
    "duplicate_barcode", "missing_final_barcode", "duplicate_final_barcode",
])
def test_rejects_invalid_design_or_calls(tmp_path, change):
    design, reference, calls = fixture(tmp_path)
    cells = ["a", "b", "c", "d", "e", "f"]
    if change == "missing_reference_guide":
        design.write_text(design.read_text().replace("u1\tTATA\t\tfalse\t\tfalse\n", ""))
    elif change == "conflicting_sequence":
        reference.write_text(reference.read_text() + "g1,AAAT\n")
    elif change == "wrong_design_sequence":
        design.write_text(design.read_text().replace("g1\tAAAA", "g1\tAAAT"))
    elif change == "invalid_eligibility":
        design.write_text(design.read_text().replace("u1\tTATA\t\tfalse\t\tfalse", "u1\tTATA\t\tfalse\t\t0"))
    elif change == "ineligible_target":
        design.write_text(design.read_text().replace("u1\tTATA\t\tfalse", "u1\tTATA\tA\tfalse"))
    elif change == "inconsistent_control":
        design.write_text(design.read_text().replace("NTC22\ttrue\tNT", "NTC22\ttrue\tOTHER"))
    elif change == "negative_target_collision":
        design.write_text(design.read_text().replace("NTC22\ttrue", "A\ttrue"))
    elif change == "unknown_call":
        calls.write_text(calls.read_text().replace("g1|g2", "g1|unknown"))
    elif change == "duplicate_call":
        calls.write_text(calls.read_text().replace("g1|g2", "g1|g1"))
    elif change == "incorrect_count":
        calls.write_text(calls.read_text().replace("b-1,2,", "b-1,1,"))
    elif change == "different_caller":
        calls.write_text(calls.read_text().replace("ambient-fdr", "other", 1))
    elif change == "inconsistent_fdr":
        calls.write_text(calls.read_text().replace("0.01", "0.02", 1))
    elif change == "nonfinite_fdr":
        calls.write_text(calls.read_text().replace("0.01", "nan", 1))
    elif change == "duplicate_barcode":
        calls.write_text(calls.read_text() + "a,0,NA,ambient-fdr,0.01\n")
    elif change == "missing_final_barcode":
        cells.append("missing")
    elif change == "duplicate_final_barcode":
        cells.append("a-1")
    with pytest.raises(ValueError):
        ORACLE.decode_guide_design(design, reference, calls, cells, tmp_path / "out.tsv")


def test_mapping_flag_requires_catatac(tmp_path):
    command = [sys.executable, str(ROOT / "validation/single_run/package_oracle.py"),
               "--profile", "multiome", "--processing", str(tmp_path), "--out-dir", str(tmp_path / "out"),
               "--id", "fixture", "--atac-peak-mex", "unused", "--atac-metrics", "unused",
               "--guide-to-target", "unused"]
    process = subprocess.run(command, capture_output=True, text=True)
    assert process.returncode == 2 and "requires catatac" in process.stderr
    assert not (tmp_path / "out").exists()


def test_oracle_joins_the_decoded_table_into_the_python_package(tmp_path, monkeypatch):
    design, reference, calls = fixture(tmp_path)
    processing = tmp_path / "processing"
    own_calls = processing / "outs/crispr_analysis/ambient_fdr/guide_fdr_calls_per_cell.csv"
    own_calls.parent.mkdir(parents=True)
    own_calls.write_bytes(calls.read_bytes())
    filtered = processing / "Solo.out/GeneFull/filtered"
    filtered.mkdir(parents=True)
    (filtered / "emptydrops_results.tsv").write_text(
        "barcode\tis_simple_cell\na-1\ttrue\nb-1\ttrue\nc-1\ttrue\n"
        "d-1\ttrue\ne-1\ttrue\nf-1\ttrue\nignored-1\tfalse\n"
    )
    monkeypatch.syspath_prepend(str(ROOT / "validation/single_run"))
    spec = importlib.util.spec_from_file_location("package_oracle", ROOT / "validation/single_run/package_oracle.py")
    package = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(package)
    commands = []
    monkeypatch.setattr(package, "run", lambda command, log: commands.append(command))
    out = tmp_path / "oracle"
    monkeypatch.setattr(sys, "argv", ["package_oracle.py", "--profile", "catatac",
                        "--processing", str(processing), "--out-dir", str(out), "--id", "fixture",
                        "--atac-peak-mex", "unused", "--atac-metrics", "unused",
                        "--library", f"guide=CRISPR Guide Capture={reference}",
                        "--guide-to-target", str(design)])
    assert package.main() == 0
    build = commands[-1]
    assert build[build.index("--obs-table") + 1] == str(out / "guide_targets.tsv")
    observations = list(csv.DictReader((out / "guide_targets.tsv").open(), delimiter="\t"))
    assert [row["barcode"] for row in observations] == list("abcdef")
    assert observations[4]["guide_assignment_status"] == "unresolved_guide"
    assert observations[4]["guide_target"] == ""
    record = json.loads((out / "guide_design.json").read_text())
    assert record["own_calls_sha256"] == hashlib.sha256(own_calls.read_bytes()).hexdigest()
    assert record["cells"] == 6
