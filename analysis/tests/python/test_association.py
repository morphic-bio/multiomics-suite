"""The association stage of a pooled screen: the request of every target against every tested
feature without a list, one test per modality and family group equal to `differential --method
sceptre` by hand and to a list of the tested pairs, the counts of untested pairs by reason, the
record, the order of the inputs, and the refusals."""
import json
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
rapidglm_pin = json.loads((Path(__file__).resolve().parents[3] / "compatibility_manifest.json").read_text())["analysis_components"]["rapidglm"]
Path(base).mkdir(parents=True, exist_ok=True)
md.set_options(pull_on_update=False)

def output_directory(base, keep_name):
    """A temporary directory, or with MSA_KEEP_TEST_OUTPUT=1 a fixed, fresh one kept for comparison."""
    import contextlib, os, shutil
    if os.environ.get('MSA_KEEP_TEST_OUTPUT') == '1':
        fixed = Path(base) / keep_name
        if fixed.exists():
            shutil.rmtree(fixed)
        fixed.mkdir(parents=True)
        return contextlib.nullcontext(str(fixed))
    return tempfile.TemporaryDirectory(dir=base)

with output_directory(base, 'kept') as temporary:
    root = Path(temporary)
    rng = np.random.default_rng(31)
    n = 600
    cells = [f"c{i}" for i in range(n)]
    # Guides: two for target A (gene A is in the object), one for B (no gene of that name), two
    # non-targeting groups, one ineligible guide. Cells 0..399 carry one guide; 400..499 carry
    # two (a1 with nt1, b1 with u1); 500..599 carry none.
    calls = []
    for i in range(n):
        if i < 100: calls.append("a1")
        elif i < 160: calls.append("a2")
        elif i < 260: calls.append("b1")
        elif i < 330: calls.append("nt1")
        elif i < 400: calls.append("nt2")
        elif i < 450: calls.append("a1|nt1")
        elif i < 500: calls.append("b1|u1")
        else: calls.append("")
    has_a = np.array([("a1" in c.split("|")) or ("a2" in c.split("|")) for c in calls])
    genes = ["A", "G1", "G2", "G3", "RARE", "ZERO"]
    x = rng.poisson(6, size=(n, len(genes))).astype(np.float32)
    x[:, 0] = rng.poisson(np.where(has_a, 1.5, 6))   # the knockdown of A's own gene
    x[:, 4] = 0
    x[:5, 4] = 3                                      # nonzero in 5 cells: below --min-nonzero 7
    x[:, 5] = 0
    # ONLYA has counts in eight cells, all carrying a1 alone: a tested feature whose pair with A
    # has no control cell with a count, and whose other pairs have no treated cell with one.
    genes.append("ONLYA")
    x = np.c_[x, np.where(np.arange(n) < 8, 2, 0)].astype(np.float32)
    peaks = ["p1", "p2"]
    y = rng.poisson(3, size=(n, len(peaks))).astype(np.float32)
    obs = pd.DataFrame({"guide_call": calls}, index=cells)
    rna = ad.AnnData(sparse.csr_matrix(x), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes))
    rna.layers["counts"] = rna.X.copy()
    atac = ad.AnnData(sparse.csr_matrix(y), obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=peaks))
    atac.layers["counts"] = atac.X.copy()
    guide_ids = ["a1", "a2", "b1", "nt1", "nt2", "u1"]
    guide = ad.AnnData(sparse.csr_matrix(np.zeros((n, len(guide_ids)), dtype=np.float32)),
                       obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=guide_ids))
    m = md.MuData({"rna": rna, "atac": atac, "guide": guide})
    m.obs = obs.copy()   # the calls are in the global observations, as count packages them
    source = root / "input.h5mu"
    m.write_h5mu(source)
    guides = root / "guides.tsv"
    guides.write_text("id\ttarget\tnon_targeting\na1\tA\t0\na2\tA\t0\nb1\tB\t0\nnt1\tNT1\t1\nnt2\tNT2\t1\nu1\tineligible:u1\t0\n")
    targets = root / "targets.tsv"
    targets.write_text("target\tkind\nA\tdiscovery\nB\tdiscovery\nNT1\tnegative\nNT2\tnegative\n")
    common = [exe, "association", "--input", str(source), "--guides", str(guides), "--targets", str(targets), "--threads", "4"]
    # The same screen with the features of each modality, the targets and the guides table in
    # another order.
    order = rng.permutation(len(genes))
    permuted = md.MuData({"rna": rna[:, order].copy(), "atac": atac[:, ::-1].copy(), "guide": guide})
    permuted.obs = obs.copy()
    permuted.write_h5mu(root / "permuted.h5mu")
    (root / "permuted_guides.tsv").write_text("id\ttarget\tnon_targeting\n" + "".join(
        line + "\n" for line in reversed(guides.read_text().splitlines()[1:])))
    (root / "permuted_targets.tsv").write_text("target\tkind\nNT2\tnegative\nB\tdiscovery\nNT1\tnegative\nA\tdiscovery\n")
    in_another_order = [exe, "association", "--input", str(root / "permuted.h5mu"), "--guides", str(root / "permuted_guides.tsv"),
                        "--targets", str(root / "permuted_targets.tsv"), "--threads", "4"]

    def run(name, extra, expect_error=None, command=common):
        p = subprocess.run(command + ["--out-dir", str(root / name)] + extra, capture_output=True, text=True)
        if expect_error:
            assert p.returncode != 0 and expect_error in p.stderr, p.stderr
            return None
        assert p.returncode == 0, p.stderr
        return json.loads((root / name / "run_record.json").read_text())

    # Site depth cannot default to a sum over only the tested windows.
    sizes, sites, fragments = (root / name for name in ("sizes.tsv", "sites.tsv", "fragments.tsv"))
    sizes.write_text("chr1\t100000\n")
    sites.write_text("target\tchrom\tposition\nA\tchr1\t1000\nB\tchr1\t20000\n")
    site_options = ["--moi", "high", "--tests", "sites", "--guide-sites", str(sites),
                    "--chrom-sizes", str(sizes), "--fragments", str(fragments)]
    fragments.write_text("chr1\t900\t1100\tunrelated\t1\n")
    run("wrong_barcodes", site_options, "no fragment records match")
    fragments.write_text("".join(f"chr1\t900\t1100\t{c}\t1\n" for c in cells[::3]))
    sites_result = run("sites", site_options)
    hashes = sites_result["params"]["resolved"]["sha256"]
    import hashlib
    assert hashes["input"] == hashlib.sha256(source.read_bytes()).hexdigest()
    assert hashes["fragments"] == hashlib.sha256(fragments.read_bytes()).hexdigest()
    summary = sites_result["results"]
    assert summary["fragments"]["records_in_cells"] == n // 3
    assert summary["fragments"]["records_total"] == n // 3
    assert summary["targets_without_a_tested_pair"] == ["B"]
    opts = json.loads((root / "sites/sites/association_atac/run_record.json").read_text())["params"]
    assert "log_depth" not in opts["resolved"]
    # The suite's text fragments carry a -1 suffix that its objects' cell names lack.
    fragments.write_text("".join(f"chr1\t900\t1100\t{c}-1\t1\n" for c in cells[::3]))
    suffixed = run("sites_suffix", site_options)["results"]
    assert suffixed["fragments"]["records_in_cells"] == n // 3
    tables = sorted((root / "sites/sites").rglob("*.tsv*"))
    assert tables
    for table in tables:
        assert table.read_bytes() == (root / "sites_suffix" / table.relative_to(root / "sites")).read_bytes(), table.name
    # The compatibility set adds no detected-feature covariate to the sites family: the sites
    # input holds only the tested windows.
    run("sites_compat", ["--moi", "low"] + site_options[2:] + ["--association-compat", "sceptre"])
    inner = json.loads((root / "sites_compat/sites/association_atac/run_record.json").read_text())["params"]["resolved"]
    assert inner["design_columns"] == ["intercept"]
    assert "log_detected" not in inner
    dup = root / "duplicate.tsv"
    dup.write_text("feature\ttarget\tkind\nG1\tA\tdiscovery\nG1\tA\tdiscovery\n")
    run("duplicate", ["--moi", "high", "--tests", "rna", "--rna-pairs", str(dup)], "duplicate requested RNA pair")

    for moi in ("low", "high"):
        rec = run(moi, ["--moi", moi])
        res, par = rec["results"], rec["params"]["resolved"]
        assert par["control_group"] == ("complement" if moi == "high" else "nt_cells")
        assert par["resampling_mechanism"] == ("crt" if moi == "high" else "permutations")
        assert par["rapidglm_tag"] == (rapidglm_pin["tag"] or "untagged") and par["modalities"] == ["rna", "atac"]
        assert par["fit_check"] == "strict" and par["confirmation_rule"].startswith("automatic:")
        assert par["stream_keys"] == "identity" and par["adjustment_family"] == "tested"
        # Cells by what they carry; a target's cells are those with any of its guides.
        assert res["cells"] == 600 and res["cells_without_guides"] == 100
        assert res["cells_with_one_guide"] == 400 and res["cells_with_several_guides"] == 100
        assert res["cells_per_target"] == {"A": 210, "B": 150, "NT1": 120, "NT2": 70}
        assert res["ineligible_guides"] == 1 and res["cells_with_an_ineligible_guide"] == 50
        assert res["features"]["rna"] == {"in_object": 7, "tested": 5, "left_out_below_min_nonzero": 2}
        # The discovery and negative pairs are requested without a list; only the positive
        # control is written.
        assert sorted(f.name for f in (root / moi / "pairs").iterdir()) == ["rna_positive.tsv"]
        assert (root / moi / "pairs/rna_positive.tsv").read_text() == "feature\ttarget\tkind\nA\tA\tpositive\n"
        assert res["positive_controls"]["targets_without_a_gene_of_that_name"] == ["B"]
        assert list(res["tests"]) == ["association_rna", "association_rna_positive", "association_atac"]
        rna_test, atac_test = res["tests"]["association_rna"], res["tests"]["association_atac"]
        for test in (rna_test, atac_test):
            assert test["request"].startswith("every target of the targets table against every tested feature")
            assert "pairs" not in test and "--pairs" not in test["argv"]
            assert test["argv"][test["argv"].index("--targets") + 1] == str(targets)
            assert test["argv"][test["argv"].index("--stream-keys") + 1] == "identity"
            assert test["argv"][test["argv"].index("--adjustment-family") + 1] == "tested"
        # A's own gene is left out of the discovery family: the request names the positive pairs.
        assert rna_test["argv"][rna_test["argv"].index("--leave-out") + 1] == str(root / moi / "pairs/rna_positive.tsv")
        assert rna_test["pairs_left_out"] == 1 and atac_test["pairs_left_out"] == 0 and "--leave-out" not in atac_test["argv"]
        # The pairs by target and kind: every pair of ONLYA fails pair QC, with A for want of
        # control cells with a count and with the others for want of treated cells with one.
        assert Path(rna_test["tally"]).read_text() == (
            "target\tkind\trequested\tpassing\tfew_treatment\tfew_control\n"
            "A\tdiscovery\t4\t3\t0\t1\nB\tdiscovery\t5\t4\t1\t0\nNT1\tnegative\t5\t4\t1\t0\nNT2\tnegative\t5\t4\t1\t0\n")
        assert rna_test["pairs_requested"] == 19 and rna_test["pairs_tested"] == 15 and rna_test["pairs_failed"] == 4
        assert rna_test["pairs_failed_by_status"] == {"failed_pair_qc": 4}
        assert rna_test["pairs_failed_pair_qc_by_reason"] == {"few_treatment": 3, "few_control": 1}
        assert rna_test["by_family"]["discovery"] == {"pairs_requested": 9, "pairs_tested": 7, "pairs_failed": 2,
                                                      "family_size": 7, "discoveries": rna_test["by_family"]["discovery"]["discoveries"],
                                                      "evaluable": True}
        assert rna_test["by_family"]["negative"]["pairs_requested"] == 10 and rna_test["by_family"]["negative"]["family_size"] == 8
        assert rna_test["targets_without_a_tested_pair"] == [] and rna_test["pairs_tested_per_target"] == {"A": 3, "B": 4, "NT1": 4, "NT2": 4}
        assert atac_test["pairs_requested"] == 8 and atac_test["pairs_tested"] == 8
        assert atac_test["pairs_failed_pair_qc_by_reason"] == {"few_treatment": 0, "few_control": 0}
        # The table holds the tested pairs only, in the order of the features, and never the
        # left-out pair or an ineligible guide.
        table = pd.read_csv(rna_test["table"], sep="\t")
        assert len(table) == 15 and table.test_valid.all() and table.p_adj_bh.notna().all()
        assert "ONLYA" not in set(table.feature_id) and "ineligible:u1" not in set(table.target)
        assert not ((table.feature_id == "A") & (table.target == "A")).any()
        positive = res["tests"]["association_rna_positive"]
        assert positive["request"] == "a list of pairs" and "--pairs" in positive["argv"] and "tally" not in positive
        assert positive["fixed_budgets"] is True
        for option, value in (("--sequential-screen", "no"), ("--early-stop-p", "0"), ("--approximation", "no")):
            assert positive["argv"][positive["argv"].index(option) + 1] == value
        assert "--approximation" not in res["tests"]["association_rna"]["argv"]
        # The knockdown of A's own gene is found; the record counts by family.
        assert positive["by_family"]["positive"] == {"pairs_requested": 1, "pairs_tested": 1, "pairs_failed": 0,
                                                     "family_size": 1, "discoveries": 1, "evaluable": True}
        assert res["discoveries"]["rna"]["positive"] == 1
        assert res["pairs_requested"] == 19 + 1 + 8 and res["pairs_tested"] == 15 + 1 + 8 and res["pairs_failed"] == 4
        assert res["pairs_tested"] + res["pairs_failed"] == res["pairs_requested"] and res["pairs_tested"] > 0
        assert res["status"] == "evaluated" and res["targets_without_a_tested_pair"] == []
        assert res["tests_not_evaluable"] == []
        summary = json.loads((root / moi / "association_summary.json").read_text())
        assert summary["pairs_tested"] == res["pairs_tested"] and summary["moi"] == moi
        assert summary["stream_keys"] == "identity" and summary["adjustment_family"] == "tested"
        assert summary["tests"]["association_rna"]["pairs_failed_pair_qc_by_reason"] == {"few_treatment": 3, "few_control": 1}
        assert summary["tests"]["association_rna"]["tally_sha256"] == rna_test["tally_sha256"]
        assert str(root) not in json.dumps(summary)
        # Each test equals `differential --method sceptre` by hand with the recorded command line,
        # and writes no object.
        for name, test in res["tests"].items():
            # Test the effective engine settings, including the fixed-budget positive family.
            child = json.loads(Path(test["record"]).read_text())
            resolved = child["params"]["resolved"]
            assert resolved["rapidglm_tag"] == (rapidglm_pin["tag"] or "untagged")
            assert resolved["rapidglm_revision"] == rapidglm_pin["commit"]
            sampling = resolved["sceptre"]
            assert test["argv"][test["argv"].index("--fit-check") + 1] == sampling["fit_check"] == "strict"
            assert sampling["budgets"] == [499, 4999, 19999]
            assert sampling["approximation"] is (not test["fixed_budgets"])
            assert sampling["confirm_draws"] == (0 if test["fixed_budgets"] else 199999)
            assert summary["fit_check"] == par["fit_check"]
            assert summary["confirmation_rule"] == par["confirmation_rule"]
            argv = list(test["argv"])
            argv[argv.index("--out-dir") + 1] = str(root / f"{moi}_by_hand_{name}")
            p = subprocess.run([exe] + argv, capture_output=True, text=True)
            assert p.returncode == 0, p.stderr
            by_hand = root / f"{moi}_by_hand_{name}" / "tables" / f"{name}.tsv"
            assert by_hand.read_bytes() == Path(test["table"]).read_bytes()
            if "tally" in test:
                assert by_hand.with_suffix(".tally.tsv").read_bytes() == Path(test["tally"]).read_bytes()
                # A list of exactly the tested pairs, with the same keys and family, gives the
                # same table: a pair's row does not depend on how it was requested.
                rows = pd.read_csv(test["table"], sep="\t")
                as_list = root / f"{moi}_{name}_as_list.tsv"
                as_list.write_text("feature\ttarget\tkind\n" + "".join(
                    f"{r.feature_id}\t{r.target}\t{r.kind}\n" for r in rows.itertuples()))
                argv[argv.index("--out-dir") + 1] = str(root / f"{moi}_as_list_{name}")
                argv[argv.index("--targets")] = "--pairs"
                argv[argv.index("--pairs") + 1] = str(as_list)
                if "--leave-out" in argv:
                    del argv[argv.index("--leave-out"):argv.index("--leave-out") + 2]
                p = subprocess.run([exe] + argv, capture_output=True, text=True)
                assert p.returncode == 0, p.stderr
                assert (root / f"{moi}_as_list_{name}" / "tables" / f"{name}.tsv").read_bytes() == Path(test["table"]).read_bytes()
            assert not (root / moi / name / "analysis.h5mu").exists()
            own = json.loads(Path(test["record"]).read_text())
            assert own["results"]["retained_cells_after_assignment_qc"] == (600 if moi == "high" else 400)
            assert own["results"]["object_written"] is False
            assert own["params"]["resolved"]["sceptre"]["guide_calls_source"] == "global observations"
        assert not (root / moi / "analysis.h5mu").exists()

        # Neither the number of threads nor the order of the features, the targets and the
        # guides table changes a pair's row or a target's counts.
        def content(name):
            out = {}
            for test, entry in json.loads((root / name / "run_record.json").read_text())["results"]["tests"].items():
                lines = Path(entry["table"]).read_text().splitlines()
                out[test] = [lines[0]] + sorted(line.split("\t", 1)[1] for line in lines[1:])  # without test_row
                if "tally" in entry:
                    out[test + " tally"] = sorted(Path(entry["tally"]).read_text().splitlines())
                out[test + " counts"] = {k: entry[k] for k in ("pairs_requested", "pairs_tested", "pairs_failed", "by_family",
                                                               "pairs_failed_pair_qc_by_reason")}
            return out
        run(f"{moi}_one_thread", ["--moi", moi, "--threads", "1"])
        for name in ("association_rna", "association_rna_positive", "association_atac"):
            assert (root / f"{moi}_one_thread/{name}/tables/{name}.tsv").read_bytes() == (root / f"{moi}/{name}/tables/{name}.tsv").read_bytes()
        run(f"{moi}_permuted", ["--moi", moi], command=in_another_order)
        assert content(f"{moi}_permuted") == content(moi)
        in_table = pd.read_csv(root / f"{moi}_permuted/association_rna/tables/association_rna.tsv", sep="\t").feature_id
        assert list(dict.fromkeys(in_table)) == [g for g in np.array(genes)[order] if g in ("A", "G1", "G2", "G3")] != ["A", "G1", "G2", "G3"]

    # The modalities, and a supplied pairs file (one modality; its positive pairs run apart).
    rec = run("rna_only", ["--moi", "high", "--modalities", "rna"])
    assert list(rec["results"]["tests"]) == ["association_rna", "association_rna_positive"]
    supplied = root / "supplied.tsv"
    supplied.write_text("feature\ttarget\tkind\nG1\tA\tdiscovery\nONLYA\tA\tdiscovery\nONLYA\tB\tdiscovery\n"
                        "G2\tNT1\tnegative\nA\tA\tpositive\n")
    rec = run("supplied", ["--moi", "high", "--modalities", "rna", "--pairs", str(supplied)])
    assert rec["results"]["pairs_requested"] == 5 and rec["params"]["resolved"]["pairs_source"] == "supplied file"
    assert (root / "supplied/pairs/rna.tsv").read_text() == (
        "feature\ttarget\tkind\nG1\tA\tdiscovery\nONLYA\tA\tdiscovery\nONLYA\tB\tdiscovery\nG2\tNT1\tnegative\n")
    # A list keeps a row for every pair; a pair that fails pair QC has no adjusted p-value and is
    # outside its family, and the record counts it by reason from its row.
    test = rec["results"]["tests"]["association_rna"]
    table = pd.read_csv(test["table"], sep="\t").set_index(["feature_id", "target"])
    assert len(table) == 4 and "tally" not in test and test["request"] == "a list of pairs"
    assert table.loc[("ONLYA", "A"), "fit_status"] == "failed_pair_qc" and np.isnan(table.loc[("ONLYA", "A"), "p_adj_bh"])
    assert table.loc[("G1", "A"), "p_adj_bh"] == table.loc[("G1", "A"), "p_value"]
    assert test["by_family"]["discovery"] == {"pairs_requested": 3, "pairs_tested": 1, "pairs_failed": 2, "family_size": 1,
                                              "discoveries": test["by_family"]["discovery"]["discoveries"], "evaluable": True}
    assert test["pairs_failed_pair_qc_by_reason"] == {"few_treatment": 1, "few_control": 1}
    # Explicit confirmation draws go to the discovery and negative families only: the
    # fixed-budget positive controls use no approximation and take none.
    rec = run("confirm_draws", ["--moi", "high", "--modalities", "rna", "--confirm-draws", "999999"])
    assert "--confirm-draws" not in rec["results"]["tests"]["association_rna_positive"]["argv"]
    assert "--confirm-draws" in rec["results"]["tests"]["association_rna"]["argv"]
    assert rec["params"]["resolved"]["confirmation_rule"] == (
        "explicit confirmation draws 999999 for discovery and negative families; 0 for fixed-budget positive controls")
    rec = run("no_approximation", ["--moi", "high", "--modalities", "rna", "--approximation", "no"])
    assert rec["params"]["resolved"]["confirmation_rule"] == "none: confirm_draws 0"
    run("supplied_two", ["--moi", "high", "--pairs", str(supplied)], "--pairs applies to one modality")
    supplied.write_text("feature\ttarget\tkind\nG1\tineligible:u1\tdiscovery\n")
    run("supplied_ineligible", ["--moi", "high", "--modalities", "rna", "--pairs", str(supplied)], "not eligible for tests")

    # Refusals.
    run("no_moi", [], "missing required")
    run("bad_moi", ["--moi", "medium"], "--moi must be low or high")
    run("bad_modality", ["--moi", "low", "--modalities", "protein"], "modality not in the object")
    run("unknown_option", ["--moi", "low", "--budget", "9"], "unmapped/unused association option")
    targets.write_text("target\tkind\nA\tdiscovery\nNT1\tdiscovery\n")
    run("bad_kind", ["--moi", "low"], "a negative target holds only non-targeting guides")
    targets.write_text("target\tkind\nA\tdiscovery\nB\tdiscovery\nNT1\tnegative\nNT2\tnegative\n")

    # Never a silent pass: when no pair can be tested the stage writes its record as not
    # evaluable with the reason, and fails.
    p = subprocess.run(common + ["--out-dir", str(root / "nothing"), "--moi", "high", "--min-nonzero", "590"],
                       capture_output=True, text=True)
    assert p.returncode != 0 and "tested no pair" in p.stderr, p.stderr
    rec = json.loads((root / "nothing/run_record.json").read_text())
    assert rec["results"]["status"] == "not_evaluable" and rec["results"]["evaluable"] is False
    assert rec["results"]["pairs_tested"] == 0 and "tested no pair" in rec["results"]["reason"]
    nothing = rec["results"]["tests"]["association_rna"]
    assert nothing["status"] == "not_evaluable" and nothing["pairs_requested"] == nothing["pairs_failed"] > 0
    assert sum(nothing["pairs_failed_pair_qc_by_reason"].values()) == nothing["pairs_requested"]
    assert Path(nothing["table"]).read_text().count("\n") == 1 and nothing["by_family"]["discovery"]["family_size"] == 0
    assert json.loads((root / "nothing/association_summary.json").read_text())["status"] == "not_evaluable"

print("association stage: requests, tests equal to differential by hand and to a list, counts, order, record and refusals OK")
