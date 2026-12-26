import contextlib
import copy
import gzip
import importlib.util
import io
import json
import shutil
import subprocess
import tempfile
import time
import unittest
from pathlib import Path

SCRIPT = Path(__file__).parents[1] / "scripts/compare_composition_outputs.py"
spec = importlib.util.spec_from_file_location("compare_composition_outputs", SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

FEATURES = ["F1\tF1\tCellTag", "F2\tF2\tCellTag", "F3\tF3\tCellTag"]
BARCODES = ["AAAA", "CCCC", "GGGG", "TTTT"]
# (feature, barcode, count)
ENTRIES = [("F1", "AAAA", 3), ("F2", "CCCC", 1), ("F3", "GGGG", 7), ("F1", "TTTT", 2)]


def write_gz(path, text, mtime):
    with open(path, "wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=mtime) as handle:
            handle.write(text.encode())


def write_mex(root, barcodes, entries, gz=False):
    root.mkdir(parents=True, exist_ok=True)
    feature_ids = [line.split("\t")[0] for line in FEATURES]
    lines = [
        "%%MatrixMarket matrix coordinate integer general",
        f"{len(FEATURES)} {len(barcodes)} {len(entries)}",
    ]
    lines += [f"{feature_ids.index(f) + 1} {barcodes.index(b) + 1} {n}" for f, b, n in entries]
    files = {
        "features.tsv": "\n".join(FEATURES) + "\n",
        "barcodes.tsv": "\n".join(barcodes) + "\n",
        "matrix.mtx": "\n".join(lines) + "\n",
    }
    for name, text in files.items():
        if gz:
            write_gz(root / (name + ".gz"), text, mtime=int(time.time()))
        else:
            (root / name).write_text(text)


def make_run(root, *, order=0, mtime=1, telemetry="5.1", cachehit="3"):
    """A small run directory. `order` permutes the order of barcode-ordered outputs."""
    root.mkdir(parents=True)
    barcodes = BARCODES if order == 0 else list(reversed(BARCODES))
    entries = ENTRIES if order == 0 else list(reversed(ENTRIES))
    write_mex(root / "cr_assign/CellTag/ct", barcodes, entries)
    write_mex(root / "outs/raw_feature_bc_matrix", barcodes, entries, gz=True)
    (root / "cr_assign/CellTag/ct/feature_per_cell.csv").write_text(
        "barcode,num_features\n" + "".join(f"{b},1\n" for b in barcodes)
    )
    (root / "cr_assign/CellTag/assignBarcodes.api_run.txt").write_text(
        f"fastq_dir={root}/input_fastqs/ct\nstats.total_reads=10\n"
        f"stats.processing_time_sec={telemetry}\ndynamicPermitDelta.waitNs={telemetry}\n"
    )
    (root / "chromap_summary.csv").write_text(
        "barcode,total,duplicate,unmapped,lowmapq,cachehit,fric,estfrip,numcacheslots\n"
        f"AAAA,74,9,0,5,{cachehit},0.0{cachehit},0.2{cachehit},0\n"
    )
    (root / "atac").mkdir()
    (root / "atac/atac_peaks.narrowPeak").write_text("chr1\t10\t20\tpeak1\n")
    (root / "atac_fragments.bin").write_bytes(b"AEV1\0\1\2\3")
    write_gz(root / "atac/peaks.bed.gz", "chr1\t10\t20\n", mtime=mtime)
    (root / "Log.out").write_text(f"started at {mtime}\n")
    (root / "Log.final.out").write_text(f"finished at {mtime}\n")
    return root


def run_main(*argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        rc = module.main([str(a) for a in argv] + ["--repo-root", "/nonexistent/repo"])
    return rc, out.getvalue()


class CompareCompositionOutputsTests(unittest.TestCase):
    def setUp(self):
        self.temp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.temp)

    def report(self, a, b, *extra):
        path = self.temp / "report.json"
        rc, text = run_main(a, b, "--report", path, *extra)
        return rc, json.loads(path.read_text()), text

    def test_identical_runs_pass_with_placeholders_telemetry_and_cache_columns(self):
        a = make_run(self.temp / "a", mtime=1, telemetry="5.1", cachehit="3")
        b = make_run(self.temp / "b", mtime=2, telemetry="9.7", cachehit="4")
        rc, report, _ = self.report(a, b)
        self.assertEqual(rc, 0, report)
        files = report["files"]
        self.assertEqual(files["atac/peaks.bed.gz"]["status"], "identical")  # gzip header mtime differs
        self.assertEqual(files["cr_assign/CellTag/assignBarcodes.api_run.txt"]["status"], "identical")
        self.assertEqual(files["chromap_summary.csv"]["status"], "equal_except_cache_columns")
        self.assertEqual(files["Log.out"]["status"], "not_compared")
        self.assertEqual(files["Log.final.out"]["status"], "not_compared")
        self.assertEqual(report["verdict"], "PASS")

    def test_reference_repo_root_maps_each_runs_own_root(self):
        a = make_run(self.temp / "a", mtime=1, telemetry="5.1", cachehit="3")
        b = make_run(self.temp / "b", mtime=1, telemetry="5.1", cachehit="3")
        (a / "pf_multi_config.csv").write_text("adt,/elsewhere/checkout/manifests/refs/adt.csv\n")
        (b / "pf_multi_config.csv").write_text(f"adt,{module.REPO_ROOT}/manifests/refs/adt.csv\n")
        path = self.temp / "report.json"

        def compare(*extra):
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                rc = module.main([str(a), str(b), "--report", str(path), *extra])
            return rc, json.loads(path.read_text())

        rc, report = compare()
        self.assertEqual(rc, 1)
        self.assertEqual(report["files"]["pf_multi_config.csv"]["status"], "different")
        rc, report = compare("--reference-repo-root", "/elsewhere/checkout")
        self.assertEqual(rc, 0, report)
        self.assertEqual(report["files"]["pf_multi_config.csv"]["status"], "identical")
        self.assertEqual(report["repository_roots"]["a"], ["/elsewhere/checkout"])
        self.assertEqual(report["repository_roots"]["b"], [str(module.REPO_ROOT)])
        # A different path in the file is still a difference.
        (a / "pf_multi_config.csv").write_text("adt,/elsewhere/checkout/manifests/refs/other.csv\n")
        rc, report = compare("--reference-repo-root", "/elsewhere/checkout")
        self.assertEqual(rc, 1)
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            rc = module.main([str(a), str(b), "--reference-repo-root", "/x", "--repo-root", "/y"])
        self.assertEqual(rc, 2)

    def test_order_only_differences_need_the_list_and_derive_it(self):
        a = make_run(self.temp / "a")
        b = make_run(self.temp / "b", order=1)
        rc, report, _ = self.report(a, b)
        self.assertEqual(rc, 1)
        derived = self.temp / "order_only.txt"
        rc, report, _ = self.report(a, b, "--derive-order-only", derived)
        self.assertEqual(rc, 1)
        listed = dict(line.split("\t") for line in derived.read_text().splitlines())
        self.assertEqual(
            listed,
            {
                "cr_assign/CellTag/ct/barcodes.tsv": "lines",
                "cr_assign/CellTag/ct/feature_per_cell.csv": "lines",
                "cr_assign/CellTag/ct/matrix.mtx": "mex",
                "outs/raw_feature_bc_matrix/barcodes.tsv.gz": "lines",
                "outs/raw_feature_bc_matrix/matrix.mtx.gz": "mex",
            },
        )
        rc, report, _ = self.report(a, b, "--order-only", derived)
        self.assertEqual(rc, 0, report)
        self.assertEqual(report["counts"]["equal_after_canonical_order"], 5)

    def test_mex_reads_txt_sibling_lists(self):
        a = make_run(self.temp / "a")
        b = make_run(self.temp / "b", order=1)
        for run in (a, b):
            ct = run / "cr_assign/CellTag/ct"
            for stem in ("barcodes", "features"):
                (ct / f"{stem}.tsv").rename(ct / f"{stem}.txt")
        derived = self.temp / "order_only.txt"
        self.report(a, b, "--derive-order-only", derived)
        self.assertIn("cr_assign/CellTag/ct/matrix.mtx\tmex", derived.read_text().splitlines())

    def test_real_content_difference_fails_even_when_listed_order_only(self):
        a = make_run(self.temp / "a")
        b = make_run(self.temp / "b", order=1)
        order_only = self.temp / "order_only.txt"
        self.report(a, b, "--derive-order-only", order_only)
        # One count changes: same shape and barcodes, different content.
        changed = [(f, bc, n + 1 if bc == "GGGG" else n) for f, bc, n in reversed(ENTRIES)]
        write_mex(b / "cr_assign/CellTag/ct", list(reversed(BARCODES)), changed)
        (b / "atac/atac_peaks.narrowPeak").write_text("chr1\t10\t21\tpeak1\n")
        rc, report, _ = self.report(a, b, "--order-only", order_only)
        self.assertEqual(rc, 1)
        self.assertEqual(report["files"]["cr_assign/CellTag/ct/matrix.mtx"]["status"], "different")
        peaks = report["files"]["atac/atac_peaks.narrowPeak"]
        self.assertEqual(peaks["status"], "different")
        self.assertEqual(peaks["first_difference"]["line"], 1)
        # A difference outside the cache columns of chromap_summary.csv also fails.
        (b / "chromap_summary.csv").write_text(
            "barcode,total,duplicate,unmapped,lowmapq,cachehit,fric,estfrip,numcacheslots\n"
            "AAAA,75,9,0,5,3,0.03,0.23,0\n"
        )
        rc, report, _ = self.report(a, b, "--order-only", order_only)
        self.assertEqual(report["files"]["chromap_summary.csv"]["status"], "different")

    def test_missing_file_fails(self):
        a = make_run(self.temp / "a")
        b = make_run(self.temp / "b")
        (b / "atac/atac_peaks.narrowPeak").unlink()
        (b / "extra.tsv").write_text("x\n")
        rc, report, _ = self.report(a, b)
        self.assertEqual(rc, 1)
        self.assertEqual(report["files"]["atac/atac_peaks.narrowPeak"]["status"], "only_in_a")
        self.assertEqual(report["files"]["extra.tsv"]["status"], "only_in_b")
        self.assertEqual(report["verdict"], "FAIL")

    def test_identity_normalization_preserves_every_scientific_field(self):
        a, b = self.temp / 'a', self.temp / 'b'
        a.mkdir(); b.mkdir()
        old = {'argv': ['/old/STAR', '--runThreadN', '8', '--readFilesIn', 'STAR'],
               'components': {'star_suite': {'revision': 'old', 'tree': 'old', 'path': '/old'}},
               'binary': '/old/STAR', 'binary_sha256': 'old', 'WITH_CHROMAP': 1,
               'recipe_revision': 'old', 'recipe_tracked_dirty': False}
        new = {'argv': ['/new/multiomics', *old['argv'][1:]],
               'components': {'star_suite': {'commit': 'new', 'tree': 'new', 'repository': 'https://new',
                                            'contract_version': 1}},
               'binary': '/new/multiomics', 'binary_sha256': 'new', 'input_digest': 'new',
               'runner': 'scripts/run_multiomics.py',
               'component_labels': {'star_suite': {'tag': 'rc2'}},
               'build_component_labels': {'star_suite': {'tag': 'dev'}}}
        for root, data in ((a, old), (b, new)):
            (root / 'multiomics_runtime.json').write_text(json.dumps(data))
        self.assertEqual(self.report(a, b)[0], 1)
        rc, report, _ = self.report(a, b, '--normalize-identity')
        self.assertEqual(rc, 0, report)
        self.assertEqual(report['files']['multiomics_runtime.json']['status'], 'equal_except_identity')
        for change in ('value', 'dropped-option', 'extra-field', 'component-option', 'input-name'):
            changed = copy.deepcopy(new)
            if change == 'value': changed['argv'][2] = '16'
            if change == 'dropped-option': del changed['argv'][1:3]
            if change == 'extra-field': changed['scientific_setting'] = 99
            if change == 'component-option': changed['components']['star_suite']['flags'] = ['--changed']
            if change == 'input-name': changed['argv'][-1] = 'multiomics'
            (b / 'multiomics_runtime.json').write_text(json.dumps(changed))
            self.assertEqual(self.report(a, b, '--normalize-identity')[0], 1, change)

    def test_identity_normalization_record_and_rendered_commands(self):
        a, b = self.temp / 'a', self.temp / 'b'
        a.mkdir(); b.mkdir()
        files = ('run_record.json', 'rendered_star_command.txt', 'PREFLIGHT.txt', 'RUN_STAR_TRIMODAL_SMOKE.sh')
        for root, binary in ((a, '/old/run_star_composed.py'), (b, '/new/run_multiomics.py')):
            record = {'argv': [binary, '--runThreadN', '8'], 'lane': 1, 'exit_code': 0}
            if root == b: record.update(input_digest='new', binary_sha256='new')
            (root / files[0]).write_text(json.dumps(record))
            (root / files[1]).write_text(binary + ' --runThreadN 8\n')
            (root / files[2]).write_text('threads=8\nstar_binary=' + binary + '\n')
            (root / files[3]).write_text('#!/usr/bin/env bash\nset -euo pipefail\n/usr/bin/time -v -o time.log \\\n  ' + binary + ' \\\n  --runThreadN 8\n')
        rc, report, _ = self.report(a, b, '--normalize-identity')
        self.assertEqual(rc, 0, report)
        for name in files:
            path = b / name
            original = path.read_text()
            path.write_text(original.replace('8', '16'))
            rc, report, _ = self.report(a, b, '--normalize-identity')
            self.assertEqual(rc, 1, name)
            self.assertEqual(report['files'][name]['status'], 'different')
            path.write_text(original)

    def test_content_varying_list_drops_named_fields_only(self):
        a = make_run(self.temp / "a")
        b = make_run(self.temp / "b")
        header = "barcode\tcell_index\tumi_count\n"
        (a / "emptydrops_results.tsv").write_text(header + "AAAA\t10\t50\nCCCC\t11\t50\n")
        (b / "emptydrops_results.tsv").write_text(header + "CCCC\t12\t50\nAAAA\t13\t50\n")
        seq_header = "Feature Index Sequence Hamming Distance Counts Match Position Feature Name\n"
        (a / "feature_sequences.txt").write_text(seq_header + "  1 ACGT  0  4  0 F1\n  1 ACGA  1  1  0 F1\n")
        (b / "feature_sequences.txt").write_text(seq_header + "  1 ACGA  1  1  0 F1\n  1 ACGT  0  4  1 F1\n")
        varying = self.temp / "varying.txt"
        varying.write_text(
            "emptydrops_results.tsv\tdrop-columns:cell_index\nfeature_sequences.txt\tfeature-sequences\n"
        )
        rc, report, _ = self.report(a, b)
        self.assertEqual(rc, 1)
        rc, report, _ = self.report(a, b, "--content-varying", varying)
        self.assertEqual(rc, 0, report)
        self.assertEqual(report["counts"]["equal_except_varying_content"], 2)
        # A change in a kept column still fails.
        (b / "emptydrops_results.tsv").write_text(header + "CCCC\t12\t51\nAAAA\t13\t50\n")
        rc, report, _ = self.report(a, b, "--content-varying", varying)
        self.assertEqual(report["files"]["emptydrops_results.tsv"]["status"], "different")
        # A method that drops content is refused in the order-only list.
        rc, text = run_main(a, b, "--order-only", varying)
        self.assertEqual(rc, 2, text)

    def test_timestamped_run_subdirectory_is_canonicalised(self):
        a = make_run(self.temp / "a" / "star_run_20260928_170000")
        b = make_run(self.temp / "b" / "star_run_20260928_171500")
        rc, report, _ = self.report(self.temp / "a", self.temp / "b")
        self.assertEqual(rc, 0, report)
        self.assertIn("star_run_<TS>/cr_assign/CellTag/assignBarcodes.api_run.txt", report["files"])

    @unittest.skipUnless(shutil.which("samtools"), "samtools not installed")
    def test_bam_compares_without_pg_and_co(self):
        def bam(path, pg, read_seq):
            sam = (
                "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n"
                f"@PG\tID:STAR\tPN:STAR\tCL:{pg}\n@CO\tuser command line: {pg}\n"
                f"r1\t0\tchr1\t10\t60\t4M\t*\t0\t0\t{read_seq}\tIIII\n"
            )
            subprocess.run(["samtools", "view", "-b", "-o", str(path), "-"], input=sam.encode(), check=True)

        a = make_run(self.temp / "a")
        b = make_run(self.temp / "b")
        bam(a / "atac_possorted.bam", "/old/STAR", "ACGT")
        bam(b / "atac_possorted.bam", "/new/multiomics", "ACGT")
        rc, report, _ = self.report(a, b)
        self.assertEqual(rc, 0, report)
        self.assertEqual(report["files"]["atac_possorted.bam"], {"status": "identical", "method": "bam"})
        bam(b / "atac_possorted.bam", "/new/multiomics", "ACGA")
        rc, report, _ = self.report(a, b)
        self.assertEqual(report["files"]["atac_possorted.bam"]["status"], "different")

    def test_acceptance_column_is_reported_and_validated(self):
        a = make_run(self.temp / "a")
        b = make_run(self.temp / "b", order=1)
        derived = self.temp / "derived.txt"
        self.report(a, b, "--derive-order-only", derived)
        lines = derived.read_text().splitlines()
        accepted = "cr_assign/CellTag/ct/feature_per_cell.csv"
        listed = self.temp / "order_only.txt"
        listed.write_text("".join(
            line + ("\taccepted:GM1-test" if line.startswith(accepted + "\t") else "") + "\n" for line in lines))
        rc, report, text = self.report(a, b, "--order-only", listed)
        self.assertEqual(rc, 0, report)
        self.assertEqual(report["author_accepted"], {accepted: "GM1-test"})
        self.assertEqual(report["files"][accepted]["acceptance"], "GM1-test")
        self.assertIn("author-accepted (GM1-test)", text)
        # The acceptance column does not weaken the method: a content change still fails.
        (b / accepted).write_text("barcode,num_features\n" + "".join(f"{x},2\n" for x in BARCODES))
        rc, report, _ = self.report(a, b, "--order-only", listed)
        self.assertEqual(report["files"][accepted]["status"], "different")
        for bad in ("\tnote", "\taccepted:", "\taccepted:x\textra"):
            listed.write_text(accepted + "\tlines" + bad + "\n")
            rc, text = run_main(a, b, "--order-only", listed)
            self.assertEqual(rc, 2, bad)

    @unittest.skipUnless(shutil.which("samtools"), "samtools not installed")
    def test_representation_bam_and_size_field(self):
        sam = ("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n@PG\tID:chromap\tPN:chromap\n"
               + "".join(f"r{i}\t0\tchr1\t{10 + i}\t60\t4M\t*\t0\t0\tACGT\tIIII\n" for i in range(2000)))

        def bam(path, text, level):
            subprocess.run(["samtools", "view", "--output-fmt", f"bam,level={level}", "--no-PG", "-o", str(path), "-"],
                           input=text.encode(), check=True)

        def verify(root, size, extra=""):
            (root / "verify.json").write_text(
                '{\n  "bam": "%s/star_run/atac.bam",\n  "atac_bam_size": %d,\n  "records": 2000%s\n}\n'
                % (root, size, extra))

        a, b = make_run(self.temp / "a"), make_run(self.temp / "b")
        for root, level in ((a, 1), (b, 9)):
            (root / "star_run").mkdir()
            bam(root / "star_run/atac.bam", sam, level)
            verify(root, (root / "star_run/atac.bam").stat().st_size)
        sizes = [(r / "star_run/atac.bam").stat().st_size for r in (a, b)]
        self.assertNotEqual(sizes[0], sizes[1])
        listed = self.temp / "representation.txt"
        listed.write_text("star_run/atac.bam\tbam-decompressed\taccepted:GM1-bam\n"
                          "verify.json\tbam-size-field:atac_bam_size=star_run/atac.bam\taccepted:GM1-bam\n")
        rc, report, _ = self.report(a, b)
        self.assertEqual(rc, 1)
        self.assertEqual(report["files"]["verify.json"]["status"], "different")
        rc, report, _ = self.report(a, b, "--representation", listed)
        self.assertEqual(rc, 0, report)
        self.assertEqual(report["files"]["star_run/atac.bam"]["status"], "equal_decompressed")
        self.assertEqual(report["files"]["verify.json"]["status"], "equal_except_representation")
        self.assertEqual(report["files"]["verify.json"]["representation_values"], sizes)
        self.assertEqual(set(report["author_accepted"]), {"star_run/atac.bam", "verify.json"})
        # Another field changes: fails.
        verify(b, sizes[1], ',\n  "extra": 1')
        self.assertEqual(self.report(a, b, "--representation", listed)[0], 1)
        # The field does not match the BAM it describes: fails.
        verify(b, sizes[1] + 1)
        rc, report, _ = self.report(a, b, "--representation", listed)
        self.assertEqual(report["files"]["verify.json"]["status"], "different")
        verify(b, sizes[1])
        # A @PG change (ignored by the default BAM rule) is part of decompressed content.
        bam(b / "star_run/atac.bam", sam.replace("PN:chromap", "PN:chromap\tVN:2"), 9)
        verify(b, (b / "star_run/atac.bam").stat().st_size)
        rc, report, _ = self.report(a, b, "--representation", listed)
        self.assertEqual(report["files"]["star_run/atac.bam"]["status"], "different")
        self.assertEqual(report["files"]["verify.json"]["status"], "different")
        # The size field alone, without its BAM listed, is refused.
        bam(b / "star_run/atac.bam", sam, 9)
        verify(b, (b / "star_run/atac.bam").stat().st_size)
        listed.write_text("verify.json\tbam-size-field:atac_bam_size=star_run/atac.bam\n")
        rc, report, _ = self.report(a, b, "--representation", listed)
        self.assertEqual(report["files"]["verify.json"]["status"], "different")
        # Representation methods are refused in the other lists, and vice versa.
        listed.write_text("star_run/atac.bam\tbam-decompressed\n")
        self.assertEqual(run_main(a, b, "--order-only", listed)[0], 2)
        listed.write_text("verify.json\tlines\n")
        self.assertEqual(run_main(a, b, "--representation", listed)[0], 2)

    def test_expected_missing_file_option_and_json_flag(self):
        a = make_run(self.temp / "a")
        b = make_run(self.temp / "b")
        (b / "chromap_summary.csv").unlink()
        summary = "--chromapAtacSummary"
        for root, binary, argv in ((a, "/old/run_multiomics.py", ["--runThreadN", "8", summary, str(a / "chromap_summary.csv"), "--x", "1"]),
                                   (b, "/new/run_multiomics.py", ["--runThreadN", "8", "--x", "1"])):
            (root / "rendered_star_command.txt").write_text(" ".join([binary, *argv]) + "\n")
            (root / "multiomics_runtime.json").write_text(json.dumps({"argv": [binary, *argv]}))
            present = "true" if root == a else "false"
            (root / "verify.json").write_text('{\n  "threads": 8,\n  "chromap_summary_exists": ' + present + "\n}\n")
        listing = self.temp / "expected_missing.txt"
        lines = ["chromap_summary.csv\tfile\taccepted:T1",
                 "rendered_star_command.txt\toption:--chromapAtacSummary\taccepted:T1",
                 "multiomics_runtime.json\toption:--chromapAtacSummary\taccepted:T1",
                 "verify.json\tjson-flag:chromap_summary_exists\taccepted:T1"]
        listing.write_text("\n".join(lines) + "\n")
        rc, report, _ = self.report(a, b, "--normalize-identity")
        self.assertEqual(rc, 1)
        rc, report, text = self.report(a, b, "--normalize-identity", "--expected-missing", listing)
        self.assertEqual(rc, 0, text)
        files = report["files"]
        self.assertEqual(files["chromap_summary.csv"]["status"], "absent_as_expected")
        self.assertEqual(files["rendered_star_command.txt"]["status"], "equal_except_identity")
        self.assertEqual(files["multiomics_runtime.json"]["status"], "equal_except_identity")
        self.assertEqual(files["verify.json"]["status"], "equal_except_expected_missing")
        self.assertEqual(set(report["author_accepted"]), {"chromap_summary.csv", "rendered_star_command.txt",
                                                            "multiomics_runtime.json", "verify.json"})
        # Each entry fails when run B does not show the decided change, or shows another one.
        (b / "chromap_summary.csv").write_text((a / "chromap_summary.csv").read_text())
        rc, report, _ = self.report(a, b, "--normalize-identity", "--expected-missing", listing)
        self.assertEqual((rc, report["files"]["chromap_summary.csv"]["status"]), (1, "different"))
        (b / "chromap_summary.csv").unlink()
        command = (b / "rendered_star_command.txt").read_text()
        (b / "rendered_star_command.txt").write_text(command.replace("--x 1", summary + " /y --x 1"))
        rc, report, _ = self.report(a, b, "--normalize-identity", "--expected-missing", listing)
        self.assertEqual((rc, report["files"]["rendered_star_command.txt"]["status"]), (1, "different"))
        (b / "rendered_star_command.txt").write_text(command.replace("8", "16"))
        rc, report, _ = self.report(a, b, "--normalize-identity", "--expected-missing", listing)
        self.assertEqual((rc, report["files"]["rendered_star_command.txt"]["status"]), (1, "different"))
        (b / "rendered_star_command.txt").write_text(command)
        verify = (b / "verify.json").read_text()
        for changed in (verify.replace("false", "true"), verify.replace("8", "16")):
            (b / "verify.json").write_text(changed)
            rc, report, _ = self.report(a, b, "--normalize-identity", "--expected-missing", listing)
            self.assertEqual((rc, report["files"]["verify.json"]["status"]), (1, "different"), changed)
        (b / "verify.json").write_text(verify)
        # Entries need an acceptance id and a known method.
        for bad in ("chromap_summary.csv\tfile\n", "chromap_summary.csv\tgone\taccepted:T1\n"):
            listing.write_text(bad)
            self.assertEqual(run_main(a, b, "--expected-missing", listing)[0], 2, bad)

    def test_expected_value_json_value(self):
        a = make_run(self.temp / "a")
        b = make_run(self.temp / "b")
        (a / "verify.json").write_text('{\n  "permit_calls": 400,\n  "summary_exists": true,\n  "threads": 8\n}\n')
        (b / "verify.json").write_text('{\n  "permit_calls": 401,\n  "summary_exists": false,\n  "threads": 8\n}\n')
        missing = self.temp / "expected_missing.txt"
        missing.write_text("verify.json\tjson-flag:summary_exists\taccepted:T1\n")
        listing = self.temp / "expected_value.txt"
        listing.write_text("verify.json\tjson-value:permit_calls=400->401\taccepted:T2\n")
        rc, report, _ = self.report(a, b, "--expected-missing", missing)
        self.assertEqual((rc, report["files"]["verify.json"]["status"]), (1, "different"))
        rc, report, text = self.report(a, b, "--expected-missing", missing, "--expected-value", listing)
        self.assertEqual(rc, 0, text)
        self.assertEqual(report["files"]["verify.json"]["status"], "equal_except_expected_missing")
        (b / "verify.json").write_text('{\n  "permit_calls": 401,\n  "summary_exists": true,\n  "threads": 8\n}\n')
        rc, report, text = self.report(a, b, "--expected-value", listing)
        self.assertEqual((rc, report["files"]["verify.json"]["status"]), (0, "equal_except_expected_value"), text)
        self.assertIn("verify.json", report["author_accepted"])
        # Only the listed value moves: another value, a longer number or another change fails.
        for changed in ('"permit_calls": 402,', '"permit_calls": 4010,', '"permit_calls": 401.5,'):
            (b / "verify.json").write_text('{\n  ' + changed + '\n  "summary_exists": true,\n  "threads": 8\n}\n')
            rc, report, _ = self.report(a, b, "--expected-value", listing)
            self.assertEqual((rc, report["files"]["verify.json"]["status"]), (1, "different"), changed)
        (b / "verify.json").write_text('{\n  "permit_calls": 401,\n  "summary_exists": true,\n  "threads": 16\n}\n')
        rc, report, _ = self.report(a, b, "--expected-value", listing)
        self.assertEqual((rc, report["files"]["verify.json"]["status"]), (1, "different"))
        # Entries need an acceptance id and the exact method form.
        for bad in ("verify.json\tjson-value:permit_calls=400->401\n", "verify.json\tjson-value:permit_calls=400\taccepted:T2\n",
                    "verify.json\tjson-flag:summary_exists\taccepted:T2\n"):
            listing.write_text(bad)
            self.assertEqual(run_main(a, b, "--expected-value", listing)[0], 2, bad)

    def test_reference_policy_acceptances_are_recorded(self):
        root = Path(__file__).parent / "reference"
        record = (root / "accepted_differences.tsv").read_text().splitlines()
        header = record[0].split("\t")
        rows = [dict(zip(header, line.split("\t"))) for line in record[1:] if line.strip()]
        ids = {row["id"] for row in rows}
        self.assertEqual(len(ids), len(rows))
        for row in rows:
            self.assertEqual(row["decided_by"], "author")
            self.assertRegex(row["date"], r"^\d{4}-\d{2}-\d{2}$")
        used = {}
        for path in sorted(root.glob("*.txt")):
            for line in path.read_text().splitlines():
                fields = line.split("\t")
                if line.startswith("#") or len(fields) < 3:
                    continue
                used.setdefault(fields[2].split(":", 1)[1], set()).add((path.name, fields[0]))
        self.assertEqual(set(used), ids)
        for row in rows:
            listed = {(row["list"], rel) for rel in row["paths"].split(",")}
            self.assertEqual(used[row["id"]], listed, row["id"])


if __name__ == "__main__":
    unittest.main()
