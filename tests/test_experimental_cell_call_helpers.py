"""Plumbing tests for the experimental multiome cell-calling helpers.

The five libscrna multiome tools moved from STAR Suite into ``multiomics``
subcommands; the GEX EmptyDrops step stays in STAR Suite and comes from the
pinned export written by ``scripts/setup_aux_tools.py``. Inputs are synthetic:
these tests check that the helpers run end to end, not their calls.
"""
import gzip
import random
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BINARY = ROOT / "build/native/multiomics"
EXPERIMENTAL = ROOT / "scripts/experimental"
HEADER = ("barcode,gex_barcode,atac_barcode,gex_umis_count,atac_peak_region_cutsites,"
          "atac_peak_region_fragments,atac_fragments,excluded_reason,is_cell")


def aux_ready():
    result = subprocess.run(["python3", str(ROOT / "scripts/setup_aux_tools.py"), "--print", "scrna_simpleed"],
                            capture_output=True, text=True)
    return result.returncode == 0


def write_arc(root: Path, cells=15, total=40, empties=400):
    rng = random.Random(7)
    root.mkdir(parents=True, exist_ok=True)
    barcodes = [''.join(rng.choice('ACGT') for _ in range(16)) + '-1' for _ in range(total)]
    rows = [HEADER]
    for i, bc in enumerate(barcodes):
        cell = i < cells
        rows.append(f"{bc},{bc[:-2]},{bc[::-1][2:]},{2000 if cell else 10},{900 if cell else 5},"
                    f"{600 if cell else 3},{1500 if cell else 8},0,{int(cell)}")
    (root / "per_barcode_metrics.csv").write_text("\n".join(rows) + "\n")
    (root / "filtered_barcodes.txt").write_text("".join(bc + "\n" for bc in barcodes[:cells - 2]))
    everything = barcodes + [''.join(rng.choice('ACGT') for _ in range(16)) + '-1' for _ in range(empties)]
    features = ([(f"ENSG{i:011d}", f"G{i}", "Gene Expression") for i in range(60)]
                + [(f"chr1:{i * 1000}-{i * 1000 + 500}",) * 2 + ("Peaks",) for i in range(20)])
    entries = []
    for j in range(len(everything)):
        for i, feature in enumerate(features):
            rate = (8 if j < cells else 0.05) if feature[2] == "Gene Expression" else (3 if j < cells else 0.02)
            n = sum(1 for _ in range(20) if rng.random() < rate / 20)
            if n:
                entries.append((i + 1, j + 1, n))
    raw = root / "raw_feature_bc_matrix"
    raw.mkdir(exist_ok=True)
    with gzip.open(raw / "features.tsv.gz", "wt") as handle:
        handle.write("".join("\t".join(f) + "\n" for f in features))
    with gzip.open(raw / "barcodes.tsv.gz", "wt") as handle:
        handle.write("".join(b + "\n" for b in everything))
    with gzip.open(raw / "matrix.mtx.gz", "wt") as handle:
        handle.write("%%MatrixMarket matrix coordinate integer general\n%\n")
        handle.write(f"{len(features)} {len(everything)} {len(entries)}\n")
        handle.write("".join("%d %d %d\n" % e for e in entries))
    return root


@unittest.skipUnless(BINARY.exists(), "build/native/multiomics not built")
class ExperimentalCellCallHelpers(unittest.TestCase):
    def setUp(self):
        self.temp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.temp)
        self.arc = write_arc(self.temp / "arc")

    def run_script(self, name, *args):
        return subprocess.run(["bash", str(EXPERIMENTAL / name), *map(str, args)],
                              capture_output=True, text=True, cwd=ROOT)

    def test_arc_driver_runs_all_five_subcommands(self):
        out = self.temp / "out"
        result = self.run_script("run_multiome_cell_call_from_arc.sh", "--out-dir", out,
                                 "--filtered-barcodes", self.arc / "filtered_barcodes.txt",
                                 "--arc-per-barcode-metrics", self.arc / "per_barcode_metrics.csv")
        self.assertEqual(result.returncode, 0, result.stderr[-2000:])
        for name in ("arc_barcode_table.tsv", "gex_evidence.tsv", "atac_evidence.tsv", "multiome_calls.tsv",
                     "comparison_vs_arc.tsv", "comparison_summary.tsv"):
            self.assertTrue((out / name).stat().st_size > 0, name)
        manifest = (out / "run_manifest.txt").read_text()
        self.assertIn(f"multiomics_bin={BINARY}", manifest)
        self.assertRegex(manifest, r"multiomics_version=multiomics \S+ input_sha256=[0-9a-f]{64}")

    def test_arc_driver_refuses_a_binary_without_the_subcommands(self):
        fake = self.temp / "fake"
        fake.write_text("#!/bin/sh\necho 'Subcommands: atac-peak-mex'\n")
        fake.chmod(0o755)
        result = self.run_script("run_multiome_cell_call_from_arc.sh", "--out-dir", self.temp / "out",
                                 "--filtered-barcodes", self.arc / "filtered_barcodes.txt",
                                 "--arc-per-barcode-metrics", self.arc / "per_barcode_metrics.csv",
                                 "--multiomics-bin", fake)
        self.assertEqual(result.returncode, 2)
        self.assertIn("lacks the scrna-arc-barcode-table subcommand", result.stderr)

    def test_external_gex_driver_requires_the_pinned_star_helper(self):
        result = self.run_script("run_multiome_cell_call_external_gex_from_arc.sh", "--out-dir", self.temp / "o",
                                 "--arc-per-barcode-metrics", self.arc / "per_barcode_metrics.csv",
                                 "--arc-raw-mex-dir", self.arc / "raw_feature_bc_matrix",
                                 "--star-scripts-dir", self.temp / "missing", "--simpleed-bin", self.temp / "missing")
        self.assertEqual(result.returncode, 2)
        self.assertIn("STAR Suite EmptyDrops helper not found", result.stderr)

    @unittest.skipUnless(aux_ready(), "run scripts/setup_aux_tools.py first")
    def test_external_gex_driver_uses_the_pinned_star_export(self):
        out = self.temp / "ext"
        result = self.run_script("run_multiome_cell_call_external_gex_from_arc.sh", "--out-dir", out,
                                 "--arc-per-barcode-metrics", self.arc / "per_barcode_metrics.csv",
                                 "--arc-raw-mex-dir", self.arc / "raw_feature_bc_matrix", "--simpleed-mode", "simple")
        self.assertEqual(result.returncode, 0, result.stderr[-2000:])
        manifest = (out / "external_gex_run_manifest.txt").read_text()
        scripts_dir = subprocess.check_output(["python3", str(ROOT / "scripts/setup_aux_tools.py"), "--print",
                                               "star_scripts_dir"], text=True).strip()
        self.assertIn(f"star_scripts_dir={scripts_dir}", manifest)
        self.assertTrue(scripts_dir.startswith(str(ROOT / "build/aux/star_suite")))
        self.assertTrue((out / "gex_emptydrops/filtered_barcodes.txt").exists())
        self.assertTrue((out / "multiome_calls.tsv").stat().st_size > 0)


if __name__ == "__main__":
    unittest.main()
