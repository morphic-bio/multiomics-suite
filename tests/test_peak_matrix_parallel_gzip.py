"""Peak matrix written with parallel deflate: same content, thread-independent bytes.

Runs ``multiomics atac-peak-mex`` (MULTIOMICS_BIN, default build/native/multiomics)
on the frozen lane-1 2M reference sidecar and compares its matrix with the
reference run's (written by the single-stream writer).
"""
from __future__ import annotations

import gzip
import os
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
BINARY = Path(os.environ.get("MULTIOMICS_BIN", REPO_ROOT / "build/native/multiomics"))
REFERENCE = Path("/data/single_binary_reference_20260928/dogmaplex_lane1_2m_sidecar/run1")
TRANSLATE = Path("/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k/chromap_index/atac2gex.tsv")

pytestmark = pytest.mark.skipif(
    not (BINARY.is_file() and (REFERENCE / "atac_fragments.bin").is_file() and TRANSLATE.is_file()),
    reason="needs the multiomics binary and the frozen lane-1 2M reference run")


def run_peak_mex(out: Path, threads: int) -> Path:
    subprocess.run([str(BINARY), "atac-peak-mex", "--sidecar", str(REFERENCE / "atac_fragments.bin"),
                    "--peaks", str(REFERENCE / "atac/atac_peaks.narrowPeak"), "--out-dir", str(out),
                    "--metrics-tsv", str(out) + ".metrics.tsv", "--barcode-translate", str(TRANSLATE),
                    "--barcode-translate-from-first", "--threads", str(threads)],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return out


def test_peak_matrix_content_and_determinism(tmp_path):
    runs = {threads: run_peak_mex(tmp_path / f"t{threads}", threads) for threads in (1, 3, 16)}
    reference = gzip.decompress((REFERENCE / "atac/peak_mex/matrix.mtx.gz").read_bytes())
    blobs = {threads: (out / "matrix.mtx.gz").read_bytes() for threads, out in runs.items()}
    assert len(set(blobs.values())) == 1, "gzip bytes depend on the thread count"
    blob = blobs[1]
    assert gzip.decompress(blob) == reference
    assert blob[:10] == bytes([0x1F, 0x8B, 8, 0, 0, 0, 0, 0, 0, 3])  # one standard member
    assert subprocess.run(["gzip", "-t", str(runs[1] / "matrix.mtx.gz")]).returncode == 0
    for name in ("features.tsv.gz", "barcodes.tsv.gz"):
        assert (runs[1] / name).read_bytes() == (REFERENCE / "atac/peak_mex" / name).read_bytes()
    assert (tmp_path / "t1.metrics.tsv").read_bytes() == (REFERENCE / "atac/atac_metrics.tsv").read_bytes()


OLD_BINARY = Path(os.environ.get("REFERENCE_MULTIOMICS_BIN",
                                 "/data/perf_lane_throughput_20260929/bin/v090/multiomics"))


@pytest.mark.skipif(not OLD_BINARY.is_file(), reason="needs the v0.9.0 binary for the comparison")
@pytest.mark.parametrize("mode", ["fragments-text", "sidecar-max-barcodes"])
def test_other_paths_match_v090(tmp_path, mode):
    """The text-fragments path and --max-barcodes give the v0.9.0 content."""
    if mode == "fragments-text":
        import struct
        chroms = dict(line.rstrip("\n").split("\t")[:2]
                      for line in open(REFERENCE / "atac_fragments.bin.chroms.tsv"))
        with open(REFERENCE / "atac_fragments.bin", "rb") as f, open(tmp_path / "frags.tsv", "w") as out:
            length = struct.unpack("<4sIIIIIQ", f.read(32))[3]
            for _ in range(200000):
                record = f.read(24)
                if not record:
                    break
                chrom, start, end, count, key = struct.unpack("<iiiIQ", record)
                barcode = "".join("ACGT"[(key >> (2 * (length - 1 - i))) & 3] for i in range(length))
                out.write(f"{chroms[str(chrom)]}\t{start}\t{end}\t{barcode}\t{count}\n")
        source = ["--fragments", str(tmp_path / "frags.tsv")]
    else:
        source = ["--sidecar", str(REFERENCE / "atac_fragments.bin"), "--max-barcodes", "500"]
    outputs = {}
    for name, binary in (("old", OLD_BINARY), ("new", BINARY)):
        out = tmp_path / name
        subprocess.run([str(binary), "atac-peak-mex", *source,
                        "--peaks", str(REFERENCE / "atac/atac_peaks.narrowPeak"), "--out-dir", str(out),
                        "--metrics-tsv", str(out) + ".metrics.tsv", "--threads", "8"],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        outputs[name] = out
    old, new = outputs["old"], outputs["new"]
    assert gzip.decompress((old / "matrix.mtx.gz").read_bytes()) == gzip.decompress((new / "matrix.mtx.gz").read_bytes())
    for name in ("features.tsv.gz", "barcodes.tsv.gz"):
        assert (old / name).read_bytes() == (new / name).read_bytes()
    assert Path(str(old) + ".metrics.tsv").read_bytes() == Path(str(new) + ".metrics.tsv").read_bytes()
