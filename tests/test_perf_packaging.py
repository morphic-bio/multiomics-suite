"""Packaging speed-up: same content, faster (perf/lane-throughput, 2026-09-29)."""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import subprocess
import sys
import zlib
from pathlib import Path

import h5py
import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "tests"))

import compare_h5mu  # noqa: E402
import extract_cr_feature_type_mex as extractor  # noqa: E402
import mex_fastio  # noqa: E402

LANE1_2M = Path("/data/single_binary_reference_20260928/dogmaplex_lane1_2m_sidecar/run1")


def test_crc32_combine_matches_zlib():
    rng = np.random.default_rng(3)
    for _ in range(40):
        a = rng.bytes(int(rng.integers(0, 3000)))
        b = rng.bytes(int(rng.integers(0, 3000)))
        assert mex_fastio.crc32_combine(zlib.crc32(a), zlib.crc32(b), len(b)) == zlib.crc32(a + b)


@pytest.mark.parametrize("level", [1, 6, 9])
def test_parallel_gzip_is_standard_and_thread_independent(tmp_path, level):
    rng = np.random.default_rng(level)
    text = "".join(f"{int(r)} {int(c)} {int(v)}\n" for r, c, v in rng.integers(1, 99999, (60000, 3)))
    data = text.encode()
    blobs = set()
    for threads in (1, 3, 16):
        path = tmp_path / f"t{threads}.gz"
        mex_fastio.write_gzip_parallel(path, data, level=level, threads=threads, chunk=1 << 16)
        assert gzip.decompress(path.read_bytes()) == data
        assert subprocess.run(["gzip", "-t", str(path)]).returncode == 0
        blobs.add(path.read_bytes())
    assert len(blobs) == 1  # bytes do not depend on the thread count
    empty = tmp_path / "empty.gz"
    mex_fastio.write_gzip_parallel(empty, b"")
    assert gzip.decompress(empty.read_bytes()) == b""


def write_combined_mex(base: Path) -> None:
    base.mkdir(parents=True)
    features = [
        ["G1", "GENE1", "Gene Expression"],
        ["A1", "CD3", "Antibody Capture"],
        ["G2", "GENE2", "Gene Expression"],
        ["H1", "Hash1", "Multiplexing Capture"],
        ["C1", "Celltag1", "CellTag"],
        ["A2", "CD4", "Antibody Capture"],
    ]
    with gzip.open(base / "features.tsv.gz", "wt") as handle:
        for row in features:
            handle.write("\t".join(row) + "\n")
    with gzip.open(base / "barcodes.tsv.gz", "wb") as handle:
        # Windows line endings must be normalised exactly as the legacy reader does.
        handle.write(b"AAAC-1\r\nGGGT-1\nTTTC-1\n")
    entries = [(1, 1, 5), (2, 1, 3), (3, 2, 7), (6, 3, 1), (4, 2, 2), (5, 3, 0), (3, 3, 12), (2, 3, 4)]
    with gzip.open(base / "matrix.mtx.gz", "wt") as handle:
        handle.write("%%MatrixMarket matrix coordinate integer general\n%\n")
        handle.write(f"{len(features)} 3 {len(entries)}\n")
        for row, col, value in entries:
            handle.write(f"{row} {col} {value}\n")


def test_fast_extraction_matches_legacy(tmp_path):
    source = tmp_path / "raw"
    write_combined_mex(source)
    types = ["Gene Expression", "Antibody Capture", "Multiplexing Capture", "CellTag"]
    for feature_type in types:
        extractor.extract_feature_type(source, feature_type, tmp_path / "legacy" / feature_type)
    results = extractor.extract_feature_types_fast(
        source, [(t, tmp_path / "fast" / t) for t in types], threads=2, keep_in_memory=True)
    for feature_type in types:
        for name in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"):
            legacy = gzip.decompress((tmp_path / "legacy" / feature_type / name).read_bytes())
            fast = gzip.decompress((tmp_path / "fast" / feature_type / name).read_bytes())
            assert fast == legacy, (feature_type, name)
        import scipy.io as sio
        reread = sio.mmread(str(tmp_path / "fast" / feature_type / "matrix.mtx.gz"))
        held = results[feature_type]["matrix"]
        assert held.dtype == reread.dtype and held.row.dtype == reread.row.dtype
        assert np.array_equal(held.row, reread.row) and np.array_equal(held.col, reread.col)
        assert np.array_equal(held.data, reread.data)
    # the zero-valued CellTag entry is dropped by both
    assert results["CellTag"]["selected_nnz"] == 0


def test_fast_extraction_refuses_non_integer_layouts(tmp_path):
    source = tmp_path / "raw"
    write_combined_mex(source)
    text = gzip.decompress((source / "matrix.mtx.gz").read_bytes()).replace(b"integer", b"real")
    (source / "matrix.mtx.gz").write_bytes(gzip.compress(text))
    with pytest.raises(ValueError, match="fast extraction needs"):
        extractor.extract_feature_types_fast(source, [("CellTag", tmp_path / "out")])


def test_builder_preloaded_mex_gives_identical_h5mu(tmp_path):
    import build_multiome_mudata
    from test_build_multiome_mudata_feature_library import make_fixture

    make_fixture(tmp_path)
    # Write the RNA MEX gzipped with the fast writer, as the packager does.
    source = tmp_path / "rna_src"
    (tmp_path / "rna").rename(source)
    rna_dir = tmp_path / "rna"
    rna_dir.mkdir()
    for name in ("features.tsv", "barcodes.tsv", "matrix.mtx"):
        mex_fastio.write_gzip_parallel(rna_dir / f"{name}.gz", (source / name).read_bytes(), level=9)
    argv = ["--rna-mex-dir", str(rna_dir), "--atac-mex-dir", str(tmp_path / "atac"),
            "--hash-mex-dir", str(tmp_path / "hash"), "--filtered-barcodes", str(tmp_path / "cells.tsv"),
            "--strip-barcode-suffix"]
    build_multiome_mudata.main([*argv, "--output-h5mu", str(tmp_path / "from_files.h5mu")])
    import scipy.io as sio
    build_multiome_mudata.PRELOADED_MEX[str(rna_dir.resolve())] = {
        "features_lines": (source / "features.tsv").read_text().splitlines(keepends=True),
        "barcodes_lines": (source / "barcodes.tsv").read_text().splitlines(keepends=True),
        "matrix": sio.mmread(str(source / "matrix.mtx")),
    }
    try:
        build_multiome_mudata.main([*argv, "--output-h5mu", str(tmp_path / "from_memory.h5mu")])
    finally:
        build_multiome_mudata.PRELOADED_MEX.clear()
    # The two files differ only in their own output names, which are not stored.
    report = compare_h5mu.compare(tmp_path / "from_files.h5mu", tmp_path / "from_memory.h5mu", [])
    assert report["status"] in ("identical", "identical_content"), report["differences"]


def _make_h5(path: Path, value: int = 3, attr: str = "x", order=("a", "b"), text="/run/A/rna_mex") -> None:
    # track_order: members are listed in creation order, so an order change is visible.
    with h5py.File(path, "w", track_order=True) as handle:
        for name in order:
            group = handle.create_group(name)
            group.attrs["kind"] = attr
            group.create_dataset("data", data=np.arange(5) * value)
        handle.create_dataset("path", data=text)


def test_compare_h5mu_detects_changes_and_applies_replacements(tmp_path):
    base = tmp_path / "base.h5"
    _make_h5(base)
    same = tmp_path / "same.h5"
    same.write_bytes(base.read_bytes())
    assert compare_h5mu.compare(base, same, [])["status"] == "identical"
    for name, kwargs in {"value": {"value": 4}, "attr": {"attr": "y"}, "order": {"order": ("b", "a")},
                         "text": {"text": "/run/B/rna_mex"}}.items():
        other = tmp_path / f"{name}.h5"
        _make_h5(other, **kwargs)
        assert compare_h5mu.compare(base, other, [])["status"] == "different", name
    moved = tmp_path / "text.h5"
    report = compare_h5mu.compare(base, moved, [("/run/B", "/run/A")])
    assert report["status"] == "identical_content" and report["replacements_used"] == {"/run/B": 1}


@pytest.mark.skipif(not (LANE1_2M / "run_record.json").is_file(), reason="lane-1 2M reference run not on this host")
def test_lane_packaging_engines_agree_on_lane1_2m(tmp_path):
    """Both engines on the frozen 2M lane-1 run: same MEX content, same h5mu content."""
    outputs = {}
    for engine in ("subprocess", "inprocess"):
        out = tmp_path / engine / "lane01"
        subprocess.run([sys.executable, str(REPO_ROOT / "scripts/build_dogmaplex_lane_mudata.py"),
                        "--lane", "1", "--star-run-dir", str(LANE1_2M), "--output-dir", str(out),
                        "--skip-qc", "--engine", engine], check=True, cwd=REPO_ROOT,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        outputs[engine] = out
    legacy, fast = outputs["subprocess"], outputs["inprocess"]
    for mod in ("rna", "protein", "hash", "celltag"):
        for name in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"):
            assert gzip.decompress((legacy / f"{mod}_mex" / name).read_bytes()) == \
                gzip.decompress((fast / f"{mod}_mex" / name).read_bytes()), (mod, name)
    for name in ("simple_cells.tsv", "conditions.tsv", "conditions.summary.json", "rendered_commands.sh"):
        a = (legacy / name).read_text().replace(str(legacy), "<OUT>")
        b = (fast / name).read_text().replace(str(fast), "<OUT>")
        assert a == b, name
    report = compare_h5mu.compare(legacy / "DP01.h5mu", fast / "DP01.h5mu", [(str(fast), str(legacy))])
    assert report["status"] in ("identical", "identical_content"), report["differences"]
    record = json.loads((fast / "packaging_record.json").read_text())
    assert record["engine"] == "inprocess" and record["status"] == "complete"
