import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("compare_mex", ROOT / "scripts/compare_integration_mex.py")
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def write_mex(path, genes, barcodes, rows):
    path.mkdir()
    (path / "features.tsv").write_text("\n".join(genes) + "\n")
    (path / "barcodes.tsv").write_text("\n".join(barcodes) + "\n")
    (path / "matrix.mtx").write_text(f"%%MatrixMarket matrix coordinate integer general\n%\n{len(genes)} {len(barcodes)} {len(rows)}\n" + "\n".join(rows) + "\n")


def test_reordered_axes_compare_equal_but_reassigned_counts_do_not(tmp_path):
    old, same, changed = [tmp_path / name for name in ("old", "same", "changed")]
    write_mex(old, ["g1", "g2"], ["b1", "b2"], ["1 1 3", "2 2 1"])
    write_mex(same, ["g2", "g1"], ["b2", "b1"], ["2 2 3", "1 1 1"])
    write_mex(changed, ["g2", "g1"], ["b2", "b1"], ["1 2 3", "2 1 1"])
    assert module.compare(old, same)["counts_equal"]
    result = module.compare(old, changed)
    assert result["before_sum"] == result["after_sum"] == 4
    assert result["lost_entries"] == result["added_entries"] == 2
    assert result["l1"] == 8
