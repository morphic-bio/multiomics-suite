#!/usr/bin/env python3
# MuData assertions moved from STAR Suite 7da2e6a9f27f8b38658dd1098b0d515d4857020e.
# MIT license: native/STAR-SUITE-LICENSE. Original full-file SHA256 in provenance.
import subprocess
import tempfile
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[1]

def write_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")

def test_ambient_fdr_mudata():
    ad = pytest.importorskip("anndata")
    md = pytest.importorskip("mudata")
    np = pytest.importorskip("numpy")
    pd = pytest.importorskip("pandas")
    sp = pytest.importorskip("scipy.sparse")
    with tempfile.TemporaryDirectory(prefix="multiomics_ambient_fdr.") as tmp:
        work = Path(tmp)
        counts = work / "counts.h5ad"
        obs = pd.DataFrame({"guide_fdr_num_umis": [7, 9, 0],
                            "guide_fdr_min_called_umi": [7, 3, 0]},
                           index=["cell1-1", "cell2-1", "cell3-1"])
        var = pd.DataFrame(index=["gene1", "gene2"])
        ad.AnnData(X=sp.csr_matrix(np.array([[1, 0], [0, 1], [1, 1]], dtype=np.float32)),
                   obs=obs, var=var).write_h5ad(counts)
        atac = work / "atac"
        write_text(
            atac / "matrix.mtx",
            """%%MatrixMarket matrix coordinate integer general
%
1 3 3
1 1 5
1 2 6
1 3 7
""",
        )
        write_text(atac / "features.tsv", "chr1:10-20\tchr1:10-20\tPeaks\n")
        write_text(atac / "barcodes.tsv", "cell1-1\ncell2-1\ncell3-1\n")
        output_h5mu = work / "out.h5mu"
        subprocess.run(
            [
                "python3",
                str(ROOT / "scripts" / "build_multiome_mudata.py"),
                "--rna-h5ad",
                str(counts),
                "--atac-mex-dir",
                str(atac),
                "--output-h5mu",
                str(output_h5mu),
                "--all-barcodes-are-cells",
            ],
            check=True,
            cwd=ROOT,
        )

        mdata = md.read_h5mu(output_h5mu)
        assert "guide_fdr_num_umis" in mdata.obs.columns
        assert "guide_fdr_min_called_umi" in mdata.obs.columns
        assert mdata.obs.loc["cell1-1", "guide_fdr_num_umis"] == 7
        assert mdata.obs.loc["cell2-1", "guide_fdr_min_called_umi"] == 3
