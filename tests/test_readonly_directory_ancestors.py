"""Exercise both production writers when mkdir(existing ancestor) is EROFS.

On Linux/Lustre a cold existing directory on a read-only parent returned EROFS
until stat populated its metadata. A writable output bind below such a parent
must work without attempting to create the existing ancestor. The test shim
reproduces that errno precedence without mounts or elevated permissions.
"""
import gzip
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    binary, shim = map(str, map(Path, sys.argv[1:3]))
    with tempfile.TemporaryDirectory(prefix="multiomics-readonly-") as tmp:
        root = Path(tmp)
        ancestor = root / "readonly-ancestor"
        ancestor.mkdir()
        env = dict(os.environ, LD_PRELOAD=shim,
                   MULTIOMICS_TEST_READONLY_ANCESTOR=str(ancestor),
                   OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                   MKL_NUM_THREADS="1", NUMBA_NUM_THREADS="1")

        def run(argv):
            p = subprocess.run([binary, *argv], env=env, stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, text=True, timeout=120)
            assert p.returncode == 0, (argv, p.returncode, p.stderr)

        # The synth command calls analysis make_dirs for its H5AD directory.
        h5ad = ancestor / "analysis" / "h5ad"
        run(["analyze", "synth", "--out", str(root / "synthetic.h5mu"),
             "--h5ad-dir", str(h5ad), "--cells", "12", "--seed", "1"])
        assert all((h5ad / name).stat().st_size > 0 for name in ["rna.h5ad", "atac.h5ad"])

        # A real peak/MEX conversion exercises the native mkdir_p implementation.
        fragments = root / "fragments.tsv"
        fragments.write_text("chr1\t10\t30\tAAAAAAAAAAAAAAAA\t1\n")
        peaks = root / "peaks.bed"
        peaks.write_text("chr1\t0\t100\tpeak1\n")
        out = ancestor / "native" / "peak_mex"
        run(["atac-peak-mex", "--fragments", str(fragments), "--peaks", str(peaks),
             "--out-dir", str(out), "--metrics-tsv", str(out.parent / "metrics.tsv"),
             "--threads", "1"])
        assert gzip.open(out / "barcodes.tsv.gz", "rt").read().strip() == "AAAAAAAAAAAAAAAA"
        lines = [x.strip() for x in gzip.open(out / "matrix.mtx.gz", "rt")
                 if not x.startswith("%")]
        assert tuple(map(int, lines[0].split())) == (1, 1, 1)
        assert tuple(map(int, lines[1].split()[:2])) == (1, 1)
        assert int(lines[1].split()[2]) > 0
    print("Both production writers accept existing read-only ancestors.")


if __name__ == "__main__":
    main()
