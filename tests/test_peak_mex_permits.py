#!/usr/bin/env python3
"""The ATAC peak/MEX step under a permit pool: same outputs, one permit per thread.

Run by ctest with the path of tests/native/peak_mex_permit_probe.cpp's executable.
It writes a synthetic AEV1 sidecar (sorted fragments on two chromosomes, 100
dense regions and a uniform background, 2,000 barcodes, enough records for
several parallel ranges) and a peak file, then runs the probe with given peaks
and with peaks called from the sidecar, at several thread counts and pool sizes
including a pool of one permit.
"""
import random
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

CHROMS = ("chr1", "chr2")
CHROM_LENGTH = 10_000_000
REGIONS_PER_CHROM = 50
RECORDS = 300_000
BARCODE_LENGTH = 16


def write_inputs(root: Path) -> tuple[Path, Path]:
    rng = random.Random(7)
    barcodes = [rng.getrandbits(2 * BARCODE_LENGTH) for _ in range(2000)]
    centres = {c: sorted(rng.randrange(100_000, CHROM_LENGTH - 100_000, 1000)
                         for _ in range(REGIONS_PER_CHROM)) for c in range(len(CHROMS))}
    records = []
    for _ in range(RECORDS):
        chrom = rng.randrange(len(CHROMS))
        if rng.random() < 0.7:
            start = rng.choice(centres[chrom]) + rng.randrange(-250, 250)
        else:
            start = rng.randrange(0, CHROM_LENGTH - 1000)
        end = start + rng.randrange(50, 300)
        records.append((chrom, start, end, 1, rng.choice(barcodes)))
    records.sort()
    sidecar = root / "atac_fragments.bin"
    with sidecar.open("wb") as out:
        out.write(struct.pack("<4sIIIIIQ", b"AEV1", 1, 24, BARCODE_LENGTH, len(CHROMS), 0, len(records)))
        for record in records:
            out.write(struct.pack("<iiiIQ", *record))
    Path(str(sidecar) + ".chroms.tsv").write_text("".join(f"{i}\t{name}\n" for i, name in enumerate(CHROMS)))
    peaks = root / "peaks.narrowPeak"
    peaks.write_text("".join(f"{CHROMS[c]}\t{x - 300}\t{x + 300}\tpeak\n"
                             for c in range(len(CHROMS)) for x in centres[c]))
    return sidecar, peaks


def main() -> int:
    probe = sys.argv[1]
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        sidecar, peaks = write_inputs(root)
        cases = [(peak_source, threads, pool)
                 for peak_source in (str(peaks), "-")
                 for threads, pool in ((1, 1), (4, 1), (4, 3), (8, 8))]
        for number, (peak_source, threads, pool) in enumerate(cases):
            out = root / f"case{number}"
            result = subprocess.run([probe, str(sidecar), peak_source, str(out), str(threads), str(pool)],
                                    capture_output=True, text=True, timeout=900)
            label = f"peaks={'called' if peak_source == '-' else 'given'} threads={threads} pool={pool}"
            print(label, result.stdout.strip())
            if result.returncode != 0:
                print(result.stderr[-4000:], file=sys.stderr)
                raise SystemExit(f"FAIL: {label}")
    print("PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
