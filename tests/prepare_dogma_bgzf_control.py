#!/usr/bin/env python3
"""Re-encode the frozen DOGMA GEX/ADT fixture, preserving decoded bytes."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import pysam


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    args.destination.mkdir(parents=True, exist_ok=False)
    for name in ("fastq", "gex", "adt"):
        (args.destination / name).mkdir()
    manifest = (args.source / "MANIFEST.txt").read_text()
    if "read_count=100000\n" not in manifest:
        raise SystemExit("Expected the established 100K DOGMA fixture")
    records = []
    for source in sorted((args.source / "fastq").glob("*.fastq.gz")):
        target = args.destination / "fastq" / source.name
        if source.name.startswith(("gex_", "adt_")):
            before = hashlib.sha256()
            with gzip.open(source, "rb") as inp, pysam.BGZFile(str(target), "wb") as out:
                for chunk in iter(lambda: inp.read(1024 * 1024), b""):
                    before.update(chunk)
                    out.write(chunk)
            after = hashlib.sha256()
            with gzip.open(target, "rb") as inp:
                for chunk in iter(lambda: inp.read(1024 * 1024), b""):
                    after.update(chunk)
            assert before.digest() == after.digest(), source
            records.append({"source": str(source), "bgzf": str(target), "decoded_sha256": before.hexdigest(),
                            "encoded_sha256": hashlib.sha256(target.read_bytes()).hexdigest()})
        else:
            target.symlink_to(source.resolve())
    for directory in ("gex", "adt"):
        for source in (args.source / directory).iterdir():
            (args.destination / directory / source.name).symlink_to(args.destination / "fastq" / source.resolve().name)
    (args.destination / "MANIFEST.txt").write_text(manifest)
    (args.destination / "bgzf_equivalence.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()
