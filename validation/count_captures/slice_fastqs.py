#!/usr/bin/env python3
"""A deterministic slice of a library's FASTQ files: records SKIP+1 to SKIP+COUNT of each read
file, copied in step, with the lane runner's checks (complete records, equal read identifiers
across the files). Used to arrange one deep lane as two captures for a ladder rung: the first
capture is records 1 to N (the existing downsample), the second records N+1 to 2N.

  slice_fastqs.py --skip N --count N --out DIR R1.fastq.gz R2.fastq.gz [R3.fastq.gz]
Writes DIR/<same file names> and DIR/slice.json (sources, skip, count, records written).
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
from contextlib import ExitStack
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--skip", type=int, required=True)
    parser.add_argument("--count", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("sources", nargs="+", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    targets = [args.out / source.name for source in args.sources]
    written = 0
    with ExitStack() as stack:
        readers = [stack.enter_context(gzip.open(path, "rt")) for path in args.sources]
        writers = [stack.enter_context(gzip.open(path, "wt", compresslevel=6)) for path in targets]
        for i in range(args.skip + args.count):
            records = [[handle.readline() for _ in range(4)] for handle in readers]
            if all(not record[0] for record in records):
                break
            if any(not record[0] or not record[3] or not record[2].startswith("+")
                   or len(record[1].strip()) != len(record[3].strip()) for record in records):
                raise ValueError("Truncated or unequal FASTQ streams")
            keys = [re.sub(r"/[123]$", "", record[0].split()[0]) for record in records]
            if len(set(keys)) != 1:
                raise ValueError(f"FASTQ read IDs disagree: {keys}")
            if i < args.skip:
                continue
            for writer, record in zip(writers, records):
                writer.writelines(record)
            written += 1
    (args.out / "slice.json").write_text(json.dumps(
        {"sources": [str(p) for p in args.sources], "skip": args.skip, "count": args.count, "records_written": written,
         "rule": f"records {args.skip + 1} to {args.skip + written} of each file"}, indent=2) + "\n")
    print(f"{args.out}: {written} records")
    return 0 if written == args.count else 1


if __name__ == "__main__":
    raise SystemExit(main())
