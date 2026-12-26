#!/usr/bin/env python3
import csv
import sys
from pathlib import Path


def usage() -> None:
    print(
        "Usage: compare_chromap_summaries.py <expected_summary.csv> "
        "<observed_summary.csv> <out_metrics.tsv>",
        file=sys.stderr,
    )


def read_summary(path: Path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"{path} has no header")
        rows = {row["barcode"]: row for row in reader}
        return reader.fieldnames, rows


def main() -> int:
    if len(sys.argv) != 4:
        usage()
        return 2

    expected_path = Path(sys.argv[1])
    observed_path = Path(sys.argv[2])
    out_path = Path(sys.argv[3])

    expected_header, expected = read_summary(expected_path)
    observed_header, observed = read_summary(observed_path)

    stable_columns = [
        "total",
        "duplicate",
        "unmapped",
        "lowmapq",
    ]
    telemetry_columns = [
        "cachehit",
        "fric",
        "estfrip",
        "numcacheslots",
    ]

    shared_barcodes = sorted(set(expected) & set(observed))
    expected_only = len(set(expected) - set(observed))
    observed_only = len(set(observed) - set(expected))

    stable_diffs = 0
    telemetry_diffs = 0
    missing_stable_columns = [
        column
        for column in stable_columns
        if column not in expected_header or column not in observed_header
    ]
    missing_telemetry_columns = [
        column
        for column in telemetry_columns
        if column not in expected_header or column not in observed_header
    ]

    if not missing_stable_columns:
        for barcode in shared_barcodes:
            for column in stable_columns:
                if expected[barcode][column] != observed[barcode][column]:
                    stable_diffs += 1

    if not missing_telemetry_columns:
        for barcode in shared_barcodes:
            for column in telemetry_columns:
                if expected[barcode][column] != observed[barcode][column]:
                    telemetry_diffs += 1

    exact_match = expected_header == observed_header and expected == observed
    stable_match = (
        expected_only == 0
        and observed_only == 0
        and not missing_stable_columns
        and stable_diffs == 0
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as out:
        print("metric\tvalue", file=out)
        print(f"expected_rows\t{len(expected)}", file=out)
        print(f"observed_rows\t{len(observed)}", file=out)
        print(f"shared_barcodes\t{len(shared_barcodes)}", file=out)
        print(f"expected_only_barcodes\t{expected_only}", file=out)
        print(f"observed_only_barcodes\t{observed_only}", file=out)
        print(f"exact_summary_match\t{str(exact_match).lower()}", file=out)
        print(f"stable_summary_match\t{str(stable_match).lower()}", file=out)
        print(f"stable_field_differences\t{stable_diffs}", file=out)
        print(f"telemetry_field_differences\t{telemetry_diffs}", file=out)
        print(
            "missing_stable_columns\t"
            + (",".join(missing_stable_columns) if missing_stable_columns else "none"),
            file=out,
        )
        print(
            "missing_telemetry_columns\t"
            + (
                ",".join(missing_telemetry_columns)
                if missing_telemetry_columns
                else "none"
            ),
            file=out,
        )

    with out_path.open() as out:
        sys.stdout.write(out.read())

    return 0 if stable_match else 1


if __name__ == "__main__":
    raise SystemExit(main())
