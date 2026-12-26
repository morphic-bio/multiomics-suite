#!/usr/bin/env python3
"""Build the manifest's clean STAR/Chromap/RapidMACS composition, with provenance."""
from __future__ import annotations
import argparse
import datetime
import json
from pathlib import Path
import subprocess

from run_star_composed import MANIFEST, sha256, validate_sources


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log-dir", required=True, type=Path)
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    manifest = json.loads(MANIFEST.read_text())
    identities = validate_sources(manifest)
    star = Path(identities["star_suite"]["path"])
    chromap = Path(identities["chromap_suite"]["path"])
    args.log_dir.mkdir(parents=True, exist_ok=False)
    commands = [
        ["make", "-C", str(chromap), "clean"],
        ["make", "-C", str(chromap), f"-j{args.jobs}", "libchromap.a", "librapidmacs"],
        ["make", "-C", str(star / "core/legacy/source"), "clean"],
        ["make", "-C", str(star / "core/legacy/source"), f"-j{args.jobs}", "STAR", "WITH_CHROMAP=1", f"CHROMAP_SUITE_DIR={chromap}", f"STAR_SUITE_COMMIT_SHA={identities['star_suite']['revision']}"],
        ["make", "-C", str(star / "core/features/libchromap_contract"), f"-j{args.jobs}", "star_multiome_atac_peak_mex", f"CHROMAP_DIR={chromap}"],
    ]
    record = {"created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(), "components": identities, "WITH_CHROMAP": 1, "commands": commands, "status": "building"}
    receipt = args.log_dir / "build.json"
    receipt.write_text(json.dumps(record, indent=2) + "\n")
    try:
        for i, command in enumerate(commands):
            print(f"Build step {i + 1}/{len(commands)}", flush=True)
            with (args.log_dir / f"step_{i + 1}.log").open("w") as log:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        validate_sources(manifest)
        binary = star / "core/legacy/source/STAR"
        helper = star / "core/features/libchromap_contract/star_multiome_atac_peak_mex"
        record.update(status="complete", binary_sha256=sha256(binary), peak_mex_sha256=sha256(helper))
        (star / "multiomics_build.json").write_text(json.dumps(record, indent=2) + "\n")
    except BaseException:
        record["status"] = "failed"
        raise
    finally:
        receipt.write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    main()
