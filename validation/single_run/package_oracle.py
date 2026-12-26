#!/usr/bin/env python3
"""The Python packager as the test oracle of `multiomics package` (G-S2).

Takes the arguments `multiomics package` takes and runs the Python packager's steps on the same
processing outputs, as separate processes:

* dogmaplex: the commands scripts/build_dogmaplex_lane_mudata.py renders (its --engine
  subprocess sequence; the lane runner's run_record.json check is the only step left out, as
  count's processing directory has count's own record): EmptyDrops is_simple_cell cells,
  extract_cr_feature_type_mex.py for rna/protein/hash/celltag, decode_dogmaplex_conditions.py,
  build_multiome_mudata.py;
* protein, catatac: the same arrangement with the EmptyDrops is_simple_cell cells
  (extraction of rna and the feature libraries, build_multiome_mudata.py; protein with CLR);
* multiome: build_multiome_mudata.py on Solo.out/GeneFull/raw with the Solo filtered cells.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
if __package__:
    from .guide_design_oracle import decode_guide_design
else:
    from guide_design_oracle import decode_guide_design

ROOT = Path(__file__).resolve().parents[2]
PY = sys.executable


def run(cmd: list[str], log) -> None:
    log.write("+ " + " ".join(cmd) + "\n")
    log.flush()
    subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--profile", required=True)
    p.add_argument("--processing", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--id", required=True)
    p.add_argument("--atac-peak-mex", required=True)
    p.add_argument("--atac-metrics", required=True)
    p.add_argument("--library", action="append", default=[])
    p.add_argument("--hash-library")
    p.add_argument("--condition-library")
    p.add_argument("--hash-sample-attributes")
    p.add_argument("--feature-call-conditions")
    p.add_argument("--lane", type=int)
    p.add_argument("--guide-to-target", type=Path)
    a = p.parse_args()
    if a.guide_to_target is not None and a.profile != "catatac":
        p.error("--guide-to-target requires catatac")
    run_dir, out = a.processing.resolve(), a.out_dir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    libraries = [tuple(x.split("=", 2)) for x in a.library]
    log = (out / "oracle.log").open("w")
    build = [PY, str(ROOT / "scripts/build_multiome_mudata.py"), "--atac-mex-dir", a.atac_peak_mex,
             "--strip-barcode-suffix"]
    if a.profile == "multiome":
        build[2:2] = ["--rna-mex-dir", str(run_dir / "Solo.out/GeneFull/raw")]
        cells = run_dir / "Solo.out/GeneFull/filtered/barcodes.tsv"
        source = "STAR EmptyDrops (Solo GeneFull filtered)"
    else:
        extractions = [("rna", "Gene Expression")] + [(m, t) for m, t, _ in libraries]
        for mod, feature_type in extractions:
            run([PY, str(ROOT / "scripts/extract_cr_feature_type_mex.py"), "--input-mex-dir",
                 str(run_dir / "outs/raw_feature_bc_matrix"), "--feature-type", feature_type,
                 "--out-dir", str(out / f"{mod}_mex")], log)
        build[2:2] = ["--rna-mex-dir", str(out / "rna_mex")]
        if a.profile in ("dogmaplex", "protein", "catatac"):
            (emptydrops,) = list((run_dir / "Solo.out/GeneFull/filtered").glob("**/emptydrops_results.tsv*"))
            table = pd.read_csv(emptydrops, sep="\t")
            selected = table["is_simple_cell"].astype(str).str.lower().isin(["1", "true", "yes"])
            barcodes = table.loc[selected, "barcode"].astype(str)
            if not len(barcodes) or not barcodes.is_unique:
                raise ValueError("Invalid final cell set")
            (out / "simple_cells.tsv").write_text("\n".join(barcodes) + "\n")
            cells = out / "simple_cells.tsv"
            source = "STAR EmptyDrops is_simple_cell"
        else:
            raise ValueError(f"Unsupported profile: {a.profile}")
        if a.profile == "dogmaplex":
            (hash_assignments,) = [q for q in (run_dir / "cr_assign").glob("**/hash_demux_assignments.tsv")
                                   if a.hash_library in q.parts]
            call_root = run_dir / "outs/feature_analysis" / a.condition_library
            refs = {m: r for m, _, r in libraries}
            run([PY, str(ROOT / "scripts/decode_dogmaplex_conditions.py"), "--hash-assignments", str(hash_assignments),
                 "--celltag-calls", str(call_root / "ambient_fdr/feature_fdr_calls_per_cell.csv"),
                 "--celltag-reference", refs["celltag"], "--plate-map", a.hash_sample_attributes,
                 "--celltag-map", a.feature_call_conditions, "--lane", str(a.lane),
                 "--barcodes", str(out / "simple_cells.tsv"), "--output", str(out / "conditions.tsv")], log)
            build += ["--obs-table", str(out / "conditions.tsv"),
                      "--celltag-ambient-fdr-dir", str(call_root / "ambient_fdr")]
        for mod, _, ref in libraries:
            build += [f"--{mod}-mex-dir", str(out / f"{mod}_mex"), f"--{mod}-feature-ref", ref,
                      f"--{mod}-source", "star_suite_process_features"]
        if a.profile in ("dogmaplex", "protein"):
            build += ["--protein-normalization", "clr"]
    if a.guide_to_target is not None:
        references = [ref for mod, _, ref in libraries if mod == "guide"]
        if not references:
            raise ValueError("guide design requires the counting feature reference")
        obs = out / "guide_targets.tsv"
        selected = Path(cells).read_text().splitlines()
        record = decode_guide_design(a.guide_to_target, references[-1],
                                     run_dir / "outs/crispr_analysis/ambient_fdr/guide_fdr_calls_per_cell.csv",
                                     selected, obs)
        (out / "guide_design.json").write_text(json.dumps(record, indent=2) + "\n")
        build += ["--obs-table", str(obs)]
    build += ["--filtered-barcodes", str(cells), "--subset-to-filtered-barcodes", "--cell-join", "filtered",
              "--cell-call-source", source, "--per-barcode-metrics", a.atac_metrics,
              "--output-h5mu", str(out / f"{a.id}.h5mu")]
    run(build, log)
    log.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
