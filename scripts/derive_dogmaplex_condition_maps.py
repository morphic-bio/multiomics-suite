#!/usr/bin/env python3
"""Derive the DOGMA-plex (GEO GSE309834) per-cell condition maps.

Writes two small reference tables used to decode each cell's perturbation:

* ``hto_pair_plate_map.tsv``  hashtag pair -> plate (1-40) -> plate set, dose, donor
* ``celltag_compound_map.tsv`` (plate set, CellTag) -> compound, target, condition class

Sources are all public:

* the authors' processed AnnData ``obs`` (read remotely with HTTP range requests,
  no 36.5 GB download), which labels each cell with plate, dose, donor, plate set,
  CellTag and compound;
* hashtag reads with cell barcodes from one lane, streamed from SRA, e.g.::

    fastq-dump -X 3000000 --split-spot -Z SRR35856181 \\
      | awk 'NR%12==6{bc=substr($0,1,16)} NR%12==10{print bc"\\t"substr($0,1,15)}' \\
      > hto_lane1_bc_tag.tsv

  (spot = I1 8 bp, R1 28 bp = CB16+UMI12, R2 90 bp with the 15 bp hashtag at 0).

The hashtag-pair map is inferred: for every authors' lane cell with >= ``--min-reads``
valid hashtag reads, take its two most-read hashtags and tabulate them by the
authors' plate label. Confirm against the preprint's supplementary Tables S1/S5
when available.
"""

from __future__ import annotations

import argparse
import collections
import gzip
from pathlib import Path

import pandas as pd

H5AD_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE309nnn/GSE309834/suppl/"
    "GSE309834_processed_adata.h5ad"
)
OBS_COLUMNS = [
    "plate",
    "dosage",
    "Donor",
    "PlateGeneral",
    "Celltag",
    "ct_label",
    "target",
    "Well",
    "library",
]


def read_remote_obs(url: str) -> pd.DataFrame:
    import fsspec
    import h5py
    from anndata.io import read_elem

    handle = fsspec.filesystem("https").open(
        url, "rb", block_size=8 << 20, cache_type="readahead"
    )
    with h5py.File(handle, "r") as h5:
        return read_elem(h5["obs"])


def read_hto_reference(path: Path) -> dict[str, str]:
    ref = {}
    with gzip.open(path, "rt") as fh:
        next(fh)
        for line in fh:
            name, _, seq = line.strip().partition(",")
            if name and seq:
                ref[seq] = name
    return ref


def derive_pair_map(
    obs: pd.DataFrame,
    hto_reads: Path,
    hto_ref: dict[str, str],
    lane: str,
    min_reads: int,
) -> pd.DataFrame:
    lane_obs = obs[obs["library"] == lane]
    barcodes = lane_obs.index.str.split("#").str[1].str.rsplit("-", n=1).str[0]
    plate_of = dict(zip(barcodes, lane_obs["plate"]))
    counts: dict[str, collections.Counter] = collections.defaultdict(
        collections.Counter
    )
    with open(hto_reads) as fh:
        for line in fh:
            bc, tag = line.rstrip("\n").split("\t")
            if bc in plate_of and tag in hto_ref:
                counts[bc][hto_ref[tag]] += 1
    rows = []
    for bc, tally in counts.items():
        top = tally.most_common(2)
        if len(top) == 2 and sum(tally.values()) >= min_reads:
            rows.append((plate_of[bc], tuple(sorted(name for name, _ in top))))
    calls = pd.DataFrame(rows, columns=["plate", "pair"])
    grouped = calls.groupby("plate")["pair"]
    pair = grouped.agg(lambda s: s.value_counts().index[0])
    meta = obs.groupby("plate")[["PlateGeneral", "Donor", "dosage"]].first()
    table = meta.join(
        pd.DataFrame(
            {
                "hto_a": pair.str[0],
                "hto_b": pair.str[1],
                "lane1_pair_purity": grouped.agg(
                    lambda s: s.value_counts(normalize=True).iloc[0]
                ).round(3),
                "lane1_cells_ge20_hto_reads": grouped.size(),
            }
        )
    )
    table = table.rename(
        columns={"PlateGeneral": "plate_set", "Donor": "donor", "dosage": "dose"}
    ).reset_index()
    if table[["hto_a", "hto_b"]].duplicated().any():
        raise SystemExit(
            "hashtag pairs are not unique across plates; inspect the input"
        )
    return table


def derive_celltag_map(obs: pd.DataFrame) -> pd.DataFrame:
    grouped = obs.groupby(["PlateGeneral", "Celltag"])
    table = grouped.agg(
        compound=("ct_label", lambda s: s.value_counts().index[0]),
        target=("target", "first"),
        well=("Well", "first"),
        donor=("Donor", "first"),
        authors_cells=("ct_label", "size"),
    ).reset_index()
    if (grouped["ct_label"].nunique() > 1).any():
        raise SystemExit("a (plate set, CellTag) maps to more than one compound")
    table["condition_class"] = (
        table["compound"]
        .map({"Vehicle": "vehicle_stim", "No stim": "unstimulated"})
        .fillna("compound")
    )
    table = table.rename(columns={"PlateGeneral": "plate_set", "Celltag": "celltag"})
    return table[
        [
            "plate_set",
            "celltag",
            "compound",
            "target",
            "condition_class",
            "well",
            "donor",
            "authors_cells",
        ]
    ].sort_values(["plate_set", "well"])


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--hto-reads",
        type=Path,
        required=True,
        help="TSV of cell barcode and first 15 bp of HTO R2",
    )
    parser.add_argument(
        "--hto-reference",
        type=Path,
        required=True,
        help="GSE309834_HTO_reference.csv.gz",
    )
    parser.add_argument(
        "--obs-tsv",
        type=Path,
        help="cached authors' obs table; read remotely when absent",
    )
    parser.add_argument(
        "--lane", default="DP_1", help="authors' library label matching --hto-reads"
    )
    parser.add_argument("--min-reads", type=int, default=20)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()

    if args.obs_tsv and args.obs_tsv.exists():
        obs = pd.read_csv(args.obs_tsv, sep="\t", index_col=0)
    else:
        obs = read_remote_obs(H5AD_URL)
        if args.obs_tsv:
            obs.to_csv(args.obs_tsv, sep="\t")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    pair_map = derive_pair_map(
        obs,
        args.hto_reads,
        read_hto_reference(args.hto_reference),
        args.lane,
        args.min_reads,
    )
    pair_map.to_csv(args.out_dir / "hto_pair_plate_map.tsv", sep="\t", index=False)
    derive_celltag_map(obs).to_csv(
        args.out_dir / "celltag_compound_map.tsv", sep="\t", index=False
    )


if __name__ == "__main__":
    main()
