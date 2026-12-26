"""Constructed inputs of test_snapatac2_later_steps.py, shared with the script that wrote its reference files
(validation/snapatac2_compat/make_reference_later_steps.py).

The made-up fragment file of snapatac2_compat/ holds three groups of cells with their own open regions and no
doublet, and SnapATAC2's doublet step removes none of them. Here cells are added that ARE doublets: each has the
fragments of two cells of different groups, and the RNA counts of both. Nothing is drawn: the pairs follow from
the order of the cells.
"""
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

N_DOUBLETS = 10


def later_inputs(compat_dir, run_dir, n_genes, out_dir):
    """Writes out_dir/fragments.tsv.gz and returns (cells, counts, pairs): the input cells in order, their RNA
    counts (cells x n_genes) and, per added cell, the two cells it is made of."""
    compat_dir, run_dir, out_dir = Path(compat_dir), Path(run_dir), Path(out_dir)
    cells = (compat_dir / "input_cells.txt").read_text().split()
    group_of = dict(line.split("\t") for line in (compat_dir / "groups.tsv").read_text().splitlines()[1:])
    names = sorted(set(group_of.values()))
    members = {g: [c for c in cells if group_of.get(c) == g] for g in names}
    pairs = []
    for i in range(N_DOUBLETS):
        ga, gb = names[i % len(names)], names[(i + 1) % len(names)]
        pairs.append((f"d{i:02d}", members[ga][i], members[gb][-(i + 1)]))
    frag = pd.read_csv(compat_dir / "fragments.tsv.gz", sep="\t", header=None, names=["chrom", "start", "end", "barcode", "count"])
    order = {c: k for k, c in enumerate(pd.unique(frag["chrom"]))}
    added = []
    for name, a, b in pairs:
        part = frag[frag["barcode"].isin([a, b])].copy()
        part["barcode"] = name
        added.append(part)
    every = pd.concat([frag] + added, ignore_index=True)
    every["chrom_order"] = every["chrom"].map(order)
    every = every.sort_values(["chrom_order", "start", "end", "barcode"], kind="stable").drop(columns="chrom_order")
    out_dir.mkdir(parents=True, exist_ok=True)
    with gzip.GzipFile(out_dir / "fragments.tsv.gz", "wb", mtime=0) as f:
        f.write(every.to_csv(sep="\t", header=False, index=False).encode())
    # the added cells stand among the others in the input, not at its end
    all_cells = list(cells)
    for i, (name, _, _) in enumerate(pairs):
        all_cells.insert(4 + 7 * i, name)
    t = pd.read_csv(run_dir / "rna_counts.tsv", sep="\t")
    base = sparse.csr_matrix((t["value"].to_numpy(np.float32), (t["cell"].to_numpy(), t["gene"].to_numpy())),
                             shape=(len(cells), n_genes))
    at = {c: k for k, c in enumerate(cells)}
    made_of = {name: (a, b) for name, a, b in pairs}
    rows = []
    for c in all_cells:
        rows.append(base[at[made_of[c][0]]] + base[at[made_of[c][1]]] if c in made_of else base[at[c]])
    counts = sparse.vstack(rows).tocsr().astype(np.float32)
    counts.sort_indices()
    return all_cells, counts, pairs
