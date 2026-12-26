#!/usr/bin/env python
"""SnapATAC2's tl.motif_enrichment on the marker regions of one run of the Python reference chain, with the
sequences it scanned and what its scanner found, for the comparison with the library on identical sequences.

The call is the chain's: motifs = snap.read_motifs(MEME written by the chain from the suite's JASPAR file),
regions = the marker regions of the joint clusters (marker_regions(pvalue=0.01)), genome_fasta, every other
argument at its default (background None, hence the hypergeometric test against the union of the regions).

usage: export_motif_steps.py RUN_DIR OUT [steps] [max_regions]
  steps: comma list of sequences,scan,sites,enrichment (default all)
  max_regions: keep at most this many regions per group (the first ones), for small test inputs
Output:
  motifs.meme                       the chain's file
  regions.tsv                       group, region (the function's input, in the chain's order)
  sequences.tsv                     region, sequence as pyfaidx returns it (the distinct regions, sorted)
  bound.u8                          per motif, one bit per sequence (numpy.packbits): motif.with_nucl_prob().exists(seqs)
  sites.tsv                         motif index, sequence index, start, score of scanner.find(seq) (forward strand)
                                    for the first motifs and sequences
  motif_enrichment_GROUP.tsv        the function's result at full precision
  motif_steps.json
"""
import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import snapatac2 as snap
from pyfaidx import Fasta
from snapatac2._utils import fetch_seq

run = Path(sys.argv[1])
out = Path(sys.argv[2])
steps = set((sys.argv[3] if len(sys.argv) > 3 else "sequences,scan,sites,enrichment").split(","))
max_regions = int(sys.argv[4]) if len(sys.argv) > 4 else 0
out.mkdir(parents=True, exist_ok=True)
cfg = json.loads((run / "config.json").read_text())
recp = out / "motif_steps.json"
rec = json.loads(recp.read_text()) if recp.exists() else {}
rec.update({"run": str(run.name), "snapatac2": snap.__version__, "max_regions": max_regions})

meme = run / "reference" / "motifs.meme"
shutil.copyfile(meme, out / "motifs.meme")
motifs = snap.read_motifs(str(meme))
marker_sets = json.loads((run / "reference" / "marker_regions.json").read_text())
regions = {g: ps for g, ps in marker_sets["joint_leiden"].items() if len(ps) > 0}
if max_regions:
    regions = {g: ps[:max_regions] for g, ps in regions.items()}
pd.DataFrame([(g, p) for g, ps in regions.items() for p in ps], columns=["group", "region"]).to_csv(out / "regions.tsv", sep="\t", index=False)
all_regions = sorted(set(p for ps in regions.values() for p in ps))
rec["motifs"] = len(motifs)
rec["groups"] = {g: len(ps) for g, ps in regions.items()}
rec["distinct_regions"] = len(all_regions)

genome = Fasta(cfg["fasta"], one_based_attributes=False)
sequences = [fetch_seq(genome, r) for r in all_regions]
if "sequences" in steps:
    with open(out / "sequences.tsv", "w") as f:
        for r, s in zip(all_regions, sequences):
            f.write(f"{r}\t{s}\n")
    letters = {}
    for s in sequences:
        for c in set(s):
            letters[c] = letters.get(c, 0) + s.count(c)
    rec["sequence_letters"] = dict(sorted(letters.items()))
    rec["sequence_lengths"] = sorted(set(len(s) for s in sequences))

if "scan" in steps:
    t0 = time.time()
    bound = np.zeros((len(motifs), len(sequences)), dtype=bool)
    for i, m in enumerate(motifs):
        bound[i] = m.with_nucl_prob().exists(sequences)
    np.packbits(bound, axis=1).tofile(out / "bound.u8")
    (out / "motif_ids.txt").write_text("\n".join(m.id for m in motifs) + "\n")
    rec["scan"] = {"sites_found": int(bound.sum()), "motifs_without_a_site": int((bound.sum(1) == 0).sum()),
                   "motifs_in_every_sequence": int((bound.sum(1) == len(sequences)).sum()), "seconds": round(time.time() - t0, 1)}

if "sites" in steps:
    rows = []
    for i, m in enumerate(motifs[:60]):
        sc = m.with_nucl_prob()
        for j, s in enumerate(sequences[:150]):
            for pos, score in sc.find(s):
                rows.append((i, j, pos, score))
    pd.DataFrame(rows, columns=["motif", "sequence", "start", "score"]).to_csv(out / "sites.tsv", sep="\t", index=False, float_format="%.17g")
    rec["sites"] = len(rows)

if "enrichment" in steps:
    t0 = time.time()
    res = snap.tl.motif_enrichment(motifs=motifs, regions=regions, genome_fasta=cfg["fasta"])
    same = {}
    for g, df in res.items():
        t = df.to_pandas()
        t.to_csv(out / f"motif_enrichment_{g}.tsv", sep="\t", index=False, float_format="%.17g")
        chain = run / "export" / "07_motifs" / f"motif_enrichment_joint_leiden_{g}.tsv"
        if chain.exists() and not max_regions:
            c = pd.read_csv(chain, sep="\t", float_precision="round_trip")
            nine = pd.read_csv(pd.io.common.StringIO(t.to_csv(sep="\t", index=False, float_format="%.9g")), sep="\t", float_precision="round_trip")
            same[g] = bool(list(c["id"]) == list(nine["id"]) and np.array_equal(c["log2(fold change)"].to_numpy(), nine["log2(fold change)"].to_numpy())
                           and np.array_equal(c["p-value"].to_numpy(), nine["p-value"].to_numpy())
                           and np.array_equal(c["adjusted p-value"].to_numpy(), nine["adjusted p-value"].to_numpy()))
    rec["enrichment"] = {"groups": len(res), "equal_to_the_chain_export_at_nine_digits": same, "seconds": round(time.time() - t0, 1)}
recp.write_text(json.dumps(rec, indent=1) + "\n")
print(json.dumps(rec)[:1500])
