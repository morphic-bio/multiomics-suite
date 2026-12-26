"""Check run --qc-compat signac and its single options --qc-fragment-count, --qc-tsse and
--qc-nucleosome-signal through the public CLI.

The fragments and the annotation are constructed: eight genes on chr1, chr2 and chrM (two with one
TSS, two with TSSs 300 bp apart, one that is not protein coding, one on chrM), 30 cells with
fragments at random positions and around the TSSs, fragments whose start or end lies on each edge
of the windows Signac counts in, fragments of 146, 147, 148, 293, 294 and 295 bp, mitochondrial
fragments, a cell without fragments under 147 bp, a cell without fragments and a cell without
fragment ends in the flank windows. qc_compat/signac_qc.tsv is what Signac 1.15.0 returns for
them (CountFragments, NucleosomeSignal(n = NULL), TSSEnrichment(fast = TRUE));
validation/qc_compat/ has the script that wrote it.

The value also sets NucleosomeSignal's own number of lines (--qc-nucleosome-lines cells:5000), which is
above the lines of this file, so the comparison with the reference file is unchanged; the limit itself
is checked against the first lines of the file.
"""
import gzip
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd

exe, out = sys.argv[1], Path(sys.argv[2])
ref = Path(__file__).resolve().parent / "qc_compat"
out.mkdir(parents=True, exist_ok=True)
rng = np.random.RandomState(5)
sizes = {"chr1": 200_000, "chr2": 100_000, "chrM": 16_569}
# name, chromosome, 1-based start, end, strand, type
genes = [("G1", "chr1", 10_000, 14_000, "+", "protein_coding"), ("G2", "chr1", 30_000, 40_000, "-", "protein_coding"),
         ("G3", "chr1", 40_300, 45_000, "+", "protein_coding"), ("G4", "chr1", 40_300, 47_000, "+", "protein_coding"),
         ("G5", "chr1", 80_000, 82_000, "+", "lncRNA"), ("G6", "chr2", 20_000, 25_000, "-", "protein_coding"),
         ("G7", "chrM", 3_000, 4_000, "+", "protein_coding"), ("G8", "chr2", 60_000, 61_000, "+", "protein_coding")]
with open(out / "genes.gtf", "w") as f:
    for name, chrom, start, end, strand, kind in genes:
        attr = f'gene_id "{name}"; gene_name "{name}"; gene_biotype "{kind}"; gene_type "{kind}";'
        f.write(f"{chrom}\ttest\tgene\t{start}\t{end}\t.\t{strand}\t.\t{attr}\n")
        f.write(f'{chrom}\ttest\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t{attr} transcript_id "{name}.1";\n')
        f.write(f'{chrom}\ttest\texon\t{start}\t{start + 200}\t.\t{strand}\t.\t{attr} transcript_id "{name}.1";\n')
(out / "chrom.sizes").write_text("".join(f"{c}\t{n}\n" for c, n in sizes.items()))
cells = [f"cell{i}" for i in range(30)]
(out / "cells.txt").write_text("\n".join(cells) + "\n")
# One TSS per protein-coding gene off chrM, 1-based: the start on +, the end on -.
tss = [(chrom, start if strand == "+" else end) for _, chrom, start, end, strand, kind in genes
       if kind == "protein_coding" and chrom != "chrM"]
assert len(tss) == 6 and tss.count(("chr1", 40_300)) == 2

rows = set()
lengths = [40, 60, 90, 120, 146, 147, 148, 200, 250, 293, 294, 295, 400, 600]
for i, cell in enumerate(cells[:27]):
    for _ in range(150 + 10 * i):                      # background, both nuclear chromosomes
        chrom = "chr1" if rng.randint(3) else "chr2"
        start = int(rng.randint(100, sizes[chrom] - 1000))
        rows.add((chrom, start, start + lengths[rng.randint(len(lengths))], cell))
    for chrom, t in tss:                               # around the TSSs, fewer for later cells
        for _ in range(max(2, 40 - 3 * (i % 13))):
            start = t - 700 + int(rng.randint(1300))
            rows.add((chrom, start, start + 30 + int(rng.randint(250)), cell))
    for _ in range(5 * (i % 7)):                        # mitochondrial fragments
        start = int(rng.randint(0, 16_000))
        rows.add(("chrM", start, start + lengths[rng.randint(len(lengths))], cell))
# Every edge of the windows, for every TSS, in cells 0 to 5: starts and ends one step inside and outside.
for k, (chrom, t) in enumerate(tss):
    cell = cells[k]
    for s in (t - 500, t - 499, t - 498, t + 498, t + 499, t + 500, t - 999, t - 998, t - 902, t - 901,
              t + 902, t + 903, t + 999, t + 1000):
        rows.add((chrom, s, s + 50, cell))
    for e in (t - 499, t - 498, t + 501, t + 502, t + 503, t - 999, t - 998, t - 899, t - 898,
              t + 902, t + 903, t + 1002, t + 1003):
        rows.add((chrom, e - 60, e, cell))
    # fragments of one or two bases at the upper edges: the end is inside the counted offsets, and the fragment
    # is read only when it overlaps the window
    for s, e in ((t + 499, t + 501), (t + 500, t + 502), (t - 902, t - 900), (t - 901, t - 899),
                 (t + 999, t + 1001), (t + 1000, t + 1002)):
        rows.add((chrom, s, e, cell))
# cell27: no fragment under 147 bp. cell28: no fragments. cell29: ends around TSSs, none in the flank windows.
for _ in range(120):
    start = int(rng.randint(100, 150_000))
    rows.add(("chr1", start, start + [147, 200, 294, 400][rng.randint(4)], cells[27]))
for chrom, t in tss:
    for d in range(-200, 200, 7):
        rows.add((chrom, t + d, t + d + 100, cells[29]))
order = {"chr1": 0, "chr2": 1, "chrM": 2}
rows = sorted(rows, key=lambda r: (order[r[0]], r[1], r[2], r[3]))
with gzip.open(out / "fragments.tsv.gz", "wt") as f:
    for chrom, start, end, cell in rows:
        f.write(f"{chrom}\t{start}\t{end}\t{cell}\t1\n")


def signac_rules():
    """The three metrics by the rules of METHODS.md, written out for every fragment and TSS."""
    n = len(cells)
    index = {c: i for i, c in enumerate(cells)}
    total, free, mono, centre, flank = (np.zeros(n) for _ in range(5))
    for chrom, s, e, cell in rows:
        i = index[cell]
        total[i] += 1
        free[i] += e - s < 147
        mono[i] += 147 < e - s < 294
        for tc, t in tss:
            if tc != chrom:
                continue
            for rs, w, acc in ((t - 500, 1001, centre), (t - 1000, 100, flank), (t + 901, 100, flank)):
                if not (s <= rs + w - 2 and e >= rs):      # the fragment overlaps the window [rs, rs + w - 1]
                    continue
                acc[i] += 0 < s - (rs + 1) <= w
                acc[i] += 0 < e - (rs + 1) <= w
    with np.errstate(divide="ignore", invalid="ignore"):
        signal = mono / free
        flank_mean = flank / 200
        flank_mean[flank == 0] = (flank / 200).mean()
        norm = centre / flank_mean
    norm[np.isnan(norm)] = 0
    return total, signal, norm / 1001, centre, flank, mono, free


def suite_rules():
    """The default metrics: non-mitochondrial fragments; 147 <= length <= 294 over length < 147 without chrM."""
    n = len(cells)
    index = {c: i for i, c in enumerate(cells)}
    total, free, mono = (np.zeros(n) for _ in range(3))
    for chrom, s, e, cell in rows:
        if chrom == "chrM":
            continue
        i = index[cell]
        total[i] += 1
        free[i] += e - s < 147
        mono[i] += 147 <= e - s <= 294
    return total, np.where(free > 0, mono / np.maximum(free, 1), 0)


common = [exe, "run", "--cells", str(out / "cells.txt"), "--fragments", str(out / "fragments.tsv.gz"),
          "--chrom-sizes", str(out / "chrom.sizes"), "--gtf", str(out / "genes.gtf"), "--doublets", "none",
          "--tile-matrix", "no", "--gene-activity", "none", "--peak-calling", "none", "--joint", "none",
          "--cluster", "none", "--umap", "no", "--markers", "none", "--atac-markers", "none", "--threads", "2"]
# Thresholds at which Signac's metrics remove cells by each criterion, and looser ones for the default metrics
# (a run stops when fewer than ten cells pass).
strict = ["--min-atac-fragments", "330", "--min-tsse", "2.5", "--max-nucleosome-signal", "1.05"]
loose = ["--min-atac-fragments", "300", "--min-tsse", "1", "--max-nucleosome-signal", "1.3"]
unfiltered = ["--cell-filter", "none"]


def run(name, extra=(), ok=True):
    p = subprocess.run(common + ["--out-dir", str(out / name)] + list(extra), capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (name, p.stderr[-2000:])
    if not ok:
        return p.stderr
    record = json.loads((out / name / "run_record.json").read_text())
    table = pd.read_csv(out / name / "tables/cells_before_qc.tsv", sep="\t").set_index("barcode").loc[cells]
    return record, table


def value(text):
    return math.nan if text in ("NA", "NaN") else float(text)


signac = pd.read_csv(ref / "signac_qc.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False).set_index("cell").loc[cells]
r_count = signac["fragment_count"].astype(float).to_numpy()
r_signal = np.array([value(x) for x in signac["nucleosome_signal"]])
r_tsse = np.array([value(x) for x in signac["tss_enrichment"]])
total, signal, tsse, centre, flank, mono, free = signac_rules()
# The rules written out above are Signac's: its values for these fragments, cell by cell.
assert np.array_equal(total, r_count)
assert np.array_equal(np.isnan(signal), np.isnan(r_signal)) and np.isnan(r_signal).sum() == 1          # cell28
assert np.array_equal(np.isinf(signal), np.isinf(r_signal)) and np.isinf(r_signal).sum() == 1          # cell27
finite = np.isfinite(r_signal)
assert np.allclose(signal[finite], r_signal[finite], rtol=1e-14, atol=0)
assert np.allclose(tsse, r_tsse, rtol=1e-13, atol=0) and flank[29] == 0 and tsse[29] > 0 and tsse[28] == 0
assert np.array_equal(signac["mononucleosomal"].astype(float).to_numpy(), mono)
assert np.array_equal(signac["nucleosome_free"].astype(float).to_numpy(), free)

# ---- Defaults: the suite's definitions, and no new entry in the record.
r_default, t_default = run("default", loose)
resolved = r_default["params"]["resolved"]
for key in ("qc_compat", "qc_fragment_count", "qc_tsse", "qc_nucleosome_signal", "qc_compat_reference", "qc_compat_not_reproduced"):
    assert key not in resolved, key
assert "n_gene_tss" not in r_default["results"]["atac_qc"]
s_total, s_signal = suite_rules()
assert np.array_equal(t_default["atac_n_fragment"].to_numpy(), s_total)
assert np.allclose(t_default["atac_nucleosome_signal"].to_numpy(), s_signal, rtol=1e-6)
assert not np.array_equal(s_total, total) and np.isfinite(t_default["atac_nucleosome_signal"]).all()

# ---- The compatibility value: Signac's three metrics in the columns, and its decisions at each threshold.
r_compat, t_compat = run("compat", ["--qc-compat", "signac"] + strict)
resolved = resolved_compat = r_compat["params"]["resolved"]
assert (resolved["qc_compat"], resolved["qc_fragment_count"], resolved["qc_tsse"], resolved["qc_nucleosome_signal"]) == \
    ("signac", "all", "signac", "signac")
assert "TSSEnrichment(fast = TRUE)" in resolved["qc_compat_reference"]
assert not any("this run was given" in x for x in resolved["qc_compat_not_reproduced"])
assert r_compat["results"]["atac_qc"]["n_gene_tss"] == 6
definitions = r_compat["results"]["atac_qc"]["definitions"]
assert "CountFragments" in definitions["n_fragment"] and "TSSEnrichment" in definitions["tsse"] and "NucleosomeSignal" in definitions["nucleosome_signal"]
assert np.array_equal(t_compat["atac_n_fragment"].to_numpy(), r_count)
got = t_compat["atac_nucleosome_signal"].to_numpy(dtype=float)
assert np.array_equal(np.isnan(got), np.isnan(r_signal)) and np.array_equal(np.isinf(got), np.isinf(r_signal))
assert np.allclose(got[finite], r_signal[finite], rtol=1e-6, atol=0)                                    # as printed
assert np.allclose(t_compat["atac_tsse"].to_numpy(), r_tsse, rtol=1e-6, atol=1e-9)
assert np.array_equal(t_compat["atac_tss_center_insertions"].to_numpy(), centre)
assert np.array_equal(t_compat["atac_tss_flank_insertions"].to_numpy(), flank)
# decisions, cell by cell, as R decides them (a missing value fails)
fails = {"count": r_count < 330, "tsse": r_tsse < 2.5, "signal": ~np.where(np.isfinite(r_signal), r_signal <= 1.05, False)}
keep_r = ~(fails["count"] | fails["tsse"] | fails["signal"])
assert all(x.sum() >= 4 for x in fails.values()) and fails["signal"][27] and fails["signal"][28]
assert np.array_equal(t_compat["pass_qc"].to_numpy(dtype=bool), keep_r)
removed = r_compat["results"]["cell_filter"]["removed_by"]
assert removed["min_atac_fragments"] == int(fails["count"].sum())
assert removed["min_tsse"] == int((fails["tsse"] & ~fails["count"]).sum())
assert removed["max_nucleosome_signal"] == int((fails["signal"] & ~fails["count"] & ~fails["tsse"]).sum())
assert 10 <= keep_r.sum() < len(cells) - 4
assert r_compat["results"]["cell_filter"]["n_after"] == int(keep_r.sum())
# the default metrics decide other cells at the same thresholds
by_default = (t_default["atac_n_fragment"] >= 330) & (t_default["atac_tsse"] >= 2.5) & (t_default["atac_nucleosome_signal"] <= 1.05)
assert not np.array_equal(by_default.to_numpy(), keep_r)
assert t_default["pass_qc"].sum() >= 10

# ---- Each single option by itself, and an option overriding the value.
_, t_count = run("count_all", ["--qc-fragment-count", "all"] + unfiltered)
assert np.array_equal(t_count["atac_n_fragment"].to_numpy(), r_count)
assert np.array_equal(t_count["atac_tsse"].to_numpy(), t_default["atac_tsse"].to_numpy())
r_one, t_one = run("tsse_signac", ["--qc-tsse", "signac"] + unfiltered)
assert r_one["params"]["resolved"]["qc_compat"] == "none" and "qc_compat_reference" not in r_one["params"]["resolved"]
assert np.array_equal(t_one["atac_tsse"].to_numpy(), t_compat["atac_tsse"].to_numpy())
assert np.array_equal(t_one["atac_n_fragment"].to_numpy(), s_total)
_, t_nuc = run("nucleosome_signac", ["--qc-nucleosome-signal", "signac"] + unfiltered)
assert np.array_equal(np.isnan(t_nuc["atac_nucleosome_signal"].to_numpy(dtype=float)), np.isnan(r_signal))
r_over, t_over = run("override", ["--qc-compat", "signac", "--qc-tsse", "suite"] + unfiltered)
assert r_over["params"]["resolved"]["qc_tsse"] == "suite"
assert any("--qc-tsse suite" in x for x in r_over["params"]["resolved"]["qc_compat_not_reproduced"])
assert np.array_equal(t_over["atac_tsse"].to_numpy(), t_default["atac_tsse"].to_numpy())
assert np.array_equal(t_over["atac_n_fragment"].to_numpy(), r_count)
run("spelled", ["--qc-fragment-count", "all", "--qc-tsse", "signac", "--qc-nucleosome-signal", "signac"] + strict)
assert (out / "spelled/tables/cells_before_qc.tsv").read_bytes() == (out / "compat/tables/cells_before_qc.tsv").read_bytes()

# ---- The lines the nucleosome signal reads. NucleosomeSignal's default is n = ncol(object) * 5000 lines of the
# fragment file, which the value sets (cells:5000): 150,000 here, more than the file holds, so every line is read
# and the values are those of the reference file (written with n = NULL). With a limit below the file's lines the
# first lines of the file count, whatever their barcode (the rule is that of Signac's reader, established on
# constructed files; the unit case fragment_lines_as_signac_reads_them holds what it returned).
assert resolved_compat["qc_nucleosome_lines"] == "cells:5000"
lines = r_compat["results"]["atac_qc"]["nucleosome_signal_lines"]
assert (lines["limit"], lines["lines_read"], lines["input_ended_within_the_limit"]) == (150000, len(rows), True)
assert "qc_nucleosome_lines" not in r_default["params"]["resolved"] and "nucleosome_signal_lines" not in r_default["results"]["atac_qc"]


def first_lines(n):
    mono_n, free_n = np.zeros(len(cells)), np.zeros(len(cells))
    for chrom, s_, e_, cell in rows[:n]:
        length = e_ - s_
        if length < 147:
            free_n[cells.index(cell)] += 1
        elif 147 < length < 294:
            mono_n[cells.index(cell)] += 1
    with np.errstate(divide="ignore", invalid="ignore"):
        return mono_n / free_n


def same_signal(table, expected):
    got = table["atac_nucleosome_signal"].to_numpy(dtype=float)
    assert np.array_equal(np.isnan(got), np.isnan(expected)) and np.array_equal(np.isinf(got), np.isinf(expected))
    ok = np.isfinite(expected)
    assert np.allclose(got[ok], expected[ok], rtol=1e-7, atol=0)          # the table prints eight digits


third = len(rows) // 3
r_lines, t_lines = run("lines", ["--qc-nucleosome-signal", "signac", "--qc-nucleosome-lines", str(third)] + unfiltered)
same_signal(t_lines, first_lines(third))
assert not np.allclose(np.nan_to_num(first_lines(third), posinf=-1), np.nan_to_num(r_signal, posinf=-1))      # another signal than from every line
lines = r_lines["results"]["atac_qc"]["nucleosome_signal_lines"]
assert (lines["limit"], lines["lines_read"], lines["input_ended_within_the_limit"]) == (third, third, False)
assert lines["cells_without_a_line_among_them"] == int(sum(1 for c in cells if not any(r[3] == c for r in rows[:third])))
assert r_lines["params"]["resolved"]["qc_nucleosome_lines"] == str(third) and r_lines["params"]["resolved"]["qc_compat"] == "none"
per_cell = third // len(cells)
r_per, t_per = run("lines_per_cell", ["--qc-compat", "signac", "--qc-nucleosome-lines", f"cells:{per_cell}"] + unfiltered)
same_signal(t_per, first_lines(per_cell * len(cells)))
assert any("--qc-nucleosome-lines cells:" in x for x in r_per["params"]["resolved"]["qc_compat_not_reproduced"])
r_all, t_all = run("lines_all", ["--qc-compat", "signac", "--qc-nucleosome-lines", "all"] + unfiltered)
same_signal(t_all, r_signal)
assert "nucleosome_signal_lines" not in r_all["results"]["atac_qc"] and any("n = NULL" in x for x in r_all["params"]["resolved"]["qc_compat_not_reproduced"])
# A plain-text copy of the file with two comment lines first: comment lines are not counted.
with gzip.open(out / "fragments.tsv.gz", "rt") as f:
    (out / "fragments_header.tsv").write_text("# id=test\n# two comment lines\n" + f.read())
header = [str(out / "fragments_header.tsv") if i > 0 and common[i - 1] == "--fragments" else x for i, x in enumerate(common)]
p = subprocess.run(header + ["--out-dir", str(out / "lines_header"), "--qc-nucleosome-signal", "signac", "--qc-nucleosome-lines", str(third)] + unfiltered,
                   capture_output=True, text=True)
assert p.returncode == 0, p.stderr[-2000:]
same_signal(pd.read_csv(out / "lines_header/tables/cells_before_qc.tsv", sep="\t").set_index("barcode").loc[cells], first_lines(third))
assert "needs --qc-nucleosome-signal signac" in run("bad_lines", ["--qc-nucleosome-lines", "100"], ok=False)
assert "--qc-nucleosome-lines must be all" in run("bad_lines_zero", ["--qc-nucleosome-signal", "signac", "--qc-nucleosome-lines", "cells:0"], ok=False)
assert "--qc-compat must be none, signac or snapatac2" in run("bad_compat", ["--qc-compat", "archr"], ok=False)
assert "invalid value for --qc-tsse" in run("bad_tsse", ["--qc-tsse", "fast"], ok=False)
assert "invalid value for --qc-fragment-count" in run("bad_count", ["--qc-fragment-count", "mito"], ok=False)
print("qc compat checks passed;", int(keep_r.sum()), "of", len(cells), "cells kept as R keeps them")
