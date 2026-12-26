"""Check run --peak-compat signac and its single options through the public CLI.

The fragment file is constructed: a uniform background on chr1, 40 sites that many fragments of
both groups share (with several fragments starting at one position, in one cell and in different
cells), and a site on chrM. The group files Signac's SplitFragments would write (every row of a
group's cells, in file order) are written to the output directory as a.bed and b.bed. The
reference files in peak_compat_signac/ are the narrowPeak files of the original MACS3 3.0.3 on
those two files with the command of Signac's CallPeaks and the suite's threshold:

    macs3 callpeak -t a.bed -g 5000000 -f BED --nomodel --extsize 200 --shift -100 -n a --pvalue 1e-5

peak_compat_signac/feature_matrix.tsv is what Signac 1.15.0's FeatureMatrix counts in the joined
peaks for a second fragment file (the same rows plus fragments that span whole peaks or end at a
peak's first or last base); validation/peak_compat_signac/ has the script that wrote it.

The value itself sets CallPeaks' own defaults (group.by = NULL: one MACS call on the whole fragment
file, MACS's q 0.05, -g 2.7e9). peak_compat_signac/whole_file_peaks.narrowPeak is the narrowPeak file
of the original MACS3 3.0.3 on fragments.tsv.gz with the command CallPeaks builds for that call
(validation/peak_compat_signac/macs3_whole_file_reference.sh):

    macs3 callpeak -t fragments.tsv.gz -g 2.7e+09 -f BED --nomodel --extsize 200 --shift -100 -n all_fragments

The comparisons with the group files give the call per group and P 1e-5 beside the value (PER_GROUP).
"""
import gzip
import json
from pathlib import Path
import subprocess
import sys

import mudata as md
import numpy as np

exe, out = sys.argv[1], Path(sys.argv[2])
reference_dir = Path(__file__).resolve().parent / "peak_compat_signac"
out.mkdir(parents=True, exist_ok=True)
md.set_options(pull_on_update=False)
rng = np.random.RandomState(11)
length, mito_length = 5_000_000, 16_569
cells = [f"cell{i}" for i in range(12)]
group = {c: "a" if i < 6 else "b" for i, c in enumerate(cells)}
rows = []
for i in range(6000):
    start = int(rng.randint(0, length - 1000))
    rows.append(("chr1", start, start + 80 + int(rng.randint(300)), cells[rng.randint(12)], 1 + int(rng.randint(3))))
for k in range(40):
    centre = 50000 + 100000 * k
    for i in range(60):
        start = centre - 60 + int(rng.randint(120))
        rows.append(("chr1", start, start + 100 + int(rng.randint(200)), cells[rng.randint(12)], 1 + int(rng.randint(4))))
    # One position shared by fragments of every cell, with different ends.
    for c in cells:
        rows.append(("chr1", centre, centre + 90 + int(rng.randint(200)), c, 1))
for i in range(300):
    start = int(rng.randint(0, mito_length - 500))
    rows.append(("chrM", start, start + 60 + int(rng.randint(200)), cells[rng.randint(12)], 1))
for i in range(120):
    start = 8000 - 50 + int(rng.randint(100))
    rows.append(("chrM", start, start + 60 + int(rng.randint(200)), cells[rng.randint(12)], 1 + int(rng.randint(2))))
rows = sorted(set(rows))  # chr1 before chrM; then start, end, cell
assert len({r[:4] for r in rows}) == len(rows)


def write_fragments(path, table):
    with gzip.open(path, "wt") as f:
        for chrom, start, end, cell, count in table:
            f.write(f"{chrom}\t{start}\t{end}\t{cell}\t{count}\n")


# The same starts with other ends and counts, and every fragment once more in the next cell of its
# group: the same tags after the duplicate rule.
changed = []
for chrom, start, end, cell, count in rows:
    limit = length if chrom == "chr1" else mito_length
    changed.append((chrom, start, min(limit, end + 40), cell, count + 2))
    i = cells.index(cell)
    other = cells[(i + 1) % 6 + (0 if i < 6 else 6)]
    changed.append((chrom, start, min(limit, end + 75), other, 1))
changed = sorted(set(changed))

write_fragments(out / "fragments.tsv.gz", rows)
write_fragments(out / "changed.tsv.gz", changed)
for g in ("a", "b"):
    with open(out / f"{g}.bed", "w") as f:
        for chrom, start, end, cell, count in rows:
            if group[cell] == g:
                f.write(f"{chrom}\t{start}\t{end}\t{cell}\t{count}\n")
(out / "cells.txt").write_text("\n".join(cells) + "\n")
(out / "chrom.sizes").write_text(f"chr1\t{length}\nchrM\t{mito_length}\n")
(out / "genes.gtf").write_text(
    'chr1\ttest\tgene\t1000\t3000\t.\t+\t.\tgene_id "G1"; gene_name "G1"; gene_type "protein_coding";\n')
(out / "groups.tsv").write_text("".join(f"{c}\t{g}\n" for c, g in group.items()))
common = [exe, "run", "--cells", str(out / "cells.txt"), "--chrom-sizes", str(out / "chrom.sizes"),
          "--gtf", str(out / "genes.gtf"), "--cell-filter", "none", "--doublets", "none", "--tile-matrix", "no",
          "--gene-activity", "none", "--atac-reduction", "none", "--joint", "none", "--cluster", "none",
          "--umap", "no", "--markers", "none", "--atac-markers", "none", "--peak-gsize", str(length),
          "--peak-groups", "file:" + str(out / "groups.tsv"), "--threads", "2"]


# What the value set before it took CallPeaks' own defaults, as explicit options beside it: one call per group at
# the suite's P threshold (the group reference files were written for CallPeaks(group.by) with --pvalue 1e-5).
PER_GROUP = ["--peak-calling", "cluster", "--peak-pvalue", "1e-5"]


def run(name, extra=(), fragments="fragments.tsv.gz"):
    dest = out / name
    subprocess.run(common + ["--fragments", str(out / fragments), "--out-dir", str(dest)] + list(extra),
                   check=True, capture_output=True)
    record = json.loads((dest / "run_record.json").read_text())
    return dest, record, md.read_h5mu(dest / "analysis.h5mu")


def fails(name, extra, message):
    bad = subprocess.run(common + ["--fragments", str(out / "fragments.tsv.gz"), "--out-dir", str(out / name)]
                         + list(extra), capture_output=True)
    assert bad.returncode != 0 and message in bad.stderr, (name, bad.stderr[-300:])


def peak_files(dest):
    return {name: (dest / name).read_bytes() for name in
            ["peaks/groups/a.narrowPeak", "peaks/groups/b.narrowPeak", "peaks/groups/a.summits.bed",
             "peaks/groups/b.summits.bed", "peaks/merged_peaks.bed", "tables/peaks.tsv"]}


def intervals(path):
    return [(x[0], int(x[1]), int(x[2])) for x in (line.split("\t") for line in Path(path).read_text().splitlines())]


def union(*sets):
    """Intervals that overlap or touch become one, as GenomicRanges reduce does."""
    merged = []
    order = {"chr1": 0, "chrM": 1}
    for chrom, start, end in sorted((x for s in sets for x in s), key=lambda x: (order[x[0]], x[1], x[2])):
        if merged and merged[-1][0] == chrom and start <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], end)
        else:
            merged.append([chrom, start, end])
    return [tuple(x) for x in merged]


default, r_default, m_default = run("default")
none, r_none, _ = run("none", ["--peak-compat", "none"])
signac, r_signac, m_signac = run("signac", ["--peak-compat", "signac"] + PER_GROUP)
spelled, r_spelled, m_spelled = run("spelled_out", ["--peak-pileup", "shifted-tag", "--peak-merge", "union",
                                                    "--peak-mito-fragments", "include", "--peak-min-length", "0",
                                                    "--peak-max-gap", "0", "--peak-counting", "fragment", "--peak-matrix-order", "signac"])

# Without the option nothing changes, and the resolved values are recorded.
assert peak_files(default) == peak_files(none)
resolved = r_default["params"]["resolved"]
assert (resolved["peak_compat"], resolved["peak_pileup"], resolved["peak_merge"], resolved["peak_mito_fragments"]) == \
    ("none", "fragment", "fixed-width", "exclude")
assert (resolved["peak_min_length"], resolved["peak_max_gap"], resolved["peak_fragment_weight"]) == (200, 30, "once")
assert resolved["peak_counting"] == "paired-insertion"
assert "peak_compat_reference" not in resolved and "peak_compat_not_reproduced" not in resolved
assert "counting_definition" not in r_default["results"]["peak_matrix"]
peaks_default = r_default["results"]["peaks"]
assert peaks_default["pileup"] == "fragment" and peaks_default["merge_method"] == "fixed-width"
assert peaks_default["mitochondrial_fragments_excluded"] is True and "FRAG" in peaks_default["source"]
assert all(end - start == 501 for _, start, end in intervals(default / "peaks/merged_peaks.bed"))
assert not any(chrom == "chrM" for chrom, _, _ in intervals(default / "peaks/merged_peaks.bed"))

# --peak-compat signac sets six single options; giving them one by one is the same run.
resolved = r_signac["params"]["resolved"]
assert (resolved["peak_compat"], resolved["peak_pileup"], resolved["peak_merge"], resolved["peak_mito_fragments"]) == \
    ("signac", "shifted-tag", "union", "include")
assert (resolved["peak_min_length"], resolved["peak_max_gap"], resolved["peak_counting"]) == (0, 0, "fragment")
assert "FeatureMatrix" in resolved["peak_compat_reference"]
given = [x for x in resolved["peak_compat_not_reproduced"] if "this run was given" in x]
assert len(given) == 3 and any("--peak-calling cluster" in x for x in given) and any(x.startswith("gene activity") for x in given) \
    and any("--peak-pvalue" in x and str(length) in x for x in given), given
assert resolved["peak_calling"] == "cluster"
assert "FeatureMatrix" in r_signac["results"]["peak_matrix"]["counting_definition"]
assert (resolved["peak_pvalue"], resolved["peak_qvalue"], resolved["peak_genome_size"]) == (1e-5, 0, length)
assert r_spelled["params"]["resolved"]["peak_compat"] == "none"
assert peak_files(spelled) == peak_files(signac)
assert r_spelled["params"]["resolved"]["peak_counting"] == "fragment"
assert (m_spelled["atac"].layers["counts"] != m_signac["atac"].layers["counts"]).nnz == 0
peaks_signac = r_signac["results"]["peaks"]
assert peaks_signac["compat"] == "signac" and peaks_signac["pileup"] == "shifted-tag"
assert peaks_signac["merge_method"] == "union" and peaks_signac["mitochondrial_fragments_excluded"] is False
assert "-f BED --nomodel --shift -100 --extsize 200" in peaks_signac["source"]
assert "counted once" in peaks_signac["pileup_definition"] and "end coordinate is not used" in peaks_signac["pileup_definition"]
assert m_signac["atac"].uns["peaks"]["pileup"] == "shifted-tag"

# Per group: the narrowPeak file of the original MACS3 with Signac's command, byte for byte.
for g in ("a", "b"):
    expected = (reference_dir / f"{g}_peaks.narrowPeak").read_bytes()
    assert len(expected.splitlines()) >= 40
    assert (signac / f"peaks/groups/{g}.narrowPeak").read_bytes() == expected, g
    mine = [row for row in rows if group[row[3]] == g]
    x = peaks_signac["groups"][g]
    assert x["n_fragments"] == x["n_tags"] == len(mine)
    assert x["duplicate_count_sum"] == sum(row[4] for row in mine) > len(mine)
    positions = len({(row[0], row[1]) for row in mine})
    assert x["n_tags_after_duplicate_rule"] == positions < len(mine)
    tag_size = sum(row[2] - row[1] for row in mine[:10]) // 10
    assert (x["tag_size"], x["max_gap"], x["min_length"]) == (tag_size, tag_size, 200), x
    assert not (signac / f"peaks/tmp/{g}.tags.bed").exists()

# Merged peaks: the union of the two groups' intervals, the mitochondrial site included.
called = {g: intervals(signac / f"peaks/groups/{g}.narrowPeak") for g in ("a", "b")}
expected_union = union(called["a"], called["b"])
merged = intervals(signac / "peaks/merged_peaks.bed")
assert merged == expected_union
assert len(merged) < len(called["a"]) + len(called["b"])
assert any(chrom == "chrM" for chrom, _, _ in merged)
assert len({end - start for _, start, end in merged}) > 1
var = m_signac["atac"].var
assert list(var.index) == [f"{chrom}:{start}-{end}" for chrom, start, end in merged]
assert set(var["source_group"]) <= {"a", "b", "a,b"} and (var["source_group"] == "a,b").sum() >= 40

# The peak matrix. No fragment of this file spans a whole peak, so a fragment overlaps a peak exactly when one of
# its ends is inside it, and the two ways of counting give one matrix.
a = m_signac["atac"]
row_of = {c: i for i, c in enumerate(a.obs_names)}
chroms = np.array([chrom for chrom, _, _ in merged])
starts, ends = np.array([s for _, s, _ in merged]), np.array([e for _, _, e in merged])


def count_matrix(table, overlap):
    """1 per peak holding a fragment end, or (overlap) per peak sharing at least one base with the fragment."""
    x = np.zeros(a.shape)
    for chrom, start, end, cell, count in table:
        on = chroms == chrom
        if overlap:
            hit = on & (start < ends) & (end > starts)
        else:
            hit = on & (((starts <= start) & (start < ends)) | ((starts <= end - 1) & (end - 1 < ends)))
        x[row_of[cell], hit] += 1
    return x


expected = count_matrix(rows, False)
assert expected.sum() > 3000 and np.array_equal(expected, count_matrix(rows, True))
assert np.array_equal(a.layers["counts"].toarray(), expected)

# A second fragment file: the same rows, and at every peak of chr1 fragments that span the whole peak (no end
# inside it), that end one base before the peak or on its first base, and that start on its last base or one
# base after it. Counted into the joined peaks given as a BED file: --peak-compat signac counts as Signac's
# FeatureMatrix does (the reference file), the default counts fragment ends, and --peak-counting overrides.
spanning = list(rows)
for k, (chrom, start, end) in enumerate(merged):
    if chrom != "chr1":
        continue
    c1, c2, c3 = cells[k % 12], cells[(k + 5) % 12], cells[(k + 7) % 12]
    spanning += [(chrom, start - 150 - k, end + 120 + k, c1, 1), (chrom, start - 30, end + 40, c2, 2),
                 (chrom, start - 90, start, c3, 1), (chrom, start - 90, start + 1, c1, 1),
                 (chrom, end - 1, end + 80, c2, 1), (chrom, end, end + 80, c3, 1)]
spanning = sorted(set(spanning))
assert len({r[:4] for r in spanning}) == len(spanning)
write_fragments(out / "spanning.tsv.gz", spanning)
(out / "union_peaks.bed").write_text("".join(f"{chrom}\t{start}\t{end}\n" for chrom, start, end in merged))
by_ends, by_overlap = count_matrix(spanning, False), count_matrix(spanning, True)
n_chr1 = sum(1 for chrom, _, _ in merged if chrom == "chr1")
assert by_overlap.sum() - by_ends.sum() == 2 * n_chr1 and n_chr1 >= 40   # the two spanning fragments of each peak
reference = np.zeros(a.shape)
peak_of = {name: j for j, name in enumerate(var.index)}
for line in (reference_dir / "feature_matrix.tsv").read_text().splitlines()[2:]:
    peak, cell, count = line.split("\t")
    reference[row_of[cell], peak_of[peak]] = float(count)
assert np.array_equal(reference, by_overlap)      # Signac's FeatureMatrix: every peak a fragment overlaps
supplied = ["--peaks", str(out / "union_peaks.bed")]
_, r_fm, m_fm = run("spanning_signac", ["--peak-compat", "signac"] + supplied, fragments="spanning.tsv.gz")
assert list(m_fm["atac"].var.index) == list(var.index)
assert np.array_equal(m_fm["atac"].layers["counts"].toarray(), reference)
assert r_fm["results"]["peak_matrix"]["counting"] == "fragment"
_, r_ends, m_ends = run("spanning_default", supplied, fragments="spanning.tsv.gz")
assert np.array_equal(m_ends["atac"].layers["counts"].toarray(), by_ends)
_, r_over, m_over = run("spanning_signac_ends", ["--peak-compat", "signac", "--peak-counting", "paired-insertion"] + supplied,
                        fragments="spanning.tsv.gz")
assert np.array_equal(m_over["atac"].layers["counts"].toarray(), by_ends)
assert r_over["params"]["resolved"]["peak_counting"] == "paired-insertion"
assert any("another --peak-counting" in x for x in r_over["params"]["resolved"]["peak_compat_not_reproduced"])
_, _, m_frag = run("spanning_fragment_only", ["--peak-counting", "fragment"] + supplied, fragments="spanning.tsv.gz")
assert np.array_equal(m_frag["atac"].layers["counts"].toarray(), reference)

# One end of each fragment, and tags at one position counted once: other ends, other duplicate
# counts and a copy of every fragment in another cell of its group give the same per-group peaks.
gaps = ["--peak-compat", "signac", "--peak-max-gap", "150"] + PER_GROUP
fixed_gap, r_fixed_gap, _ = run("signac_gap150", gaps)
fixed_gap_changed, r_changed, _ = run("signac_gap150_changed", gaps, fragments="changed.tsv.gz")
assert r_fixed_gap["params"]["resolved"]["peak_max_gap"] == 150
for g in ("a", "b"):
    assert r_fixed_gap["results"]["peaks"]["groups"][g]["max_gap"] == 150
    assert r_changed["results"]["peaks"]["groups"][g]["n_tags"] == 2 * r_fixed_gap["results"]["peaks"]["groups"][g]["n_tags"]
    assert (r_changed["results"]["peaks"]["groups"][g]["n_tags_after_duplicate_rule"]
            == r_fixed_gap["results"]["peaks"]["groups"][g]["n_tags_after_duplicate_rule"])
    assert (fixed_gap / f"peaks/groups/{g}.narrowPeak").read_bytes() == \
        (fixed_gap_changed / f"peaks/groups/{g}.narrowPeak").read_bytes(), g
assert (fixed_gap / "peaks/merged_peaks.bed").read_bytes() == (fixed_gap_changed / "peaks/merged_peaks.bed").read_bytes()
# The fragment pile-up reads the ends and counts every fragment of every cell.
_, _, _ = run("default_changed", fragments="changed.tsv.gz")
assert (default / "peaks/groups/a.narrowPeak").read_bytes() != (out / "default_changed/peaks/groups/a.narrowPeak").read_bytes()

# Single options override the compatibility value.
no_mito, r_no_mito, _ = run("signac_no_mito", ["--peak-compat", "signac", "--peak-mito-fragments", "exclude"] + PER_GROUP)
assert r_no_mito["results"]["peaks"]["mitochondrial_fragments_excluded"] is True
assert not any(chrom == "chrM" for chrom, _, _ in intervals(no_mito / "peaks/merged_peaks.bed"))
for g in ("a", "b"):
    assert r_no_mito["results"]["peaks"]["groups"][g]["n_fragments"] == \
        sum(1 for row in rows if group[row[3]] == g and row[0] != "chrM")
fixed, r_fixed, _ = run("signac_fixed_width", ["--peak-compat", "signac", "--peak-merge", "fixed-width"] + PER_GROUP)
assert r_fixed["params"]["resolved"]["peak_merge"] == "fixed-width"
for g in ("a", "b"):
    assert (fixed / f"peaks/groups/{g}.narrowPeak").read_bytes() == (signac / f"peaks/groups/{g}.narrowPeak").read_bytes()
assert all(end - start == 501 or chrom == "chrM" for chrom, start, end in intervals(fixed / "peaks/merged_peaks.bed"))
tags_only, r_tags_only, _ = run("shifted_tag_only", ["--peak-pileup", "shifted-tag"])
resolved = r_tags_only["params"]["resolved"]
assert (resolved["peak_compat"], resolved["peak_merge"], resolved["peak_mito_fragments"]) == ("none", "fixed-width", "exclude")
assert all(r_tags_only["results"]["peaks"]["groups"][g]["max_gap"] == 30 for g in ("a", "b"))
union_only, r_union_only, _ = run("union_only", ["--peak-merge", "union"])
assert r_union_only["results"]["peaks"]["pileup"] == "fragment"
for g in ("a", "b"):
    assert (union_only / f"peaks/groups/{g}.narrowPeak").read_bytes() == (default / f"peaks/groups/{g}.narrowPeak").read_bytes()
assert intervals(union_only / "peaks/merged_peaks.bed") == union(intervals(default / "peaks/groups/a.narrowPeak"),
                                                                 intervals(default / "peaks/groups/b.narrowPeak"))

# ---- The value by itself: CallPeaks without groups. One call on every fragment of the file, whatever its barcode,
# at MACS's own threshold and Signac's genome size; the file of that call is the original MACS3's on the fragment
# file itself, byte for byte, and its intervals are the peak set.
def without(command, *options):
    return [x for i, x in enumerate(command) if x not in options and (i == 0 or command[i - 1] not in options)]


alone = without(common, "--peak-gsize", "--peak-groups", "--gene-activity")


def run_alone(name, extra=(), fragments="fragments.tsv.gz", cell_list=None):
    dest = out / name
    command = [str(cell_list) if cell_list is not None and i > 0 and alone[i - 1] == "--cells" else x for i, x in enumerate(alone)]
    subprocess.run(command + ["--fragments", str(out / fragments), "--out-dir", str(dest)] + list(extra), check=True, capture_output=True)
    return dest, json.loads((dest / "run_record.json").read_text()), md.read_h5mu(dest / "analysis.h5mu")


whole, r_whole, m_whole = run_alone("whole_file", ["--peak-compat", "signac"])
resolved = r_whole["params"]["resolved"]
assert (resolved["peak_calling"], resolved["peak_qvalue"], resolved["peak_genome_size"]) == ("all-fragments", 0.05, 2700000000)
assert (resolved["gene_activity_max_width"], resolved["gene_activity_counting"], resolved["gene_activity_upstream"]) == (500000, "fragment", 2000)
assert "group.by = NULL" in resolved["peak_compat_reference"] and "GeneActivity" in resolved["peak_compat_reference"]
assert not any("this run was given" in x for x in resolved["peak_compat_not_reproduced"])
whole_reference = (reference_dir / "whole_file_peaks.narrowPeak").read_bytes()
assert len(whole_reference.splitlines()) >= 40
assert (whole / "peaks/groups/all_fragments.narrowPeak").read_bytes() == whole_reference
x = r_whole["results"]["peaks"]
assert x["calling"] == "all-fragments" and x["calls"] == len(whole_reference.splitlines()) and x["threshold"] == "q 0.05"
assert x["calls_on_sequences_absent_from_chrom_sizes"] == 0 and "whatever its barcode" in x["groups_from"]
g = x["groups"]["all_fragments"]
assert g["n_tags"] == len(rows) and g["n_tags_after_duplicate_rule"] == len({(r[0], r[1]) for r in rows})
whole_calls = intervals(whole / "peaks/groups/all_fragments.narrowPeak")
assert intervals(whole / "peaks/merged_peaks.bed") == whole_calls and any(chrom == "chrM" for chrom, _, _ in whole_calls)
assert list(m_whole["atac"].var.index) == [f"{chrom}:{start}-{end}" for chrom, start, end in whole_calls]
assert not (whole / "peaks/tmp/all_fragments.tags.bed").exists()
assert whole_calls != merged                                   # another peak set than the groups' joined calls
# Every barcode of the file is read: with ten of the twelve cells given, and with every row once more under a barcode
# that is no cell (appended, so that the first rows of the file are the same), the call is the same; a call on
# the cells of the command (--peak-calling all-cells) is another.
(out / "ten_cells.txt").write_text("\n".join(cells[:10]) + "\n")       # a run needs ten cells
half, r_half, m_half = run_alone("whole_file_ten_cells", ["--peak-compat", "signac"], cell_list=out / "ten_cells.txt")
assert (half / "peaks/groups/all_fragments.narrowPeak").read_bytes() == whole_reference and m_half["atac"].n_obs == 10
write_fragments(out / "with_other.tsv.gz", rows + [(chrom, start, end, "not_a_cell", 1) for chrom, start, end, _, _ in rows])
other, r_other, _ = run_alone("whole_file_other_barcode", ["--peak-compat", "signac"], fragments="with_other.tsv.gz")
assert r_other["results"]["peaks"]["groups"]["all_fragments"]["n_tags"] == 2 * len(rows)
assert (other / "peaks/groups/all_fragments.narrowPeak").read_bytes() == whole_reference
cells_only, r_cells_only, _ = run_alone("ten_cells_all_cells", ["--peak-compat", "signac", "--peak-calling", "all-cells"],
                                        cell_list=out / "ten_cells.txt")
assert any("--peak-calling all-cells" in x for x in r_cells_only["params"]["resolved"]["peak_compat_not_reproduced"])
scores = lambda path: [line.split("\t")[:3] + line.split("\t")[4:] for line in Path(path).read_text().splitlines()]
assert scores(cells_only / "peaks/groups/all.narrowPeak") != scores(whole / "peaks/groups/all_fragments.narrowPeak")
# The single option by itself, and what it needs.
spelled_whole, r_spelled_whole, _ = run_alone("whole_file_spelled", [
    "--peak-calling", "all-fragments", "--peak-pileup", "shifted-tag", "--peak-mito-fragments", "include", "--peak-min-length", "0",
    "--peak-max-gap", "0", "--peak-merge", "union", "--peak-qvalue", "0.05", "--peak-gsize", "2700000000"])
assert r_spelled_whole["params"]["resolved"]["peak_compat"] == "none"
assert (spelled_whole / "peaks/groups/all_fragments.narrowPeak").read_bytes() == whole_reference
fails("bad_whole_pileup", ["--peak-calling", "all-fragments"], b"needs --peak-pileup shifted-tag")
fails("bad_whole_mito", ["--peak-compat", "signac", "--peak-mito-fragments", "exclude"], b"needs --peak-mito-fragments include")
fails("bad_compat", ["--peak-compat", "archr"], b"--peak-compat must be none, signac or snapatac2")
fails("bad_pileup", ["--peak-pileup", "ends"], b"unknown peak pile-up")
fails("bad_merge", ["--peak-merge", "reduce"], b"unknown peak merge")
fails("bad_mito", ["--peak-mito-fragments", "yes"], b"--peak-mito-fragments")
fails("bad_weight", ["--peak-compat", "signac", "--peak-fragment-weight", "duplicate-count"], b"duplicate count is not read")
fails("bad_gap", ["--peak-compat", "signac", "--peak-pileup", "fragment"], b"need --peak-pileup shifted-tag")
print("peak compat signac checks passed")

# Reverse the chromosome table without changing any fragments. Signac's imported caller
# rows, matrix columns and per-peak provenance must stay in the caller's order.
(out / "reversed.sizes").write_text(f"chrM\t{mito_length}\nchr1\t{length}\n")
ordered, ordered_record, ordered_m = run("signac_reversed_chrom_table",
    ["--peak-compat", "signac", "--chrom-sizes", str(out / "reversed.sizes")])
ordinary, ordinary_record, ordinary_m = run("signac_ordinary_chrom_table", ["--peak-compat", "signac"])
assert list(ordered_m["atac"].var_names) == list(ordinary_m["atac"].var_names)
assert (ordered / "peaks/merged_peaks.bed").read_bytes() == (ordinary / "peaks/merged_peaks.bed").read_bytes()
assert (ordered_m["atac"].layers["counts"] != ordinary_m["atac"].layers["counts"]).nnz == 0
assert list(ordered_m["atac"].var["source_group"]) == list(ordinary_m["atac"].var["source_group"])
assert np.array_equal(ordered_m["atac"].var["neglog10_pvalue"], ordinary_m["atac"].var["neglog10_pvalue"])
assert ordered_record["params"]["resolved"]["peak_matrix_order"] == "signac"
assert "Signac" in ordered_record["results"]["peak_matrix"]["column_order"]
# An explicit position value restores the chromosome-table order.
position, _, position_m = run("signac_explicit_position",
    ["--peak-compat", "signac", "--peak-matrix-order", "position", "--chrom-sizes", str(out / "reversed.sizes")])
assert position_m["atac"].var.iloc[0]["chrom"] == "chrM"
assert set(position_m["atac"].var_names) == set(ordered_m["atac"].var_names)

# A supplied three-column BED has no names and preserves its exact row order.
bed = out / "reverse_rows.bed"
bed.write_text("".join(f"{chrom}\t{start}\t{end}\n" for chrom,start,end in reversed(merged)))
_, _, bed_m = run("signac_supplied_reverse_rows", ["--peak-compat", "signac", "--peaks", str(bed)])
assert list(bed_m["atac"].var_names) == [f"{chrom}:{start}-{end}" for chrom,start,end in reversed(merged)]
