"""Check run --peak-fragment-weight through the public CLI on a constructed fragment file.

The file has a uniform background in which every 40th fragment is long and has a duplicate count
of 20 to 39, and 40 sites shared by many fragments with counts of 1 to 4. `once` (the default) must
give the peaks of the same fragments with every count set to 1; `duplicate-count` uses the counts.
"""
import gzip
import json
from pathlib import Path
import subprocess
import sys

import mudata as md
import numpy as np

exe, out = sys.argv[1], Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
md.set_options(pull_on_update=False)
rng = np.random.RandomState(7)
length = 5_000_000
cells = [f"cell{i}" for i in range(12)]
group = {c: "a" if i < 6 else "b" for i, c in enumerate(cells)}
rows = []
for i in range(6000):
    start = int(rng.randint(0, length - 1000))
    if i % 40 == 0:
        rows.append((start, start + 250 + int(rng.randint(100)), cells[rng.randint(12)], 20 + int(rng.randint(20))))
    else:
        rows.append((start, start + 80 + int(rng.randint(300)), cells[rng.randint(12)], 1))
for k in range(40):
    for i in range(25):
        start = 50000 + 100000 * k - 150 + int(rng.randint(200))
        rows.append((start, start + 100 + int(rng.randint(200)), cells[rng.randint(12)], 1 + int(rng.randint(4))))
rows.sort()


def write(path, ones):
    with gzip.open(path, "wt") as f:
        for start, end, cell, count in rows:
            f.write(f"chr1\t{start}\t{end}\t{cell}\t{1 if ones else count}\n")


write(out / "counted.tsv.gz", False)
write(out / "ones.tsv.gz", True)
(out / "cells.txt").write_text("\n".join(cells) + "\n")
(out / "chrom.sizes").write_text(f"chr1\t{length}\n")
(out / "genes.gtf").write_text(
    'chr1\ttest\tgene\t1000\t3000\t.\t+\t.\tgene_id "G1"; gene_name "G1"; gene_type "protein_coding";\n')
(out / "groups.tsv").write_text("".join(f"{c}\t{g}\n" for c, g in group.items()))
common = [exe, "run", "--cells", str(out / "cells.txt"), "--chrom-sizes", str(out / "chrom.sizes"),
          "--gtf", str(out / "genes.gtf"), "--cell-filter", "none", "--doublets", "none", "--tile-matrix", "no",
          "--gene-activity", "none", "--atac-reduction", "none", "--joint", "none", "--cluster", "none",
          "--umap", "no", "--markers", "none", "--atac-markers", "none", "--peak-gsize", str(length),
          "--peak-groups", "file:" + str(out / "groups.tsv"), "--threads", "2"]


def run(name, fragments, extra=()):
    dest = out / name
    subprocess.run(common + ["--fragments", str(out / fragments), "--out-dir", str(dest)] + list(extra),
                   check=True, capture_output=True)
    record = json.loads((dest / "run_record.json").read_text())
    return dest, record, md.read_h5mu(dest / "analysis.h5mu")


def peak_files(dest):
    return {name: (dest / name).read_bytes() for name in
            ["peaks/groups/a.narrowPeak", "peaks/groups/b.narrowPeak", "peaks/groups/a.summits.bed",
             "peaks/groups/b.summits.bed", "peaks/merged_peaks.bed", "tables/peaks.tsv"]}


def counts(m):
    return m["atac"].layers["counts"].toarray()


default, r_default, m_default = run("default", "counted.tsv.gz")
once, r_once, m_once = run("once", "counted.tsv.gz", ["--peak-fragment-weight", "once"])
ones, r_ones, m_ones = run("ones", "ones.tsv.gz")
ones_dup, r_ones_dup, m_ones_dup = run("ones_duplicate_count", "ones.tsv.gz", ["--peak-fragment-weight", "duplicate-count"])
dup, r_dup, m_dup = run("duplicate_count", "counted.tsv.gz", ["--peak-fragment-weight", "duplicate-count"])

# The default is once, and it is recorded in the parameters, the results and the object.
assert r_default["params"]["resolved"]["peak_fragment_weight"] == "once"
assert r_default["results"]["peaks"]["fragment_weight"] == "once"
assert "count of 1" in r_default["results"]["peaks"]["fragment_weight_definition"]
assert m_default["atac"].uns["peaks"]["fragment_weight"] == "once"
assert r_dup["params"]["resolved"]["peak_fragment_weight"] == "duplicate-count"
assert r_dup["results"]["peaks"]["fragment_weight"] == "duplicate-count"
assert "its duplicate count" in r_dup["results"]["peaks"]["fragment_weight_definition"]

# once: the peaks of the same fragments with every count set to 1, file for file, and the same matrix.
reference = peak_files(ones)
assert len(reference["peaks/merged_peaks.bed"].splitlines()) == 40
for dest in (default, once, ones_dup):
    assert peak_files(dest) == reference, dest
for m in (m_once, m_ones, m_ones_dup):
    assert list(m["atac"].var_names) == list(m_default["atac"].var_names)
    assert np.array_equal(counts(m), counts(m_default))

# duplicate-count: the single fragments with a high count are called as well.
with_counts = peak_files(dup)
n_dup = len(with_counts["peaks/merged_peaks.bed"].splitlines())
assert n_dup > 140, n_dup
assert with_counts["peaks/groups/a.narrowPeak"] != reference["peaks/groups/a.narrowPeak"]
called_once = {line.split(b"\t")[1] for line in reference["peaks/merged_peaks.bed"].splitlines()}
assert all(40000 < int(s) % 100000 < 60000 for s in called_once), "a peak away from the shared sites"

# Per group: fragments, the counts handed to the caller and the duplicate counts of those fragments.
for g in ("a", "b"):
    mine = [row for row in rows if group[row[2]] == g]
    n, total = len(mine), sum(row[3] for row in mine)
    assert total > n
    for record, handed, duplicates in ((r_default, n, total), (r_dup, total, total), (r_ones, n, n), (r_ones_dup, n, n)):
        x = record["results"]["peaks"]["groups"][g]
        assert (x["n_fragments"], x["pileup_count_sum"], x["duplicate_count_sum"]) == (n, handed, duplicates), (g, x)

# The peak matrix and the fragment QC do not use the option: under either value a fragment adds 1 to
# each peak that holds one of its two ends, whatever its duplicate count, and the duplicate fraction
# is computed from the counts.
for m in (m_default, m_dup):
    a = m["atac"]
    expected = np.zeros(a.shape)
    row_of = {c: i for i, c in enumerate(a.obs_names)}
    starts, ends = a.var["chromStart"].to_numpy(), a.var["chromEnd"].to_numpy()
    for start, end, cell, count in rows:
        hit = ((starts <= start) & (start < ends)) | ((starts <= end - 1) & (end - 1 < ends))
        expected[row_of[cell], hit] += 1
    assert expected.sum() > 1000
    assert np.array_equal(counts(m), expected)
for column in ("atac_n_fragment", "atac_n_reads", "atac_frac_dup", "atac_tsse"):
    assert np.array_equal(m_default.obs[column].to_numpy(), m_dup.obs[column].to_numpy()), column
    assert np.array_equal(m_default.obs[column].to_numpy(), m_once.obs[column].to_numpy()), column
assert int(m_default.obs["atac_n_fragment"].sum()) == len(rows)
assert int(m_default.obs["atac_n_reads"].sum()) == sum(row[3] for row in rows)
assert int(m_ones.obs["atac_n_reads"].sum()) == len(rows)

bad = subprocess.run(common + ["--fragments", str(out / "counted.tsv.gz"), "--out-dir", str(out / "invalid"),
                               "--peak-fragment-weight", "twice"], capture_output=True)
assert bad.returncode != 0 and b"unknown peak fragment weight" in bad.stderr
print("peak fragment weight checks passed")
