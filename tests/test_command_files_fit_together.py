"""Files that one command writes must work as input of every command that reads them.

`count` hands its stages the binary fragment file, so a fault in how a command reads the text file that
`count` also writes for the user stays hidden there: up to 1.2.1 `analyze run` found no cell in the suite's own
`fragments.tsv.gz`, because its barcodes end in "-1" and the cell names of the packaged object do not.

The processing files of a tiny capture are written here as the processing stage writes them, with different
ATAC and RNA barcodes. The program then writes the rest itself: the text fragments (`atac-fragments`), the
packaged object and cell list (`package`) and the pooled fragments (`pool-fragments`). Every command that takes
`--fragments` or `--pooled-fragments` must find each fragment of the called cells in each of these files, with the
same tables, and every pair of cell list, count matrix and object must give the same cells. The files name cells
with and without "-1", as in a real run; nothing here edits a barcode the program wrote. usage: test_command_files_fit_together.py MULTIOMICS
"""
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import struct
import subprocess
import sys
import tempfile

# The commands of `multiomics analyze` that read fragments. A new one fails test_every_reader_is_covered until it
# is added here and to main().
READERS = {"run", "association"}
CHROMS = [("chr1", 400_000), ("chr2", 200_000)]
CELLS, EMPTY, GENES = 160, 60, 24
LIBRARIES = {"Antibody Capture": ["CD3", "CD4", "CD19", "IgG1_isotype"], "CRISPR Guide Capture": ["a1", "nt1", "nt2", "nt3"]}


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        with gzip.open(path, "wt") as f:
            f.write(text)
    else:
        path.write_text(text)
    return path


def write_mex(path, features, barcodes, entries):
    write(path / "features.tsv", "".join("\t".join(f) + "\n" for f in features))
    write(path / "barcodes.tsv", "".join(b + "\n" for b in barcodes))
    write(path / "matrix.mtx", f"%%MatrixMarket matrix coordinate integer general\n{len(features)} {len(barcodes)} {len(entries)}\n"
          + "".join(f"{i + 1} {j + 1} {v}\n" for (i, j), v in sorted(entries.items(), key=lambda e: (e[0][1], e[0][0]))))


def write_processing(root, seed):
    """The output of the processing stage for one capture; returns the number of fragments of its cells."""
    rng = random.Random(seed)
    names = set()
    while len(names) < 2 * (CELLS + EMPTY):
        names.add("".join(rng.choice("ACGT") for _ in range(16)))
    names = sorted(names)
    rng.shuffle(names)
    atac, rna = names[:CELLS + EMPTY], names[CELLS + EMPTY:]          # the two barcodes of each droplet
    write(root / "atac2gex.tsv", "".join(f"{a}\t{r}\n" for a, r in zip(atac, rna)))
    p = root / "processing"

    # RNA, antibody and guide counts. The feature matrix names droplets with the suffix, as STAR writes it.
    features = [(f"G{i}", f"G{i}", "Gene Expression") for i in range(GENES)]
    features += [(name, name, kind) for kind, members in LIBRARIES.items() for name in members]
    entries, calls = {}, []
    for j in range(CELLS + EMPTY):
        cell = j < CELLS
        for i in range(GENES):
            value = rng.randint(1, 12 if i % 2 == j % 2 else 4) if cell else rng.randint(0, 1)
            if value:
                entries[i, j] = value
        for i in range(4):
            entries[GENES + i, j] = rng.randint(20, 90) if cell and i % 2 == j % 2 else rng.randint(10, 25)
        if cell:
            guide = j % 4
            entries[GENES + 4 + guide, j] = rng.randint(5, 20)
            calls.append(f"{rna[j]}-1,1,{LIBRARIES['CRISPR Guide Capture'][guide]},ambient-fdr,0.01\n")
    suffixed = [r + "-1" for r in rna]
    write_mex(p / "outs/raw_feature_bc_matrix", features, suffixed, entries)
    write_mex(p / "Solo.out/GeneFull/filtered", features[:GENES], rna[:CELLS],
              {k: v for k, v in entries.items() if k[0] < GENES and k[1] < CELLS})
    write(p / "Solo.out/GeneFull/filtered/emptydrops_results.tsv", "barcode\tis_simple_cell\n"
          + "".join(f"{b}\t{int(j < CELLS)}\n" for j, b in enumerate(suffixed)))
    write(p / "outs/crispr_analysis/ambient_fdr/guide_fdr_calls_per_cell.csv",
          "cell_barcode,num_features,feature_call,caller,default_fdr\n" + "".join(calls))

    # Fragments around four open sites, in the order of the binary file: by chromosome, start and end.
    records, in_cells, metrics = [], 0, []
    sites = [(0, 60_000), (0, 150_000), (0, 290_000), (1, 90_000)]
    for j in range(CELLS + EMPTY):
        n = rng.randint(40, 80) if j < CELLS else rng.randint(1, 5)
        in_cells += n if j < CELLS else 0
        metrics.append(f"{rna[j]}\t{n}\t{n}\t{2 * n}\t1\n")
        key = sum("ACGT".index(b) << 2 * (15 - k) for k, b in enumerate(atac[j]))
        for _ in range(n):
            chrom, centre = sites[rng.choice([0, 1, 2, 3, j % 4])]
            start = centre + rng.randint(-400, 400)
            records.append((chrom, start, start + rng.choice([60, 90, 120, 200, 230, 380]), rng.randint(1, 3), key))
    records.sort()
    with open(p / "atac_fragments.bin", "wb") as f:
        f.write(struct.pack("<4sIIIIIQ", b"AEV1", 1, 24, 16, len(CHROMS), 0, len(records)))
        for r in records:
            f.write(struct.pack("<iiiIQ", *r))
    write(p / "atac_fragments.bin.chroms.tsv", "".join(f"{i}\t{name}\n" for i, (name, _) in enumerate(CHROMS)))
    write_mex(p / "atac/peak_mex", [("chr1:59600-60400", "chr1:59600-60400", "Peaks", "chr1", "59600", "60400")], suffixed[:CELLS],
              {(0, j): 1 + j % 3 for j in range(CELLS)})
    write(p / "atac/atac_metrics.tsv", "barcode\tatac_fragments\tatac_peak_region_fragments\tatac_peak_region_cutsites\tatac_peak_fraction\n" + "".join(metrics))
    return in_cells, len(records)


def main(exe, root):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")

    def call(*argv):
        p = subprocess.run([exe, *map(str, argv)], env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=300)
        assert p.returncode == 0, (" ".join(map(str, argv)), p.returncode, p.stderr[-3000:])
        return p.stdout + p.stderr

    def test_every_reader_is_covered():
        commands = re.findall(r"\(see --help-([a-z]+)\)", call("analyze", "--help"))
        assert READERS <= set(commands), commands
        found = {c for c in commands if re.search(r"--(pooled-)?fragments\b", call("analyze", "--help-" + c))}
        assert found == READERS, f"add to this test the commands that read fragments: {sorted(found ^ READERS)}"

    test_every_reader_is_covered()
    sizes = write(root / "chrom.sizes", "".join(f"{name}\t{length}\n" for name, length in CHROMS))
    gtf = write(root / "genes.gtf", "".join(
        f'{"chr1" if i < 16 else "chr2"}\ttest\t{kind}\t{60_000 + 9_000 * (i % 16)}\t{63_000 + 9_000 * (i % 16)}\t.\t{"+-"[i % 2]}\t.\t'
        f'gene_id "G{i}"; transcript_id "T{i}"; gene_name "G{i}"; gene_type "protein_coding";\n'
        for i in range(GENES) for kind in ("gene", "transcript", "exon")))
    guides = write(root / "guides.csv", "id,name,sequence,feature_type\n" + "".join(
        f"{g},{g},{'ACGT'[i] * 20},CRISPR Guide Capture\n" for i, g in enumerate(LIBRARIES["CRISPR Guide Capture"])))
    antibodies = write(root / "antibodies.csv", "id,name,sequence,feature_type\n" + "".join(
        f"{a},{a},{'ACGT'[i] * 15},Antibody Capture\n" for i, a in enumerate(LIBRARIES["Antibody Capture"])))
    design = write(root / "design.tsv", "guide_id\tsequence\ttarget\tnon_targeting\tanalysis_control_label\n" + "".join(
        f"{g}\t{'ACGT'[i] * 20}\t{'A' if g == 'a1' else g.upper()}\t{'false' if g == 'a1' else 'true'}\t{'' if g == 'a1' else 'NT'}\n"
        for i, g in enumerate(LIBRARIES["CRISPR Guide Capture"])))

    # Two captures; from here on the program writes every file.
    expected, files = {}, {}
    for seed, name in enumerate(("L1", "L2"), 1):
        d = root / name
        expected[name] = write_processing(d, seed)
        p, table, text = d / "processing", d / "atac2gex.tsv", d / "atac/fragments.tsv.gz"
        text.parent.mkdir()
        call("atac-fragments", "--sidecar", p / "atac_fragments.bin", "--barcode-translate", table, "--barcode-translate-from-first", "--out", text)
        assert Path(str(text) + ".tbi").is_file()
        plain = d / "without-index.tsv.gz"
        shutil.copy(text, plain)
        call("package", "--profile", "multifeature", "--processing", p, "--out-dir", d / "package", "--id", name,
             "--atac-peak-mex", p / "atac/peak_mex", "--atac-metrics", p / "atac/atac_metrics.tsv",
             "--library", f"guide=CRISPR Guide Capture={guides}", "--guide-to-target", design,
             "--library", f"protein=Antibody Capture={antibodies}")
        files[name] = {"binary": (p / "atac_fragments.bin", table), "text": (text, ""), "text without index": (plain, "")}
    pooled = root / "pooled/fragments.tsv.gz"
    call("pool-fragments", "--out", pooled, "--chrom-sizes", sizes, *(f"{n}={files[n]['text'][0]}" for n in files))

    common = ["--chrom-sizes", sizes, "--gtf", gtf, "--cell-filter", "none", "--doublets", "none", "--tile-matrix", "no", "--gene-activity", "none",
              "--atac-reduction", "none", "--joint", "none", "--cluster", "none", "--umap", "no", "--markers", "none", "--atac-markers", "none",
              "--peak-calling", "all-cells", "--peak-gsize", "600000", "--rna-n-pcs", "5", "--protein-n-pcs", "2", "--knn-k", "10",
              # the second reader of fragments; more lines than the file has, as the two formats order equal starts differently
              "--qc-nucleosome-signal", "signac", "--qc-nucleosome-lines", "1000000", "--seed", "1"]
    objects = {n: root / n / f"package/{n}.h5mu" for n in files}
    raw = {n: root / n / "processing/outs/raw_feature_bc_matrix" for n in files}

    def sheet(kind):
        rows = "".join("\t".join(map(str, (n, objects[n], *files[n][kind], raw[n]))) + "\n" for n in files)
        return write(root / f"sheet-{kind.replace(' ', '-')}.tsv", "sample\th5mu\tfragments\tbarcode_translate\tprotein_raw_mex\n" + rows)

    guide_table = write(root / "guides.tsv", "id\ttarget\tnon_targeting\na1\tA\t0\n" + "".join(f"nt{i}\tNT{i}\t1\n" for i in (1, 2, 3)))
    targets = write(root / "targets.tsv", "target\tkind\nA\tdiscovery\n" + "".join(f"NT{i}\tnegative\n" for i in (1, 2, 3)))
    guide_sites = write(root / "sites.tsv", "target\tchrom\tposition\nA\tchr1\t60000\n")

    def fragments(kind):
        path, table = files["L1"][kind]
        return ["--fragments", path] + (["--barcode-translate", table] if table else [])

    # Each case: how its command line is built from the kind of fragment file, and the captures it reads.
    cases = {
        "packaged object": (lambda k: ["run", "--input-h5mu", objects["L1"], "--protein-raw-mex", raw["L1"], *fragments(k), *common], ["L1"]),
        "count matrix": (lambda k: ["run", "--rna-mex", root / "L1/processing/Solo.out/GeneFull/filtered", *fragments(k), *common], ["L1"]),
        # The feature matrix of every droplet with the packaged cell list, and the object with a list of every droplet.
        "feature matrix and cell list": (lambda k: ["run", "--rna-mex", raw["L1"], "--cells", root / "L1/package/cells.tsv", *fragments(k), *common], ["L1"]),
        "object and droplet list": (lambda k: ["run", "--input-h5mu", objects["L1"], "--cells", root / "L1/processing/Solo.out/GeneFull/filtered/emptydrops_results.tsv",
                                               "--protein-raw-mex", raw["L1"], *fragments(k), *common], ["L1"]),
        "pooled captures": (lambda k: ["run", "--samples", sheet(k), "--pooled-fragments", pooled, *common], ["L1", "L2"]),
        "guide sites": (lambda k: ["association", "--input", objects["L1"], "--guides", guide_table, "--targets", targets, "--moi", "high",
                                   "--tests", "sites", "--guide-sites", guide_sites, "--chrom-sizes", sizes, *fragments(k)], ["L1"]),
    }

    def run(case, kind, threads):
        out = root / "runs" / f"{case} {kind} {threads}".replace(" ", "-")
        call("analyze", *cases[case][0](kind), "--threads", threads, "--out-dir", out)
        results = json.loads((out / "run_record.json").read_text())["results"]
        summary = results["fragments"]
        want = [sum(expected[n][i] for n in cases[case][1]) for i in (0, 1)]
        assert [summary["records_in_cells"], summary["records_total"]] == want, (case, kind, threads, summary, want)
        if "--protein-raw-mex" in cases[case][0](kind) or case == "pooled captures":      # the raw matrix names droplets with the suffix, the object without it
            assert results["protein"]["n_empty_droplets"] == EMPTY * len(cases[case][1]), (case, results["protein"])
        if (out / "tables/cells.tsv").is_file():
            header, *rows = (line.split("\t") for line in (out / "tables/cells.tsv").read_text().splitlines())
            signal = [float(row[header.index("atac_nucleosome_signal")]) for row in rows]
            assert len(signal) == CELLS * len(cases[case][1]) and all(math.isfinite(v) for v in signal), (case, kind, threads)
        # Every table and peak file, except those that hold run times.
        return summary["input_format"], {str(f.relative_to(out)): f.read_bytes() for f in sorted(out.rglob("*"))
                                         if f.is_file() and re.search(r"\.(tsv|bed|narrowPeak)(\.gz)?$", f.name) and "timing" not in f.name}

    # One thread streams a text file; more threads read an indexed one by chromosome.
    kinds = [("binary", 2), ("text", 2), ("text", 1), ("text without index", 2)]
    jobs = [(c, k, t) for c in cases for k, t in kinds]
    (root / "runs").mkdir()
    with ThreadPoolExecutor(4) as pool:
        done = dict(zip(jobs, pool.map(lambda j: run(*j), jobs)))
    formats = set()
    for case in cases:
        reference = done[case, "binary", 2][1]
        assert reference, case
        for kind, threads in kinds:
            read_as, tables = done[case, kind, threads]
            formats.add(read_as)
            assert tables.keys() == reference.keys(), (case, kind, tables.keys() ^ reference.keys())
            different = [name for name in reference if tables[name] != reference[name]]
            assert not different, (case, kind, threads, different)
    assert {"sidecar", "tsv-tabix", "tsv-stream"} <= formats, formats

    # The same cells and RNA counts whichever files name them.
    def rna(case):
        header, *rows = (line.split("\t") for line in done[case, "text", 2][1]["tables/cells.tsv"].decode().splitlines())
        return {row[0].split("-")[0]: row[header.index("rna_total_counts")] for row in rows}
    single = [c for c in cases if cases[c][0]("text")[0] == "run" and cases[c][1] == ["L1"]]
    assert len(single) == 4 and all(rna(c) == rna(single[0]) and len(rna(c)) == CELLS for c in single), single

    # Barcodes that do not match at all are reported as such: here the cells' names, given as if they were ATAC barcodes.
    p = subprocess.run([exe, "analyze", *map(str, cases["packaged object"][0]("text")), "--barcode-translate", str(files["L1"]["binary"][1]),
                        "--out-dir", str(root / "wrong")], env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=300)
    assert "belongs to a cell; compare its barcodes with the cell names" in p.stderr, p.stderr[-2000:]
    print(f"{len(jobs)} runs: {', '.join(cases)}; the suite's own files give the same cells and tables")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="multiomics-files-") as temporary:
        main(str(Path(sys.argv[1]).resolve()), Path(temporary))
