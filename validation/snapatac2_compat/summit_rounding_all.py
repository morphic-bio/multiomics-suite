#!/usr/bin/env python
"""Every per-group call of one run whose summit differs between SnapATAC2 (MACS3) and the library (RapidMACS):
the pile-up of the region is rebuilt from the fragment file as in summit_rounding_check.py, and the maxima of
the smoothed signal are computed three ways:
  numpy   MACS3's own routine (coefficients from numpy.linalg.pinv, numpy.convolve, 16 decimals);
  terms   the coefficients k / sum(k^2), the terms added one by one in ascending k (RapidMACS's evaluation);
  pairs   the same coefficients with the terms paired, sum over k of (k / sum(k^2)) * (x[i+k] - x[i-k]), so that
          a signal that is symmetric about a base gives exactly 0 there.
For each region the script says whether the summits each side reported are among the maxima of `numpy` and of
`terms`, and whether `pairs` gives the same maxima as `numpy`.

usage: summit_rounding_all.py FRAGMENTS.tsv.gz RUN_DIR PROBE_DIR OUT.tsv
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from MACS3.Signal.SignalProcessing import maxima

frag, run, probe, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
groups = pd.read_csv(run / "export" / "03_peaks" / "peak_groups.tsv", sep="\t", dtype=str)
window = 201
half = 100
denom = float(sum(j * j for j in range(-half, half + 1)))
coef = np.array([k / denom for k in range(-half, half + 1)])
key = ["chrom", "start", "end", "peak"]
rows = []
for f in sorted((run / "export" / "03_peaks" / "macs3").glob("group_*.tsv")):
    g = f.stem.split("_", 1)[1]
    r = pd.read_csv(f, sep="\t", float_precision="round_trip")
    s = pd.read_csv(probe / "macs3" / f.name, sep="\t", float_precision="round_trip")
    m = s.merge(r, on=key, how="outer", indicator=True)
    regions = m.loc[m["_merge"] != "both", ["chrom", "start", "end"]].drop_duplicates()
    cells = set(groups.loc[groups["cluster"] == g, "barcode"])
    for chrom, start, end in regions.itertuples(index=False):
        start, end = int(start), int(end)
        text = subprocess.run(["tabix", frag, f"{chrom}:{max(start - 70000, 1)}-{end + 200}"], capture_output=True, text=True, check=True).stdout
        pile = np.zeros(end - start, dtype=np.float32)
        for line in text.split("\n"):
            if not line:
                continue
            c, a, b, bc = line.split("\t")[:4]
            if bc not in cells:
                continue
            for pos in (int(a), int(b) - 1):
                lo, hi = max(pos - 100, start), min(pos + 100, end)
                if lo < hi:
                    pile[lo - start:hi - start] += 1
        boundary = 10 if start >= 10 else start
        data = np.zeros(end - start + 20, dtype=np.float32)
        n = min(pile.size, data.size - 10 - boundary)
        data[10 + boundary:10 + boundary + n] = pile[:n]
        first = data[0] - np.abs(data[1:half + 1][::-1] - data[0])
        last = data[-1] + np.abs(data[-half - 1:-1][::-1] - data[-1])
        padded = np.concatenate((first, data, last)).astype("f8")
        if padded.size < window + data.size - 1:
            continue
        terms = np.zeros(data.size)
        pairs = np.zeros(data.size)
        for i in range(data.size):
            acc = 0.0
            for k in range(window):
                acc += coef[k] * padded[i + k]
            terms[i] = acc
            acc = 0.0
            for k in range(1, half + 1):
                acc += coef[half + k] * (padded[i + half + k] - padded[i + half - k])
            pairs[i] = acc

        def falls(slope):
            return np.where(np.diff(np.sign(slope.round(16))) <= -1)[0]
        m_numpy = maxima(data, window)
        m_terms, m_pairs = falls(terms), falls(pairs)
        # reported summit = region start + (array offset - boundary - 10)
        offs_r = sorted(int(x) for x in r.loc[(r["chrom"] == chrom) & (r["start"] == start) & (r["end"] == end), "peak"])
        offs_s = sorted(int(x) for x in s.loc[(s["chrom"] == chrom) & (s["start"] == start) & (s["end"] == end), "peak"])
        to_region = lambda a: sorted(int(x) - boundary - 10 for x in a)   # noqa: E731
        rows.append({"group": g, "region": f"{chrom}:{start}-{end}", "summits_snapatac2": offs_r, "summits_library": offs_s,
                     "maxima_numpy": to_region(m_numpy), "maxima_terms": to_region(m_terms), "maxima_pairs": to_region(m_pairs),
                     "snapatac2_summits_among_numpy_maxima": set(offs_r) <= set(to_region(m_numpy)),
                     "library_summits_among_terms_maxima": set(offs_s) <= set(to_region(m_terms)),
                     "pairs_equal_numpy": list(m_pairs) == list(m_numpy),
                     "terms_equal_numpy": list(m_terms) == list(m_numpy)})
df = pd.DataFrame(rows)
out.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(out, sep="\t", index=False)
print("regions with a differing call:", len(df))
for c in ("snapatac2_summits_among_numpy_maxima", "library_summits_among_terms_maxima", "terms_equal_numpy", "pairs_equal_numpy"):
    print(f"  {c}: {int(df[c].sum())} of {len(df)}")
