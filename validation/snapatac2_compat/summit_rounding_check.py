#!/usr/bin/env python
"""Why a sub-peak summit can differ by one base between MACS3 (as SnapATAC2 calls it) and RapidMACS.

For one call whose summit differs, the pile-up of the group's tags over the called region is rebuilt from
the fragment file as SnapATAC2 builds it (both ends of every fragment, each covering 100 bp either side,
duplicates kept) and laid out as MACS3 3.0.4 lays it out for its sub-peak search (the region shifted by 20
positions in an array 20 longer than the region). The slope of the smoothed signal (window: the minimum
length, 200) is then computed in two ways:
  numpy    MACS3's own routine (SignalProcessing.maxima: coefficients from numpy.linalg.pinv, numpy.convolve,
           the result rounded to 16 decimals before its sign is taken);
  exact    the coefficients k / sum(k^2), each output a sum over k in ascending order in double precision,
           rounded the same way (how RapidMACS evaluates it).
The maxima are where the sign of the slope falls; the script prints both sets and the slope around the
places where they differ.

usage: summit_rounding_check.py FRAGMENTS.tsv.gz GROUPS.tsv GROUP CHROM START END [WINDOW]
"""
import subprocess
import sys

import numpy as np
import pandas as pd
from MACS3.Signal.SignalProcessing import maxima

frag, groups_file, group, chrom, start, end = sys.argv[1:7]
start, end = int(start), int(end)
window = int(sys.argv[7]) if len(sys.argv) > 7 else 200
groups = pd.read_csv(groups_file, sep="\t", float_precision="round_trip", dtype=str)
cells = set(groups.loc[groups["cluster"] == group, "barcode"])
text = subprocess.run(["tabix", frag, f"{chrom}:{max(start - 70000, 1)}-{end + 200}"], capture_output=True, text=True, check=True).stdout
pile = np.zeros(end - start, dtype=np.float32)
n = 0
for line in text.split("\n"):
    if not line:
        continue
    c, s, e, bc = line.split("\t")[:4]
    if bc not in cells:
        continue
    for pos in (int(s), int(e) - 1):
        a, b = max(pos - 100, start), min(pos + 100, end)
        if a < b:
            pile[a - start:b - start] += 1
            n += 1
print(f"group {group}: {len(cells)} cells, {n} tags over {chrom}:{start}-{end}; pile-up maximum {pile.max():.0f}")

# MACS3 3.0.4, __close_peak_with_subpeaks: array of the region's length + 20, values written from index 20
peakdata = np.zeros(end - start + 20, dtype=np.float32)
peakdata[20:] = pile[:end - start]          # the last 20 positions of the region fall outside the array
window = window // 2 * 2 + 1
half = (window - 1) // 2
m_numpy = np.linalg.pinv(np.array([[1, k, k ** 2] for k in range(-half, half + 1)], dtype="i8"))[1]
denom = float(sum(j * j for j in range(-half, half + 1)))
m_exact = np.array([k / denom for k in range(-half, half + 1)])
print("largest difference between numpy's coefficients and k / sum(k^2):", float(np.abs(m_numpy - m_exact).max()))
first = peakdata[0] - np.abs(peakdata[1:half + 1][::-1] - peakdata[0])
last = peakdata[-1] + np.abs(peakdata[-half - 1:-1][::-1] - peakdata[-1])
padded = np.concatenate((first, peakdata, last)).astype("f8")
slope_numpy = np.convolve(m_numpy[::-1], padded, mode="valid")
slope_exact = np.zeros(peakdata.size)
for i in range(peakdata.size):
    acc = 0.0
    for k in range(window):
        acc += m_exact[k] * padded[i + k]
    slope_exact[i] = acc


def falls(slope):
    sign = np.sign(slope.round(16))
    return np.where(np.diff(sign) <= -1)[0]


a, b = falls(slope_numpy), falls(slope_exact)
print("positions are array offsets; the region's own offset is 20 less")
print("MACS3 maxima(signal, window):  ", maxima(peakdata, window).tolist())
print("numpy coefficients, convolve:  ", a.tolist())
print("exact coefficients, term sum:  ", b.tolist())
for off in sorted(set(a.tolist()) ^ set(b.tolist())):
    w = slice(max(off - 2, 0), off + 4)
    print(f" around array offset {off} (region offset {off - 20}):")
    print("   pile-up       ", peakdata[w].tolist())
    print("   slope, numpy  ", [f"{x:.3e}" for x in slope_numpy[w]])
    print("   slope, exact  ", [f"{x:.3e}" for x in slope_exact[w]])
