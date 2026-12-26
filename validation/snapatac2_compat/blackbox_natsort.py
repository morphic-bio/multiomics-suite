#!/usr/bin/env python
"""The order aggregate_X gives the groups, natsorted(numpy.unique(labels)), on label sets of several kinds, for
the comparison with the library's natural_order (through the probe, mode=natural_order).

usage: blackbox_natsort.py OUT_DIR [PROBE]
Writes OUT_DIR/set_N.labels.txt and set_N.order.txt; with PROBE runs it on each set and reports equality."""
import subprocess
import sys
from pathlib import Path

import numpy as np
from natsort import natsorted

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
probe = sys.argv[2] if len(sys.argv) > 2 else None
sets = [
    [str(i) for i in range(23)] + ["-1"],
    ["10", "9", "2", "1", "0", "11", "100", "20", "3"],
    ["c10", "c2", "c1", "b3", "a", "a1", "a01", "A2", "c2x", "c2x10", "c2x9", "c"],
    ["0.1", "0.10", "0.2", "1.5", "1.10", "1"],
    ["01", "1", "001", "10", "010"],
    ["T cell", "B cell", "NK 2", "NK 10", "NK 1", "mono-1", "mono-10", "mono-2", "-1", "-2", "-10"],
    ["3_1", "3_10", "3_2", "10_1", "2_5", "2"],
    ["x", "X", "x1", "X1", "1x", "1X", ""],
]
ok = 0
for i, labels in enumerate(sets):
    cells = labels * 2          # repeated labels, as the cells of a grouping
    (out / f"set_{i}.labels.txt").write_text("\n".join(cells) + "\n")
    order = [str(v) for v in natsorted(np.unique(np.array(cells)))]
    (out / f"set_{i}.order.txt").write_text("\n".join(order) + "\n")
    if probe:
        d = out / f"lib_{i}"
        subprocess.run([probe, "mode=natural_order", f"out={d}", f"labels={out / f'set_{i}.labels.txt'}"], check=True)
        lib = [l for l in (d / "order.txt").read_text().split("\n")]
        lib = lib[:-1] if lib and lib[-1] == "" else lib
        same = lib == order
        ok += same
        print(f"set {i}: {len(order)} labels, the same order: {same}" + ("" if same else f"\n   natsort {order}\n   library {lib}"))
if probe:
    print(f"{ok} of {len(sets)} sets in the same order")
