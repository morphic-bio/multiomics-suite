"""Write analysis/tests/unit/loess_interpolated_fixture.hpp from what R's loess returned.

usage: make_loess_fixture.py DIR OUT.hpp   (DIR holds loess_points.tsv of export_seurat_reference.R)
"""
import sys
from pathlib import Path

d, out = Path(sys.argv[1]), Path(sys.argv[2])
rows = [line.split("\t") for line in (d / "loess_points.tsv").read_text().splitlines()[1:]]


def block(values):
    lines = []
    for i in range(0, len(values), 6):
        lines.append("      " + ", ".join(values[i:i + 6]) + ",")
    return "\n".join(lines)


out.write_text(f"""// Written by validation/rna_compat/make_loess_fixture.py; do not edit.
// The fitted values R 4.5.0's loess(y ~ x, span = 0.3) returns for {len(rows)} constructed points. The 80th to 83rd x
// are equal, so the first cut of the interpolation tree has a run of equal values centred on the median; R cuts
// after the run. validation/rna_compat/export_seurat_reference.R wrote the values.
#pragma once
#include <vector>

namespace loess_interpolated_fixture {{
inline const std::vector<double>& x() {{
  static const std::vector<double> v = {{
{block([r[0] for r in rows])}
  }};
  return v;
}}
inline const std::vector<double>& y() {{
  static const std::vector<double> v = {{
{block([r[1] for r in rows])}
  }};
  return v;
}}
inline const std::vector<double>& fitted() {{
  static const std::vector<double> v = {{
{block([r[2] for r in rows])}
  }};
  return v;
}}
}}  // namespace loess_interpolated_fixture
""")
