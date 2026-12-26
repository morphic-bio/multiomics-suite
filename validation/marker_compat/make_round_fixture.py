#!/usr/bin/env python3
"""r_round3_halves.txt (written by export_seurat_reference.R) as a C++ header for the unit tests.
usage: make_round_fixture.py r_round3_halves.txt OUT.hpp"""
import sys

rows = [line.split() for line in open(sys.argv[1]) if len(line.split()) == 2]
with open(sys.argv[2], "w") as f:
    f.write("// R's round(k / n, 3) for every k / n that is a half in the third decimal, in increasing k: '1' when R\n"
            "// (4.5.0) rounds up. Written by validation/marker_compat/export_seurat_reference.R and make_round_fixture.py.\n"
            "#pragma once\n\nnamespace r_round3_fixture {\nstruct Halves {\n  int n;\n  const char* up;\n};\nconst Halves halves[] = {\n")
    for n, bits in rows:
        f.write(f"    {{{n},\n")
        for i in range(0, len(bits), 100):
            f.write(f'     "{bits[i:i + 100]}"\n')
        f.write("    },\n")
    f.write("};\n}  // namespace r_round3_fixture\n")
