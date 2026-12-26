#!/bin/sh
# The reference of `run --peak-compat signac` at CallPeaks' own defaults (group.by = NULL): one call of the original
# MACS3 on the whole fragment file with the command Signac 1.15.0's CallPeaks builds for it
# (effective.genome.size = 2.7e9, no additional arguments, so MACS's own q 0.05), named as the suite names its one
# group. FRAGMENTS is the fragments.tsv.gz that analysis/tests/python/test_peak_compat_signac.py writes.
# usage: macs3_whole_file_reference.sh FRAGMENTS OUT_DIR [MACS3]
#   -> OUT_DIR/all_fragments_peaks.narrowPeak, copied to analysis/tests/python/peak_compat_signac/whole_file_peaks.narrowPeak
set -eu
fragments=$1; out=$2; macs3=${3:-macs3}
mkdir -p "$out"
"$macs3" --version
"$macs3" callpeak -t "$fragments" -g 2.7e+09 -f BED --nomodel --extsize 200 --shift -100 -n all_fragments --outdir "$out"
