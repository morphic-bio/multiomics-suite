#!/usr/bin/env bash
set -euo pipefail
# Benchmark runs keep chromap_summary.csv (Chromap's per-barcode mapping summary)
# for comparisons that read it; the lane runner writes it only on request.
exec python3 "$(dirname "${BASH_SOURCE[0]}")/../scripts/run_dogmaplex_lane.py" --chromap-summary "$@"
