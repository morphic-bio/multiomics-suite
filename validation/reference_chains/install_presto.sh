#!/usr/bin/env bash
# Build only the pinned optional Seurat accelerator in the existing R runtime.
# Usage: install_presto.sh /absolute/external/output-dir CPU_LIST
set -euo pipefail
OUT=$(realpath -m "$1")
CPUS=$2
test ! -e "$OUT"
mkdir -p "$OUT/library"
curl -fL https://github.com/immunogenomics/presto/archive/7636b3d0465c468c35853f82f1717d3a64b3c8f6.tar.gz -o "$OUT/presto.tar.gz"
python3 - "$OUT/presto.tar.gz" <<'PY'
import hashlib,sys
assert hashlib.sha256(open(sys.argv[1],'rb').read()).hexdigest() == '0a1c9e9e3c1566c5a66502d94cec05eec9c61d0bd3ca8bd64308e6e44b9653f3'
PY
docker run --rm --network none --cpuset-cpus "$CPUS" -e MAKEFLAGS=-j4 \
  -v "$OUT:/out" --entrypoint R \
  sha256:4b3eed2736194576a7f0001f5cc50498bb42185afbbc6ff5947b7f65c771df8a \
  CMD INSTALL --library=/out/library /out/presto.tar.gz > "$OUT/install.log" 2>&1
