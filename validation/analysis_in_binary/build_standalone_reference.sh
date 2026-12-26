#!/usr/bin/env bash
# Build the standalone multiomics-analyze that the 0.10.0 analysis-parity gate compares with
# `multiomics analyze`: the analysis layer exported from COMMIT (git archive, so nothing else in
# the checkout enters), configured as the layer's validated standalone build (msa_dev: manifest
# pins with -D paths, system HDF5 1.10.7 and HTSlib 1.13 shared, the RapidGLM-validated OpenBLAS
# 0.3.20 and LAPACKE 3.10.0, data read from the source tree), recording SOURCE_REVISION (the
# executable's build-source commit) as its source revision. Run at nice 10 under the shared lock.
# usage: build_standalone_reference.sh COMMIT SOURCE_REVISION OUT_DIR
set -euo pipefail
COMMIT=${1:?commit}; REVISION=${2:?source revision}; OUT=$(realpath -m "${3:?output directory}")
REPO=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
E=/data/analysis_layer_envs
N=/data/rapidglm/validation/local-data/numerical-deps/root/usr
GLM_SOURCE=${RAPIDGLM_SOURCE:-$E/src/rapidglm-56a1561-checkout}
test ! -e "$OUT" || { echo "exists: $OUT" >&2; exit 2; }
mkdir -p "$OUT/src"
git -C "$REPO" archive "$COMMIT" analysis compatibility_manifest.json | tar -x -C "$OUT/src"
# XGBoost's CMake writes its library into the source tree it is given, so build from a copy under
# OUT: the shared environment under $E is only read.
cp -a "$E/src/xgboost-v1.7.6" "$OUT/xgboost-v1.7.6"
cmake -S "$OUT/src/analysis" -B "$OUT/build" -DCMAKE_BUILD_TYPE=Release -DMSA_BUILD_TESTS=OFF \
  -DBLA_VENDOR=OpenBLAS -DBLAS_openblas_LIBRARY=$N/lib/x86_64-linux-gnu/openblas-pthread/libopenblas.so \
  -DLAPACK_openblas_LIBRARY=$N/lib/x86_64-linux-gnu/openblas-pthread/libopenblas.so \
  -DLAPACKE_INCLUDE_DIR=$N/include -DLAPACKE_LIBRARY=$N/lib/x86_64-linux-gnu/liblapacke.a \
  -DRAPIDGLM_DIR="$GLM_SOURCE" -DXGBOOST_DIR=$OUT/xgboost-v1.7.6 \
  -DRAPIDMACS_DIR=/data/Chromap-suite-atac-sampling-20260916/third_party/rapidmacs \
  -DMSA_SOURCE_REVISION="$REVISION" > "$OUT/configure.log" 2>&1
nice -n 10 cmake --build "$OUT/build" --target multiomics-analyze -j 12 > "$OUT/build.log" 2>&1
B="$OUT/build/multiomics-analyze"
{ echo "{\"commit\": \"$COMMIT\", \"source_revision\": \"$REVISION\","
  echo " \"analysis_tree\": \"$(git -C "$REPO" rev-parse "$COMMIT:analysis")\","
  echo " \"binary_sha256\": \"$(sha256sum "$B" | cut -d' ' -f1)\", \"data_dir\": \"$OUT/src/analysis/data\","
  echo " \"version\": $("$B" version)}"; } > "$OUT/standalone.json"
ldd "$B" > "$OUT/ldd.txt"
cat "$OUT/standalone.json" | head -12
