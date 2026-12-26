# Build with scripts/build_multiomics_container.py. Its context is a clean
# clone, including .git, so the input commit can be verified in the container.
# Private component repositories (RapidGLM) are fetched with a token that the
# driver supplies as the BuildKit secret github_token: it is mounted only for
# the build step and never enters a layer, the build log or the receipt.
ARG BUILD_IMAGE
FROM ${BUILD_IMAGE} AS builder
ARG BUILD_IMAGE_DIGEST
ARG JOBS=12
ARG RELEASE=0
ENV MULTIOMICS_BUILD_CONTAINER_DIGEST=${BUILD_IMAGE_DIGEST}
COPY source/ /src/
COPY compatibility_manifest.json /inputs/compatibility_manifest.json
COPY components/ /components/
COPY local_sources.json /inputs/local_sources.json
COPY downloads/ /build/downloads/
WORKDIR /src
RUN --mount=type=secret,id=github_token,required=false \
    if [ "$RELEASE" = 1 ]; then set -- --release; else set --; fi; \
    if [ -f /run/secrets/github_token ]; then export MULTIOMICS_GIT_TOKEN_FILE=/run/secrets/github_token; fi; \
    nice -n 10 python3 scripts/build_multiomics.py \
      --manifest /inputs/compatibility_manifest.json --local-sources /inputs/local_sources.json \
      --build-dir /build --jobs "$JOBS" "$@"
# Licence texts of everything compiled or linked into the executable.
RUN set -e; L=/build/licenses; mkdir -p $L/analysis-third-party; \
    cp /build/sources/hdf5-*/COPYING $L/HDF5-COPYING; \
    cp -L /build/sources/packages/openblas/usr/share/doc/libopenblas-pthread-dev/copyright $L/OPENBLAS-COPYRIGHT; \
    cp -L /build/sources/packages/lapacke/usr/share/doc/liblapacke-dev/copyright $L/LAPACKE-COPYRIGHT; \
    cp -L /usr/share/doc/libgfortran-12-dev/copyright $L/GCC-RUNTIME-COPYRIGHT; \
    cp /build/sources/xgboost/*/LICENSE $L/XGBOOST-LICENSE; \
    cp /build/sources/xgboost/*/dmlc-core/LICENSE $L/DMLC-CORE-LICENSE; \
    cp /build/sources/rapidglm/*/LICENSE $L/RAPIDGLM-LICENSE; \
    cp /src/analysis/THIRD_PARTY_LICENSES.md $L/ANALYSIS-THIRD-PARTY-LICENSES.md; \
    cp -r /src/analysis/licenses/. $L/analysis-third-party/; \
    for d in /src/analysis/third_party/*/; do n=$(basename $d); \
      for f in $d/LICENSE* $d/COPYING* $d/*_LICENSE; do [ -f "$f" ] && cp "$f" "$L/analysis-third-party/$n-$(basename $f)"; done; \
    done; true

# Runtime requirements of the executable: the shared libraries below, and `/bin/sh` with the
# coreutils `mkdir`, `rm` and `ls`, which STAR Suite runs through system() during processing.
# Python is only for scripts/run_multiomics.py; `multiomics count` and its stages need none.
# Open files: Docker's default soft limit is 1024; `multiomics count` and the processing command
# raise the soft limit to the hard limit at start (as `chromap` does) and log both values, so
# Chromap's parallel low-memory merge is not capped by the default.
FROM ubuntu:22.04@sha256:3ba65aa20f86a0fad9df2b2c259c613df006b2e6d0bfcc8a146afb8c525a9751
RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 libstdc++6 libgomp1 zlib1g libbz2-1.0 liblzma5 libdeflate0 libssl3 \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /opt/multiomics
COPY --from=builder /build/native/multiomics build/native/multiomics
COPY --from=builder /build/receipt.json build/receipt.json
COPY --from=builder /build/inputs.json build/inputs.json
COPY --from=builder /build/build.log build/build.log
COPY --from=builder /inputs/compatibility_manifest.json compatibility_manifest.json
COPY --from=builder /src/scripts/run_multiomics.py /src/scripts/run_star_composed.py /src/scripts/multiomics_provenance.py scripts/
COPY --from=builder /src/LICENSE /src/native/STAR-SUITE-LICENSE licenses/
COPY --from=builder /build/sources/htslib-1.23/LICENSE licenses/HTSLIB-LICENSE
COPY --from=builder /build/sources/chromap_suite/*/LICENSE licenses/CHROMAP-LICENSE
COPY --from=builder /build/sources/chromap_suite/*/third_party/rapidmacs/LICENSE licenses/RAPIDMACS-LICENSE
COPY --from=builder /build/sources/chromap_suite/*/third_party/rapidmacs/NOTICE licenses/RAPIDMACS-NOTICE
COPY --from=builder /build/licenses/ licenses/
RUN ln -s /opt/multiomics/scripts/run_multiomics.py /usr/local/bin/multiomics
ENTRYPOINT ["/usr/local/bin/multiomics"]
