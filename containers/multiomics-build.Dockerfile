FROM ubuntu:22.04@sha256:3ba65aa20f86a0fad9df2b2c259c613df006b2e6d0bfcc8a146afb8c525a9751
ENV DEBIAN_FRONTEND=noninteractive LC_ALL=C TZ=UTC SOURCE_DATE_EPOCH=0
RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates pkg-config autoconf automake \
    gcc-11=11.4.0-1ubuntu1~22.04.3 gcc-12=12.3.0-1ubuntu1~22.04.3 g++-12=12.3.0-1ubuntu1~22.04.3 \
    cmake=3.22.1-1ubuntu1.22.04.2 make=4.3-4.1build1 \
    git=1:2.34.1-1ubuntu1.17 python3=3.10.6-1~22.04.1 \
    xxd=2:8.2.3995-1ubuntu2.36 zlib1g-dev=1:1.2.11.dfsg-2ubuntu9.2 \
    libbz2-dev=1.0.8-5ubuntu0.1 liblzma-dev=5.2.5-2ubuntu1.1 \
    libdeflate-dev=1.10-2 libssl-dev=3.0.2-0ubuntu1.29 \
    libglib2.0-dev=2.72.4-0ubuntu2.10 \
    libgfortran-12-dev=12.3.0-1ubuntu1~22.04.3 libboost-dev=1.74.0.3ubuntu7 \
    && ln -s /usr/bin/gcc-11 /usr/local/bin/gcc \
    && ln -s /usr/bin/g++-12 /usr/local/bin/g++ \
    && rm -rf /var/lib/apt/lists/*

# C is compiled with gcc 11.4 and C++ with g++ 12.3, the two compiler versions
# the manifest binds (as on the reference host). libgfortran-12-dev supplies the
# static Fortran runtime that the static OpenBLAS needs; libboost-dev the Boost
# 1.74 headers the analysis layer and RapidGLM compile against (as on the host).
# The built image's immutable ID is recorded as the input container digest.
# The runtime image is a post-build artifact and never enters its own inputs.
