FROM catatac-signac:macs2-2.2.9.1

ENV DEBIAN_FRONTEND=noninteractive
ENV CRAN_REPO=https://cloud.r-project.org

RUN apt-get update && apt-get install -y --no-install-recommends \
    python3-dev \
    python3-venv \
  && rm -rf /var/lib/apt/lists/*

RUN python3 -m venv /opt/macs3 \
 && /opt/macs3/bin/pip install --no-cache-dir --upgrade pip setuptools wheel \
 && /opt/macs3/bin/pip install --no-cache-dir macs3==3.0.3 \
 && ln -sf /opt/macs3/bin/macs3 /usr/local/bin/macs3

RUN Rscript -e "if (!requireNamespace('dsb', quietly=TRUE)) install.packages('dsb', repos=Sys.getenv('CRAN_REPO'), Ncpus=4)"

RUN Rscript -e "pkgs <- c(Seurat='5.3.0', Signac='1.15.0', Rsamtools='2.24.1', GenomicRanges='1.60.0'); for (p in names(pkgs)) { stopifnot(requireNamespace(p, quietly=TRUE)); got <- as.character(packageVersion(p)); if (got != pkgs[[p]]) stop(p, ' version ', got, ' != ', pkgs[[p]]) }; stopifnot(requireNamespace('dsb', quietly=TRUE)); system('macs3 --version')"

ENTRYPOINT []
CMD ["bash"]
