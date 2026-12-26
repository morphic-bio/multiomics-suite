#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
full_dataset_dir="${FULL_DATASET_DIR:-/data/atac-seq/10xMultiome/pbmc_unsorted_3k}"
benchmark_dir="${BENCHMARK_DIR:-/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k}"

export BENCHMARK_DIR="$full_dataset_dir"
export FASTQ_DIR="${FASTQ_DIR:-$full_dataset_dir/source/fastqs/pbmc_unsorted_3k/atac}"
export CHROMAP_INDEX="${CHROMAP_INDEX:-$benchmark_dir/chromap_index/genome.index}"
export ATAC_WHITELIST="${ATAC_WHITELIST:-$benchmark_dir/chromap_index/737K-arc-v1_atac.txt}"
export RUN_ROOT="${RUN_ROOT:-$full_dataset_dir/libchromap_parity_$(date -u +%Y%m%d_%H%M%S)}"

exec "$script_dir/run_libchromap_parity_100k.sh"
