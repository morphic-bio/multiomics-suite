#!/usr/bin/env bash
set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
chromap_dir="${CHROMAP_DIR:-/data/Chromap-suite}"
benchmark_dir="${BENCHMARK_DIR:-/data/atac-seq/benchmarks/pbmc_unsorted_3k_100k}"
reference="${REFERENCE_FASTA:-/data/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa}"
index="${CHROMAP_INDEX:-$benchmark_dir/chromap_index/genome.index}"
whitelist="${ATAC_WHITELIST:-$benchmark_dir/chromap_index/737K-arc-v1_atac.txt}"
fastq_dir="${FASTQ_DIR:-$benchmark_dir/fixture/atac}"
threads="${THREADS:-16}"
run_root="${RUN_ROOT:-$benchmark_dir/libchromap_parity_$(date -u +%Y%m%d_%H%M%S)}"

mkdir -p "$run_root"/{chromap_cli,chromap_lib,compare,logs,metrics}

join_by_comma() {
  local IFS=,
  echo "$*"
}

require_file() {
  local path="$1"
  if [[ ! -f "$path" ]]; then
    printf 'Missing required file: %s\n' "$path" >&2
    exit 1
  fi
}

require_file "$chromap_dir/chromap"
require_file "$chromap_dir/chromap_lib_runner"
require_file "$reference"
require_file "$index"
require_file "$whitelist"

mapfile -t read1 < <(find "$fastq_dir" -maxdepth 1 -type f -name '*_R1_*.fastq.gz' | sort)
mapfile -t read2 < <(find "$fastq_dir" -maxdepth 1 -type f -name '*_R3_*.fastq.gz' | sort)
mapfile -t barcode < <(find "$fastq_dir" -maxdepth 1 -type f -name '*_R2_*.fastq.gz' | sort)

if [[ ${#read1[@]} -eq 0 || ${#read1[@]} -ne ${#read2[@]} || ${#read1[@]} -ne ${#barcode[@]} ]]; then
  printf 'Unexpected ATAC FASTQ set in %s: R1=%s R3=%s R2=%s\n' \
    "$fastq_dir" "${#read1[@]}" "${#read2[@]}" "${#barcode[@]}" >&2
  exit 1
fi

read1_csv="$(join_by_comma "${read1[@]}")"
read2_csv="$(join_by_comma "${read2[@]}")"
barcode_csv="$(join_by_comma "${barcode[@]}")"

cli_fragments="$run_root/chromap_cli/fragments.tsv"
cli_summary="$run_root/chromap_cli/summary.csv"
lib_fragments="$run_root/chromap_lib/fragments.tsv"
lib_summary="$run_root/chromap_lib/summary.csv"

{
  printf 'run_root\t%s\n' "$run_root"
  printf 'chromap_dir\t%s\n' "$chromap_dir"
  printf 'benchmark_dir\t%s\n' "$benchmark_dir"
  printf 'reference\t%s\n' "$reference"
  printf 'index\t%s\n' "$index"
  printf 'whitelist\t%s\n' "$whitelist"
  printf 'fastq_dir\t%s\n' "$fastq_dir"
  printf 'threads\t%s\n' "$threads"
  printf 'read1\t%s\n' "$read1_csv"
  printf 'read2\t%s\n' "$read2_csv"
  printf 'barcode\t%s\n' "$barcode_csv"
} > "$run_root/MANIFEST.tsv"

{
  printf 'Chromap-suite git\t'
  git -C "$chromap_dir" rev-parse HEAD
  printf 'coordination git\t'
  git -C "$repo_dir" rev-parse HEAD 2>/dev/null || true
  printf 'chromap version\t'
  "$chromap_dir/chromap" --version 2>&1
  printf 'chromap_lib_runner version\t'
  "$chromap_dir/chromap_lib_runner" --version 2>&1
} > "$run_root/VERSIONS.txt"

cat > "$run_root/COMMANDS.sh" <<EOF
#!/usr/bin/env bash
set -euo pipefail

"/usr/bin/time" -v "$chromap_dir/chromap" \\
  -t "$threads" \\
  -x "$index" \\
  -r "$reference" \\
  -1 "$read1_csv" \\
  -2 "$read2_csv" \\
  -b "$barcode_csv" \\
  --barcode-whitelist "$whitelist" \\
  -l 2000 \\
  --trim-adapters \\
  --remove-pcr-duplicates \\
  --remove-pcr-duplicates-at-cell-level \\
  --Tn5-shift \\
  --BED \\
  --summary "$cli_summary" \\
  -o "$cli_fragments"

"/usr/bin/time" -v "$chromap_dir/chromap_lib_runner" \\
  -t "$threads" \\
  -x "$index" \\
  -r "$reference" \\
  -1 "$read1_csv" \\
  -2 "$read2_csv" \\
  -b "$barcode_csv" \\
  --barcode-whitelist "$whitelist" \\
  -l 2000 \\
  --trim-adapters \\
  --remove-pcr-duplicates \\
  --remove-pcr-duplicates-at-cell-level \\
  --Tn5-shift \\
  --BED \\
  --summary "$lib_summary" \\
  -o "$lib_fragments"
EOF
chmod +x "$run_root/COMMANDS.sh"

(
  cd "$run_root"
  ./COMMANDS.sh > logs/parity.stdout.log 2> logs/parity.stderr.log
)

"$repo_dir/scripts/compare_fragment_tuples.sh" \
  "$cli_fragments" \
  "$lib_fragments" \
  "$run_root/compare" | tee "$run_root/metrics/fragment_tuple_metrics.tsv"

"$repo_dir/scripts/compare_chromap_summaries.py" \
  "$cli_summary" \
  "$lib_summary" \
  "$run_root/metrics/summary_metrics.tsv"

printf 'run_root\t%s\n' "$run_root"
