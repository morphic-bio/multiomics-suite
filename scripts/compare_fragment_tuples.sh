#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  compare_fragment_tuples.sh <expected_fragments.tsv[.gz]> <observed_fragments.tsv[.gz]> <out_dir>

Writes:
  <out_dir>/expected.fragments.5col.sorted.tsv
  <out_dir>/observed.fragments.5col.sorted.tsv
  <out_dir>/expected.per_barcode_counts.tsv
  <out_dir>/observed.per_barcode_counts.tsv
  <out_dir>/fragment_tuple_metrics.tsv
USAGE
}

if [[ $# -ne 3 ]]; then
  usage
  exit 2
fi

expected_fragments="$1"
observed_fragments="$2"
out_dir="$3"

mkdir -p "$out_dir"

read_fragments() {
  local path="$1"
  if [[ "$path" == *.gz ]]; then
    gzip -cd "$path"
  else
    cat "$path"
  fi
}

normalize_fragments() {
  local path="$1"
  read_fragments "$path" |
    awk 'BEGIN{OFS="\t"} !/^#/ && NF >= 5 {print $1,$2,$3,$4,$5}' |
    sort -k1,1 -k2,2n -k3,3n -k4,4 -k5,5
}

per_barcode_counts() {
  local path="$1"
  read_fragments "$path" |
    awk 'BEGIN{OFS="\t"} !/^#/ && NF >= 4 {count[$4] += 1} END{for (bc in count) print bc,count[bc]}' |
    sort -k1,1
}

expected_sorted="$out_dir/expected.fragments.5col.sorted.tsv"
observed_sorted="$out_dir/observed.fragments.5col.sorted.tsv"
expected_counts="$out_dir/expected.per_barcode_counts.tsv"
observed_counts="$out_dir/observed.per_barcode_counts.tsv"
metrics="$out_dir/fragment_tuple_metrics.tsv"

normalize_fragments "$expected_fragments" > "$expected_sorted"
normalize_fragments "$observed_fragments" > "$observed_sorted"
per_barcode_counts "$expected_fragments" > "$expected_counts"
per_barcode_counts "$observed_fragments" > "$observed_counts"

expected_rows="$(wc -l < "$expected_sorted")"
observed_rows="$(wc -l < "$observed_sorted")"
shared_rows="$(comm -12 "$expected_sorted" "$observed_sorted" | wc -l)"

python3 - "$expected_rows" "$observed_rows" "$shared_rows" > "$metrics" <<'PY'
import sys

expected = int(sys.argv[1])
observed = int(sys.argv[2])
shared = int(sys.argv[3])
union = expected + observed - shared
recall = shared / expected if expected else 0.0
precision = shared / observed if observed else 0.0
jaccard = shared / union if union else 0.0

print("metric\tvalue")
print(f"expected_rows\t{expected}")
print(f"observed_rows\t{observed}")
print(f"shared_rows\t{shared}")
print(f"recall_vs_expected\t{recall:.12f}")
print(f"precision_vs_observed\t{precision:.12f}")
print(f"jaccard\t{jaccard:.12f}")
print(f"exact_fragment_tuple_match\t{str(expected == observed == shared).lower()}")
PY

if cmp -s "$expected_counts" "$observed_counts"; then
  printf 'per_barcode_counts_match\ttrue\n' >> "$metrics"
else
  printf 'per_barcode_counts_match\tfalse\n' >> "$metrics"
fi

cat "$metrics"
