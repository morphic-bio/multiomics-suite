#!/bin/bash
# Compare the reader's view of each .rds of make_dump_cases.R with R's (the .dump next to it).
#   check_dumps.sh CASE_DIR path/to/multiomics-analyze
set -u
dir=$1; exe=$2; failed=0; n=0
for f in "$dir"/*.rds; do
  b=${f%.rds}; n=$((n + 1))
  if "$exe" inspect "$f" --tree > "$b.read" 2> "$b.err" && cmp -s "$b.dump" "$b.read"; then
    printf 'ok    %-32s %7d values\n' "$(basename "$b")" "$(wc -l < "$b.dump")"
  else
    failed=$((failed + 1)); printf 'FAIL  %-32s %s\n' "$(basename "$b")" "$(head -c 200 "$b.err")"
  fi
done
echo "$((n - failed)) of $n files read as R reports them"
[ "$failed" = 0 ]
