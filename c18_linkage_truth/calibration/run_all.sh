#!/usr/bin/env bash
# Run iso.sh over sel.tsv, resumable: finished isolates (WORK/out/RUN.stats) are skipped.
# Usage: run_all.sh WORK [JOBS] [THREADS_PER_JOB]
set -uo pipefail
w=$1; J=${2:-2}; export THREADS=${3:-2}
here="$(cd "$(dirname "$0")" && pwd)"; mkdir -p "$w/log"
for sp in campy salm ecoli tb; do awk -F'\t' -v s=$sp 'NR>1 && $1==s{print $1" "$2}' "$here/sel.tsv"; done \
  | xargs -P "$J" -L 1 sh -c '[ -s "'"$w"'/out/$1.stats" ] || "'"$here"'/iso.sh" "$0" "$1" "'"$w"'" > "'"$w"'/log/$1.log" 2>&1 || echo "FAIL $1" >> "'"$w"'/log/failed.txt"'
echo "pass done: $(ls "$w"/out/*.stats | wc -l) of $(($(wc -l < "$here/sel.tsv")-1))"
