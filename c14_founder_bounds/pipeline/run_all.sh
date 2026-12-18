#!/usr/bin/env bash
# Run iso.sh over sel_illumina.tsv, resumable: finished isolates (WORK/out/RUN.stats) are skipped.
# Usage: run_all.sh WORK [JOBS] [THREADS_PER_JOB]
set -uo pipefail
w=$1; J=${2:-2}; export THREADS=${3:-2}
here="$(cd "$(dirname "$0")" && pwd)"; mkdir -p "$w/log"
# Paired-end runs first, species by species; single-end Ion Torrent runs last (SKESA takes about 35 min on
# each and gives fragmented assemblies, n50 300 to 450 bases, so they must not hold up the rest).
for lay in PAIRED SINGLE; do for sp in campy salm tb ecoli; do
  awk -F'\t' -v s=$sp -v l=$lay 'NR>1 && $1==s && $10==l{print $1" "$2}' "$here/sel_illumina.tsv"; done; done \
  | xargs -P "$J" -L 1 sh -c '[ -s "'"$w"'/out/$1.stats" ] || "'"$here"'/iso.sh" "$0" "$1" "'"$w"'" > "'"$w"'/log/$1.log" 2>&1 || echo "FAIL $1" >> "'"$w"'/log/failed.txt"'
echo "pass done: $(ls "$w"/out/*.stats | wc -l) of $(($(wc -l < "$here/sel_illumina.tsv")-1))"
