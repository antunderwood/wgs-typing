#!/usr/bin/env bash
# Every sample of C17: unmixed isolates in samples.tsv (skipping runs under 20-fold), then
# in silico mixtures of major + minor at minor fractions 5, 10, 20, 40%. Total depth 50-fold.
# Usage: run_all.sh WORK   (about 3 h on 4 cores; resumable, finished samples are skipped)
set -uo pipefail
w=$1; here="$(cd "$(dirname "$0")" && pwd)"
declare -A G=([tb]=4.4mb [saur]=2.8mb [kleb]=5.5mb) GB=([tb]=4400000 [saur]=2800000 [kleb]=5500000)
for sp in tb saur kleb; do
  tail -n +2 "$here/samples.tsv" | awk -F'\t' -v s=$sp '$1==s && $5!="None"' | while IFS=$'\t' read -r _ role acc bs run bc; do
    if (( bc < 20 * ${GB[$sp]} )); then echo "skip $sp $acc: $bc bases, under 20-fold" >&2; continue; fi
    "$here/fetch.sh" "$run" "${G[$sp]}" "$w" && "$here/sample.sh" "${sp}_${role}_${acc}" "${G[$sp]}" "$w" "$run" || echo "FAIL $sp $acc" >&2
    echo "$(date -u +%FT%TZ) done ${sp}_${role}_${acc}" >&2
  done
  M=$(awk -F'\t' -v s=$sp '$1==s && $2=="major"{print $5}' "$here/samples.tsv"); m=$(awk -F'\t' -v s=$sp '$1==s && $2=="minor"{print $5}' "$here/samples.tsv")
  for f in 0.05 0.10 0.20 0.40; do
    "$here/sample.sh" "${sp}_mix_f${f}" "${G[$sp]}" "$w" "$M" "$m" "$f" || echo "FAIL ${sp} mix $f" >&2
    echo "$(date -u +%FT%TZ) done ${sp}_mix_f$f" >&2
  done
done
