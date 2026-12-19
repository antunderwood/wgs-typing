#!/usr/bin/env bash
# d and n (SPEC 3) and the SPEC 4 filtered d and n for every pair inside each group of sel.tsv whose
# profiles exist. One `cast dist` call per group (linked hosts plus their matched controls).
# Usage: pairs.sh WORK   -> WORK/dist/GROUP.tsv
set -euo pipefail
w=$1; here="$(cd "$(dirname "$0")" && pwd)"; cast=${CAST_BIN:-/home/user/cast/target/release/cast}
mkdir -p "$w/dist"
for g in $(awk -F'\t' 'NR>1{print $5}' "$here/sel.tsv" | sort -u); do
  P=$(awk -F'\t' -v g=$g -v w="$w" 'NR>1 && $5==g{print w"/out/"$2".castp"}' "$here/sel.tsv" | while read f; do if [ -s "${f%.castp}.stats" ]; then echo "$f"; fi; done)
  n=$(echo "$P" | grep -c . || true)
  key=$(echo "$P" | sha256sum | cut -c1-16)
  [[ $n -ge 2 ]] || continue
  [[ -s $w/dist/$g.tsv && "$(cat "$w/dist/$g.key" 2>/dev/null)" == "$key" ]] && continue
  # cast dist names profiles by content hash and lists pairs (i, j), i < j, in input order; keep the order
  echo "$P" > "$w/dist/$g.list"
  "$cast" dist $P > "$w/dist/$g.tsv.tmp" && mv "$w/dist/$g.tsv.tmp" "$w/dist/$g.tsv" && echo "$key" > "$w/dist/$g.key"
done
