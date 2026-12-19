#!/bin/bash
# twin_dist.sh SP  -- distances from each twin of species SP to every isolate of SP
set -euo pipefail
SP=$1
W=/home/user/c18work
OUT=$W/twindist; mkdir -p "$OUT"
L=$OUT/$SP.list
: > "$L"
# twins first, labelled RUN_50x / RUN_30x
while read -r sp run; do
  [ "$sp" = "$SP" ] || continue
  for c in 50 30; do
    p=$W/twins$c/out/$run.castp
    [ -s "$p" ] && echo -e "${run}_${c}x\t$p" >> "$L"
  done
done < $W/twins_sel.txt
# all species isolates
awk -v s="$SP" '$1==s{print $2}' $W/sel_sp.txt | while read -r r; do
  p=$W/out/$r.castp
  [ -s "$p" ] && echo -e "$r\t$p" >> "$L"
done
n=$(wc -l < "$L"); echo "$SP: $n profiles"
/home/user/cast/target/release/examples/stable_labels_allpairs "$L" "$OUT/$SP.raw.tsv" 20 2 300 1000:0.001
