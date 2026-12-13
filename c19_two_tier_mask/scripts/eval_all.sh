#!/bin/bash
# Evaluate every rebuilt isolate. Usage: eval_all.sh WORK_DIR OUT_DIR
# Writes OUT_DIR/arms.tsv and OUT_DIR/pairs.tsv (overwritten).
set -euo pipefail
HERE=$(cd $(dirname $0) && pwd); W=$1; O=$2; mkdir -p $O
E=$HERE/../target/release/c19
: > $O/arms.tsv; : > $O/pairs.tsv; : > $O/collisions.tsv; hdr=--header
for d in $W/*/; do
  iso=$(basename $d)
  [ -s $d/ont30.truth.paf ] || continue
  for a in ont30 ill; do
    [ -s $d/$a.tiers.fa ] && [ ! -s $d/$a.tiers_sub.fa ] && python3 -I $HERE/tiers_sub.py $d/$a.tiers.fa $d/$a.masked.tsv.gz $d/$a.tiers_sub.fa 2>/dev/null
    for th in 15 20; do
      [ -s $d/$a.tiers.fa ] && [ ! -s $d/$a.tiers_s$th.fa ] && python3 -I $HERE/tiers_sub.py $d/$a.tiers.fa $d/$a.masked.tsv.gz $d/$a.tiers_s$th.fa 0.$th 2>/dev/null
    done
    [ -s $d/$a.tiers.fa ] && [ ! -s $d/$a.tiers_c4.fa ] && python3 -I $HERE/tiers_guard.py $d/$a.tiers.fa $d/$a.masked.tsv.gz $d/$a.tiers_c 2 3 4 2> $d/$a.guard.txt
  done
  $E eval --iso $iso --dir $d --arms-out $O/arms.tsv --pairs-out $O/pairs.tsv --coll-out $O/collisions.tsv $hdr; hdr=
done
