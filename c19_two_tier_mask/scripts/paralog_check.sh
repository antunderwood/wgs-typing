#!/bin/bash
# Check whether the largest rescued collision cluster sits in a diverged paralog of the truth genome.
# Usage: paralog_check.sh WORK_DIR/ATCC-25922 RESULTS_DIR
# Prints (1) collided rescued sites per assembly contig index and truth offset shift,
# (2) where the main contig lifts in truth, (3) a self alignment of that truth region.
set -euo pipefail
D=$1; R=$2; T=$(mktemp -d)
zcat $R/collisions.tsv.gz | awk -F'\t' '$1=="ATCC-25922" && $2=="ont30" && $3=="r0007" && $4=="1" && $12=="true" {
  split($8,a,":"); split($9,b,":"); print $6, b[2]-a[2]}' | sort | uniq -c | sort -rn | head -5
name=$(awk '/^>/{i++; if(i==126){sub(">","",$1); print $1}}' $D/ont30.asm.fa)
echo "contig index 125 is $name"; awk -v n=$name '$1==n' $D/ont30.truth.paf | cut -f1-11
reg=$(awk -v n=$name '$1==n{print $6":"$8+1"-"$9; exit}' $D/ont30.truth.paf)
samtools faidx $D/truth.fa $reg > $T/r.fa
minimap2 -c -x asm20 -P $D/truth.fa $T/r.fa 2>/dev/null | cut -f1-11
rm -r $T
