#!/usr/bin/env bash
# Samples built before profile7.py existed lack the raw assembly. Move their outputs to
# WORK/out_v1 and build them again (reads are subsampled with fixed seeds, so the inputs are the
# same); compare_v1.py then checks that the masked-FASTA profiles came out identical.
# Usage: rerun_r7.sh WORK
set -uo pipefail
w=$1; here="$(cd "$(dirname "$0")" && pwd)"; mkdir -p "$w/out_v1"
for a in "$w"/out/*.amb.tsv; do
  case $a in *.r7.amb.tsv) continue;; esac
  n=$(basename "$a" .amb.tsv)
  [[ -s $w/out/$n.r7.castp ]] && continue
  mv "$w/out/$n".{castp,amb.tsv,alleles.tsv.gz,mask.txt,asm.txt} "$w/out_v1/" 2> /dev/null
done
"$here/run_all.sh" "$w"
