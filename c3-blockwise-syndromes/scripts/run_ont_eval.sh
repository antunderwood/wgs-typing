#!/bin/bash
# Decode real ONT and Illumina objects against each other and the hybrid truth.
# Usage: run_ont_eval.sh PROFILE_DIR ISOLATE > eval.tsv   (header included)
# Profiles from profile_ont.sh. For each pair: the masked profiles as `cast profile`
# gives them (rule0007 false), and with the record 0007 order (single-copy filter on
# the unmasked assembly; rule0007 true). For ont30 against ill, also the flank
# homopolymer filter (max_hp_below 4).
set -euo pipefail
E=$(dirname "$0")/../target/release/c3-syndrome
P=$1; iso=$2
B=1000,10000,100000; C=3,5,10
hdr=""
run() { $E eval "$@" --blocks $B --capacity $C $hdr; hdr=--no-header; }
PAIRS=${PAIRS:-"ont30:truth ont100:truth ill:truth ont30:ill ont100:ill"}
for pair in $PAIRS; do
  pair=${pair/:/ }
  set -- $pair; a=$1; b=$2
  [ -s $P/$iso.$a.castp ] && [ -s $P/$iso.$b.castp ] || continue
  sca=(--single-copy-a $P/$iso.$a.raw.castp); scb=()
  [ $b != truth ] && scb=(--single-copy-b $P/$iso.$b.raw.castp)
  run $P/$iso.$a.castp $P/$iso.$b.castp --label-a $iso.$a --label-b $iso.$b
  run $P/$iso.$a.castp $P/$iso.$b.castp --label-a $iso.$a --label-b $iso.$b "${sca[@]}" "${scb[@]}"
  if [ $a = ont30 ] && [ $b = ill ]; then
    run $P/$iso.$a.castp $P/$iso.$b.castp --label-a $iso.$a --label-b $iso.$b "${sca[@]}" "${scb[@]}" --max-hp-below 4
  fi
done
