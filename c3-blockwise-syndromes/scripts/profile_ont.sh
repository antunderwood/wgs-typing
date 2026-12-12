#!/bin/bash
# Profile the nanopore-pipeline outputs of one isolate with `cast profile`.
# Usage: profile_ont.sh CAST_BIN WORK_DIR/ISOLATE OUT_DIR
# Writes ISO.truth, ISO.<arm> (agreement-rule masked assembly, *.maskref.fa) and
# ISO.<arm>.raw (unmasked assembly, for the record 0007 single-copy order).
set -euo pipefail
C=$1; W=$2; O=$3; iso=$(basename $W)
[ -s $O/$iso.truth.castp ] || $C profile $W/truth.fa -o $O/$iso.truth.castp > /dev/null
for arm in ont100 ont30 ill; do
  [ -s $W/$arm.maskref.fa ] || continue
  [ -s $O/$iso.$arm.castp ] || $C profile $W/$arm.maskref.fa -o $O/$iso.$arm.castp > /dev/null
  [ -s $O/$iso.$arm.raw.castp ] || $C profile $W/$arm.asm.fa -o $O/$iso.$arm.raw.castp > /dev/null
done
