#!/usr/bin/env bash
# profile7.py with nothing masked must equal `cast profile` on the same assembly, byte for byte.
# Usage: test_profile7.sh WORK SAMPLE   (needs WORK/out/SAMPLE.{asm.fa.gz,alleles.tsv.gz})
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"; cast=${CAST_BIN:-/home/user/cast/target/release/cast}
t=$(mktemp -d); trap 'rm -rf "$t"' EXIT
zcat "$1/out/$2.asm.fa.gz" > "$t/a.fa"; zcat "$1/out/$2.alleles.tsv.gz" > "$t/al.tsv"
python3 -I "$here/profile7.py" "$t/a.fa" "$t/a.fa" "$t/al.tsv" "$cast" "$t/p7.castp" "$t/amb.tsv" 2> /dev/null
"$cast" profile "$t/a.fa" -o "$t/raw.castp" > /dev/null
cmp "$t/p7.castp" "$t/raw.castp" && echo "PASS $2: profile7 with no mask equals cast profile byte for byte"
