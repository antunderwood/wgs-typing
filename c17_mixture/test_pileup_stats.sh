#!/usr/bin/env bash
# pileup_stats.py must write the same masked FASTA as cast's mask.py (agreement rule).
# Synthetic pileup: random depths 0 to 40, random mixes of matches, mismatches, deletions, indels, read starts/ends.
# Usage: test_pileup_stats.sh   (CAST_ROOT defaults to /home/user/cast)
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"; root=${CAST_ROOT:-/home/user/cast}
t=$(mktemp -d); trap 'rm -rf "$t"' EXIT
python3 -I - "$t" <<'PY'
import random, sys
random.seed(1); t = sys.argv[1]
seq = "".join(random.choice("ACGT") for _ in range(5000))
open(f"{t}/a.fa", "w").write(">c1\n" + seq[:3000] + "\n>c2\n" + seq[3000:] + "\n")
with open(f"{t}/p.txt", "w") as fh:
    for ci, (name, s) in enumerate((("c1", seq[:3000]), ("c2", seq[3000:]))):
        for i, ref in enumerate(s):
            d = random.choice([0, 5, 9, 10, 11, 20, 40]); mm = random.random() * 0.3
            b = "".join(random.choice(".,") if random.random() > mm else random.choice("ACGTacgt*") for _ in range(d))
            if d and random.random() < 0.1: b = "^]" + b + "+2AC$"
            fh.write(f"{name}\t{i+1}\t{ref}\t{d}\t{b if d else '*'}\tI\n")
PY
python3 -I "$root/analysis/nanopore/scripts/mask.py" "$t/a.fa" "$t/ref.fa" < "$t/p.txt" > /dev/null 2> /dev/null
python3 -I "$here/pileup_stats.py" "$t/a.fa" "$t/new.fa" "$t/al.tsv" < "$t/p.txt" 2> "$t/log"
cmp "$t/ref.fa" "$t/new.fa" && echo "PASS: masked FASTA identical ($(grep -o N "$t/new.fa" | wc -l) N of 5000)"
