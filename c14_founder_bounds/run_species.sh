#!/usr/bin/env bash
# C14 for one species: all-pairs d and n over founders and isolates, then windowed bounds (cast repository,
# examples/exclusion_geometry, read only) for the triples chosen by triples.py.
# Usage: run_species.sh SP WORK [THREADS]      (WORK holds out/*.castp from pipeline/run_all.sh and founders/SP/p)
set -euo pipefail
sp=$1; w=$2; T=${3:-4}
here=$(cd "$(dirname "$0")" && pwd); cast=${CAST_DIR:-/home/user/cast}/target/release/examples
d=$w/an/$sp; mkdir -p "$d"
awk -F'\t' -v s=$sp 'NR>1 && $1==s{print $2}' "$here/pipeline/sel_illumina.tsv" | while read r; do [[ -s $w/out/$r.castp ]] && echo "$r"; done | sort > "$d/runs.txt"
{ tail -n +2 "$here/founders/$sp.pool.tsv" | sort | while read a; do printf '%s\t%s\n' "$a" "$w/founders/$sp/p/$a.castp"; done
  while read r; do printf '%s\t%s\n' "$r" "$w/out/$r.castp"; done < "$d/runs.txt"; } > "$d/list.tsv"
[[ -s $d/pairs.tsv ]] || "$cast/stable_labels_allpairs" "$d/list.tsv" "$d/pairs.tsv.tmp" 20 "$T" 300 1000:0.001 && mv "$d/pairs.tsv.tmp" "$d/pairs.tsv"
python3 -I "$here/triples.py" "$here/founders/$sp.pool.tsv" "$d/runs.txt" "$d/pairs.tsv" "$d/triples.tsv" "$d/triples_all.tsv"
"$cast/exclusion_geometry" "$d/list.tsv" "$d/triples.tsv" "$d/geom.tsv" "$d/landmark.tsv" "$T"
echo "done $sp: $(($(wc -l < "$d/geom.tsv")-1)) triples"
