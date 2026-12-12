#!/usr/bin/env bash
# Mutation set object study (candidates C1 and C10): one species per call.
#
# Usage: CAST_DIR=/path/to/cast c1_mutation_set/run.sh SPECIES WORK_DIR [THREADS]
#   CAST_DIR: a clone of antunderwood/cast at commit 9c69617, built with
#   `cargo build --release --examples`. This crate is built with
#   `cargo build --release --examples` in c1_mutation_set/.
#   WORK_DIR/<sp>/genomes.tsv from select_genomes.py; WORK_DIR/<sp>/asm/ from
#   CAST_DIR/analysis/m3_dominant_clone/download.py (see README). Results go to
#   c1_mutation_set/results/<sp>.*; profiles and objects are deleted.
#
# Steps:
#   1. cast profile of each assembly (k 31, no read mask: assemblies only)
#   2. in-lab d and n for all pairs, from the profiles (stable_labels_allpairs;
#      unfiltered columns only are used)
#   3. mutation set object of each profile (mutation_set encode), with sizes
#   4. d and n for all pairs from the objects alone (mutation_set allpairs)
#   5. diff of steps 2 and 4 (must be empty)
#   6. consensus, derived alleles, carrier counts, delta sizes (mutation_set consensus)
#   7. gzip -9 and xz -9 sizes of 5 objects, to show general compressors do not help
set -euo pipefail
sp=$1; work=$2; threads=${3:-4}
here=$(cd "$(dirname "$0")" && pwd); root=${CAST_DIR:?set CAST_DIR to a built cast clone}
cast="$root/target/release/cast"; allp="$root/target/release/examples/stable_labels_allpairs"
ms="${CARGO_TARGET_DIR:-$here/target}/release/examples/mutation_set"
d="$work/$sp"; res="$here/results"; mkdir -p "$d/p" "$d/o" "$res"
log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $sp $*"; }
tail -n +2 "$d/genomes.tsv" | cut -f1 > "$d/order.txt"
log profiles
xargs -P "$threads" -I{} sh -c "[ -s $d/p/{}.castp ] || $cast profile -o $d/p/{}.castp $d/asm/{}.fna.gz > /dev/null" < "$d/order.txt"
awk -v p="$d/p" '{print $1"\t"p"/"$1".castp"}' "$d/order.txt" > "$d/plist.tsv"
awk -v p="$d/o" '{print $1"\t"p"/"$1".castm"}' "$d/order.txt" > "$d/olist.tsv"
log "in-lab pairs"
"$allp" "$d/plist.tsv" "$d/inlab.tsv" 25 "$threads" 0 1000:0.001 > /dev/null
log encode
"$ms" encode "$d/plist.tsv" "$d/o" "$res/$sp.sizes.tsv" "$threads"
log "object pairs"
"$ms" allpairs "$d/olist.tsv" "$d/objpairs.tsv" 40 "$threads"
log diff
cut -f1-4 "$d/inlab.tsv" | sort > "$d/a.tsv"; sort "$d/objpairs.tsv" > "$d/b.tsv"
diff "$d/a.tsv" "$d/b.tsv" > "$res/$sp.pair_diff.txt" || true
echo "pairs $(($(wc -l < "$d/a.tsv") - 1)) differing_lines $(wc -l < "$res/$sp.pair_diff.txt")" > "$res/$sp.pair_check.txt"
gzip -9 -n -c "$d/objpairs.tsv" > "$res/$sp.pairs.tsv.gz"
log consensus
"$ms" consensus "$d/plist.tsv" "$res/$sp"
log compressors
{ echo -e "name\tobject_bytes\tgzip9_bytes\txz9_bytes"
  head -5 "$d/order.txt" | while read -r a; do
    echo -e "$a\t$(stat -c %s "$d/o/$a.castm")\t$(gzip -9 -n -c "$d/o/$a.castm" | wc -c)\t$(xz -9 -c "$d/o/$a.castm" | wc -c)"
  done; } > "$res/$sp.compressors.tsv"
cp "$d/asm/downloads.tsv" "$res/$sp.downloads.tsv"; cp "$d/genomes.tsv" "$res/$sp.genomes.tsv"
rm -rf "$d/p" "$d/o"
log "done: $(cat "$res/$sp.pair_check.txt")"
