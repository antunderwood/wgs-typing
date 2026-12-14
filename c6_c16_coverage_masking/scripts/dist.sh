#!/usr/bin/env bash
# Profiles and pairwise d, n for one species: native against each level, per arm and per profile kind.
# Usage: dist.sh SPECIES_DIR OUT_DIR   (needs iso.sh outputs <s>.done)
# Kinds: m  = cast profile of the masked assembly (cast 1-dev.1 as released: single-copy counted after the mask)
#        uf = record 0007 order: single-copy on the unmasked assembly, then masked windows dropped (cast-uniqfirst)
#        r  = cast profile of the unmasked assembly (for hidden sites)
# Writes OUT_DIR/hashes.tsv (hash, sample.arm.level.kind, sites, non-ACGT windows),
#        OUT_DIR/<arm>.<L>.<kind>.tsv for kind m and uf (native + level profiles of that kind, recombination filter on)
#        OUT_DIR/asm.<L>.r.tsv (native raw + level raw, filter off)
set -euo pipefail
d=$1 out=$2; CAST=${CAST:-cast}
UF=${UF:-$(cd "$(dirname "$0")/../cast-uniqfirst" && pwd)/target/release/cast-uniqfirst}
mkdir -p "$out"; : > "$out/hashes.tsv"; tmp=$(mktemp -d "$out/tmp.XXXX"); trap 'rm -rf "$tmp"' EXIT
samples=$(ls "$d" | sed -n 's/\.done$//p' | sort)
prof() { # in.fa.gz name
  [[ -s $tmp/$2.castp ]] && return 0
  "$CAST" profile "$1" -o "$tmp/$2.castp" | awk -F'\t' -v n="$2" '$1=="profile_hash"{h=$2} $1=="sites"{s=$2} $1=="removed_non_acgt"{x=$2} END{print h"\t"n"\t"s"\t"x}' >> "$out/hashes.tsv"; }
uf() { # raw masked name
  "$UF" "$tmp/$1.castp" "$tmp/$2.castp" "$tmp/$3.castp" | awk -F'\t' -v n="$3" '$1=="profile_hash"{h=$2} $1=="sites"{s=$2} END{print h"\t"n"\t"s"\tNA"}' >> "$out/hashes.tsv"; }
for s in $samples; do
  prof "$d/$s.native.masked.fa.gz" "$s.native.0.m"; prof "$d/$s.native.raw.fa.gz" "$s.native.0.r"; uf "$s.native.0.r" "$s.native.0.m" "$s.native.0.uf"
done
for L in 50 30 20 15 10; do for arm in asm remask; do
  have=()
  for s in $samples; do
    [[ -s $d/$s.$arm.$L.masked.fa.gz ]] || continue
    prof "$d/$s.$arm.$L.masked.fa.gz" "$s.$arm.$L.m"
    if [[ $arm == asm ]]; then prof "$d/$s.asm.$L.raw.fa.gz" "$s.asm.$L.r"; raw="$s.asm.$L.r"; else raw="$s.native.0.r"; fi
    uf "$raw" "$s.$arm.$L.m" "$s.$arm.$L.uf"; have+=("$s")
  done
  [[ ${#have[@]} -ge 1 ]] || continue
  for k in m uf; do
    "$CAST" dist $tmp/*.native.0.$k.castp $(for s in "${have[@]}"; do echo "$tmp/$s.$arm.$L.$k.castp"; done) > "$out/$arm.$L.$k.tsv"
  done
  if [[ $arm == asm ]]; then
    "$CAST" dist --recomb-filter off $tmp/*.native.0.r.castp $(for s in "${have[@]}"; do echo "$tmp/$s.asm.$L.r.castp"; done) > "$out/asm.$L.r.tsv"
  fi
  rm -f $tmp/*.$arm.$L.*.castp
done; done
