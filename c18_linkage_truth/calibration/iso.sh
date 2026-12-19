#!/usr/bin/env bash
# One isolate for C18: fetch reads (SRA object, AWS mirror), cap at 100-fold (rasusa seed 42), SKESA, map own reads (bwa mem),
# SPEC 7.2 agreement mask (c17_mixture/pileup_stats.py), record 0007 profile (c17_mixture/profile7.py).
# Usage: iso.sh SP RUN WORK      (SP: campy, ecoli, salm or tb)
# Writes WORK/out/RUN.castp and WORK/out/RUN.stats (key<TAB>value). Reads and temporary files are deleted.
set -euo pipefail
sp=$1 run=$2 w=$3; T=${THREADS:-2}; CAP=${CAP:-100}
here="$(cd "$(dirname "$0")" && pwd)"; c17="$here/../../c17_mixture"
cast=${CAST_BIN:-/home/user/cast/target/release/cast}
export MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX:-/opt/mm/root}; B=$MAMBA_ROOT_PREFIX/envs/bio/bin
declare -A G=([campy]=1700000 [ecoli]=5200000 [salm]=4800000 [tb]=4400000)
o=$w/out; mkdir -p "$o"; [[ -s $o/$run.stats ]] && exit 0
t=$w/tmp/$run; rm -rf "$t"; mkdir -p "$t"; cd "$t"
# reads: the SRA object from the AWS Open Data mirror (fast here), unpacked with fasterq-dump
for i in 1 2 3 4 5; do curl -sf -m 3600 -o "$run.sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run" && break; sleep $((i*20)); done
[[ -s $run.sra ]] || { echo "download failed $run" >&2; exit 1; }
"$B/fasterq-dump" --split-3 -e "$T" -t "$t" -O . "./$run.sra" > /dev/null 2>&1; rm -f "$run.sra"
r1=$(ls *_1.fastq 2>/dev/null || true); r2=$(ls *_2.fastq 2>/dev/null || true)
if [[ -n $r1 && -n $r2 ]]; then
  "$B/rasusa" reads -c "$CAP" -g "${G[$sp]}" -s 42 -o a1.fq -o a2.fq "$r1" "$r2" 2> rasusa.log
  rm -f "$r1" "$r2" *.fastq; reads="a1.fq,a2.fq"; mapr="a1.fq a2.fq"; layout=PAIRED
else
  s=$(ls *.fastq | grep -v '_[12].fastq' | head -1); [[ -n $s ]] || s=$(ls *.fastq | head -1)
  "$B/rasusa" reads -c "$CAP" -g "${G[$sp]}" -s 42 -o a1.fq "$s" 2> rasusa.log
  rm -f *.fastq; reads="a1.fq"; mapr="a1.fq"; layout=SINGLE
fi
bases=$(awk 'NR%4==2{n+=length($0)} END{print n+0}' a1.fq ${mapr#a1.fq})
# SKESA's mate-pair connection step can run for hours on some libraries. After SKESA_TIMEOUT (default 25 min)
# (paired runs only) the paired run is stopped and the two read files are assembled as unpaired libraries instead (asm_mode).
asm_mode=default
if ! timeout "$([[ $layout == PAIRED ]] && echo "${SKESA_TIMEOUT:-1500}" || echo 0)" "$B/skesa" --reads "$reads" --cores "$T" --memory 12 --contigs_out asm.fa > /dev/null 2> skesa.log; then
  [[ $layout == PAIRED ]] || exit 1
  asm_mode=unpaired_after_timeout; rm -f asm.fa
  "$B/skesa" --reads a1.fq --reads a2.fq --cores "$T" --memory 12 --contigs_out asm.fa > /dev/null 2> skesa.log
fi
"$B/bwa" index asm.fa 2> /dev/null
"$B/bwa" mem -t "$T" asm.fa $mapr 2> /dev/null | "$B/samtools" sort -@1 -o a.bam - 2> /dev/null
"$B/samtools" index a.bam; "$B/samtools" faidx asm.fa
"$B/samtools" mpileup -a -B -q 1 -Q 0 -d 0 -f asm.fa a.bam 2> /dev/null \
  | python3 -I "$c17/pileup_stats.py" asm.fa masked.fa alleles.tsv 2> mask.txt
python3 -I "$c17/profile7.py" asm.fa masked.fa alleles.tsv "$cast" "$o/$run.castp" amb.tsv 2>> mask.txt
python3 -I - "$o/$run.stats" asm.fa mask.txt "$bases" "${G[$sp]}" "$layout" "$sp" "$asm_mode" <<'PY'
import sys
out, asm, mask, bases, g, layout, sp, asm_mode = sys.argv[1:]
L = []; cur = 0
for l in open(asm):
    if l.startswith(">"):
        if cur: L.append(cur)
        cur = 0
    else: cur += len(l.strip())
if cur: L.append(cur)
L.sort(reverse=True); tot = sum(L); acc = 0
for x in L:
    acc += x
    if acc >= tot / 2: n50 = x; break
kv = {"sp": sp, "layout": layout, "bases_used": bases, "depth_used": round(int(bases) / int(g), 1),
      "contigs": len(L), "asm_length": tot, "n50": n50, "asm_mode": asm_mode}
for l in open(mask):
    p = l.strip().split()
    if len(p) == 2 and p[0] in ("positions", "masked", "masked_depth", "masked_agreement"): kv[p[0]] = p[1]
if "masked" in kv and "positions" in kv: kv["masked_fraction"] = round(int(kv["masked"]) / int(kv["positions"]), 6)
with open(out + ".tmp", "w") as fh:
    for k, v in kv.items(): fh.write(f"{k}\t{v}\n")
PY
mv "$o/$run.stats.tmp" "$o/$run.stats"; cd "$w"; rm -rf "$t"
