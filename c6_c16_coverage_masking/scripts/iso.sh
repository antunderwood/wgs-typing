#!/usr/bin/env bash
# One isolate: native and downsampled assemblies, SPEC 7.2 mask (agreement rule), CAST profiles.
# Usage: iso.sh SAMPLE RUN OUT_DIR   (env LEVELS="50 30 20 15 10", THREADS=4, CAST=path, SCRIPTS=dir)
# Arms per level L: asm (reads downsampled to L, SKESA, own reads mapped to own assembly, mask)
#                   remask (native assembly, downsampled reads mapped, mask): isolates the mask effect.
# Keeps per level: <s>.<arm>.<L>.masked.fa.gz, .raw.fa.gz (asm arm), .mask.tsv, .reads.tsv. Deletes reads.
set -euo pipefail
s=$1 run=$2 out=$3
T=${THREADS:-4}; LEVELS=${LEVELS:-"50 30 20 15 10"}
CAST=${CAST:-cast}; SC=${SCRIPTS:-$(cd "$(dirname "$0")" && pwd)}
mkdir -p "$out"; [[ -e $out/$s.done || -e $out/$s.dup ]] && exit 0
mkdir "$out/lock_$s" 2>/dev/null || exit 0
tmp=$out/tmp_$s
# A failed run must not leave its reads behind: tmp dirs of failed runs filled the disk on 12 Dec.
trap 'rc=$?; cd "$out"; rm -rf "$tmp"; rmdir "$out/lock_$s" 2>/dev/null; exit $rc' EXIT
rm -rf "$tmp"; mkdir -p "$tmp"; cd "$tmp"
ok=0; for i in 1 2 3 4 5; do curl -sS --fail -o run.sra "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run" && { ok=1; break; }; sleep $((i*5)); done
[[ $ok == 1 ]] || { echo "download failed" > "$out/$s.fail"; exit 1; }
fasterq-dump --split-files -e $T -O . ./run.sra >/dev/null 2>&1; rm -f run.sra
[[ -s run_1.fastq && -s run_2.fastq ]] || { echo "not paired" > "$out/$s.fail"; exit 1; }
mv run_1.fastq L0_1.fq; mv run_2.fastq L0_2.fq; rm -f run.fastq
mask() { # asm r1 r2 prefix
  bwa index "$1" 2>/dev/null; samtools faidx "$1"
  bwa mem -t $T "$1" "$2" "$3" 2>/dev/null | samtools sort -@2 -o m.bam - 2>/dev/null; samtools index m.bam
  samtools mpileup -a -B -q 1 -Q 0 -d 0 -f "$1" m.bam 2>/dev/null | python3 -I "$SC/mask_stats.py" "$1" "$4.masked.fa" "$4.mask.tsv"
  gzip -n -f "$4.masked.fa"; rm -f m.bam m.bam.bai "$1".{amb,ann,bwt,pac,sa,fai}
}
readstats() { seqkit stats -T -a "$1" "$2" | awk -F'\t' 'NR>1{n+=$4;b+=$5;l=$7} END{print "reads\t"n"\nbases\t"b"\nmean_len\t"l}'; }
# native
readstats L0_1.fq L0_2.fq > "$out/$s.native.reads.tsv"
# Same run deposited twice (e.g. SRA and ENA accessions of one library): identical read and base
# counts to an isolate already in this species. Record the twin in <s>.dup and stop.
twin=$(for f in "$out"/*.native.reads.tsv; do {  [[ $f == "$out/$s.native.reads.tsv" ]] && continue
  [[ $f -ot "$out/$s.native.reads.tsv" ]] && cmp -s <(head -2 "$f") <(head -2 "$out/$s.native.reads.tsv") && basename "$f" .native.reads.tsv; } || true; done | head -1)
if [[ -n $twin ]]; then echo -e "twin\t$twin" > "$out/$s.dup"; rm -f "$out/$s.native.reads.tsv"; cd "$out"; rm -rf "$tmp"; exit 0; fi
skesa --reads L0_1.fq,L0_2.fq --cores $T --memory ${SKESA_MEM:-$((12 / (4 / T)))} --contigs_out nat.fa >/dev/null 2>&1
gsize=$(awk '!/^>/{n+=length($0)} END{print n}' nat.fa)
bases=$(awk '$1=="bases"{print $2}' "$out/$s.native.reads.tsv")
cov=$(awk -v b=$bases -v g=$gsize 'BEGIN{printf "%.1f", b/g}')
printf "genome_size\t%s\nnative_cov\t%s\n" $gsize $cov >> "$out/$s.native.reads.tsv"
gzip -n -c nat.fa > "$out/$s.native.raw.fa.gz"
mask nat.fa L0_1.fq L0_2.fq "$out/$s.native"
for L in $LEVELS; do
  awk -v c=$cov -v l=$L 'BEGIN{exit !(c >= 1.1*l)}' || continue
  rasusa reads -c $L -g $gsize -s 42 -o d_1.fq -o d_2.fq L0_1.fq L0_2.fq 2>/dev/null
  readstats d_1.fq d_2.fq > "$out/$s.asm.$L.reads.tsv"
  skesa --reads d_1.fq,d_2.fq --cores $T --memory ${SKESA_MEM:-$((12 / (4 / T)))} --contigs_out a.fa >/dev/null 2>&1 || : > a.fa
  if [[ -s a.fa ]]; then gzip -n -c a.fa > "$out/$s.asm.$L.raw.fa.gz"; mask a.fa d_1.fq d_2.fq "$out/$s.asm.$L"; fi
  cp nat.fa n2.fa; mask n2.fa d_1.fq d_2.fq "$out/$s.remask.$L"; rm -f n2.fa
  rm -f d_1.fq d_2.fq a.fa
done
cd "$out"; rm -rf "$tmp"; date -u +%FT%TZ > "$out/$s.done"
