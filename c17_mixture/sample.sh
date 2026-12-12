#!/usr/bin/env bash
# One sample: subsample reads to D-fold (default 50), assemble (SKESA), map own reads (bwa mem),
# mask (SPEC 7.2 agreement rule, pileup_stats.py), profile (cast), extract ambiguous sites.
# Unmixed:  sample.sh NAME GENOME_SIZE WORK RUN
# Mixture:  sample.sh NAME GENOME_SIZE WORK RUN_MAJOR RUN_MINOR MINOR_FRACTION
#   major reads subsampled to (1-f)*D with seed 42, minor to f*D with seed 43, then pooled.
# Outputs WORK/out/NAME.{castp,amb.tsv} (cast profile on the masked FASTA, as cast's mask_one.sh),
#   NAME.{r7.castp,r7.amb.tsv} (record 0007 order, profile7.py), alleles.tsv.gz, mask.txt, asm.txt, asm.fa.gz, masked.fa.gz
set -euo pipefail
name=$1 g=$2 w=$3 r1=$4 r2=${5:-} f=${6:-}
D=${DEPTH:-50}; T=${THREADS:-4}
here="$(cd "$(dirname "$0")" && pwd)"; cast=${CAST_BIN:-/home/user/cast/target/release/cast}
export MAMBA_ROOT_PREFIX=${TOOLS:-/home/user/tools}/mamba; X="${TOOLS:-/home/user/tools}/bin/micromamba run -n mix"
o=$w/out; mkdir -p "$o"; [[ -s $o/$name.amb.tsv ]] && exit 0
t=$w/tmp_$name; rm -rf "$t"; mkdir -p "$t"; cd "$t"
R=$w/reads
if [[ -z $f ]]; then
  $X rasusa reads -c "$D" -g "$g" -s 42 -o a1.fq -o a2.fq "$R/${r1}_1.fq.gz" "$R/${r1}_2.fq.gz" 2> rasusa.log
else
  cM=$(python3 -c "print(round((1-$f)*$D, 4))"); cm=$(python3 -c "print(round($f*$D, 4))")
  $X rasusa reads -c "$cM" -g "$g" -s 42 -o M1.fq -o M2.fq "$R/${r1}_1.fq.gz" "$R/${r1}_2.fq.gz" 2> rasusa.log
  $X rasusa reads -c "$cm" -g "$g" -s 43 -o m1.fq -o m2.fq "$R/${r2}_1.fq.gz" "$R/${r2}_2.fq.gz" 2>> rasusa.log
  cat M1.fq m1.fq > a1.fq; cat M2.fq m2.fq > a2.fq; rm M?.fq m?.fq
fi
$X skesa --reads a1.fq,a2.fq --cores "$T" --memory 12 --contigs_out asm.fa > /dev/null 2> skesa.log
$X bwa index asm.fa 2> /dev/null
$X bwa mem -t "$T" asm.fa a1.fq a2.fq 2> /dev/null | $X samtools sort -@2 -o a.bam - 2> /dev/null
$X samtools index a.bam; $X samtools faidx asm.fa
$X samtools mpileup -a -B -q 1 -Q 0 -d 0 -f asm.fa a.bam 2> /dev/null \
  | python3 -I "$here/pileup_stats.py" asm.fa masked.fa alleles.tsv 2> "$o/$name.mask.txt"
"$cast" profile masked.fa -o "$o/$name.castp" > /dev/null
python3 -I "$here/ambig_sites.py" masked.fa alleles.tsv "$cast" amb.tsv 2>> "$o/$name.mask.txt"
python3 -I "$here/profile7.py" asm.fa masked.fa alleles.tsv "$cast" "$o/$name.r7.castp" "$o/$name.r7.amb.tsv" 2>> "$o/$name.mask.txt"
gzip -n -c asm.fa > "$o/$name.asm.fa.gz"; gzip -n -c masked.fa > "$o/$name.masked.fa.gz"
awk '!/^>/{n+=length($0)} /^>/{c++} END{print "contigs\t"c"\nlength\t"n}' asm.fa > "$o/$name.asm.txt"
gzip -n -c alleles.tsv > "$o/$name.alleles.tsv.gz"; mv amb.tsv "$o/$name.amb.tsv"
cd "$w"; rm -rf "$t"
