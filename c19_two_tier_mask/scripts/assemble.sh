#!/bin/bash
# Rebuild the ONT 30x and Illumina arms of cast analysis/nanopore for one isolate and write
# the C19 mask tiers. Same tools, versions, settings and seeds as cast's
# analysis/nanopore/scripts/assemble.sh; the ONT 100x arm is skipped (C19's claim is about 30x),
# and mask.py is replaced by mask_tiers.py, whose strict output is the same agreement mask.
# Usage: assemble.sh ISOLATE   (ONT_ROOT laid out as in cast analysis/nanopore/README.md)
set -euo pipefail
iso=$1; T=${THREADS:-4}; HERE=$(cd $(dirname $0) && pwd)
R=${ONT_ROOT:-/home/user/ont}; W=$R/work/$iso; mkdir -p $W; cd $W
export MAMBA_ROOT_PREFIX=${TOOLS:-/home/user/tools}/mamba; MM=${TOOLS:-/home/user/tools}/bin/micromamba
asm() { $MM run -n asm "$@"; }; med() { $MM run -n medaka1 "$@"; }
line=$(awk -v i=$iso '$1==i' $R/meta/samples.tsv); truth=$(echo "$line" | cut -f2); irun=$(echo "$line" | cut -f6)
log() { echo "$(date -u +%FT%TZ) $iso $*" >> $R/run.log; }
[ -s truth.fa ] || zcat $R/truth/$truth.fna.gz > truth.fa
G=$(grep -v '>' truth.fa | tr -d '\n' | wc -c)
tiers() { # arm bam
  asm samtools mpileup -a -B -q 1 -Q 0 -d 0 -f $1.asm.fa $2 2>/dev/null \
    | python3 -I $HERE/mask_tiers.py $1.asm.fa $1.maskref.fa $1.tiers.fa $1.masked.tsv.gz 2> $1.mask.txt
}
if [ ! -s ont.filt.fq.gz ]; then asm seqkit seq -j $T -m 1000 -Q 10 $R/reads/$iso.ont.raw.fq.gz -o ont.filt.fq.gz; fi
c=30
[ -s ont$c.fq.gz ] || asm rasusa reads -c $c -g $G -s 42 -o ont$c.fq.gz ont.filt.fq.gz
if [ ! -s ont$c.asm.fa ]; then
  [ -s flye$c/assembly.fasta ] || { log "flye $c start"; asm flye --nano-hq ont$c.fq.gz -o flye$c -t $T > /dev/null 2>&1; }
  log "medaka $c start"; med medaka_consensus -i ont$c.fq.gz -d flye$c/assembly.fasta -o medaka$c -t $T -m ${MEDAKA_MODEL:-r1041_e82_400bps_sup_v4.3.0} > medaka$c.log 2>&1
  cp medaka$c/consensus.fasta ont$c.asm.fa; log "ont$c done"
fi
if [ ! -s ont$c.tiers.fa ]; then
  asm sh -c "minimap2 -t $T -ax map-ont ont$c.asm.fa ont$c.fq.gz | samtools sort -@2 -o ont$c.bam - && samtools index ont$c.bam && samtools faidx ont$c.asm.fa"
  tiers ont$c ont$c.bam; rm -f ont$c.bam ont$c.bam.bai; log "ont$c tiers done"
fi
if [ "$irun" != "NA" ]; then
  if [ ! -s ill.asm.fa ]; then
    log "shovill start"; $MM run -n shovill shovill --R1 $R/reads/${iso}.ill_1.fq.gz --R2 $R/reads/${iso}.ill_2.fq.gz --outdir shovill --cpus $T --ram 12 --force > shovill.log 2>&1
    cp shovill/contigs.fa ill.asm.fa; log "shovill done"
  fi
  if [ ! -s ill.tiers.fa ]; then
    asm sh -c "bwa index ill.asm.fa 2>/dev/null && bwa mem -t $T ill.asm.fa $R/reads/${iso}.ill_1.fq.gz $R/reads/${iso}.ill_2.fq.gz 2>/dev/null | samtools sort -@2 -o ill.bam - && samtools index ill.bam && samtools faidx ill.asm.fa"
    tiers ill ill.bam; rm -f ill.bam ill.bam.bai; log "ill tiers done"
  fi
fi
# Assembly-to-truth alignments, used only to label site names as correct or wrong.
for a in ont30 ill; do
  [ -s $a.asm.fa ] && [ ! -s $a.truth.paf ] && asm minimap2 -t $T -c --cs -x asm5 truth.fa $a.asm.fa > $a.truth.paf 2>/dev/null
done
rm -rf flye$c/00-assembly flye$c/10-consensus flye$c/20-repeat flye$c/30-contigger flye$c/40-polishing medaka$c/*.bam* medaka$c/*.hdf shovill/*.bam* 2>/dev/null || true
log "C19 ALL DONE"
