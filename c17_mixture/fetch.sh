#!/usr/bin/env bash
# Download one SRA run (NCBI open-data bucket on AWS, as cast's mask_one.sh), split, and cap at
# 100-fold with rasusa seed 42. Usage: fetch.sh RUN GENOME_SIZE WORK  ->  WORK/reads/RUN_{1,2}.fq.gz
set -euo pipefail
run=$1 g=$2 w=$3
export MAMBA_ROOT_PREFIX=${TOOLS:-/home/user/tools}/mamba; X="${TOOLS:-/home/user/tools}/bin/micromamba run -n mix"
mkdir -p "$w/reads"; [[ -s $w/reads/${run}_2.fq.gz ]] && exit 0
t=$w/tmp_$run; rm -rf "$t"; mkdir -p "$t"; cd "$t"
ok=0; for i in 1 2 3 4 5; do curl -sS --fail -o run.sra "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run" && { ok=1; break; }; sleep $((i * 5)); done
[[ $ok == 1 ]] || { echo "$run: download failed" >&2; exit 1; }
$X fasterq-dump --split-files -e 4 -O . ./run.sra > /dev/null 2>&1; rm run.sra
[[ -s run_1.fastq && -s run_2.fastq ]] || { echo "$run: no paired reads" >&2; exit 1; }
$X rasusa reads -c 100 -g "$g" -s 42 -o r1.fq.gz -o r2.fq.gz run_1.fastq run_2.fastq 2> /dev/null
mv r1.fq.gz "$w/reads/${run}_1.fq.gz"; mv r2.fq.gz "$w/reads/${run}_2.fq.gz"; cd "$w"; rm -rf "$t"
