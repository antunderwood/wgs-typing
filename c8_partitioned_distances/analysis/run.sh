#!/usr/bin/env bash
# C8 partitioned-distance study, end to end. Usage:
#   CAST_REPO=/path/to/cast analysis/run.sh WORK_DIR [THREADS]
# CAST_REPO: a checkout of antunderwood/cast at 9c69617 (the commit Cargo.toml
# pins), built with `cargo build --release`. It supplies the cast binary, the
# genome lists of the exclusion study (analysis/m4_exclusion_species/results),
# the NCBI pair table (analysis/discordance/results) and the downloader.
# Needs about 15 GB of memory (the Enterobacteriaceae plasmid table), 60 GB of
# disk (profiles are about 100 MB each) and about 5 hours on 4 cores, most of it the PLSDB
# table builds and the Klebsiella pair run (about 1 hour of wall time on 3 threads).
# NCBI Pathogen Detection metadata changes daily: the study used Klebsiella
# PDG000000012.2605 and Staphylococcus_aureus PDG000000073.1352.
set -euo pipefail
work=$1; threads=${2:-4}
here=$(cd "$(dirname "$0")" && pwd); crate=$(cd "$here/.." && pwd)
: "${CAST_REPO:?set CAST_REPO}"
cast="$CAST_REPO/target/release/cast"; R="$CAST_REPO/analysis/m4_exclusion_species/results"
D="$CAST_REPO/analysis/discordance/results"; DL="$CAST_REPO/analysis/m3_dominant_clone/download.py"
(cd "$crate" && cargo build --release -q); P="$crate/target/release/partdist"
mkdir -p "$work/plsdb" "$work/p" "$work/sk" "$work/holdsh" && cd "$work"

# 1. PLSDB 2024_05_31_v2 (figshare 10.6084/m9.figshare.27252609.v2). No licence is
#    stated, so the files are fetched, not redistributed. MD5s from figshare.
fs=https://ndownloader.figshare.com/files
for x in 49859772:sequences.fasta.bz2:11e4e64f972e61f3183fd0af26163f2a 49859742:nuccore.csv:b38597fbcf9c00ec76f40c55c2211ba7 \
         49859727:taxonomy.csv:862b3bf17afdf8feca708aaae7a4be08 49859715:assembly.csv:79e50d707fb1a09deb403735ff7105db \
         49859712:biosample.csv:d2390b995e186c5417fafbf07699d5b4; do
  IFS=: read -r id f md5 <<< "$x"
  [[ -s plsdb/$f ]] || curl -sL --retry 5 -o plsdb/$f $fs/$id
  echo "$md5  plsdb/$f" | md5sum -c --quiet
done

declare -A ORG=([kleb]=Klebsiella [saur]=Staphylococcus_aureus)
declare -A RANK=([kleb]="family Enterobacteriaceae Klebsiella_pneumoniae" [saur]="genus Staphylococcus Staphylococcus_aureus")
declare -A PDG=([kleb]=PDG000000012.2605 [saur]=PDG000000073.1352)
SRC="PLSDB 2024_05_31_v2 figshare 10.6084/m9.figshare.27252609.v2 sequences.fasta.bz2 md5 11e4e64f972e61f3183fd0af26163f2a"
for sp in kleb saur; do
  org=${ORG[$sp]}
  # 2. Test genomes: all genomes of the exclusion study, main and held-out sets.
  (echo asm_acc; cat $R/$sp.genomes.tsv $R/heldout_$sp.genomes.tsv | grep -v asm_acc | cut -f1 | sort -u) > $sp.genomes.tsv
  python3 -I "$DL" $sp.genomes.tsv asm_$sp 8
  [[ -s pd_$org.tsv ]] || curl -s --retry 5 -o pd_$org.tsv \
    https://ftp.ncbi.nlm.nih.gov/pathogen/Results/$org/latest_snps/Metadata/${PDG[$sp]}.metadata.tsv
  python3 -I - $sp.genomes.tsv pd_$org.tsv $sp.biosamples.txt <<'E'
import sys
want = {l.strip() for l in open(sys.argv[1]) if l.startswith("GCA")}
f = open(sys.argv[2]); h = f.readline().rstrip("\n").split("\t"); I = {k: i for i, k in enumerate(h)}
bs = {x[I["biosample_acc"]] for x in (l.rstrip("\n").split("\t") for l in f)
      if x[I["asm_acc"]] in want and x[I["biosample_acc"]] not in ("", "NULL")}
open(sys.argv[3], "w").write("\n".join(sorted(bs)) + "\n")
E
  # 3. Plasmid records, held-out complete genomes, chromosome panel.
  python3 -I "$here/select_plasmids.py" plsdb ${RANK[$sp]} 10 20261212 $sp.biosamples.txt ${sp}_pls
  (echo asm_acc; tail -n+2 ${sp}_pls.holdout.tsv | cut -f1 | sed 's/^GCF_/GCA_/') > ${sp}_holdout.genomes.tsv
  python3 -I "$DL" ${sp}_holdout.genomes.tsv hold 4
  python3 -I "$DL" ${sp}_pls.chrom_panel.tsv chrom_$sp 8
  # 4. Tables: plasmid sites minus sites seen on any panel chromosome.
  bzcat plsdb/sequences.fasta.bz2 | $P table-build --include ${sp}_pls.include --chunk 300000000 \
    --label $sp-plsdb2024-c8 --source "$SRC; ${RANK[$sp]% *} minus test and holdout BioSamples" -o $sp.cpl
  zcat chrom_$sp/*.fna.gz | awk '/^>/{keep=(tolower($0) !~ /plasmid/)} keep' | $P table-build --label $sp-chromosomes-c8 \
    --source "chromosome records (header without 'plasmid') of the 200 GenBank assemblies in ${sp}_chrom_panel.tsv" -o ${sp}_chrom.cpl
  $P table-subtract $sp.cpl ${sp}_chrom.cpl -o ${sp}_pc.cpl
  # 5. Validation on held-out complete genomes, whole and cut into 50 kb and 10 kb pieces.
  for acc in $(tail -n+2 ${sp}_holdout.genomes.tsv); do for pc in 0 50000 10000; do
    python3 -I "$here/shred.py" hold/$acc.fna.gz $pc holdsh/$acc.$pc.fna holdsh/$acc.$pc.truth.tsv
    $cast profile -o holdsh/$acc.$pc.castp holdsh/$acc.$pc.fna > /dev/null
  done; done
  $P split --table ${sp}_pc.cpl --min-permille 100 --out-dir holdsplit_$sp \
    $(for a in $(tail -n+2 ${sp}_holdout.genomes.tsv); do echo holdsh/$a.{0,50000,10000}.castp; done) > /dev/null
  # 6. Profiles, split, sketches.
  tail -n+2 $sp.genomes.tsv | xargs -P "$threads" -I{} sh -c \
    "[ -s p/{}.castp ] || $cast profile -o p/{}.castp asm_$sp/{}.fna.gz > p/{}.log; [ -s sk/{}.casts ] || $cast sketch -o sk/{}.casts p/{}.castp > /dev/null"
  $P split --table ${sp}_pc.cpl --min-permille 100 --out-dir split_$sp --threads "$threads" \
    $(tail -n+2 $sp.genomes.tsv | sed 's|^|p/|; s|$|.castp|') > split_$sp.tsv
  # 7. Pairs: sketch shortlist (3 or fewer mismatches) plus every NCBI-cluster pair.
  $cast sketch-dist $(tail -n+2 $sp.genomes.tsv | sed 's|^|sk/|; s|$|.casts|') > $sp.skd.tsv
done
for f in p/*.log; do echo -e "$(grep profile_hash $f | cut -f2)\t$(basename $f .log)"; done > hash2acc.tsv
python3 -I "$here/select_pairs.py" hash2acc.tsv $D/species_ncbi_vs_cast_pairs.tsv
python3 -I "$here/score_holdout.py" holdout.tsv saur:holdsplit_saur:holdsh:saur_holdout.genomes.tsv kleb:holdsplit_kleb:holdsh:kleb_holdout.genomes.tsv
for sp in kleb saur; do
  org=${ORG[$sp]}
  # 8. Pair runs, then the strict accessory measure on every pair with d_f1 <= 10
  #    (presence in the other genome's whole assembly, any copy number).
  $P pairs --pairs $sp.pairs.tsv --profile-dir p --split-dir split_$sp --threads "$threads" > $sp.pairs_out.tsv
  awk -F'\t' 'BEGIN{print "name_a\tname_b"} !/^#/ && $1!="a" && $5<=10 {print $1"\t"$2}' $sp.pairs_out.tsv > $sp.close10.tsv
  $P accessory-strict --pairs $sp.close10.tsv --profile-dir p --split-dir split_$sp --asm-dir asm_$sp --threads "$threads" > $sp.close10.strict.tsv
  python3 -I "$here/score.py" $sp.pairs_out.tsv pd_$org.tsv $D/species_ncbi_vs_cast_pairs.tsv $org $sp
  python3 -I "$here/score.py" $sp.pairs_out.tsv pd_$org.tsv $D/species_ncbi_vs_cast_pairs.tsv $org $sp.strict 20 $sp.close10.strict.tsv
  # 9. Technical control: two assemblies of the same BioSample.
  python3 -I "$here/select_replicates.py" pd_$org.tsv 30 20261212 rep_$sp
  python3 -I "$DL" rep_$sp.genomes.tsv asm_rep 8
  mkdir -p prep
  tail -n+2 rep_$sp.genomes.tsv | xargs -P "$threads" -I{} sh -c "[ -s prep/{}.castp ] || $cast profile -o prep/{}.castp asm_rep/{}.fna.gz > /dev/null"
  $P split --table ${sp}_pc.cpl --min-permille 100 --out-dir split_rep --threads "$threads" \
    $(tail -n+2 rep_$sp.genomes.tsv | sed 's|^|prep/|; s|$|.castp|') > split_rep_$sp.tsv
  cut -f1,2 rep_$sp.pairs.tsv > rep_$sp.p2.tsv
  $P pairs --pairs rep_$sp.p2.tsv --profile-dir prep --split-dir split_rep --threads "$threads" > rep_$sp.pairs_out.tsv
  $P accessory-strict --pairs rep_$sp.p2.tsv --profile-dir prep --split-dir split_rep --asm-dir asm_rep --threads "$threads" > rep_$sp.strict.tsv
done
# 10. Of the profile accessory sites of each Klebsiella draft, the share present
#     in the long-read assembly of the same BioSample in some copy number.
mkdir -p repchk
echo -e "a\tb\tprofile_acc_sites\tin_b_assembly\tshare" > rep_kleb.collapsed.tsv
tail -n+2 rep_kleb.p2.tsv | while read -r a b; do
  zcat asm_rep/$b.fna.gz | $P table-build --label "$b-all" --source "$b whole assembly" -o repchk/$b.cpl > /dev/null
  echo -e "$a\t$b\t$(python3 "$here/collapsed.py" prep/$a.castp prep/$b.castp repchk/$b.cpl)" >> rep_kleb.collapsed.tsv
done
