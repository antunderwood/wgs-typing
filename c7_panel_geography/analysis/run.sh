#!/usr/bin/env bash
# C7 panel geography test, end to end. Usage:
#   CAST_REPO=/path/to/cast analysis/run.sh WORK_DIR [THREADS]
# CAST_REPO: antunderwood/cast at 9c69617, built with `cargo build --release`.
# Needs ../c7_site_tables built (`cargo build --release` there) for sitetab.
# NCBI releases change daily: results/*_{north,world,south}.tsv record the
# accessions drawn, so step 1 can be skipped by copying them into WORK_DIR.
set -euo pipefail
work=$1; threads=${2:-4}
here=$(cd "$(dirname "$0")" && pwd)
: "${CAST_REPO:?set CAST_REPO}"
cast="$CAST_REPO/target/release/cast"; R="$CAST_REPO/analysis/m4_exclusion_species/results"
D="$CAST_REPO/analysis/discordance/results"
S="$here/../../c7_site_tables/target/release/sitetab"
mkdir -p "$work/pd" "$work/p" && cd "$work"
declare -A ORG=([campy]=Campylobacter [pneu]=Streptococcus_pneumoniae)
declare -A SPN=([campy]="Campylobacter jejuni" [pneu]="Streptococcus pneumoniae")
declare -A TEST=([campy]="$R/campy.genomes.tsv $R/heldout_campy.genomes.tsv" [pneu]="$R/heldout_pneu.genomes.tsv")
panels="north world south north2"
fixed=0:0,tg:1:3000:2:2000,tg:1:10000:2:2000,tg:1:30000:2:2000
for sp in ${SPECIES:-campy pneu}; do
  org=${ORG[$sp]}; B=https://ftp.ncbi.nlm.nih.gov/pathogen/Results/$org/latest_snps
  # 1. metadata, clusters, panels of 400: north, world, south (seed 20261213)
  #    and north2, a second North panel (seed 20261214) for the resampling noise floor
  for m in $panels; do
    mode=${m%2}; seed=20261213; [[ $m == *2 ]] && seed=20261214
    if [[ ! -s ${sp}_$m.tsv ]]; then
      if [[ ! -s pd/$org.tsv ]]; then
        pdg=$(curl -s $B/Metadata/ | grep -o 'PDG[0-9.]*\.metadata\.tsv' | head -1 | sed 's/.metadata.tsv//')
        python3 -I "$CAST_REPO/analysis/m4_exclusion_species/pd_fetch.py" "$org" "$pdg" pd/$org.tsv
        curl -s --retry 5 -o pd/$org.clusters.tsv $B/Clusters/$pdg.reference_target.cluster_list.tsv
      fi
      python3 -I "$here/select_panel_geo.py" $mode pd/$org.tsv pd/$org.clusters.tsv "${SPN[$sp]}" 400 $seed ${sp}_$m.tsv ${TEST[$sp]}
    fi
  done
  (echo asm_acc; awk -v o=$org -F'\t' '$1==o{print $2; print $3}' $D/species_ncbi_vs_cast_pairs.tsv | sort -u) > ${sp}_pairgenomes.tsv
  (echo -e "pair_id\tprofile_a\tprofile_b"; awk -v o=$org -v w="$work" -F'\t' '$1==o{print $2"|"$3"\t"w"/p/"$2".castp\t"w"/p/"$3".castp"}' $D/species_ncbi_vs_cast_pairs.tsv) > ${sp}_pairs.tsv
  # 2. download and profile (raw assemblies, as in C7). Panels whose table is
  #    already built are skipped, so panel profiles may be deleted after step 3
  #    (each is about 30 MB; four panels of both species need about 120 GB).
  need="${sp}_pairgenomes.tsv"; for m in $panels; do [[ -s ${sp}_$m.cassite ]] || need="$need ${sp}_$m.tsv"; done
  for f in $need; do python3 -I "$CAST_REPO/analysis/m3_dominant_clone/download.py" $f asm 8; done
  for f in $need; do tail -n+2 $f | cut -f1; done | sort -u | \
    xargs -P "$threads" -I{} sh -c "[ -s p/{}.castp ] || $cast profile -o p/{}.castp asm/{}.fna.gz > p/{}.log"
  # 3. tables
  for m in $panels; do
    tail -n+2 ${sp}_$m.tsv | cut -f1 | sed "s|^|$work/p/|; s|$|.castp|" > ${sp}_$m.list
    [[ -s ${sp}_$m.cassite ]] || $S build --list ${sp}_$m.list --species "${SPN[$sp]}" --label $sp-$m-2026-12-13 -o ${sp}_$m.cassite > ${sp}_$m.build
  done
  # 4. the same pairs under each table, settings fixed in C7 section 7
  $S study --table $(for m in $panels; do echo ${sp}_$m.cassite; done) --pairs ${sp}_pairs.tsv --threads "$threads" --rules $fixed > ${sp}_study_geo.tsv
done
# 5. score and compare
for sp in campy pneu; do
  org=${ORG[$sp]}
  python3 -I "$here/score_geo.py" ${sp}_study_geo.tsv $D/species_ncbi_vs_cast_pairs.tsv $D/recomb_pairs.tsv $org pd/$org.tsv ${sp}_geo
  python3 -I "$here/compare_tables.py" 1 $(for m in $panels; do echo ${sp}_$m.cassite; done) > ${sp}_sites.tsv
done
for sp in campy pneu; do for m in $panels; do
  echo -e "$sp\t$m\t$(grep site_table ${sp}_$m.build | cut -f2)\t$(grep ^sites ${sp}_$m.build | cut -f2)"
done; done | sed "1i species\tpanel\tsite_table_sha256\tsites" > tables.tsv
