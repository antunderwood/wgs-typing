#!/usr/bin/env bash
# C7 site-table study, end to end. Usage:
#   CAST_REPO=/path/to/cast analysis/run.sh WORK_DIR [THREADS]
# CAST_REPO: a checkout of antunderwood/cast at 9c69617 (the commit Cargo.toml
# pins), built with `cargo build --release`. It supplies the cast binary, the
# test genome lists (analysis/m4_exclusion_species/results), the NCBI pair
# tables (analysis/discordance/results) and the downloader.
# NCBI Pathogen Detection releases change daily. The panels drawn here used
# Campylobacter PDG000000003.2972 and Streptococcus_pneumoniae PDG000000074.792;
# results/*_panel.tsv record the accessions, so steps 1 and 2 can be skipped by
# copying those files into WORK_DIR.
set -euo pipefail
work=$1; threads=${2:-4}
here=$(cd "$(dirname "$0")" && pwd); crate=$(cd "$here/.." && pwd)
: "${CAST_REPO:?set CAST_REPO}"
cast="$CAST_REPO/target/release/cast"; R="$CAST_REPO/analysis/m4_exclusion_species/results"
D="$CAST_REPO/analysis/discordance/results"
(cd "$crate" && cargo build --release -q); S="$crate/target/release/sitetab"
mkdir -p "$work/pd" "$work/p" "$work/sk" && cd "$work"
declare -A ORG=([campy]=Campylobacter [pneu]=Streptococcus_pneumoniae)
declare -A SPN=([campy]="Campylobacter jejuni" [pneu]="Streptococcus pneumoniae")
declare -A TEST=([campy]="$R/campy.genomes.tsv $R/heldout_campy.genomes.tsv" [pneu]="$R/heldout_pneu.genomes.tsv")
for sp in campy pneu; do
  org=${ORG[$sp]}; B=https://ftp.ncbi.nlm.nih.gov/pathogen/Results/$org/latest_snps
  # 1. metadata and cluster list of the current release
  if [[ ! -s $sp\_panel.tsv ]]; then
    pdg=$(curl -s $B/Metadata/ | grep -o 'PDG[0-9.]*\.metadata\.tsv' | head -1 | sed 's/.metadata.tsv//')
    python3 -I "$CAST_REPO/analysis/m4_exclusion_species/pd_fetch.py" "$org" "$pdg" pd/$org.tsv
    curl -s --retry 5 -o pd/$org.clusters.tsv $B/Clusters/$pdg.reference_target.cluster_list.tsv
    # 2. panel: 400 units, none in an NCBI SNP cluster with a test genome
    python3 -I "$here/select_panel.py" pd/$org.tsv pd/$org.clusters.tsv "${SPN[$sp]}" 400 20261212 $sp\_panel.tsv ${TEST[$sp]}
  fi
  (echo asm_acc; for t in ${TEST[$sp]}; do tail -n+2 $t | cut -f1; done | sort -u) > $sp\_test.tsv
  (echo asm_acc; awk -v o=$org -F'\t' '$1==o{print $2; print $3}' $D/species_ncbi_vs_cast_pairs.tsv | sort -u) > $sp\_pairgenomes.tsv
  (echo -e "pair_id\tprofile_a\tprofile_b"; awk -v o=$org -v w="$work" -F'\t' '$1==o{print $2"|"$3"\t"w"/p/"$2".castp\t"w"/p/"$3".castp"}' $D/species_ncbi_vs_cast_pairs.tsv) > $sp\_pairs.tsv
  # 3. download, profile, sketch
  for f in $sp\_test.tsv $sp\_panel.tsv; do python3 -I "$CAST_REPO/analysis/m3_dominant_clone/download.py" $f asm 8; done
  for f in $sp\_test.tsv $sp\_panel.tsv; do tail -n+2 $f | cut -f1; done | sort -u | xargs -P "$threads" -I{} sh -c \
    "[ -s p/{}.castp ] || $cast profile -o p/{}.castp asm/{}.fna.gz > p/{}.log; [ -s sk/{}.casts ] || $cast sketch -o sk/{}.casts p/{}.castp > /dev/null"
done
for f in p/*.log; do echo -e "$(grep profile_hash $f | cut -f2)\t$(basename $f .log)"; done > hash2acc.tsv
for sp in campy pneu; do
  # 4. panels: A (all 400), B (lineage-disjoint), As (random subset of A, size of B)
  tail -n+2 $sp\_panel.tsv | cut -f1 | sed "s|^|$work/p/|; s|$|.castp|" > $sp\_panel.list
  $cast sketch-dist $(for f in $sp\_pairgenomes.tsv $sp\_panel.tsv; do tail -n+2 $f | cut -f1; done | sort -u | sed 's|^|sk/|; s|$|.casts|') > $sp\_sk.tsv
  python3 -I "$here/lineage_split.py" $sp\_sk.tsv hash2acc.tsv $sp\_panel.tsv $sp\_pairgenomes.tsv $sp\_panel_nearest.tsv
  awk -F'\t' -v w="$work" 'NR>1 && $2>=0.002{print w"/p/"$1".castp"}' $sp\_panel_nearest.tsv > $sp\_panelB.list
  python3 -I -c "import random,sys; l=open(sys.argv[1]).read().split(); n=int(sys.argv[2]); open(sys.argv[3],'w').write('\n'.join(sorted(random.Random(20261212).sample(l,n)))+'\n')" \
    $sp\_panel.list "$(wc -l < $sp\_panelB.list)" $sp\_panelAs.list
  for arm in a:panel b:panelB as:panelAs; do
    a=${arm%%:*}; l=${arm##*:}
    $S build --list $sp\_$l.list --species "${SPN[$sp]}" --label $sp-$a-2026-12-12 -o $sp\_$a.cassite > $sp\_$a.build
  done
  # 5. d_stable under a grid of rules
  $S study --table $sp\_a.cassite --pairs $sp\_pairs.tsv --threads "$threads" \
    --rules 0:0,0:1,0:2,0:4,0:8,0:20,50:0,50:1,50:2,50:4,50:8,50:20,90:0,90:2,90:8 > $sp\_study_a.tsv
  $S study --table $sp\_a.cassite --pairs $sp\_pairs.tsv --threads "$threads" \
    --rules 0:0:keep,0:1:keep,0:2:keep,0:4:keep,0:8:keep,10:0:keep,10:2:keep,10:4:keep,25:2:keep,25:4:keep > $sp\_study_a_keep.tsv
  $S study --table $sp\_b.cassite $sp\_as.cassite --pairs $sp\_pairs.tsv --threads "$threads" \
    --rules 0:0,0:1,0:2,0:4,50:0,50:1,50:2,90:0 > $sp\_study_b_as.tsv
  cat $sp\_study_a.tsv <(tail -n+2 $sp\_study_a_keep.tsv) <(tail -n+2 $sp\_study_b_as.tsv) | awk -F'\t' '!seen[$1"\t"$2"\t"$3]++' > $sp\_study_all.tsv
  # 6. score
  python3 -I "$here/score.py" $sp\_study_all.tsv $D/species_ncbi_vs_cast_pairs.tsv $D/recomb_pairs.tsv ${ORG[$sp]} $sp\_score.tsv
  # 7. table-guided import mask (section 7 of the README). The grid was run on
  #    C. jejuni arm A only; three settings fixed from it run on every other arm.
  fixed=tg:1:3000:2:2000,tg:1:10000:2:2000,tg:1:30000:2:2000
  if [[ $sp == campy ]]; then
    $S study --table $sp\_a.cassite --pairs $sp\_pairs.tsv --threads "$threads" \
      --rules tg:1:300:2:0,tg:1:300:3:0,tg:1:1000:2:0,tg:1:1000:3:0,tg:1:3000:2:0,tg:1:3000:3:0,tg:1:1000:2:500,tg:1:3000:2:500,tg:2:1000:2:0,tg:2:3000:2:0,$fixed,tg:1:10000:2:500,tg:1:10000:3:2000,tg:1:30000:3:2000 > $sp\_study_tg.tsv
    $S study --table $sp\_b.cassite $sp\_as.cassite --pairs $sp\_pairs.tsv --threads "$threads" --rules $fixed | tail -n+2 >> $sp\_study_tg.tsv
  else
    $S study --table $sp\_a.cassite $sp\_b.cassite $sp\_as.cassite --pairs $sp\_pairs.tsv --threads "$threads" --rules $fixed > $sp\_study_tg.tsv
  fi
  python3 -I "$here/score.py" $sp\_study_tg.tsv $D/species_ncbi_vs_cast_pairs.tsv $D/recomb_pairs.tsv ${ORG[$sp]} $sp\_score_tg.tsv
done

# 8. Clonal-species check (S. aureus): panel A only, the three fixed settings.
sp=saur; org=Staphylococcus_aureus
if [[ ! -s saur_panel.tsv ]]; then
  B=https://ftp.ncbi.nlm.nih.gov/pathogen/Results/$org/latest_snps
  pdg=$(curl -s $B/Metadata/ | grep -o 'PDG[0-9.]*\.metadata\.tsv' | head -1 | sed 's/.metadata.tsv//')
  python3 -I "$CAST_REPO/analysis/m4_exclusion_species/pd_fetch.py" "$org" "$pdg" pd/$org.tsv
  curl -s --retry 5 -o pd/$org.clusters.tsv $B/Clusters/$pdg.reference_target.cluster_list.tsv
  python3 -I "$here/select_panel.py" pd/$org.tsv pd/$org.clusters.tsv "Staphylococcus aureus" 400 20261212 saur_panel.tsv $R/saur.genomes.tsv $R/heldout_saur.genomes.tsv
fi
(echo asm_acc; awk -F'\t' '$1=="Staphylococcus_aureus"{print $2; print $3}' $D/species_ncbi_vs_cast_pairs.tsv | sort -u) > saur_pairgenomes.tsv
(echo -e "pair_id\tprofile_a\tprofile_b"; awk -v w="$work" -F'\t' '$1=="Staphylococcus_aureus"{print $2"|"$3"\t"w"/p/"$2".castp\t"w"/p/"$3".castp"}' $D/species_ncbi_vs_cast_pairs.tsv) > saur_pairs.tsv
for f in saur_pairgenomes.tsv saur_panel.tsv; do python3 -I "$CAST_REPO/analysis/m3_dominant_clone/download.py" $f asm 8; done
for f in saur_pairgenomes.tsv saur_panel.tsv; do tail -n+2 $f | cut -f1; done | sort -u | xargs -P "$threads" -I{} sh -c "[ -s p/{}.castp ] || $cast profile -o p/{}.castp asm/{}.fna.gz > p/{}.log"
tail -n+2 saur_panel.tsv | cut -f1 | sed "s|^|$work/p/|; s|$|.castp|" > saur_panel.list
$S build --list saur_panel.list --species "Staphylococcus aureus" --label saur-a-2026-12-12 -o saur_a.cassite > saur_a.build
$S study --table saur_a.cassite --pairs saur_pairs.tsv --threads "$threads" --rules 0:0,tg:1:3000:2:2000,tg:1:10000:2:2000,tg:1:30000:2:2000 > saur_study_tg.tsv
python3 -I "$here/score.py" saur_study_tg.tsv $D/species_ncbi_vs_cast_pairs.tsv $D/recomb_pairs.tsv Staphylococcus_aureus saur_score_tg.tsv
