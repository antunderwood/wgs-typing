# C6 + C16: how coverage and the read mask move d and n

Brief: `wave-briefs.md`, Thread 2. Can the read mask's effect on the distance be captured by an
interval [d_low, d_high] and by quality tiers fitted from the mask alone? Kill criterion: no
systematic downward shift in d as coverage falls AND no enrichment of disagreement with a
mapping pipeline among pairs with wide intervals.

**Verdict: the kill criterion is not met on either half, so C6/C16 stays alive, but neither the
interval rule as briefed nor the pre-registered tier rule works as written.**

1. d falls systematically with coverage, and it falls because n falls. In Klebsiella, E. coli, S. aureus and Salmonella the SNP
   density d/n stays within 0.9 to 1.1 of native down to 15-fold (TB within 0.98 to 1.20), so the bias is almost entirely the mask
   removing shared sites, not false or lost alleles at surviving sites. At 10-fold the agreement mask
   (depth under 10 masks about half the bases, and one masked base removes all 31 windows over it) keeps only
   3 to 20% of n (median by species).
2. Pneumococcus and C. jejuni gain density as coverage falls (d/n ratio 1.25 to 2.70 at 20 to 10-fold): the
   sites that survive carry more differences than the ones lost. Assembling from downsampled reads causes most of
   it; the remask arm (native assembly, downsampled mask) cuts upward pair errors from 105 to 27 over all species
   and levels.
3. The briefed interval, d_high = d_L + (d_L / n_L) x m, under-covers: d_nat lies inside [d_L, d_high_point]
   for 16 to 32 of 45 to 48 pairs per species at 30-fold. With a Poisson 95% upper bound on density it still
   misses 9 to 19 of 45 at 30-fold in Klebsiella, pneumococcus, Salmonella and S. aureus. It covers at
   10-fold (39 to 48 of 45 to 48) only because the interval is then 28 to 148 SNPs wide on average. Two reasons: the
   mask explains only 45 to 94% of lost n (the rest are sites missing from the downsampled raw assembly,
   which m does not count; C. jejuni is lowest), and at 50 to 30-fold some clusters lose SNPs faster than
   sites (S. aureus PDS cluster of SRR17843332..46: 14 of 15 pairs lose 1 to 5 SNPs, 28 in total, at 50-fold with n down
   4 to 6%; NCBI agrees with native).
4. Wide intervals are enriched for disagreement with NCBI Pathogen Detection (pooled one-sided Fisher
   p = 2.7e-8, 66 of 139 wide pairs disagree against 33 of 179 narrow), but only pneumococcus
   (p = 7.8e-8) and C. jejuni (p = 1.6e-5) are significant on their own. These are the two recombining
   species where CAST and NCBI already disagree for other reasons (see C7), so this is partly confounded.
5. Tiers on fraction masked (boundaries 1, 5, 20%, fixed before looking): the pre-registered rule
   ("finest t with training false inclusion under 1% at t and at every larger testable t", held out by
   SNP cluster) returns no threshold for any tier pair, including 1-1. The rule is too brittle: one
   training-half fluctuation above 1% at any larger t fails the tier. The pooled curves
   (`results/tiers/fi_curve_asm.tsv`) separate the tiers clearly: tier 1-1 false inclusion is 0 to 0.7%
   for every t from 0 to 10 (n above t 722 to 1119); 2-2 is 0.6 to 7%; 3-3 is 1 to 18%; 4-4
   (over 20% masked in both) is 17 to 65%. A tier 4 isolate cannot support an inclusion call at 0 to 10 SNPs.
   These curves are descriptive (both halves pooled), not a held-out result.
6. Self distances: an isolate at native coverage against itself downsampled gives d_self > 0 in 6 of
   632 isolate-level comparisons, max 2 (`results/final/self.tsv`). False SNPs from downsampling alone are rare
   with the record 0007 (uf) profile.

What this does not show: the 'truth' is the same pipeline on all reads, not an independent
truth. Pairs are within NCBI SNP clusters, so they are close (mostly under 50 SNPs), and only 3 clusters
per species, so the pairs within a cluster are not independent. Illumina only. One downsampling seed (rasusa 42).

## Design

- Isolates: 3 NCBI Pathogen Detection SNP clusters x 6 isolates with paired Illumina runs per species
  (`scripts/select_iso.py`, `meta/sel_*.tsv`). E. coli cluster rank 1 contained the same runs twice (SRA and
  ENA accessions: SRR7819122=ERR1094982, SRR7819129=ERR1094981, SRR7819059=ERR1095028); iso.sh detects
  twins by identical read and base counts and writes `.dup`. E. coli therefore also runs cluster rank 4.
  129 isolates processed, 126 unique, 45 within-cluster pairs per species (48 for E. coli).
- Per isolate (`scripts/iso.sh`): SKESA on all reads (native), rasusa to 50, 30, 20, 15, 10-fold (seed 42)
  when below native, then two arms: asm (SKESA on the downsampled reads, own reads mapped back, SPEC 7.2
  agreement mask: depth under 10 or under 90% agreeing sets N) and remask (native assembly, mask from the
  downsampled reads).
- Profiles (`scripts/dist.sh`): three kinds. uf is the primary kind: single-copy sites counted on the
  unmasked assembly, then masked windows dropped, as record 0007 requires (`cast-uniqfirst/`). m is
  `cast profile` 1-dev.1 on the masked FASTA as released; it counts copies after masking, which turns
  masked paralogs into false single-copy sites. m has 347 upward pair errors against 105 for uf (asm arm,
  all levels). r is the raw profile, used for the hidden-site count m.
- d and n are SPEC 4 recombination-filtered d and n from `cast dist`.

## Reproduce

Needs SKESA, bwa, samtools, sra-tools, rasusa, seqkit, Python 3 with matplotlib, `cast` from antunderwood/cast
(1-dev.1, commit 9c69617) on PATH or in `$CAST`, and `cargo build --release` in `cast-uniqfirst/`.
About 22 CPU-minutes per isolate plus about 15 hours of `cast dist` on 4 cores.

```
# from a working directory holding meta/ (copy of ./meta)
scripts/supervise.sh $PWD/meta $PWD/runs 3 2       # all isolates, resumable; reruns until no new .done
scripts/extra_ecoli_r4.sh                           # E. coli spare cluster (rank 4)
THREADS=2 SKESA_MEM=9 scripts/iso.sh salm_SRR19787690 SRR19787690 $PWD/runs/salm   # about 400-fold, needs more memory
scripts/dist_all.sh tb kleb ecoli saur pneu campy salm
python3 -I scripts/analyse.py runs dist meta res            # isolates, pairs, self, mixed tables
python3 -I scripts/interim.py res/pairs.tsv 9 > res/summary_all_ranks.tsv
python3 -I scripts/final.py res res/final                   # shift by native d bin, interval, self
python3 -I scripts/tiers.py res res/tiers asm               # tiers, FI curves, kill2_disagreement.tsv
python3 -I scripts/tiers.py res res/tiers remask
python3 -I scripts/plots.py res res/fig
```

`meta/pd_*.tsv` (NCBI distances) came from `meta/pd_all.sh`, using `analysis/discordance/pd_pairs.py` in
antunderwood/cast; retrieval dates are in the logs. The `latest_snps` URLs in `meta/sources.tsv` have since moved.

## Results files

- `results/summary_all_ranks.tsv`: per species, kind, arm and level: pairs, sum d native, sum d at level,
  d and n ratios, density ratio, pairs down and up, interval coverage (point and upper bound), mean width.
- `results/final/shift_by_bin.tsv`, `interval.tsv`, `self.tsv`: from `final.py`.
- `results/tiers/`: tier tables, FI curves per tier pair, kill criterion part 2.
- `results/pairs.tsv`, `isolates.tsv`, `self.tsv`, `mixed.tsv.gz`: the full tables.
- `results/fig/fig_shift.png`: d kept against n kept, per species, by native d bin.
  `results/fig/fig_n_by_level.png`: median n kept by coverage.

## Key table (uf profiles, asm arm, same-cluster pairs)

| species | level | pairs | sum d native | sum d at level | n kept | density ratio | pairs down / up |
|---|---|---|---|---|---|---|---|
| TB | 30 | 45 | 294 | 297 | 0.98 | 1.03 | 6 / 7 |
| TB | 10 | 45 | 294 | 37 | 0.12 | 1.03 | 33 / 2 |
| K. pneumoniae | 30 | 45 | 1872 | 1761 | 0.94 | 1.00 | 34 / 4 |
| K. pneumoniae | 10 | 45 | 1872 | 223 | 0.09 | 1.40 | 45 / 0 |
| E. coli | 30 | 48 | 821 | 770 | 0.90 | 1.04 | 27 / 8 |
| E. coli | 10 | 48 | 821 | 77 | 0.09 | 1.07 | 47 / 0 |
| S. aureus | 30 | 40 | 335 | 253 | 0.83 | 0.91 | 23 / 1 |
| S. aureus | 10 | 45 | 335 | 38 | 0.07 | 1.57 | 29 / 2 |
| S. pneumoniae | 30 | 45 | 2582 | 2380 | 0.88 | 1.05 | 33 / 7 |
| S. pneumoniae | 10 | 45 | 2582 | 405 | 0.09 | 1.76 | 45 / 0 |
| C. jejuni | 30 | 45 | 1956 | 1750 | 0.68 | 1.31 | 29 / 9 |
| C. jejuni | 10 | 45 | 1956 | 963 | 0.18 | 2.70 | 40 / 2 |
| Salmonella | 30 | 45 | 794 | 716 | 0.92 | 0.98 | 28 / 1 |
| Salmonella | 10 | 45 | 794 | 74 | 0.10 | 0.90 | 43 / 0 |

n kept is the ratio of summed n; density ratio is (d ratio) / (n ratio). Fewer than 45 pairs at 50 and
30-fold means some isolates had lower native coverage than the level.

## What to do with it

- Report n with d, as the spec already requires, and treat a pair whose n has fallen well below
  what the species normally shares as a coverage problem before anything else. The fall in d is mostly a fall in n.
- The interval needs the assembly loss as well as the mask loss: count hidden sites against the raw
  profile of the other isolate, not only against its own raw assembly. Not tested here.
- Replace the tier rule with one that fits a monotone FI curve per tier pair, or use the curve directly.
  Doing this now on these data would be post hoc; it needs a fresh held-out set.
