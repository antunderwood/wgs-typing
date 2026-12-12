# C17: mixed samples, distance distortion and a three-state distance

Status: run once on in silico mixtures in three species. Kill criterion not met.

- **Mixture is a typing problem, not only a quality gate.** At a minor fraction
  of 20%, the mixture's distance to every relative of the major component
  falls by 2 to 8 SNPs (TB 4 to 5, *S. aureus* 2 to 4, *Klebsiella* 2 to 8).
  At 10% it falls by 0 to 3. At 5% it falls by 0
  to 1. The brief's kill criterion was "no measurable distortion at 20% and
  below", so C17 does not collapse into the quality tier work.
- **The error always goes one way: closer.** No mixture moved further from
  any isolate. A mixture is 0 SNPs from its major component at every
  fraction, and 0 to 2 SNPs from its minor component from 20% upwards. It
  therefore links into both clusters, so the error is false inclusion.
- **Mechanism, confirmed site by site.** Where the major carries a private
  allele and the minor carries the ancestral one, the reads disagree, the
  per-base mask removes the site, and the difference from every relative
  disappears. For 133 of 160 lost differences, the minor carries the
  relative's allele (`results/lost_*_r7.tsv`). In effect the mixture is
  typed as the two strains' common ancestor, which is the one place an
  outbreak tree cannot afford it.
- **Detection from one sample: failed.** The rule fixed in advance flagged 0
  of 12 mixtures, and it flagged 2 of 30 unmixed isolates. Unmixed
  outbreak-study isolates already carry about 3,000 (TB, *S. aureus*) to
  36,000 (*Klebsiella*) masked two-allele positions. A 22 to 32 SNP mixture adds at
  most 32. The minor allele fraction histogram shows no peak at the mixing
  fraction.
- **Three-state distance: the useful count is `n_compat_minor`, not
  `n_compatible`.** `n_compatible` (a fixed site against an ambiguous site
  holding that allele) is 1,000 to 9,000 per pair even between unmixed
  isolates, so it carries no information. The subset where the fixed allele
  is the ambiguous site's *minority* allele, `n_compat_minor`, is 0 to 3 for
  unmixed *S. aureus* and *Klebsiella* pairs and 0 to 9 for TB. With
  `d_high = d + n_compat_minor`, d_high is within -2 to +2 of the unmixed
  distance for *S. aureus* and *Klebsiella* at 5 to 20%. For TB it is within
  0 to +7, because one relative is itself noisy. `n_incompatible` was 0 in
  every close pair. The `n_compat_minor` rule was added after the first TB
  result, so it is fitted on this data and must be tested again before
  anyone relies on it.

## What this means for the specification

1. A reported `(d, n)` from a mixed sample is not conservative. It
   understates distance to the relatives of both components by up to the
   length of the major's private branch. An outbreak-level comparison (1 to
   2 SNPs) can be wrong at a 10% minor fraction.
2. The published mask alone cannot be used to detect mixtures. The only
   signal that worked here is pairwise (`n_compat_minor`), and it needs the
   per-site allele sets. The published object would then have to carry
   ambiguous sites with their alleles, ordered by read count, not just N.
   That is a change to what is exchanged, and it is not mine to decide
   (OPEN_QUESTIONS 2, exchange unit).
3. `[d, d_high]` is a natural input to the interval reporting proposed in
   C6/C16 (thread 2): masked mixture sites are a second reason why the
   observed `d` is a lower bound.

## Design

- Pairs: from the NCBI Pathogen Detection pairs in cast
  `analysis/discordance/results/` (release cited there), chosen for a major
  and minor 25 to 50 SNPs apart, with relatives of the major within 15 SNPs,
  and both with public paired Illumina reads (`fetch_runs.py`,
  `samples.tsv`).
  - TB: major GCA_000649755.1, minor GCA_000650775.1, 28 CAST SNPs apart, 3
    relatives (8 to 13 SNPs). The first TB choice (GCA_061373955.1) has no
    public short reads; `results/tb_runs_all.tsv` lists which TB genomes do.
    The brief asked for 40 SNPs; no TB pair at 40 SNPs had both reads and
    relatives.
  - *S. aureus*: GCA_027189425.1 and GCA_027189545.1, 22 SNPs, 3 relatives
    of the major (5 to 6 SNPs) and 1 of the minor (13 SNPs).
  - *Klebsiella*: GCA_059408085.1 and GCA_060407235.1, 31 SNPs, 5 relatives
    of the major (6 to 13 SNPs).
  - Unmixed controls: 4 background genomes per species from cast
    `analysis/m4_exclusion_species/results/*.genomes.tsv`. One TB relative
    (GCA_000650915.1, 2.5-fold reads) was skipped.
- Mixtures: total depth 50-fold, major reads subsampled to (1 - f) x 50 with
  rasusa seed 42 and minor reads to f x 50 with seed 43, at f = 0.05, 0.10,
  0.20, 0.40. One seed per fraction. Unmixed samples are also subsampled to
  50-fold, or use all reads if fewer.
- Per sample: SKESA 2.5.1 assembly, own reads mapped back (bwa 0.7.19),
  `samtools mpileup -a -B -q 1 -Q 0 -d 0` (samtools 1.20), and the SPEC 7.2
  agreement mask (depth below 10, or fewer than 90% of reads carrying the
  assembly base). `pileup_stats.py` writes the same masked FASTA as cast's
  `analysis/nanopore/scripts/mask.py` (`test_pileup_stats.sh`) and keeps the
  allele counts.
- Profiles, two versions, both reported:
  - `masked`: `cast profile` on the masked FASTA, as cast's
    `analysis/phe_replay/mask_one.sh` does. This counts copies after
    masking, so it does not follow record 0007.
  - `r7`: record 0007 order (`profile7.py`). `cast profile` runs on the raw
    assembly and sites whose 31-base window holds a masked base are then
    dropped. With nothing masked, its output is byte-identical to
    `cast profile` (`test_profile7.sh`).

  The two versions agree on every conclusion above. The largest difference is
  1 to 2 SNPs in a few *Klebsiella* and *S. aureus* pairs.
- Ambiguous sites (three-state): a masked middle base with depth 10 or more,
  2 or more of A, C, G, T each held by at least 2 reads and at least 5% of
  reads, all 30 flank bases unmasked, and (r7) a site that is single-copy in
  the raw assembly. Alleles are stored in canonical orientation, most common
  first.
- Detection rule, written into `analyse.py` before any mixture was looked
  at: count positions with depth 10 or more where the top two bases hold 95%
  or more of reads and the second holds 3 or more reads at a fraction of
  0.05 to 0.45. Flag a sample if its count is more than 3 times the median
  of the other unmixed isolates of the species and at least 10 above it. Two
  versions: masked positions only ("mask") and all positions ("pileup").

## Results

Change in d from the mixture to the relatives (r7, unfiltered d; the
recombination filter changed nothing here). Relatives of the minor are
included for *S. aureus*: their distance falls by 12 to 13 SNPs at 20 to
40%, which is the same effect from the other side.

| Species | f | delta d, min to max | pairs shifted by 2 or more | d to minor (unmixed) | d_high minus unmixed d |
|---|---|---|---|---|---|
| TB | 0.05 | -1 to -1 | 0 of 3 | 19 (28) | +2 to +7 |
| TB | 0.10 | -3 to -3 | 3 of 3 | 10 (28) | +1 to +5 |
| TB | 0.20 | -5 to -4 | 3 of 3 | 1 (28) | 0 to +5 |
| TB | 0.40 | -4 to -4 | 3 of 3 | 0 (28) | +4 to +8 |
| *S. aureus* | 0.05 | -1 to 0 | 0 of 4 | 18 (22) | 0 to +1 |
| *S. aureus* | 0.10 | -5 to -1 | 1 of 4 | 11 (22) | 0 to +1 |
| *S. aureus* | 0.20 | -12 to -2 | 4 of 4 | 0 (22) | 0 to +1 |
| *S. aureus* | 0.40 | -13 to -3 | 4 of 4 | 0 (22) | -4 to +4 |
| *Klebsiella* | 0.05 | -1 to 0 | 0 of 5 | 28 (31) | 0 to +2 |
| *Klebsiella* | 0.10 | -3 to 0 | 3 of 5 | 20 (31) | -1 to +1 |
| *Klebsiella* | 0.20 | -8 to -2 | 5 of 5 | 2 (31) | -1 to +1 |
| *Klebsiella* | 0.40 | -8 to -2 | 5 of 5 | 0 (31) | -2 to +1 |

Full tables: `results/summary.tsv`, `results/distortion_{r7,masked}.tsv`,
`results/pairs_unmixed_{r7,masked}.tsv` (the null distribution of the
three-state counts), `results/detection.tsv`,
`results/minor_fraction_hist.tsv`.

Detection: 0 of 12 mixtures flagged, by either version of the rule. The 2
flagged unmixed isolates are TB control GCA_000660285.1 (12,932 masked
two-allele positions; possibly mixed or contaminated itself, not checked) and
the *S. aureus* minor GCA_027189545.1 (18,543). The *S. aureus* mixtures'
counts rise with f (3,730 to 7,569) because they inherit the noisy minor's
reads, not because of the 22 mixture sites. In *S. aureus* and *Klebsiella*, background controls from other studies carry
5 to 85 times fewer such positions than the outbreak-study isolates (in TB they
are similar), so a threshold set on one batch does not transfer to another.

## Limits

- One mixed pair per species, one subsampling seed per fraction, and two
  real read sets mixed in silico. Read length and error profile differ
  between the two runs, which a real mixed culture would not show.
- One assembler (SKESA), 50-fold total depth. Other assemblers may differ.
  At 40%, read sampling makes the minor allele the more common one at 4 to 6
  sites per species, which moves those sites to the other side.
- The distance shift is bounded by the major's private branch length, here 1
  to 8 SNPs. A pair of isolates closer than these (for example a mixture of
  two strains 3 SNPs apart) will shift less in absolute terms, but it can
  still cross a 1 to 2 SNP threshold.
- Within-host diversity (many low-frequency variants) was not simulated.
- `n_compat_minor` was defined after seeing the first TB result. It needs a
  fresh test, ideally on real mixed infections (for example TB mixed-strain
  read sets from published studies), before it enters any specification.
- Analysis code is Python, following cast's `analysis/` convention. Any part
  that enters the specification needs a Rust implementation in cast.

## Reproduce

Tools: `micromamba create -n mix -c conda-forge -c bioconda bwa samtools=1.20
shovill skesa seqkit sra-tools fastp rasusa` (rasusa 5.1.1, SKESA 2.5.1, bwa
0.7.19, sra-tools 3.4.1), cast built at commit `9c69617` (`CAST_BIN`,
default `/home/user/cast/target/release/cast`). Around 3.5 h on 4 cores and
about 15 GB of disk.

```
python3 -I fetch_runs.py > samples.tsv           # NCBI + ENA lookups
./run_all.sh WORK                                 # fetch, subsample, assemble, mask, profile
./test_pileup_stats.sh; ./test_profile7.sh WORK kleb_major_GCA_059408085.1
python3 -I analyse.py WORK                        # masked-FASTA profiles
PROFILE=r7 python3 -I analyse.py WORK             # record 0007 profiles
for s in tb saur kleb; do PROFILE=r7 python3 -I explain_lost.py WORK $s > results/lost_${s}_r7.tsv; done
python3 -I summarise.py > results/summary.tsv
```

`rerun_r7.sh` and `compare_v1.py` document a rebuild. The first 22 samples
were built before `profile7.py` existed and were built again to keep their
raw assemblies. All 22 masked-FASTA profiles came out byte-identical.
