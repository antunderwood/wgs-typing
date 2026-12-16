# C18 threshold calibration on published epidemiological linkage

Question: on CAST's own measurement (recombination-filtered d and n, SPEC 4, with the SPEC 7.2 read mask and
the record 0007 profile order), which SNP thresholds separate epidemiologically linked isolates from matched
unlinked controls? Truth comes from the linkage truth set in `../` (papers whose case definitions came before
sequencing). Four species, as decided after the truth-set count: C. jejuni, E. coli (STEC), Salmonella, TB.
S. aureus, pneumococcus and Klebsiella have no usable epidemiology-first truth.

## Status

Complete for Illumina pairs of all four species (443 isolates). The single-end Ion Torrent Salmonella stratum
(one study, 2 of 6 Salmonella outbreaks) stopped at 9 of 60 isolates. SKESA took between 35 minutes and over 6
hours per isolate on these reads, so the remaining 51 were not run. The 9 are reported as a platform pilot below.

## Method

- `select.py isolates.tsv 8 sel.tsv`: one run per host per group, at most 8 linked hosts per outbreak (chosen by
  sha256 of the run accession), and every matched control of an outbreak with at least 2 linked hosts.
  495 isolates.
- `iso.sh SP RUN WORK` per isolate:
  - Download the run (AWS SRA mirror), `fasterq-dump`, and cap reads at 100-fold with rasusa (seed 42).
  - Assemble with SKESA. If the paired run exceeds 25 minutes (some libraries stall in mate-pair connection),
    assemble the two read files as unpaired libraries instead; `asm_mode` in the stats records which.
  - bwa mem back to the assembly, `samtools mpileup`, SPEC 7.2 agreement mask
    (`../../c17_mixture/pileup_stats.py`), and the record 0007 profile (`../../c17_mixture/profile7.py`).
- `run_all.sh WORK 2 2`: resumable queue (paired runs first, single-end last).
- `pairs.sh WORK`: one `cast dist` per outbreak group. `cast dist` names profiles by content hash, so the input
  order is kept in `GROUP.list`.
- `ana.py sel.tsv WORK OUT` writes three tables:
  - `pairs.tsv`: one row per pair.
  - `oc.tsv`: sensitivity and false inclusion per species, mask stratum and threshold.
  - `quantiles.tsv`: distance quantiles.
- Pair kinds:
  - Linked pair: two linked hosts of one outbreak.
  - Hard negative: a linked host against a control matched to that outbreak (by PFGE, phage type or serotype).
  - "Strict" drops outbreaks flagged as WGS-identified, polyclonal, zoonotic multi-animal or MLVA-defined.
- Mask tier of an isolate is its masked fraction: 1 if at most 1%, 2 if at most 5%, 3 if at most 20%, 4 if over
  20%. These are the C6/C16 boundaries, fixed before these data were seen. A pair takes the worse tier of its two
  isolates.
- The operating characteristic uses pairs where both isolates are Illumina. Intervals are 95% percentile
  bootstrap over outbreaks (2,000 resamples), because pairs within an outbreak are not independent.

## Result (Illumina, strict linked set, filtered d)

Sensitivity (95% CI) at each threshold, and false inclusion of hard negatives:

| Species | Linked pairs (outbreaks) | 0 | 1 | 2 | 5 | 10 | 20 |
|---|---|---|---|---|---|---|---|
| C. jejuni | 177 (10) | 0.55 | 0.75 | 0.81 (0.63 to 1.00) | 0.83 | 0.84 | 0.86 |
| E. coli | 311 (12) | 0.51 | 0.77 | 0.87 (0.75 to 0.98) | 0.97 (0.92 to 1.00) | 0.98 | 0.99 |
| Salmonella | 35 (4) | 0.83 | 0.91 | 0.94 (0.50 to 1.00) | 0.94 | 0.94 | 0.94 |
| TB | 57 (25 households) | 0.58 | 0.81 | 0.84 (0.65 to 0.97) | 0.95 (0.85 to 1.00) | 1.00 | 1.00 |

| Species | Hard negatives (outbreaks) | at 2 | at 5 | at 10 | at 20 |
|---|---|---|---|---|---|
| C. jejuni | 450 (14) | 0 | 0.002 | 0.033 (0 to 0.08) | 0.16 (0.04 to 0.33) |
| E. coli | 386 (12) | 0 | 0 | 0.021 (0 to 0.06) | 0.065 (0 to 0.15) |
| Salmonella, tier 2 or better | 95 (9) | 0 | 0 | 0 | 0.13 (0 to 0.23) |
| TB | none in the source data | | | | |

Distance quantiles (`quantiles.tsv`, tier 3 or better):

| Species | Linked median | Linked 90th percentile | Closest hard negative | Hard negative 5th percentile |
|---|---|---|---|---|
| C. jejuni | 0 | 91 | 5 | 15 |
| E. coli | 0 | 3 | 7 | 19 |
| Salmonella | 0 | 1 | 11 | 15 |
| TB | 0 | 4 | none | none |

## Reading

1. **CAST separates linked from matched unlinked pairs between 2 and 5 SNPs.** No hard negative is at or below
   4 SNPs in any species. One C. jejuni control pair sits at 5, and E. coli's closest is at 7. Linked pairs that
   are a single strain sit at 0 to 5. So the low rungs of the ladder (0, 2, 5) are usable as they stand on this
   measurement. Above 10, false inclusion rises to 2 to 16% at 20 SNPs.
2. **The sensitivity ceiling is biology or labelling, not measurement.**
   - C. jejuni levels off at about 0.86: in outbreaks 1008MT and 1609CO the linked hosts fall into two strains,
     about 8,250 and about 90 SNPs apart. Neither paper flagged them as polyclonal. Without those two outbreaks,
     sensitivity at 2 SNPs is 0.93 (121 pairs).
   - In Salmonella, one Enteritidis isolate sits 43 SNPs from its outbreak.
3. **A minimum n, or a tier 4 refusal, is required.** One Salmonella control assembled to 1.2 Mb and was 74%
   masked (tier 4). Its pairs read d = 1 to 2 on 39 shared sites, and these are the only false inclusions below
   11 SNPs in that species. A threshold call on a tier 4 isolate must be refused, not made.
4. **The mask tier does not otherwise change the answer here.** Tier 1 against tier 2 or better differs by less
   than the between-outbreak spread. In E. coli, tier 1 pairs even have lower sensitivity (0.80 at 2 SNPs),
   because tier is confounded with outbreak. Tier 3 has too few pairs to read, and only one isolate reached
   tier 4.

## Ion Torrent pilot (Salmonella, single-end, 9 isolates)

- SKESA recovers 0.87 to 3.97 Mb of a roughly 4.8 Mb genome (n50 283 to 844 bases). The masked fraction stays
  low (0.5 to 0.8%), so the mask tier does not flag these isolates. The loss shows up in n instead.
- 28 linked pairs, all from the Beef outbreak; there are no controls. Filtered d is 0 for 21 pairs, 1 for 4, 2 for
  2 and 3 for 1, so sensitivity is 0.96 at 2 SNPs and 1.00 at 3. n is 0.36 to 2.42 million shared sites
  (median 0.82 million), against a median of 4.2 million for Illumina Salmonella linked pairs.
- Reading: on this platform the measurement stays accurate on the sites it keeps, but it compares 5 to 10 times
  fewer of them. A tier rule based only on masked fraction would miss this. A minimum n, or n relative to the
  species' usual n, is the guard that catches it.

## Limits

- Hard negatives at 5 to 10 SNPs may be unrecognised cases (PFGE-matched sporadic isolates), so false inclusion
  above 5 SNPs is an upper bound. Equally, the epidemiological links themselves are imperfect.
- Salmonella rests on 4 outbreaks, 28 of its 35 pairs from one. TB has no controls, so it gives sensitivity only.
- The E. coli outbreaks from 2019 on could have used WGS in their case definition. The `strict_pre_wgs` rows
  exclude them (6 outbreaks, 143 pairs; sensitivity at 2 SNPs 0.92, at 5 SNPs 1.00).
- Within-species only. The thresholds are calibrated on Illumina; Ion Torrent is a 9-isolate pilot. This says nothing about
  recombination beyond what the SPEC 4 filter removes.
- 1 of 143 E. coli isolates (SRR7620590) ran out of memory on the first attempt and was retried. 9 of 143 E. coli
  isolates used the unpaired SKESA fallback (`asm_mode` in `results/isolate_stats.tsv`).

## Reproduce

```
python3 -I select.py ../results/isolates.tsv 8 sel.tsv     # or the shipped sel.tsv
./run_all.sh WORK 2 2                                     # about 2 days on 4 cores
./pairs.sh WORK
python3 -I ana.py sel.tsv WORK results
```

The `results/` folder holds the tables used above and per-isolate assembly and mask statistics.
