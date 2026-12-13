# C19 follow-up: guarding the permissive flank mask against paralogs

## Verdict

**Negative.** No rule tested here meets the four C19 criteria on the held-out
pairs. The frozen rule (1t20) passes all four on 3 of 5 held-out isolates. It
fails on ATCC-33560 (cut 65.4%, joint 81.7%) and on ATCC-17802 (27 wrong-copy
identifiers in the ONT30 assembly, where the current rule has none). The
pre-registered rule (1g) does worse on the cut (median 69.9%, minimum 33.4%).

The one clear gain is on false SNPs. Plain rule 1 (phase 1) produced 1 new
discordant site on the held-out pairs (ATCC-17802 ONT30). Every guarded rule
produced 0, as did every rule on the 13 in-sample pairs.

## What was run, in order

1. `PREREG.md` (committed first): guard C (read cluster) plus guard W
   (wildcard copy count), rule **1g**, as the primary.
2. In-sample (the 13 pairs from C19): 1g fails criteria 1 and 4
   (`results_insample/summary.md`).
3. `FREEZE.md` (committed before any held-out assembly was evaluated): a post
   hoc rule, **1t20**, is frozen as the held-out primary. A tier 1 base where
   20% or more of reads carry a different base (A, C, G or T) is masked.
   1t15 is the secondary.
4. Held-out: 5 isolates, `heldout/samples.tsv`. These are the same strains
   and truth assemblies as 5 of the in-sample pairs, but different
   sequencing libraries (2023-04 ONT runs basecalled with sup v3.5.1, and
   their own Illumina runs). They are therefore held out for library and
   read error, not for genome content.

## Held-out results, `r0007` order (`results_heldout/summary.md`)

| Isolate | Rule | Cut (crit. 1, at least 70%) | Joint (crit. 2, at least 93%) | New discordant (crit. 3, 0) | Wrong-copy ids ONT30 / Illumina (crit. 4, at most 1) | Passes |
|---|---|---|---|---|---|---|
| ATCC-10708 | 1t20 | 87.5% | 96.0% | 0 | 0 / 0 | yes |
| ATCC-17802 | 1t20 | 80.8% | 93.7% | 0 | 27 / 0 | no (4) |
| ATCC-25922 | 1t20 | 87.0% | 96.0% | 0 | 0 / 0 | yes |
| ATCC-33560 | 1t20 | 65.4% | 81.7% | 0 | 0 / 0 | no (1, 2) |
| ATCC-BAA-679 | 1t20 | 92.4% | 98.3% | 0 | 0 / 0 | yes |

Medians over the 5 held-out pairs:

| Rule | Status | Cut | Joint | New discordant, sum | Wrong-copy sites / events, max per genome |
|---|---|---|---|---|---|
| 0 (current) | baseline | 0% | 65.9% | 0 | 0 |
| 1 (phase 1) | pre-registered in C19 | 91.8% | 97.6% | **1** | 27 |
| 1g | pre-registered primary | 69.9% (33.4 to 82.8) | 89.8% (63.0 to 95.9) | 0 | 26 |
| 1t15 | frozen secondary | 78.2% (52.3 to 87.4) | 92.7% (74.0 to 97.0) | 0 | 27 |
| 1t20 | frozen primary | 87.0% (65.4 to 92.4) | 96.0% (81.7 to 98.3) | 0 | 27 |
| 2 (no flank mask) | ceiling | 91.8% (83.5 to 93.6) | 97.6% (92.9 to 98.6) | 1 | 34 |

The collision bar does not change the verdict. ATCC-17802 ONT30 fails both
"at most 1 per genome" and "no worse than the current rule", because rule 0
has 0 collided sites there.

## Why each failure happened

**ATCC-17802 (wrong-copy identifiers).** There are 2 events. In 24 sites,
the windows of a single tier 1 base (contig_1 position 3,272,255: depth 19,
16 reads carry the assembly base, 3 deletions, no substitutions) take the
identifier of a locus 5.7 kb away in truth. The other 3 sites are a local
event 115 bp away, which the Illumina assembly shares under the current
rule. The uncertain base is deletion-type, so no substitution-based guard
(1s, 1t15, 1t20, C) can see it. Guard W cannot see it either, because it only
spells substitutions, not a missing base. This is a failure mode that was not
present in-sample, where 96.8% of collided sites had a substitution fraction
of at least 0.20.

**ATCC-33560 (cut and joint).** This pair is an outlier before any flank
rule: under rule 0 the ONT30 assembly resolves 43.7% of truth sites (66.4 to
75.5% for the other four), and even with no flank mask the joint is 92.9%,
below the 93% bar. The tier 1 bases here carry more substitution reads, so
1t20 demotes many of them: 10.5% of ONT30 tier 1 bases have a substitution
fraction of at least 0.20, against 0.8 to 8.5% in the other four (command
below). Possible causes, none tested: the older basecaller
(sup v3.5.1), the polishing model mismatch below, and the genome's base
composition. Criterion 2 is unreachable for this pair by any flank rule, so
it is a test of the data as much as of the rule.

## Deviations from the plan

- **Polishing model.** The held-out ONT reads were basecalled with sup
  v3.5.1. The matching medaka model could not be downloaded here, so all 5
  were polished with the bundled `r1041_e82_400bps_sup_v4.3.0` (`MEDAKA_MODEL`
  in `scripts/assemble.sh`). This mismatch may have raised the ONT error
  rate.
- **Truncated read streams.** Three ONT streams were cut short in transfer.
  Read acceptance was lowered to 60-fold before subsampling to 30-fold
  (`heldout/verify_reads.py`), and partial final records were dropped.
- **Same genomes.** Held-out isolates share their truth assemblies with 5
  in-sample pairs (see step 4 above).

## Implications for the SPEC 2.3 record

`record-draft.md` is updated with these results. It recommends keeping
SPEC 2.3 as it is (option 1) for now. A substitution guard removes the
paralog cases seen in-sample. It does not cover deletion-type uncertainty at
tandem copies, and it gives up most of the cut on noisier ONT data. A rule
that hands an isolate another locus's name breaks the identifier contract,
even when the allele happens to match. That is a worse failure than a lost
comparison.

## Reproduce

```
# in-sample (13 pairs) and held-out (5 pairs); ONT_ROOT points at the read set
ONT_ROOT=<dir> bash scripts/run_all.sh
bash scripts/eval_all.sh <dir>/work <out> && gzip -f <out>/collisions.tsv
python3 -I scripts/summarise.py <out> > <out>/summary.md
```

Held-out reads: `ONT_ROOT=<dir> bash guard/heldout/download.sh` with
`guard/heldout/samples.tsv` copied to `<dir>/meta/samples.tsv`.

Share of ONT30 tier 1 bases with a substitution fraction of at least 0.20:

```
for i in <dir>/work/*/; do zcat $i/ont30.masked.tsv.gz | awk -F'\t' -v I=$i \
  'NR>1 && $6==1 {n++; if (($3-$4-$5)/$3>=0.2) s++} END{printf "%s %.1f%%\n", I, 100*s/n}'; done
```
