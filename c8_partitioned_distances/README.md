# C8: partitioned chromosome, plasmid and accessory distances

Candidate C8 asks whether one scalar distance hides differences that matter for
outbreak calls. Its falsifiable claim:

> In *Klebsiella pneumoniae* and *Staphylococcus aureus*, at least 15% of pairs
> within 5 SNPs by scalar d differ by at least 20 kb of accessory content, and
> splitting the distance reduces false close links at a matched threshold by at
> least 30% relative to the scalar distance.

Kill criterion: the partition changes no call.

## Verdict

- **Part 1 fails in S. aureus and is not shown in Klebsiella.** With an accessory
  measure that survives a technical control, 9.7% of S. aureus pairs within 5 SNPs
  (28 of 288, 95% CI 6.8 to 13.7%) differ by at least 20 kb. In Klebsiella the
  share is 22.2% (12 of 54, CI 13.2 to 34.9%), almost all of it plasmid content.
  The CI covers 15%, and those 54 pairs sit in 16 connected components, so the
  real uncertainty is wider than the CI shows.
- **The obvious accessory measure is wrong.** Counting sites of A that are absent
  from B's *profile* gives 55.6% (S. aureus) and 37.0% (Klebsiella), but 23 of 30
  pairs of assemblies of the same BioSample also cross 20 kb on that measure. In
  the median one of those 30 pairs, 77% of the "absent" sites are present in the
  other assembly, just not in a single copy, so the single-copy filter drops
  them from its profile. These are collapsed repeats, not gene content
  (`results/rep_kleb.collapsed.tsv`). The 7 pairs where under half are repeats
  are the ones with large real differences (see the control below).
- **Part 2 is untestable with the data here.** The metadata proxy for a false
  link (different country and collection years at least 5 apart) finds no such
  pair within 10 SNPs in either species. No result on false links is claimed.
- **The kill criterion is not met.** Removing plasmid sites (d_chrom_f1) adds 10
  links at 5 SNPs in Klebsiella (54 to 64) and removes none. In S. aureus it adds
  1. Whether these changes are improvements is unknown without linkage truth.
  d_chrom_f1 agrees better with NCBI's SNP distances in Klebsiella (exact on 44
  versus 36 of 208 pairs; mean absolute difference 1.86 versus 2.55). NCBI is a
  comparator here, not truth.

What this means for outbreak calls: in S. aureus the plasmid split is close to
irrelevant (no plasmid SNP in any pair within 10 chromosomal SNPs), and large
accessory differences between close pairs are rare once repeats are handled. In
Klebsiella, plasmid SNPs do enter the scalar d of close pairs (14 pairs within
5 chromosomal SNPs carry at least one), so a chromosome-only distance is a
candidate second number. That does not change the standing rule that d alone
drives names.

## What was built

`partdist` (Rust, uses `cast` at commit 9c69617 for profiles, distance and the
F1 filter):

- `table-build`, `table-subtract`, `table-info`: a versioned, hashed table of
  canonical site identifiers from every clean 31-mer window of a FASTA set (the
  C7 site-table reading of "a table that any lab can recompute"). The plasmid
  table is all PLSDB 2024_05_31_v2 plasmid records of the host taxon (genus
  *Staphylococcus*; family Enterobacteriaceae for Klebsiella), minus test and
  held-out BioSamples, minus every identifier seen on a chromosome record of 200
  complete GenBank genomes of the species. Without that subtraction 43% of S.
  aureus chromosome pieces were called plasmid, because some PLSDB "plasmids"
  of 262 to 683 kb look like chromosomes.
- `split`: a contig is plasmid when at least 100 per mille of its profile sites
  hit the table. Writes per-contig classes and the plasmid subprofile.
- `pairs`: d and n for the whole profile, with and without F1; the same for the
  chromosomal parts (a shared site is plasmid if either isolate has it on a
  plasmid contig); d and n for the plasmid parts; accessory content by the
  profile measure. Every distance is reported with its n.
- `accessory-strict`: accessory content against the other genome's whole
  assembly. A site of A is absent only if no window of B's assembly, in any copy
  number, carries its identifier. Absent sites count only in runs of at least
  100 consecutive sites along A's contigs (a SNP or contig break removes at most
  30), reported per direction and contig class.

The partition is pairwise intrinsic given the table version: d_chrom(A, B)
depends on A, B, the spec version and the table hash, never on other isolates.

## Results

Commands are in `analysis/run.sh`; outputs in `results/`.

Plasmid tables (`results/*_pc.table_info.tsv`): S. aureus 7,912,878 sites from
3,166 records; Klebsiella 106,307,637 sites from 35,368 records.

Classifier on 10 held-out complete genomes per species (`results/holdout.tsv`),
whole and cut into pieces:

| species | pieces | plasmid sites recalled | chromosome sites called plasmid |
|---|---|---|---|
| S. aureus | whole | 98.4% | 0 |
| S. aureus | 50 kb | 98.4% | 0 |
| S. aureus | 10 kb | 74.2% | 0.034% |
| Klebsiella | whole | 97.9% | 0 |
| Klebsiella | 50 kb | 84.7% | 0 |
| Klebsiella | 10 kb | 76.3% | 0.019% |

The 100 per mille threshold was chosen on the S. aureus held-out genomes;
Klebsiella is out of sample for it. One S. aureus genome carries a 4,409-site
plasmid that the table lacks and is never called.

Test sets: the 279 S. aureus and 267 Klebsiella assemblies of the cast exclusion
study. 158 S. aureus and 262 Klebsiella genomes have at least one plasmid
contig. Pairs: every sketch pair with 3 or fewer allele mismatches plus every
pair from an NCBI SNP cluster (4,703 and 2,139 pairs).

Prevalence of at least 20 kb accessory difference (both directions summed)
among pairs within t SNPs by d_f1 (`results/*.score.tsv`,
`results/*.strict.score.tsv`):

| species | t | pairs | profile measure | strict measure (CI) | strict, plasmid only |
|---|---|---|---|---|---|
| S. aureus | 2 | 220 | 55.9% | 8.6% (5.6 to 13.1%) | 2 |
| S. aureus | 5 | 288 | 55.6% | 9.7% (6.8 to 13.7%) | 6 |
| S. aureus | 10 | 343 | 54.2% | 9.9% (7.2 to 13.5%) | 6 |
| Klebsiella | 2 | 21 | 23.8% | 9.5% (2.7 to 28.9%) | 2 |
| Klebsiella | 5 | 54 | 37.0% | 22.2% (13.2 to 34.9%) | 11 |
| Klebsiella | 10 | 99 | 55.6% | 40.4% (31.3 to 50.3%) | 27 |

Same-BioSample control (`results/rep_*.summary.tsv`, `analysis/replicates.py`):
30 Klebsiella BioSamples with one short-read draft (50 to 1,267 contigs) and one
long-read assembly (2 to 68 contigs), and 3 S. aureus BioSamples with two
deposits. S. aureus: 0 on both measures. Klebsiella: 23 of 30 pairs reach 20 kb
by the profile measure (median 36.8 kb) and 9 of 30 by the strict measure
(median 11.9 kb). The 9 that remain have d of 1 to 21. Contamination or
separate cultures under one BioSample record would explain them, so this control
bounds the technical noise from above rather than measuring it.

Calls changed at threshold t (`## calls changed` in the score files):

| species | t | links by d_f1 | links by d_chrom_f1 | added | removed | links with strict accessory under 20 kb |
|---|---|---|---|---|---|---|
| S. aureus | 2 | 220 | 221 | 1 | 0 | 201 |
| S. aureus | 5 | 288 | 289 | 1 | 0 | 260 |
| Klebsiella | 2 | 21 | 24 | 3 | 0 | 19 |
| Klebsiella | 5 | 54 | 64 | 10 | 0 | 42 |

## Limits

- "Plasmid" means "matches PLSDB plasmids". ICEs, prophages, transposons and
  SCCmec are counted as chromosome. This is a plasmid partition, not a mobile
  element partition.
- The strict accessory measure needs the other genome's whole assembly, or at
  least the identifiers of its multi-copy windows. A CAST profile alone cannot
  give it, so a federated version needs the published object to carry those
  identifiers. That format change is a proposal and has not been tested.
- Accessory content between two drafts includes assembly gaps. A short-read
  draft that misses a region makes it look accessory. The strict measure fixes
  the repeat-collapse error only.
- Part 2 needs linkage truth or a proxy that finds unlinked pairs within 5 SNPs.
  Neither exists here.
- Prior art: PopPUNK separates core and accessory distances at the population
  level. C8 is only new in doing it per pair, at single-site resolution, with
  no reference. A hierarchical name over a vector of distances still needs a
  projection to one scalar (C8's broken requirement R3), and nothing here
  addresses that.
- Raw assemblies, no read mask. The known `cast profile` record 0007 bug on
  masked assemblies does not apply.
- PLSDB states no licence, so `run.sh` fetches it and it is not redistributed
  here. NCBI Pathogen Detection metadata changes daily: the study used
  Klebsiella PDG000000012.2605 and S. aureus PDG000000073.1352.

## Reproduce

```
cargo test --release
CAST_REPO=/path/to/cast analysis/run.sh WORK_DIR 4
```
