# C19: two-tier mask (strict middle base, permissive flanks)

Status: run once on the 14 isolates of the cast nanopore set (13 ONT 30-fold
vs Illumina pairs). Kill criterion not met. Three of the four
pre-registered success criteria pass; the collision criterion fails as
written.

## Question

The current specification (cast SPEC 2.3) discards every 31-mer window that
holds a masked base. One masked base therefore removes up to 31 sites, and
the per-base agreement mask (SPEC 7.2) removes far more sites than it masks
bases. The proposal: keep the strict mask for the middle base (the allele),
and use a permissive mask for the 30 flank bases (the identifier). A doubtful
flank base can only give a site a wrong name, which loses a comparison; a
doubtful middle base gives a wrong allele, which makes a false SNP.

Pre-registered claim, record 0007 order, flank rule 1, across the 13 pairs:

1. at least 70% cut in the ONT 30-fold vs Illumina site-set symmetric difference;
2. jointly resolved sites (in both site sets, same allele as truth) rise from about 82% to at least 93% of truth sites;
3. zero new false SNPs (no allele differing from truth that the strict rule did not already have);
4. at most 1 colliding site identifier per genome.

Kill: any new false SNP against truth in any species, or a cut below 30%.

## Tiers and rules

Per assembly base, from the isolate's own reads (`scripts/mask_tiers.py`):

- tier 0: passes SPEC 7.2 (depth at least 10, at least 90% of reads carry the assembly base);
- tier 1: depth at least 10 and at least 50% of reads carry the assembly base;
- tier 2: anything else.

The middle base must be tier 0 under every rule. Flank rules:

| Rule | Flank bases allowed | Status |
|---|---|---|
| 0 | tier 0 only | current specification |
| 1 | tier 0 or 1 | pre-registered |
| 2 | any tier | ceiling, not a proposal |
| 1s | tier 0, or tier 1 where under 10% of reads carry a different base (disagreement is mostly deletions) | added after the first isolate, post hoc |

Two orders, because the Rust `cast profile` does not apply record 0007 on a
masked FASTA:

- `r0007`: single-copy filter on the unmasked assembly, then drop sites that fail the rule;
- `masked`: replace bases the flank rule rejects with N, profile that with `cast profile`, then drop sites whose middle base is not tier 0.

## Results

Full tables: `results/summary.md`. Medians over 13 pairs, minimum to maximum in brackets.

| Rule (r0007) | Sym diff cut | ONT30 recovery of truth | Joint | d ONT30 vs Illumina, sum | New discordant vs truth | Assemblies with a rescued collision |
|---|---|---|---|---|---|---|
| 0 current | 0% | 81.5% (56.6 to 88.7) | 80.8% (55.8 to 87.7) | 0 | 0 | 0 of 27 |
| 1 pre-registered | 89.1% (78.9 to 93.4) | 98.9% (95.9 to 99.4) | 98.7% (95.8 to 99.4) | 0 | 0 | 10 of 27 |
| 2 ceiling | 89.2% (78.9 to 93.4) | 98.9% (95.9 to 99.4) | 98.8% (95.8 to 99.4) | 0 | 0 | 12 of 27 |
| 1s post hoc | 47.0% (34.0 to 62.4) | 91.7% (75.4 to 96.1) | 90.1% (74.3 to 95.5) | 0 | 0 | 4 of 27 |

The masked order gives the same picture (cut 89.1%, 80.0 to 93.3; joint
98.7%; no new discordant site). Under rule 0 the masked order has d = 2 in
AMtb-1, which is the known record 0007 defect; under rules 1, 2 and 1s that
pair is at d = 0 in both orders.

Verdict per criterion (rule 1):

1. **Cut: pass.** Every pair is above 70%; the lowest is 78.9% (ATCC-25922).
2. **Joint: pass.** Every pair is at or above 95.8%. The strict baseline here is 80.8%, close to the 82% the claim assumed.
3. **No new false SNP: pass, with a small denominator.** 0 new discordant sites vs truth and d = 0 for every pair, over 9.57 million rescued sites. Truth was built from the same reads (see Limits), so this tests consistency more than accuracy.
4. **At most 1 colliding identifier per genome: fail.** 10 of 27 assemblies have rescued sites whose identifier belongs to a different truth locus. Most are small (1 to 29 sites). Three are not: ATCC-25922 ONT30 (1,553 sites in 31 events), MMC234 Illumina (167 sites, 6 events) and AMtb-1 Illumina (96 sites, 7 events). Across all assemblies, 1,922 of 9,566,733 rescued sites collide (0.02%), and 913 carry an identifier that is not single copy in truth.

Rule 1 and rule 2 are almost the same: tier 2 flank bases are rare, so the
gain comes from tier 1. Rule 1s, which tries to keep only deletion-type
disagreement, removes almost all collisions (16 sites in 4 assemblies) but
also removes about half the gain, and fails criteria 1 and 2.

## What the collisions are

The largest cluster was checked by hand (`scripts/paralog_check.sh`).
ATCC-25922 ONT30 contig_94 (11.5 kb) lifts to truth 2,907,563 to 2,919,060.
That truth region has a second copy at 2,971,310 to 2,979,921 (8,052 of
8,670 bases identical, about 93%), most likely a prophage. 1,083 of the 1,553
collided sites sit on this contig and are named after the second copy,
63,089 bases away. The ONT 30-fold assembly of this isolate is also
fragmented (194 contigs).

Mechanism: reads from two diverged copies pile onto one assembled copy, the
bases that differ between copies are carried by 50 to 90% of reads, so they
are tier 1, and the strict mask had been hiding them. Rule 1 admits those
flank bases and the window takes the other copy's name. The middle base is
still tier 0, so it is a base the two copies share, and its allele matched
truth at the named locus in every case here. That is why the collisions
produced no false SNP. It is not a guarantee: a collided name carries an
allele from the wrong locus, and a pair of isolates that differ at that
middle base in only one copy would get a wrong comparison. The criterion as
written was right to count this.

The collision measure has a nonzero floor from lift artefacts (overlapping
alignments, repeats); the table counts only rescued sites, which the strict
rule did not keep, so that floor is excluded.

## Mask amplification (rule 0)

| Arm | Masked bases, median | Share of masked bases at tier 1 | Sites lost per masked base, median (min to max) |
|---|---|---|---|
| ONT30 | 26,713 | 93.8% | 15.4 (7.9 to 17.9) |
| Illumina | 6,538 | 34.3% | 5.9 (1.4 to 17.7) |

So nearly all ONT 30-fold masking is majority-supported disagreement, and
each such base costs about 15 sites. This confirms the diagnosis behind C19:
the site-set gap between platforms is mostly mask amplification.

## Reading

- The diagnosis holds, and the two-tier mask closes most of the gap without a single allele error in this set. It does not reach a compact object (the remaining symmetric difference is still 24,000 to 233,000 sites per pair), so it does not revive C3.
- The cost is real and has a known shape: identifiers taken from the wrong copy of diverged repeats. That is a naming error at 0.02% of rescued sites, concentrated in a few genomes.
- Rule 1 changes a normative MUST in SPEC 2.3 ("MUST NOT fill a base"). It would need a specification record, and a copy-number guard on tier 1 flank bases is the obvious next step: rule 1s is one blunt version of that guard and costs half the gain.

## Limits

- Truth assemblies are the deposited hybrid assemblies, built partly from the same reads. Agreement with truth is consistency, not independent accuracy.
- One isolate per species, 14 isolates in total; ATCC-25922 alone drives the worst collision figure.
- ONT 100-fold was not rebuilt; only 30-fold vs Illumina was tested.
- Rule 1s was designed after seeing AJ292 and is not a pre-registered result.
- Positions that no read covers are tier 2 here; `mask.py` in cast leaves them unmasked. This only matters for contigs with no reads.
- Collision detection depends on minimap2 lifts (asm5, primary and secondary alignments). An event is "distant" if no lifted locus lies within 1,000 bases of the truth locus of that identifier.

## Reproduce

Tools: the cast nanopore environment (flye, medaka, shovill, minimap2,
samtools, bwa) and Rust. Data: reads and truth as listed in cast
`analysis/nanopore/meta/samples.tsv`.

```
# assemblies, tiers and truth lifts (tens of minutes per isolate on 4 cores)
ONT_ROOT=ROOT scripts/run_all.sh       # ROOT holds meta/, reads/ (from cast analysis/nanopore download scripts); writes ROOT/work/ISOLATE
# evaluation
cargo build --release
cargo test --release                   # property tests: rule nesting, masked order equals cast on N-masked input, symmetry, determinism
scripts/eval_all.sh ROOT/work results   # arms.tsv, pairs.tsv, collisions.tsv
gzip -n results/collisions.tsv
python3 -I scripts/summarise.py results > results/summary.md
scripts/paralog_check.sh ROOT/work/ATCC-25922 results
```

Code: `src/lib.rs` (two-tier profile in both orders, comparison, lift and
collision logic), `src/main.rs` (`c19 eval`), `scripts/mask_tiers.py`
(tiers from mpileup), `scripts/tiers_sub.py` (rule 1s tiers). Site
identifiers and profiles come from cast at the pinned revision in
`Cargo.toml`.
