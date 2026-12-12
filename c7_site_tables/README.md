# C7: versioned, hashed per-species site property tables

Status: implemented and tested twice on held-out public data.

- **Site rules (sections 1 to 6): negative.** Dropping sites that a panel shows
  as polymorphic or rare cannot bring the *Campylobacter jejuni* recombinant
  pairs into the outbreak range without discarding more than half of the
  genuine SNPs. Do not adopt.
- **Table-guided import mask (section 7): promising, not yet a spec
  candidate.** The same table, used to find runs of differences at polymorphic
  sites in the pair's own contig order, brings 28 to 32 of 41 *C. jejuni* and 5
  of 5 pneumococcus recombinant pairs to 20 SNPs or fewer while keeping 93% to
  100% of genuine SNPs. Its settings were chosen on the *C. jejuni* pairs.

- Date: 2026-12-12.
- Candidate: C7 in `typing-proposals/stable-outbreak-typing-candidates.md`.
- Code: a Rust crate (`sitetab`) that depends on CAST
  ([antunderwood/cast](https://github.com/antunderwood/cast) at commit
  `9c69617`, pinned in `Cargo.toml`) for profiles, `d`, `n` and the F1
  recombination filter. CAST itself is not changed.
- Reproduce: `CAST_REPO=/path/to/cast analysis/run.sh WORK_DIR 4` (about
  2.5 hours on 4 cores and 60 GB of free disk; the table-guided grid is most
  of the time).

## 1. What this means for outbreak calls

1. **The falsifiable claim is met only in a way that does not help.** The claim
   was: for *C. jejuni* and pneumococcus pairs that NCBI places at 6 to 20 SNPs
   but CAST places far higher (the 46 pairs of the discordance study), `d_stable`
   is 20 or fewer for at least 80%. With a table that keeps only sites present in
   at least half of 400 panel genomes and monomorphic in all of them (rule
   `50:0`), 39 of 41 *C. jejuni* pairs and 5 of 5 pneumococcus pairs reach 20 or
   fewer. But that rule also drops 62.1% of the SNPs that NCBI and CAST agree on
   in non-recombinant *C. jejuni* pairs (37.9% kept), and it creates 88 new
   within-5-SNP links that NCBI does not make (against 3 for the current F1
   filter). Any rule that throws away most sites will pass the claim as written.
2. **After correcting for the lost resolution, the recombinant pairs stay out of
   range.** Dividing `d_stable` by the fraction of genuine SNPs kept, at most 23 of
   41 *C. jejuni* pairs come to 20 or fewer under any rule (rule `90:0`, which
   keeps 13.6% of genuine SNPs and makes 317 new t5 links). The import
   differences are removed at about the same rate as the clonal ones, so the
   table does not separate them.
3. **There is no usable middle.** The rules that keep at least 79% of genuine
   SNPs (minor allele count 1 or more allowed, or no presence floor) bring 5 or
   fewer of the 41 *C. jejuni* pairs to 20 or fewer.
4. **Pneumococcus is mixed and too small to judge.** The 400-genome table with
   rule `0:0` brings 4 of 5 recombinant pairs to 20 or fewer while keeping 77.7%
   of genuine SNPs. With 186-genome panels it brings 0 of 5. At t5 the same rule
   does agree with NCBI more often than F1 does (pairs within 5 by both: 51
   against 26 for F1; new links 7 against 4). Five recombinant pairs from a few
   clusters cannot support a decision.
5. **Portability was not the problem.** A panel with every genome within a 0.2%
   sketch mismatch rate of any test genome removed (arm B) behaved like a random
   panel of the same size (arm As) in both species. The failure is the trade-off
   in point 2, not lineage coverage.
6. **The mechanism is the one the candidates document warned about, but
   earlier than expected.** In *C. jejuni*, a genuine clonal SNP lands on a
   site that is polymorphic somewhere in a diverse 400-genome panel about 30% of
   the time (70.5% kept under `0:0`). Requiring presence in half of the panel removes
   a further 32.6% of them (37.9% kept under `50:0`). Split k-mer sites need 30 identical
   flank bases, so in a diverse species much of the genome is not a common site
   at all. `n_stable` did not fall below 100 kb (the smallest was 334 kb), so the
   failure is not a collapse of `n`; it is that the sites removed carry the
   outbreak's own SNPs.

## 2. What was built

`sitetab build` counts, over a frozen panel of CAST profiles of one species, how
many profiles carry each site and how many carry each allele (sites seen in at
least 2 profiles). The header pins the spec version, `k`, species, a version
label, the stable rule and the sorted profile hashes of the panel. The **table
hash** is the SHA-256 of the whole file. Panel order does not change the file
(property test, and checked on a real 186-genome panel built in both orders).

A **stable rule** `PCT:MINOR[:keep]`: a site is stable when it is present in at
least `PCT`% of the panel (rounded up, at least 2) and at most `MINOR` panel
profiles carry a non-majority allele. Sites the table cannot judge (absent, or
under the presence floor) are dropped by default, kept with `:keep`. Keeping
them changed little (rows `:keep` in `results/*_score.tsv`), because almost
every site shared by a close pair is in a 400-genome panel.

`sitetab dist --table T A B ...` reports `d`, `n`, F1-filtered `d` and `n`, and
`d_stable`, `n_stable` under the table's rule, with the table hash on every
row. A profile of another spec version or `k` is refused. The table does not
check the species; profiles do not record it.

`sitetab study` evaluates a grid of rules on listed pairs (analysis only).

Tests: `cargo test --release` (order invariance, write and read round trip,
symmetry, zero self-distance, `d_stable <= d` and `n_stable <= n`, a keep-all
rule equals plain `d` and `n`, refusal of other `k` and of a duplicate panel
profile, a known polymorphic site dropped).

## 3. Design of the test

- **Test pairs.** All NCBI Pathogen Detection pairs of the CAST discordance study
  (`analysis/discordance/results/species_ncbi_vs_cast_pairs.tsv` in the cast
  repo): 548 *C. jejuni* and 298 pneumococcus pairs, from 184 and 97 genomes,
  raw assemblies (no read mask). Recombinant: the 41 + 5 pairs of
  `recomb_pairs.tsv` (NCBI 6 to 20; unfiltered CAST 154 to 1,556 in
  *C. jejuni*, 352 to 854 in pneumococcus). Genuine-SNP control: pairs with NCBI
  `d` 20 or fewer and unfiltered CAST `d` at most NCBI + 3 (121 *C. jejuni*
  pairs, 865 SNPs; 54 pneumococcus pairs, 480 SNPs). The unfiltered and F1
  values computed here equal the discordance study's for all 46 recombinant
  pairs.
- **Panels.** `analysis/select_panel.py`, seed 20261212, from NCBI Pathogen
  Detection releases PDG000000003.2972 and PDG000000074.792. No panel genome is a
  test genome or in an NCBI SNP cluster with any of the 279 and 143 genomes of
  the test sets; one genome per SNP cluster. 400 per species (arm A). Arm B
  drops panel genomes whose CAST sketch mismatch rate to any genome of a scored
  pair is under 0.002, leaving 206 and 186. Arm As is a random subset of A of the
  same size as B, to separate lineage from panel size.
- **NCBI is the comparator, not the truth.** "New t5 links" are pairs within 5
  SNPs by `d_stable` but not by NCBI; some may be NCBI's error. The genuine-SNP
  control assumes that SNPs both a read-based reference pipeline and CAST count
  are real; some may be small imports that both miss.

## 4. Results

Columns: recombinant pairs with `d_stable` 20 or fewer; the same after dividing
`d_stable` by the share of genuine SNPs kept; median `d_stable` of the
recombinant pairs; genuine SNPs kept (sum `d_stable` / sum `d` over the control
pairs); median `n_stable` over all scored pairs; pair calls at t5 against NCBI.
Full grid: `results/campy_score.tsv`, `results/pneu_score.tsv`. Per-pair values:
`results/*_study_all.tsv`. Table hashes: `results/tables.tsv`.

Baselines on the same pairs, t5 calls against NCBI (both / new / lost):
unfiltered CAST *C. jejuni* 60 / 3 / 37, pneumococcus 19 / 3 / 41; F1 filter
*C. jejuni* 73 / 3 / 24, pneumococcus 26 / 4 / 34. F1 brings 0 of the 46
recombinant pairs to 20 or fewer.

### *Campylobacter jejuni* (41 recombinant pairs)

| table | rule | recomb <= 20 | after scaling | median d_stable | genuine SNPs kept | median n_stable (kb) | new t5 links | lost t5 links |
|---|---|---|---|---|---|---|---|---|
| A (400) | 0:0 | 11 | 2 | 26 | 70.5% | 1441 | 28 | 8 |
| A (400) | 0:1 | 5 | 2 | 41 | 79.0% | 1484 | 15 | 10 |
| A (400) | 0:4 | 0 | 0 | 65 | 83.0% | 1510 | 7 | 24 |
| A (400) | 50:0 | 39 | 11 | 10 | 37.9% | 980 | 88 | 1 |
| A (400) | 50:1 | 34 | 7 | 15 | 43.5% | 1015 | 75 | 1 |
| A (400) | 90:0 | 41 | 23 | 2 | 13.6% | 430 | 317 | 1 |
| B (206) | 0:0 | 5 | 1 | 39 | 70.6% | 1438 | 25 | 12 |
| B (206) | 50:0 | 34 | 6 | 14 | 37.1% | 962 | 82 | 2 |
| B (206) | 90:0 | 40 | 10 | 4 | 11.6% | 366 | 325 | 1 |
| As (206) | 0:0 | 5 | 1 | 36 | 74.5% | 1463 | 19 | 9 |
| As (206) | 50:0 | 36 | 9 | 16 | 41.0% | 1004 | 79 | 1 |
| As (206) | 90:0 | 40 | 13 | 3 | 14.5% | 441 | 267 | 1 |

### *Streptococcus pneumoniae* (5 recombinant pairs)

| table | rule | recomb <= 20 | after scaling | median d_stable | genuine SNPs kept | median n_stable (kb) | new t5 links | lost t5 links |
|---|---|---|---|---|---|---|---|---|
| A (400) | 0:0 | 4 | 3 | 15 | 77.7% | 1873 | 7 | 9 |
| A (400) | 0:1 | 0 | 0 | 26 | 83.3% | 1914 | 6 | 9 |
| A (400) | 50:0 | 5 | 3 | 10 | 54.2% | 1444 | 10 | 1 |
| A (400) | 90:0 | 5 | 2 | 8 | 36.5% | 982 | 30 | 0 |
| B (186) | 0:0 | 0 | 0 | 39 | 83.8% | 1877 | 5 | 11 |
| B (186) | 50:0 | 0 | 0 | 33 | 56.7% | 1466 | 10 | 1 |
| As (186) | 0:0 | 0 | 0 | 34 | 83.3% | 1890 | 7 | 10 |
| As (186) | 50:0 | 0 | 0 | 24 | 57.7% | 1470 | 10 | 1 |

## 5. Limits

- Raw public assemblies, no read mask, for panel and test genomes alike. Assembly
  errors in the panel make sites look polymorphic; a masked panel would drop
  fewer sites. My guess, not tested: this moves the genuine-SNP numbers by a few points and
  does not close a gap of 62%.
- The test pairs come from 12 NCBI SNP clusters per species. The 41 *C. jejuni*
  recombinant pairs are not 41 independent imports, and the 5 pneumococcus pairs
  are fewer still.
- Only one family of site property was tested: presence and allele counts.
  Homoplasy on a tree, linkage between neighbouring sites and a per-site
  recombination rate were not. Those need a site order, which a split k-mer
  table does not carry, so they would need positions from a coordinate genome at
  build time.
- The scaling correction assumes clonal SNPs fall on stable sites at the same
  rate in recombinant and non-recombinant pairs.
- The rule `50:0` and others were chosen by looking at these same pairs. No rule
  was tuned on a separate set; with the result negative, this matters less.

## 6. Status relative to the pairwise-intrinsic requirement

Decided 2026-12-12, after section 7: a table-based value is **reported as a
second number only**. `d` stays the pairwise value of CAST SPEC 3 and the only
input to names and clusters. `d_guided` (section 7), with its `n` and the table
hash, may be reported beside it. It never drives a label. The reason is the
evidence: 46 recombinant pairs, with settings tuned on 41 of them. Revisit when
an independent recombinant set exists.

## 7. Follow-up: the table as evidence for a pairwise import mask

Sections 1 to 6 show that a single-site property cannot separate import SNPs
from clonal ones: both fall on panel-polymorphic sites. They differ in
arrangement. An import puts many differences at polymorphic sites close
together; a clonal SNP is alone. So the table is used to label each difference
of a pair, and the pair's own contig order to find runs.

**Rule** `tg:MINMINOR:GAP:MINRUN:MARGIN` (`GuideParams` in
`src/site_table.rs`). A difference is *poly* when the table holds its site with
at least MINMINOR panel genomes carrying a non-majority allele. In A's contig
order, poly differences at most GAP shared sites apart chain into a run; a run
of at least MINRUN poly differences, widened by MARGIN shared sites each side,
is an import region. Same in B's order. Every shared site in a region of either
order is removed from `d` and `n`. Differences at monomorphic sites never start
a region, so an isolated SNP is kept wherever it falls, and a new allele inside
an import goes with it.

**How it differs from the known dead end.** The pairwise window-density test
(F1) asks whether a window holds more differences than the pair's own average.
This rule needs no density estimate from the pair: what makes a difference
suspect is that the panel already shows that site varying. That information
comes from the frozen table, not from the two genomes.

**Selection.** 16 settings were run on *C. jejuni* arm A (in sample). Three
settings were then fixed and run unchanged on the lineage-disjoint (B) and
size-matched (As) *C. jejuni* panels and on all three pneumococcus panels (out
of sample for the settings, though the pairs are the same ones as above).

| species | panel | rule | recomb <= 20 | median | max | genuine SNPs kept | min n (kb) | t5 both | new t5 | lost t5 |
|---|---|---|---|---|---|---|---|---|---|---|
| C. jejuni | A | tg:1:1000:2:0 | 14 of 41 | 24 | 44 | 100.0% | 1242 | 79 | 4 | 18 |
| C. jejuni | A | tg:1:3000:2:500 | 23 of 41 | 20 | 29 | 100.0% | 1173 | 82 | 5 | 15 |
| C. jejuni | A | tg:1:3000:2:2000 | 29 of 41 | 18 | 28 | 100.0% | 1108 | 82 | 5 | 15 |
| C. jejuni | A | tg:1:10000:2:2000 | 30 of 41 | 16 | 28 | 100.0% | 1093 | 82 | 7 | 15 |
| C. jejuni | A | tg:1:30000:2:2000 | 32 of 41 | 15 | 24 | 98.6% | 985 | 82 | 8 | 15 |
| C. jejuni | B | tg:1:10000:2:2000 | 28 of 41 | 17 | 28 | 100.0% | 1093 | 81 | 6 | 16 |
| C. jejuni | B | tg:1:30000:2:2000 | 31 of 41 | 15 | 24 | 98.6% | 985 | 81 | 8 | 16 |
| C. jejuni | As | tg:1:10000:2:2000 | 29 of 41 | 16 | 30 | 100.0% | 1093 | 81 | 7 | 16 |
| pneumococcus | A | tg:1:3000:2:2000 | 5 of 5 | 11 | 20 | 95.4% | 1650 | 36 | 5 | 24 |
| pneumococcus | A | tg:1:10000:2:2000 | 5 of 5 | 11 | 20 | 94.2% | 1636 | 36 | 5 | 24 |
| pneumococcus | A | tg:1:30000:2:2000 | 5 of 5 | 9 | 18 | 93.1% | 1536 | 38 | 7 | 22 |
| pneumococcus | B | tg:1:10000:2:2000 | 5 of 5 | 13 | 20 | 97.9% | 1638 | 30 | 4 | 30 |
| pneumococcus | As | tg:1:10000:2:2000 | 5 of 5 | 11 | 20 | 96.7% | 1636 | 32 | 5 | 28 |

Baselines on the same pairs (both / new / lost at t5): F1 *C. jejuni* 73 / 3 /
24 with 0 of 41 recombinant pairs at 20 or fewer; F1 pneumococcus 26 / 4 / 34
with 0 of 5. Full grid: `results/*_score_tg.tsv`; per pair:
`results/*_study_tg.tsv`.

**What this means for outbreak calls**

1. In *C. jejuni*, setting `tg:1:10000:2:2000` brings 28 to 30 of the 41
   recombinant pairs to 20 SNPs or fewer across the three panels (68% to 73%),
   against 0 for F1, and keeps every SNP in the 121 non-recombinant control
   pairs. The brief's 80% target is narrowly missed; the widest setting reaches
   31 to 32 (76% to 78%) at a cost of 1.4% of genuine SNPs.
2. In pneumococcus, settings fixed from *C. jejuni* bring all 5 recombinant
   pairs to 20 or fewer on every panel. Genuine SNPs kept are 93.1% to 97.9%,
   so 1 to 7 of every 100 genuine SNPs are masked. The upper end exceeds the
   "a few percent" abandonment criterion in the cast repo's VALIDATION.md.
3. The cost in new t5 links is small but real: 4 to 8, against 3 to 4 for F1.
   Each is a pair that NCBI puts above 5 SNPs and this rule puts at 5 or fewer.
4. Panel lineage coverage again made little difference (A, B and As within 2
   pairs of each other in *C. jejuni*).
5. In *S. aureus* (section 8) the mask costs slightly more genuine SNPs than
   F1 (98.4% kept against 99.5%) and gives the same or slightly better t5 calls.

**Limits specific to this rule**

- The settings were chosen on the *C. jejuni* pairs they are scored on. Only
  the pneumococcus and arm B and As runs are free of that selection, and the
  pneumococcus set has 5 recombinant pairs.
- The non-recombinant control is small (121 and 54 pairs, 865 and 480 SNPs)
  and comes from the same 12 clusters per species. Clonal SNPs that are
  clustered for biological reasons (selection on one gene, a mutator) and fall
  on polymorphic sites would be masked; no such pairs were in the test.
- Margin and gap are in shared sites, so a region's length in bases depends on
  local site density.
- Only one mostly clonal species was run (*S. aureus*, section 8); TB and
  *Salmonella* were not.
- Under the decision in section 6 this value is reported, not used for names.

## 8. Clonal-species check: *Staphylococcus aureus*

Same design: a 400-genome panel (NCBI release PDG000000073.1352, seed
20261212) with no genome in an NCBI SNP cluster with any of the 279 test-set
genomes, scored on the 538 NCBI pairs of the discordance study (171 genomes,
raw assemblies). Settings fixed from section 7, not tuned here. Control: 397
pairs with NCBI 20 or fewer and unfiltered CAST at most NCBI + 3 (1,986 SNPs).

| method | control SNPs kept | t5 both | new t5 | lost t5 |
|---|---|---|---|---|
| unfiltered CAST | 100.0% | 276 | 1 | 34 |
| F1 filter | 99.5% | 286 | 2 | 24 |
| site rule 0:0 | 80.7% | 295 | 11 | 15 |
| tg:1:3000:2:2000 | 98.4% | 290 | 2 | 20 |
| tg:1:10000:2:2000 | 98.4% | 290 | 2 | 20 |
| tg:1:30000:2:2000 | 98.0% | 290 | 2 | 20 |

Meaning for outbreak calls: the mask is not harmless in a mostly clonal
species. It changes `d` for 104 of 538 pairs at `tg:1:10000:2:2000` and masks
1.6% of control SNPs (F1: 0.5%). It does not add false t5 links (2, as F1) and
recovers 4 more NCBI t5 links than F1. Whether the masked control SNPs are
genuine clonal SNPs or small imports that both NCBI and unfiltered CAST count
is not known. Values: `results/saur_score_tg.tsv` (`clonal_retained`,
`clonal_retained_filtered`, `t5_*`); the unfiltered and F1 t5 rows count pairs
from `results/saur_study_tg.tsv` with `d` or `d_filtered` at most 5.
