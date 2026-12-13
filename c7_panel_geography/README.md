# C7 follow-up: does a geographically skewed panel change table-guided calls?

Status: tested in *Campylobacter jejuni* and pneumococcus, 2026-12-13.

- **C. jejuni: no geography effect beyond panel resampling noise.** A
  Europe and USA/Canada table and a worldwide or non-Northern table disagree
  on 3 to 9 of 548 pairs at 5 SNPs and 6 to 13 at 20 SNPs. Two Northern
  panels drawn with different seeds disagree on 5 and 15.
- **Pneumococcus: a small effect that repeats, in the predicted direction.**
  A Northern panel records 19% to 23% fewer polymorphic sites than the
  worldwide panel. Where `d_guided` differs between the two, it is larger under
  the Northern table in 53 of 69 pairs, and the same holds for a second
  Northern draw (53 of 68). That is under-masking. At 5 SNPs, 5 or 6 of 298
  pairs (1.7% to 2.0%) are linked under the worldwide table and not the
  Northern one, and NCBI links 10 of these 11. Two Northern draws disagree
  on 1 pair. The worldwide table pays for this with genuine SNPs: it keeps 95.0%
  of control SNPs against 97.5% for the Northern tables.
- **What the test cannot answer.** The pairs being scored are mostly Northern
  (C. jejuni: 456 of 548 pairs have both genomes in the North). The question
  that matters most, a lab outside the North using a Northern table, rests on
  15 C. jejuni and 88 pneumococcus pairs with both genomes outside the North,
  and on 6 and 4 recombinant pairs.

`d_guided` is already a second number that never drives a name (C7 README,
section 6). Nothing here changes that decision.

- Code: `analysis/` (Python for panel selection and scoring). Tables and
  distances come from `sitetab` in `../c7_site_tables`, which depends on CAST
  at commit `9c69617`. Neither is changed.
- Reproduce: build `../c7_site_tables` and a checkout of antunderwood/cast at
  `9c69617` (`cargo build --release` in each), then
  `CAST_REPO=/path/to/cast analysis/run.sh WORK_DIR 4`. About 2,000 assemblies
  are downloaded and profiled. A profile is about 30 MB, so profiles of four
  panels in both species need about 120 GB. The script skips a panel whose
  table is already built, so you can delete panel profiles once their table
  exists. On 4 cores the run took about 2 hours.

## 1. Design

**Panels.** `analysis/select_panel_geo.py` uses the same exclusion rules as C7.
It keeps GCA assemblies of the species and drops any test genome and any genome
in an NCBI SNP cluster that holds a test genome. It draws one genome per unit,
where a unit is a SNP cluster or an unclustered genome. Region comes from each
genome's BioSample `geo_loc_name` (country, mapped in `analysis/regions.py` to
nine regions). Genomes without a usable country are never drawn. Every panel
holds 400 genomes.

| panel | rule | seed | C. jejuni regions | pneumococcus regions |
|---|---|---|---|---|
| north | random units with a genome in Europe or USA/Canada | 20261213 | EUR 119, NAM 281 | EUR 197, NAM 203 |
| north2 | same rule, second draw (noise floor) | 20261214 | EUR 132, NAM 268 | EUR 191, NAM 209 |
| world | equal quota over nine regions, water filling | 20261213 | 47 to 48 per region, Central Asia 19 | 49 to 50 per region, Central Asia 1 |
| south | equal quota over the seven regions outside Europe and USA/Canada | 20261213 | 65 to 66 per region, MENA 52, Central Asia 19 | 66 to 67 per region, Central Asia 1 |

Metadata releases: Campylobacter PDG000000003.2973 and Streptococcus_pneumoniae
PDG000000074.792 (`results/metadata_sources.txt`). There was enough metadata.
After exclusion, 17,568 C. jejuni and 31,376 pneumococcus units have a usable
country. Only Central Asia was too small to fill a quota. The panels hold
accessions only (`results/*_panel_*.tsv`).

**Pairs, groups and settings** are those of C7. The test set is all 548 C.
jejuni and 298 pneumococcus NCBI pairs of the CAST discordance study, using raw
assemblies. It includes the 41 and 5 recombinant pairs and the control pairs
(NCBI 20 or fewer, unfiltered CAST at most NCBI + 3: 121 and 54 pairs, 865
and 480 SNPs). The rules are `0:0` and the three fixed guided settings of C7
section 7. This README uses `tg:1:10000:2:2000`; the others are in
`results/*_geo.summary.tsv` and `results/*_geo.flips.tsv`. Unfiltered `d` and
`n` equal the values in `../c7_site_tables/results/*_study_tg.tsv` for every
pair.

**Pair origin.** A pair is N when both genomes are in Europe or USA/Canada, S
when both have a country outside them, mixed, or unknown.

| | N | S | mixed | unknown |
|---|---|---|---|---|
| C. jejuni, all 548 pairs | 456 | 15 | 42 | 35 |
| C. jejuni, 41 recombinant | 26 | 6 | 8 | 1 |
| pneumococcus, all 298 pairs | 129 | 88 | 7 | 74 |
| pneumococcus, 5 recombinant | 0 | 4 | 0 | 1 |

**NCBI is the comparator, not the truth**, as in C7.

## 2. Results

### Sites recorded as polymorphic (minor allele count 1 or more)

`results/*_sites.tsv`. The table below gives the share of panel X's polymorphic
sites that panel Y holds but records as monomorphic.

| species | X | Y | polymorphic in X | polymorphic in Y | X poly, Y mono |
|---|---|---|---|---|---|
| C. jejuni | north | north2 (noise) | 276,592 | 259,824 | 29.2% |
| C. jejuni | north | world | 274,840 | 266,457 | 31.3% |
| C. jejuni | world | north | 266,457 | 274,840 | 29.1% |
| C. jejuni | south | north | 249,982 | 269,534 | 31.0% |
| pneumococcus | north | north2 (noise) | 150,074 | 143,225 | 29.9% |
| pneumococcus | north | world | 150,754 | 187,046 | 28.7% |
| pneumococcus | world | north | 187,046 | 150,754 | 42.6% |
| pneumococcus | south | north | 202,216 | 150,894 | 47.1% |

About 30% of any panel's polymorphic sites look monomorphic in another panel
of the same size, even when both panels are Northern. These are mostly
singletons, and their disagreement is sampling noise. In C. jejuni, geography
adds nothing to that. In pneumococcus, panels from outside the North record
24% to 41% more polymorphic sites than Northern ones, and a Northern table
calls 43% to 48% of them monomorphic, against a noise floor of 27% to 30%.

### Calls on the same pairs, `tg:1:10000:2:2000`

Per panel (`results/*_geo.summary.tsv`):

| species | panel | recomb <= 20 | control SNPs kept | t5 both / new / lost | t10 both / new / lost | t20 both / new / lost |
|---|---|---|---|---|---|---|
| C. jejuni | north | 28 of 41 | 99.3% | 83 / 8 / 14 | 155 / 17 / 33 | 284 / 35 / 26 |
| C. jejuni | north2 | 33 of 41 | 99.3% | 83 / 13 / 14 | 158 / 19 / 30 | 291 / 35 / 19 |
| C. jejuni | world | 31 of 41 | 99.8% | 83 / 6 / 14 | 155 / 16 / 33 | 288 / 32 / 22 |
| C. jejuni | south | 32 of 41 | 99.3% | 85 / 7 / 12 | 156 / 15 / 32 | 287 / 31 / 23 |
| pneumococcus | north | 5 of 5 | 97.5% | 31 / 4 / 29 | 71 / 0 / 8 | 100 / 5 / 3 |
| pneumococcus | north2 | 5 of 5 | 97.5% | 31 / 5 / 29 | 71 / 2 / 8 | 100 / 6 / 3 |
| pneumococcus | world | 5 of 5 | 95.0% | 36 / 5 / 24 | 75 / 2 / 4 | 100 / 6 / 3 |
| pneumococcus | south | 5 of 5 | 95.4% | 33 / 5 / 27 | 75 / 2 / 4 | 100 / 6 / 3 |

Pairs whose call changes between two tables, all pairs
(`results/*_geo.flips.tsv`, group `all`, origin `all`). "X only" means linked
under X and not under Y. The figure in brackets is how many of those pairs
NCBI also links.

| species | X vs Y | d differs (larger in X) | t5 changed: X only, Y only | t10 changed: X only, Y only | t20 changed: X only, Y only |
|---|---|---|---|---|---|
| C. jejuni | north vs north2 (noise) | 122 (67) | 5: 0, 5 (0) | 5: 0, 5 (3) | 15: 4 (2), 11 (9) |
| C. jejuni | north vs world | 124 (44) | 4: 3 (1), 1 (1) | 3: 2 (0), 1 (0) | 13: 6 (2), 7 (6) |
| C. jejuni | north2 vs world | 114 (25) | 9: 8 (1), 1 (1) | 6: 6 (3), 0 | 8: 7 (4), 1 (1) |
| C. jejuni | north vs south | 125 (50) | 3: 1 (0), 2 (2) | 5: 3 (0), 2 (1) | 11: 6 (2), 5 (5) |
| C. jejuni | world vs south | 90 (45) | 3: 0, 3 (2) | 2: 1 (0), 1 (1) | 6: 4 (2), 2 (1) |
| pneumococcus | north vs north2 (noise) | 38 (19) | 1: 0, 1 (0) | 2: 0, 2 (0) | 1: 0, 1 (0) |
| pneumococcus | north vs world | 69 (53) | 6: 0, 6 (5) | 6: 0, 6 (4) | 1: 0, 1 (0) |
| pneumococcus | north2 vs world | 68 (53) | 5: 0, 5 (5) | 4: 0, 4 (4) | 0 |
| pneumococcus | north vs south | 74 (49) | 5: 1 (1), 4 (3) | 6: 0, 6 (4) | 1: 0, 1 (0) |
| pneumococcus | world vs south | 45 (16) | 3: 3 (3), 0 | 0 | 0 |

## 3. What this means for outbreak calls

1. **The prediction (false exclusion under a Northern table) holds in
   pneumococcus and is not detectable in C. jejuni.** In pneumococcus, every
   call that changes between a Northern and the worldwide table at 5 or 10
   SNPs goes the predicted way: linked under the worldwide table, not linked
   under the Northern one. NCBI agrees with the worldwide call in 10 of 11
   such cases at 5 SNPs and 8 of 10 at 10 SNPs (both Northern draws counted). This
   happens in Northern pairs too (16 to 19 of 22 to 26 differing N pairs are
   larger under the Northern table), so the cause is a less diverse panel,
   not a mismatch between a pair's origin and the panel's origin. In C.
   jejuni the first Northern draw did under-mask pairs with a genome outside
   the North (larger `d_guided` in 18 of 19 differing S and mixed pairs
   against the worldwide table), but the second draw did not (5 of 15). So
   that pattern belongs to one panel draw, not to geography.
2. **The size is small.** At most 6 of 298 pneumococcus pairs (2.0%) change
   call at any level. In C. jejuni the changes between geographic panels
   (3 to 9 of 548 at 5 SNPs, 6 to 13 at 20) are no larger than between two
   Northern draws (5 and 15).
   The resampling noise is itself a finding. Two 400-genome Northern C.
   jejuni panels move the recombinant count from 28 to 33 of 41, a wider
   spread than the geographic panels produce.
3. **A broader panel is not free.** The worldwide and non-Northern
   pneumococcus tables mask 2.1 to 2.5 points more control SNPs (12 or 10 of
   480) than the Northern tables. Panel choice trades false exclusions against
   lost genuine SNPs. It does not remove them.
4. **No per-lineage panel coverage rule is proposed.** The brief asked for one
   if calls changed for more than a small share of pairs. At most 2.0% changed.
   The effect that is there acts across the whole panel (fewer polymorphic
   sites), not per lineage, which matches C7's finding that a
   lineage-disjoint panel behaved like a random one. A cheaper guard fits the
   evidence better: publish each table's count of polymorphic sites per
   megabase of shared sequence, so a thin panel can be seen. That is untested.
5. **Not answered.** Only 15 C. jejuni pairs have both genomes outside the
   North, and the recombinant pairs from outside the North (6 and 4) come
   from a few clusters. A test set of pairs from outside the North would be
   needed to say how a lab there fares with a Northern table.

## 4. Limits

- Raw public assemblies with no read mask, as in C7. Assembly errors
  inflate singleton polymorphism equally in every panel.
- BioSample country is where the sample was taken, not the lineage's origin.
  Travel-associated and imported-food isolates are counted where they were
  sampled.
- One draw per geographic panel. Only the Northern panel has a second draw,
  so the noise floor for world and south is assumed similar.
- "North" is Europe plus USA/Canada, so Oceania and East Asian high-income
  countries count as outside it. The worldwide panel is 24% Northern by
  construction.
- Test pairs, groups and settings are those of C7. The guided settings were
  tuned on the C. jejuni recombinant pairs.
