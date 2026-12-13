# C18 linkage truth set from published papers

Built 13 December 2026 for candidate C18 (threshold recalibration; see docs in the CAST repository). Every isolate row comes from a paper's own
table or supplement, and every run accession was checked against ENA on the same day. Nothing here was inferred
by us from genomic distance.

## Counts per species (strict, epidemiology-first, accessions verified)

A linked pair is two hosts in the same epidemiological group. "Strict" drops isolates whose group membership was
found by WGS first, polyclonal or zoonotic outbreaks, and clusters defined by MLVA. "Pre-WGS" further drops
PulseNet outbreaks coded 2019 or later, when the case definition itself may have used genomic distance. A hard
negative pair is an outbreak isolate against a control matched to that outbreak by PFGE, MLST, serotype, phage type
or clone, with no epidemiological link. Controls of a different ST are not counted as hard negatives.

| Species | Linked hosts | Groups (strict) | Linked pairs (strict) | Strict pre-WGS groups / pairs | Matched controls | Hard negative pairs |
|---|---|---|---|---|---|---|
| C. jejuni | 237 | 10 | 518 | 8 / 453 | 69 | 1,163 |
| E. coli (STEC) | 254 | 12 | 4,012 | 6 / 2,807 | 52 | 1,141 |
| Salmonella enterica | 70 | 6 | 308 | 6 / 308 | 93 | 854 |
| M. tuberculosis | 63 | 25 | 57 | 25 / 57 | 0 | 0 |
| S. aureus | 25 | 1 | 66 | 1 / 66 | 12 (other STs) | 0 |
| S. pneumoniae | 3 | 1 | 3 | 1 / 3 | 19 | 57 |
| K. pneumoniae | 0 | 0 | 0 | 0 / 0 | 0 | 0 |

Reproduce: `bash make_all.sh WORKDIR`, then read `WORKDIR/out/counts_by_species_extracted.tsv` (a copy of the 13 December 2026 run is in `results/`).
C. coli (5 linked isolates, one outbreak) is in `isolates.tsv` but is not one of the seven species.

## Against the C18 go/no-go rule

The rule as written (at least about 30 linked pairs in five of seven species) is **met, narrowly**: C. jejuni, E. coli,
Salmonella, TB and S. aureus clear 30 strict pairs. It is met only because one S. aureus outbreak (Harris 2013)
contributes 66 pairs on its own.

Pairs are the wrong unit. Pairs inside one outbreak share a source and a sampling process, so 66 pairs from one
neonatal unit are closer to one observation than to 66. Counting independent epidemiological groups instead,
with at least five strict groups as the bar, four species pass (C. jejuni 10, E. coli 12, Salmonella 6, TB 25) and
C18 fails the five of seven rule. If the 2019 and later PulseNet outbreaks are also dropped, E. coli falls to 6
groups and still passes.

**Decision (13 December 2026): C18 goes ahead in four species only** (C. jejuni, E. coli, Salmonella, TB).
S. aureus, pneumococcus and Klebsiella are reported as having no usable epidemiological truth.

## What kind of truth this is

- **Foodborne species (C. jejuni, E. coli, Salmonella): common-source outbreak membership, not person-to-person
  transmission.** Point-source outbreaks have almost no diversity (the papers report 0 to 3 hqSNPs in most), so
  thresholds calibrated on them will be tight and err towards exclusion when applied to longer chains, the same
  direction of bias as the within-host proxy already accepted for C18. Polyclonal outbreaks (pet store puppies,
  irrigation water) are kept in the table but flagged and excluded from the strict count.
- **TB: household membership from surveillance records.** Household is shared exposure, not proven transmission;
  Walker 2013 itself reports 109 of 114 within-individual and household pairs at five SNPs or fewer. There is no
  extractable unlinked arm: the 75 epi-unlinked patients inside MIRU-VNTR clusters are labelled only in a figure.
- **S. aureus: one outbreak.** 13 of its 25 members were found by WGS first and then followed up (flagged). Its
  controls are other STs, so they are trivial negatives.
- **Klebsiella: no usable epidemiology-first set.** Every hospital study found (Gorrie 2017 and 2022, Hawken 2022,
  Snitkin 2012, Cornick 2021) defines transmission genome-first and then checks ward overlap. Using those labels
  to calibrate a genomic threshold would be circular. Ward and month data exist per isolate in Gorrie 2022, so
  exposure pairs could be built, but they would be exposure, not linkage.
- **Pneumococcus: one three-case ward cluster.** The large household study (Tonkin-Hill 2022) does not publish
  household or mother-infant labels.

## Other caveats

- Platforms: 836 of 929 runs are paired Illumina; 93 (den Bakker 2014) are single-end Ion Torrent PGM. No
  nanopore data, so the CAST ONT site-loss issue is not exercised by this set.
- 267 of 929 runs have no collection date in ENA; for most of these the paper gives a year.
- Twin check (identical read and base counts, or same ENA sample, anywhere in the table): none found.
  This only checks inside the table; it does not search the archives for a second deposit of each run.
- Outgroups in the Timme 2017 sets were chosen by curators as related but outside the outbreak; their
  epidemiological status is not documented per isolate (flagged).
- One den Bakker LTCF isolate is dated 2012 in the appendix against a 2010 outbreak; kept as published.

## Files

- `results/isolates.tsv`: one row per run. `role` is `linked` or `unlinked_matched_control`; a control's `group_id` is the
  outbreak it was matched to. `flags` carries every reason a row is weaker than strict. ENA columns: sample, study,
  instrument, layout, collection date, country, read and base counts.
- `counts_by_species_extracted.tsv`, `counts_by_study_extracted.tsv`: produced by `build.py`.
- `studies.tsv`: all 28 studies looked at, including those not extracted and why (no accessions, labels not
  public, genome-first, full text not open).
- Code: `make_all.sh`, `parsers/`, `ena_meta.py`, `build.py`, `studies_ledger.py` (`python3 studies_ledger.py results/studies.tsv`).

## Most useful next additions, cheapest first

1. Coll et al. 2020 Lancet Microbe appendices 2 to 4 (S. aureus, East of England, 98 individuals with strong epi
   links, PRJEB3174 and PRJEB32286). Would give S. aureus many groups, but pairs were pre-selected within 50 SNPs,
   so the linked distribution is truncated by genome and needs that label.
2. Alam et al. 2015 mBio (USA300 households, SRP039020): household labels are genome-independent, but isolate names
   do not map to SRA samples. Needs the authors' mapping.
3. Klebsiella: an infection-control-defined outbreak with published per-isolate accessions; none found here.
