# C19 follow-up: copy-number guard for tier 1 flank bases (pre-registration)

Written and committed before any guard was implemented or run. Nothing below
may change after the first guard result is seen; any later rule is labelled
post hoc.

## What was already seen (so this is not blind)

- Rule 1 (flank tier 0 or 1, middle tier 0) on the 13 original pairs: 89.1%
  median cut, 98.7% joint, 0 new discordant sites, 1,922 rescued sites in 10 of
  27 assemblies whose identifier belongs to another truth locus.
- The largest case (ATCC-25922 ONT30, 1,553 sites) was inspected: a diverged
  paralog at about 93% identity whose tier 1 flank bases take the other copy's
  name.
- Post hoc rule 1s (drop any tier 1 base with 10% or more substitution reads)
  left 16 collided sites but cut the gap by only 47%.

The 13 original pairs are therefore in-sample for the guard. Held-out data,
if used, is reported separately and decides the verdict.

## Definitions

Per assembly base, from the isolate's own reads (`masked.tsv.gz`): depth,
reads carrying the assembly base (`ref`), deletions (`del`). A base is
**substitution-type** if its tier is 1 or 2 and (depth - ref - del) / depth >= 0.10.

### Guard C (read cluster guard)

A tier 1 base becomes tier 2 if the 101-base window centred on it (same
contig, clipped at contig ends) holds 3 or more substitution-type bases,
counting the base itself. Rationale: reads of two diverged copies piling onto
one assembled copy give clustered substitution disagreement; ONT noise is
mostly isolated deletions.

### Guard W (wildcard copy guard)

Extends record 0011 (an ambiguous flank base counts as every base when
counting copies) to tier 1 flank bases. For a site that passes the flank rule
with m tier 1 flank bases:

- m > 4: drop the site;
- otherwise form all 4^m spellings of those positions and count, over every
  31-base window of the unmasked assembly whose bases are all A, C, G or T
  (any middle base, either orientation), the windows whose identifier equals
  one of the spellings. Keep the site only if the total is exactly 1 (the
  site's own window).

### Rules

| Rule | Definition | Role |
|---|---|---|
| 1g | rule 1 on guard C tiers, then guard W | **primary, decides the verdict** |
| 1c | rule 1 on guard C tiers | diagnostic |
| 1w | rule 1, then guard W | diagnostic |
| 1g2, 1g4 | 1g with the cluster threshold at 2 or 4 | sensitivity only |

Both record 0007 orders are reported, as before; the verdict uses `r0007`.

## Criteria (unchanged from C19)

Per pair, rule 1g, ONT 30-fold vs Illumina:

1. symmetric difference cut of at least 70% against rule 0;
2. joint resolved sites at least 93% of truth sites;
3. zero new discordant sites against truth (any one kills);
4. at most 1 rescued site per assembly whose identifier belongs to another truth locus.

Reported per genome, with the median and range. Collisions are counted as in
C19 (`collisions.tsv`), only for rescued sites.
