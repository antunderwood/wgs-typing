# C14 pre-registration: calibrated windowed founder bounds

Written and committed before any C14 result was computed. Edits after the first data run go in a dated
"Amendments" section at the end, never in place.

## Question

Can a lab rule out an epidemiological link between its isolate A and a public isolate B from public founder
records only, with a measured false-exclusion rate per quality tier, and how many unlinked pairs does that save
from a private comparison?

## Statistic (fixed)

For ordered pair (A, B) and founder F, `examples/exclusion_geometry` of the `cast` repository (read only,
unchanged) gives per-window terms L_w for windows of 10,000 bases of F's assembly. Two bounds are used:

- `L_F` (column `l_win10000`): sum of L_w. Proven to be at most unfiltered d(A, B).
- `K_F(C)` (columns `cap1_win10000`, `cap2_win10000`, `cap3_win10000`): sum of min(C, L_w).

Both are proven lower bounds of **unfiltered** d. The unproven step is from unfiltered d to the recombination-
filtered d (SPEC 4) that the outbreak call uses. C14 replaces the fixed cap by a measured margin for that step.

Founders of B: the 3 genomes of the species pool with the smallest unfiltered d(B, F) (public, in B's record).
Sensitivity: all pool genomes. Pool per species: 40 public assemblies, fixed by seed before running
(see `founders/`). A C18 isolate is never a founder.

## Rule (fixed)

Level t in {2, 5}. Ordered pair (A, B) is **excluded at t** if the pair is not refused and
`max over F of K_F(C) > t + s(tier)`, where:

- C in {1, 2, 3}, all three reported; C = 3 is the incumbent.
- tier = the worse of the two isolates' mask tiers (C6/C16 boundaries: at most 1%, 5%, 20%, over 20%).
- s(tier) = margin in whole SNPs: the smallest s for which at most alpha = 1% of the calibration pairs of that
  tier (and of filtered d at most t) would be excluded. Calibration pools the four species; per-species margins
  are a sensitivity analysis. A tier with fewer than 100 calibration close pairs gets s of its next-lower
  tier plus 2, and is flagged as not calibrated.
- **Refusal** (no claim made): tier 4, or n(A, F) below 50% of the sites of F for the chosen F. Refusal is
  counted separately from exclusion and from "not excluded".

## Truth and evaluation (fixed)

- Truth distance is CAST's own filtered d (SPEC 4, record 0007 profiles, SPEC 7.2 mask) on the C18 Illumina
  isolates. "Close at t" is filtered d at most t, for strict linked pairs and any other pair.
- Held out by **leave one outbreak out**: margins for outbreak g are calibrated on all pairs not involving g.
  Pairs within an outbreak are not independent, so intervals are bootstrap over outbreaks as in C18, and
  Clopper-Pearson over pairs is shown beside them for reference only.
- Saving = fraction of pairs excluded among "far unlinked" pairs: different outbreaks or matched controls,
  filtered d above 2t + 10. Also shown for matched hard negatives alone.
- Test isolates: the C18 selection (`sel.tsv` of the c18 calibration), Illumina only, linked hosts capped per
  outbreak by the same hash rule. Species: C. jejuni, E. coli, Salmonella, TB.

## Bar (fixed before running)

1. **Safety.** Zero held-out false exclusions of close pairs (filtered d at most t) at t = 2 and t = 5 in each of
   the four species, for the chosen C, at tiers 1 to 3. One false exclusion at tier 1 or 2 in any species fails
   C14 as an outbreak rule.
2. **Saving.** At t = 5, at least 50% of far unlinked pairs excluded in at least 3 of 4 species, at tiers 1 to 2.
3. **Reporting.** For every species, the number of close pairs and of independent outbreaks behind the zero, and
   the resulting 95% upper limit. Where the upper limit is above 1%, the report says the 0.1% claim of the
   candidate document is **not demonstrated**, whatever the point estimate.

## Known limits, stated now

- A 0.1% false-exclusion rate needs about 3,000 close pairs with zero failures (rule of three). C18 has
  hundreds of close pairs from 4 to 25 independent groups, so criterion 1 can pass while the 0.1% claim
  stays undemonstrated. Criterion 3 exists to keep those two statements apart.
- TB has no controls and Salmonella has 4 outbreaks. Saving there is measured on cross-outbreak pairs only
  and is weak evidence.
- Founders are raw public assemblies without a read mask, as in a real public record.
- The minimum-n refusal cannot be tested against Ion Torrent data here (stalled assemblies, profiles lost).
  It is tested only on the Illumina n distribution and is labelled untested for low-n platforms.
- Recombining species: power may collapse for E. coli. That is reported, not tuned away.
