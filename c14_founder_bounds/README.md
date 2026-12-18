# C14 result (four species)

Rule, constants and bar: `PREREG.md` (committed before any data). Reproduce: profiles and founder pools as in
`run_species.sh`, then `python3 -I analyse.py WORK OUT`. Tables: `results/result.tsv`.

Setting: tiers 1 to 2, t = 5, C = 3, margin calibrated leave-outbreak-out, ordered pairs. "Close" = filtered d <= 5.
Upper limit = Clopper-Pearson over pairs, which overstates independence.

| Species | Close pairs (groups) | False exclusions | 95% upper limit | Far unlinked pairs | Saving | Matched hard negatives, saving | Refused |
|---|---|---|---|---|---|---|---|
| C. jejuni | 402 (15) | 0 | 0.7% | 26,998 | 0.73 | 760, 0.44 | 29% |
| Salmonella | 108 (10) | 0 | 2.7% | 3,230 | 0.22 | 170, 0.0 | 0% |
| TB | 166 (25) | 0 | 1.8% | 3,572 | 0.01 | none | 0% |
| E. coli | 646 (12) | 0 | 0.5% | 19,298 | 0.83 | 722, 0.23 | 0.5% |
| All four | 1,288 (62) | 0 | 0.2% | 50,442 | 0.70 | 1,592, 0.31 | 0.8% |

Verdict against the bar so far:
1. Safety: no false exclusion in any of the four species (1,288 close pairs, 62 groups). Note the raw bound (margin 0, no cap) also had zero false
   exclusions of close pairs (max excess of bound over filtered d was 0), so the calibration was not tested by a failure.
2. Saving at t = 5 of at least 50% in at least 3 of 4 species: **fails**. C. jejuni (0.73) and E. coli (0.83) reach it, Salmonella (0.22) and TB (0.01) do not: 2 of 4. Matched hard negatives are excluded far less often (0.0 to 0.44).
3. 0.1% claim: **not demonstrated** (per-species upper limits 0.5% to 2.7% from 10 to 25 independent groups; pooled 0.2% over 62 groups, pairs overstate independence).

Likely reasons for the low Salmonella and TB saving (not tested): the founder pools are 40 public genomes with no
lineage matching, so most isolates are far from all 3 nearest founders and the windowed bound has nothing to
subtract. Refusal (tier 4, or n below half of F's sites) removes 29% of C. jejuni pairs.
Not tested: low-n platforms (Ion Torrent), TB controls, founder pools matched to lineage.

## Suggested future step (not started)

An amendment with founders matched to each isolate's lineage for Salmonella and TB, to test whether the low saving
there comes from unmatched 40-genome pools. It would be reported as a labelled amendment to `PREREG.md`, not as a
re-run of the bar above.
