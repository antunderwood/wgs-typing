# C14 interim result (salm, tb, campy; E. coli pending)

Rule, constants and bar: `PREREG.md` (committed before any data). Reproduce: profiles and founder pools as in
`run_species.sh`, then `python3 -I analyse.py WORK OUT salm tb campy`. Tables: `results/result.tsv`.

Setting: tiers 1 to 2, t = 5, C = 3, margin calibrated leave-outbreak-out, ordered pairs. "Close" = filtered d <= 5.
Upper limit = Clopper-Pearson over pairs, which overstates independence.

| Species | Close pairs (groups) | False exclusions | 95% upper limit | Far unlinked pairs | Saving | Matched hard negatives, saving | Refused |
|---|---|---|---|---|---|---|---|
| C. jejuni | 402 (15) | 0 | 0.7% | 26,998 | 0.73 | 760, 0.44 | 29% |
| Salmonella | 108 (10) | 0 | 2.7% | 3,230 | 0.22 | 170, 0.0 | 0% |
| TB | 166 (25) | 0 | 1.8% | 3,572 | 0.01 | none | 0% |
| E. coli | pending | | | | | | |

Verdict against the bar so far:
1. Safety: no false exclusion in the three species. Note the raw bound (margin 0, no cap) also had zero false
   exclusions of close pairs (max excess of bound over filtered d was 0), so the calibration was not tested by a failure.
2. Saving at t = 5 of at least 50% in at least 3 of 4 species: **cannot pass**. Only C. jejuni reaches it.
3. 0.1% claim: **not demonstrated** (upper limits 0.7% to 2.7%, from 10 to 25 independent groups).
