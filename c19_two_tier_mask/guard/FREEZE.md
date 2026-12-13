# C19 follow-up: rule frozen for the held-out pairs

Written after the in-sample results below and before any held-out assembly was
evaluated. The held-out verdict uses rule **1t20** in the `r0007` order and the
four original criteria. Rule 1t15 is reported as a secondary.

## Why the pre-registered rule was replaced

Pre-registered primary rule 1g (guard C plus guard W, `PREREG.md`) on the 13
original pairs: cut 76.4% (58.6 to 87.3%), joint 96.4%, 0 new discordant
sites, collided rescued sites in 9 of 27 assemblies (max 449). It fails
criteria 1 and 4 in-sample.

Post hoc diagnostic (in-sample, rule 1 collisions): the largest substitution
fraction among a collided site's tier 1 flank bases is at least 0.20 for 96.8%
of the 1,922 collided sites, while only 3.1% of all 623,459 tier 1 bases reach
0.20 (0.15: 98.4% and 9.0%; 0.10: 99.2% and 39.6%).

## Rules 1t15 and 1t20

Rule 1 on tiers where every tier 1 base with (depth - ref - del) / depth at
least 0.15 (1t15) or 0.20 (1t20) becomes tier 2 (`scripts/tiers_sub.py`).

In-sample, r0007, 13 pairs (post hoc, so not evidence for the rule):

| Rule | Cut | Joint | New discordant | Assemblies with a rescued collision, max sites |
|---|---|---|---|---|
| 1t15 | 78.6% (65.7 to 89.0) | 96.2% (90.9 to 98.9) | 0 | 6 of 27, 11 |
| 1t20 | 86.3% (74.1 to 92.4) | 97.3% (94.8 to 99.3) | 0 | 7 of 27, 28 |

1t20 is frozen because it is the only one that meets criteria 1 to 3 on every
in-sample pair. Neither meets criterion 4. For scale, the current rule
(rule 0) already has more than 1 collided site in 7 of 27 assemblies by the
same measure (max 116), so criterion 4 is stricter than the status quo.
