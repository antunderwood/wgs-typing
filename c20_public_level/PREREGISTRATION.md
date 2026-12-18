# C20: finest stable public name level (pre-registration)

Status: written before any measurement. Date: 2026-12-16. Nothing in this file has been run.

## Question

Which level t of the ladder 250, 100, 50, 25, 10, 5 gives a public founder-anchored name
that (a) survives a re-profiling of the same isolate and (b) rarely splits epidemiologically
linked isolates? The 25 SNP floor in the two-layer design is a guess.

## Label rule

SPEC 7.3 leader rule (top-down, primary) and the bottom-up founder rule of
cast analysis/stable_labels section 4.1 (secondary). Public order: INSDC first-public date,
then accession. Founders are the first eligible isolates in that order; a twin is never a
founder. Same founder table for the original and the twin. Filtered d, n rule of 7.3
(n at least 0.90 of the smaller profile).

## Refusal rule (added because of the Ion Torrent finding)

An isolate is "refused" (not named) when the 7.3 n rule fails against every candidate
founder, or when its n against its assigned founder is below 0.5 of the species median n
among Illumina isolates. Refusals are counted and reported, never counted as renames.

## Measures, per species and per level

1. Rename rate: fraction of non-founder isolates whose level-t label (founder id at t,
   and all coarser levels under the top-down rule) differs when the isolate is replaced by
   its twin (same DNA on another platform, or the 20x downsampled arm). Wilson 95% CI.
2. False split rate: among C18 strict linked pairs with filtered d at most t, the fraction
   with different level-t labels. Also report all linked pairs with d above t separately
   (that is recall of the d definition, not a labelling failure).
3. Width growth: largest and 99th percentile d between two members of one label, and the
   ratio to t.
4. Binding limit per level: stability vs false split vs bounded width trade-off
   (stable_labels result 1) or the 1-in-s sampling limit, stated from the numbers.

## Success bar (chosen before running)

A level passes in a species if rename rate is below 1% and false split rate is below 5%,
and the upper 95% bound is reported next to each. The finest stable public level for the
scheme is the finest level that passes in at least 3 of the 4 species with usable truth
(C. jejuni, E. coli, Salmonella, TB). A level with fewer than 30 eligible isolates or fewer
than 30 linked pairs in a species is marked "not testable" for that species, not "pass".

## Known limits of the design, stated up front

- Controls: C18 has no TB controls and thin Salmonella linked groups.
- Twins: ONT vs Illumina twins exist for one isolate per species in cast analysis/nanopore,
  so they cannot make a population; twins for the C18 isolates must be made by downsampling,
  which models coverage noise only, not a different lab or platform.
- Chaining: a bridging isolate always forces a false split somewhere (result 1), so a zero
  false split rate at a fine level is evidence the test set is sparse, not that the rule wins.
