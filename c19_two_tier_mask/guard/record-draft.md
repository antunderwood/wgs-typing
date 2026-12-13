# NNNN. Mask the middle base strictly and the flanks permissively (draft record)

- Status: draft, for the cast repository; recommends option 1 (no change)
- Date: 2026-12-13
- Deciders: (maintainer)
- Kind: scientific

## Context

SPEC 7.2 sets a base to N when depth is under 10 or fewer than 90% of reads
carry the assembly base (record 0007). SPEC 2.3 then discards every window
that holds an N, so one masked base removes up to 31 sites. On the nanopore
check set (Hall et al. 2024, 13 ONT 30-fold vs Illumina pairs) the current
rule loses a median of 15.4 sites per masked ONT base. ONT and Illumina site
sets of the same DNA differ by 0.29 to 2.4 million identifiers, so 19.2% of
truth sites (median) are not resolved by both. Neither platform has a
false SNP at shared sites (`c19_two_tier_mask/README.md` in the companion
repository).

A doubtful flank base can only change which identifier a window gets. A
doubtful middle base changes the allele. The two need different masks.

Measured risk of a permissive flank mask: when reads from two diverged
copies of a repeat pile onto one assembled copy, the bases where the copies
differ are carried by 50 to 90% of reads. A flank rule that admits those
bases lets the window take the other copy's identifier (1,922 such sites out
of 9.57 million rescued sites under the simplest rule, concentrated in a
prophage paralog of ATCC-25922). The same bases show a coherent minority
substitution, while ONT noise is mostly deletion.

## Options considered

1. Keep SPEC 2.3 as it is: no naming risk, but about 19% of truth sites are
   lost on one platform or the other.
2. Flank bases pass if at least 50% of reads carry the assembly base (rule 1):
   cuts the ONT vs Illumina site-set difference by 89% (median), but names
   about 0.02% of rescued sites after the wrong copy.
3. Option 2, but a flank base where 20% or more of reads carry a different
   base is still masked (rule 1t20): in-sample cut 86%, wrong-copy names
   reduced from 1,922 to 62 sites. Chosen after the in-sample data was seen,
   then frozen and tested on 5 held-out pairs (same strains, different
   libraries): median cut 87.0%, 0 false SNPs, but 27 wrong-copy sites in one
   ONT assembly where the current rule has none (a deletion-type doubtful
   base that no substitution guard sees), and a 65.4% cut on the noisiest
   ONT pair. Fails the acceptance criteria.
4. Option 2 plus a read cluster guard and a wildcard copy count (rule 1g,
   pre-registered): in-sample cut 76%, still 563 wrong-copy sites; held-out
   median cut 69.9% (minimum 33.4%). Rejected.

Plain option 2 also produced 1 false SNP on the held-out pairs; every guarded
rule produced none.

## Decision

Recommended: option 1, keep SPEC 2.3 as it is. Giving a window another
locus's identifier breaks the identifier contract even when the allele
matches, and no tested guard removes it on held-out data without losing most
of the gain. Maintainer decision pending. The text below is kept so that a
later rule can reuse it; it is not proposed.

Text that option 3 would need:

- SPEC 7.2: "Each base receives a middle mask and a flank mask. The middle
  mask is the agreement rule above. A base passes the flank mask if its depth
  is at least 10, at least 50% of the reads that cover it carry the assembly
  base, and fewer than 20% carry a different base (A, C, G or T)."
- SPEC 2.3, first bullet: "the middle base fails the middle mask, or any
  flank base fails the flank mask, or the window contains any base that is
  not A, C, G or T". The paragraph "Masked and unsupported positions are
  absent" is unchanged for the middle base. For flank bases it changes from
  "each window that holds such a base is discarded" to "each window that
  holds a base failing the flank mask is discarded".

No base is filled. A flank base that passes the flank mask is the isolate's
own assembly base; it is read, not imputed.

Methods sentence: "The allele (middle base) was retained only where at least
90% of reads carried the assembly base at a depth of at least 10. Flank bases
were retained where at least 50% of reads carried the assembly base and
fewer than 20% carried a different base."

## Consequences

- This changes a MUST in SPEC 2.3 and every profile changes: a spec version
  bump. Profiles from the two versions MUST NOT be compared.
- The single-copy filter is unchanged (record 0007 order, record 0011
  spelling rule).
- Known residual: wrong-copy identifiers at diverged repeats where the
  minority copy is under 20% of reads. Their allele matched truth in every
  case measured, because the middle base still needs 90% agreement, but this
  is not guaranteed.
- Not tested: ONT 100-fold, other basecallers beyond those in the held-out
  set, mixed samples (C17), and more than one isolate per species.
- Conformance tests needed: a two-copy repeat at 93% identity collapsed onto
  one copy with 30% minority reads must yield no site whose flanks cover a
  differing base; an ONT homopolymer deletion at 40% must not remove the
  covering windows.
