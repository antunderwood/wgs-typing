# C3 revised: blockwise syndrome objects

Wave 1, thread 3 of `typing-proposals/wave-briefs.md`. Date: 2026-12-12.

## Question

Can a public object of a few tens of kilobytes per isolate return the exact set of
differing sites below a capacity, an honest `n`, and degrade gracefully as data
quality falls? Kill criteria from the brief: any silent miscorrection; block loss
above 30% at ONT 30x; serialised size above 100 kB.

## Answer

**No. C3 fails the size and block-loss criteria by one to two orders of magnitude, and
no encoding can rescue it.** It passes the miscorrection criterion, but only with at
least 1 check syndrome per block.

The cause is not the code. The masked sites of two isolates differ far more than
their alleles do. On real ONT 30x data of the same DNA, the two site sets differ by
about 1 million elements. A block decodes only if its share of that difference is
at most the capacity, and blocks are split by hash, so the loss follows a Poisson
law that depends only on that difference size. Clustering of the masked sites in
the genome does not help. To keep 70% of blocks, the object must carry roughly 8.7
bytes per differing element. No encoding of an arbitrary set of D elements can be
smaller than log2 C(2^62, D) bits, about 5.6 bytes per element at D = 500,000.

The flag variant (drop every block that holds a masked site of either isolate) is
worse, not better: it loses a block if it holds any of the hundreds of thousands of
masked sites, so 1,000 blocks lose 100% in every arm (Table D of
`results/block_loss_model.tsv`).

## Findings

1. **Correctness holds.** Across 214 settings on real data, 3,565,232 blocks
   decoded and every one returned exactly the full-profile difference
   (`exact_in_decoded` is true in every row of `results/eval_*.tsv`). Property
   tests cover exact decoding under capacity and "lost or exact" over capacity.
2. **Check syndromes are required.** With no check syndrome, 1 of 3,000
   over-capacity blocks decoded to a wrong set (test
   `overflow_without_extra_syndromes_can_miscorrect`). This is expected for
   PinSketch: Berlekamp-Massey returns a random degree-c polynomial, which splits
   into distinct roots with probability about 1/c!. With 1 check syndrome, 0 of
   3,000. The tool refuses to build an object with no check syndrome.
3. **The loss model is exact enough to replace experiments.** On real pairs, the
   measured block loss matched the Poisson model to within 0.0073 at all 63
   settings with loss between 1% and 99% (Table C).
4. **Real ONT 30x against truth (same DNA):** D = 970,319 (AJ292, *K. variicola*)
   and 1,046,078 (AMtb-1, *M. tuberculosis*). At 1,000 blocks, capacity 10
   (100 kB): 100% of blocks lost. At 100,000 blocks (10 MB): 38% and 47% lost.
5. **Real ONT 30x against Illumina** (the realistic cross-lab case, same DNA):
   D = 1,018,888 (AJ292) and 1,147,597 (AMtb-1); 44% and 59% of blocks lost even
   at 10 MB. Over all 13 such pairs
   of the nanopore study, median D = 481,492 and the smallest object with 30% or
   less loss is 2.5 to 20.9 MB (median 4.2 MB), against a 100 kB limit.
6. **Best case is still marginal.** Two independent complete genomes of *E. coli*
   ATCC 25922 from two labs (GCA_045288035.1 and GCA_000743255.1) differ by only
   9,367 elements, with d = 2. At 100 kB (1,000 blocks, capacity 10), 33% of
   blocks are lost and the decoded d is 1, not 2. These are finished genomes with
   the same gene content. Any real outbreak pair adds accessory differences.
7. **Graceful degradation is not graceful for typing.** A SNP in a lost block
   disappears from the decoded d. The decoded n shows the loss honestly, but the
   decoded d is biased downwards, which is the same direction as masking: poor
   data looks closer. At 1 to 2 SNPs, losing one SNP flips an inclusion call.
8. **Record 0007 order changes little here.** Running the single-copy filter on
   the unmasked assembly removes 464 to 3,022 sites per ONT profile and changes D
   by 0.3% or less. It does remove the 1 false SNP in AMtb-1 ONT 30x against
   Illumina (d 1 to 0). Both versions are in `results/eval_ont_real.tsv`
   (`rule0007` column).
9. **A reference-free "robust site" filter does not rescue it.** Keeping only
   sites whose flanks hold no homopolymer of 4 or more keeps 86% of AMtb-1 ONT 30x sites
   but cuts D by only 27% (AMtb-1 ONT 30x against Illumina: 1,147,597 to 843,105).
   In AJ292 it cuts D by 37% (1,018,888 to 644,544) at a cost of 24% of shared
   sites. Either way D stays near 10^6, two orders above what 100 kB can carry.
   The masked sites are not concentrated enough in that context.

## What this decides

The headline claim (a compact public object with exact 1 SNP resolution and no
central registry) is aspirational under the current mask. A compact object can
only work if the two site sets nearly agree, so the real constraint is upstream:
shrink the site-set difference between labs by about a factor of 100. The SPEC 6
route (sketch to shortlist, then fetch the full profile or masked assembly) already
avoids this, at the cost of moving the full profile.

## Limits

- Two isolates rebuilt with real ONT data (AJ292, AMtb-1), one per species, from
  the Hall et al. 2024 reads; the other 12 are covered through the model from the
  published comparison table. The model was checked on real decodes only for these
  two and the E. coli pair.
- Same-DNA pairs only, so D here is a lower bound for any real outbreak pair.
- Profiles come from `cast profile` (Rust, cast at 9c69617) on the agreement-rule
  masked assemblies of the nanopore pipeline, not from `poc/cast.py`. Site counts
  agree with the study's within 0.1%.
- The 200-isolate-per-species data of thread 2 does not exist yet, so step 5 of
  the brief (block loss against coverage) uses the two ONT depths only.
- No prior-art claim: the object is PinSketch (Dodis et al. 2004) applied per
  block, as in minisketch. Nothing here is novel.

## Object

`src/lib.rs`. Per block (`site_hash(id) mod B`, the CAST SplitMix64 finaliser): the
site count and the odd power sums S1, S3, ... of the elements
`(1 << 62) | (site_id << 2) | allele` over GF(2^64) (modulus x^64 + x^4 + x^3 + x + 1).
Capacity c plus e check sums. Decoding: Berlekamp-Massey, a split test
(x^(2^64) = x mod the locator), Berlekamp trace root finding, then three checks:
every root carries the tag bits, every root belongs to this block, and the e check
sums agree. Size: 60 + B (4 + 8 (c + e)) bytes with the current 12-character spec version. Deterministic: no seeds; the
hardware carry-less multiply and the software loop give the same bits (tested).

## Reproduce

```
cargo test --release                       # 9 tests, about 20 s
cargo build --release
# E. coli two-lab pair: NCBI GCA_045288035.1 and GCA_000743255.1, profiled with cast 9c69617
target/release/c3-syndrome eval A.castp B.castp --blocks 1000,2000,5000,10000 \
  --capacity 3,5,10,20 --label-a GCA_045288035.1 --label-b GCA_000743255.1 \
  > results/eval_ecoli_atcc25922_twolabs.tsv
# Real ONT: run cast analysis/nanopore (README there) for AJ292 and AMtb-1, then
scripts/profile_ont.sh CAST_BIN WORK/AJ292 PROFILES      # and AMtb-1
scripts/run_ont_eval.sh PROFILES AJ292 > a.tsv            # and AMtb-1; concatenate
python3 -I scripts/summarise.py results/eval_ont_real.tsv > results/summary.tsv
python3 -I scripts/block_loss_model.py CAST/analysis/nanopore/results/comparisons.tsv \
  results/eval_ecoli_atcc25922_twolabs.tsv results/eval_ont_real.tsv > results/block_loss_model.tsv
```

Wall time: the ONT rebuild about 40 minutes per isolate on 4 CPUs; each `eval`
up to about 4 minutes at 100,000 blocks.
