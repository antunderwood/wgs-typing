# Mutation set object: serialisation, size, exact distances, derived alleles (candidates C1 and C10)

Date: 2026-12-12. Brief: thread 5 of the wave briefs (wave 1). Builds on CAST
(`antunderwood/cast` at commit 9c69617), read only.

## Verdict

1. **The full mutation set object fails the kill criterion by a factor of about 30.**
   Median 30.9 MB per isolate in *Klebsiella* and 28.7 MB in *E. coli*, against a
   limit of 1 MB. The encoding is within 0.06% to 0.25% of the information floor
   for an exact set of that size, and gzip -9 or xz -9 gain nothing, so no layout
   rescues it. The object is about 18 to 19 times the size of the gzip assembly
   it came from.
2. **Distances from the objects are exact.** 139,300 pairs (19,900 per species),
   0 differ in `d` or `n` from the in-lab profile values. No 64-bit site hash
   collided within a genome. This is close to a tautology for a lossless encoding:
   what it shows is that SHA-256 truncated to 64 bits caused no false shared site.
3. **Derived allele counts against a species-wide majority consensus are hundreds
   only in TB.** Median 424 in TB; 4,600 to 17,500 elsewhere. Candidate C2 assumed
   "hundreds, not millions" inside a clone. Against a species consensus that holds
   only for TB; for the other six species C2 needs a lineage-level consensus,
   which is a weaker, more reference-like artefact.
4. **Variants are not singleton-dominated in this sample**, 30% to 56% singletons,
   but the sample oversamples SNP clusters (160 of 200 genomes in 20 clusters of 8),
   which inflates carrier counts. Treat the "more than 5 carriers" column as an
   upper bound.
5. **A delta object against a shared core codebook does not rescue size either**,
   except in TB (median 0.32 MB). Elsewhere it is 2.9 to 11.3 MB, almost all of it
   the non-core sites that each genome must still publish in full.

What this decides: publishing the full site set as the public object is not
operationally realistic. The repository's own finding stands (OPEN_QUESTIONS 2,
`analysis/m1_bench` in cast): the gzip assembly is the smallest exact object.
Any object under 1 MB has to drop exactness on `n`, which is what candidate C3
(blockwise syndromes) trades.

## Data

- NCBI Pathogen Detection, release per species in `results/pd_releases.tsv`,
  retrieval times in `results/<sp>.pd_source.tsv`.
- `select_genomes.py`, seed 20261212: 20 SNP clusters (PDS) of at least 8 GCA
  assemblies, 8 assemblies from each, plus 40 background assemblies. 200 per
  species, 1,400 in all, every one downloaded and MD5-checked
  (`results/<sp>.downloads.tsv`, `results/<sp>.genomes.tsv`).
- *S. enterica* is the whole species, not one serovar. *E. coli* excludes *Shigella*.
- **Assemblies only, no per-base read mask** (Margus, 2026-12-12: assemblies now,
  masked profiles later). The mask removes sites, so these sizes are an upper
  bound on masked objects; the reduction cannot approach the factor of 30 needed.
  For the masked rerun, note that `cast profile` at 9c69617 counts copies on the
  masked FASTA it is given (record 0007 not applied); use the 0007-order tool in
  this repository.

## The object (step 1)

`src/lib.rs` is the normative description of the layout. In short:

- header: magic `CASTMSO1`, spec version, k, input type, site hash id, mask summary
  (kind and masked bases), SHA-256 of the source profile's hashed part, site count;
- site hashes: first 8 bytes of SHA-256(`CAST-site` 0x00, spec version, 0x00, k,
  packed flank id), ascending, Rice-coded gaps with parameter
  floor(log2(2^64 / N));
- bases: 2 bits each, in hash order, separate from the hashes, so "site absent"
  and "shared site, different base" stay distinct.

Every object is encoded twice and decoded once; both encodings were byte-identical
and every round trip exact (`mutation_set encode` refuses otherwise). The decoder
refuses any non-canonical byte string. A variant identifier for C10 is derivable
from (site hash, base) without changing the object.

## Results

From `python3 -I summarise.py results` (`results/summary.md`).
1 MB = 1,000,000 bytes.

### Full object (steps 2 and 3)

| Species | Sites, median | Object MB, median (max) | Bits per site | Above entropy floor | gzip FASTA MB, median | Object / FASTA | gzip -9 gain | Pairs | Pairs with d or n different |
|---|---|---|---|---|---|---|---|---|---|
| M. tuberculosis | 4,305,916 | 24.48 (25.60) | 45.49 | 0.19% | 1.28 | 19.2 | 0.10% | 19,900 | 0 |
| K. pneumoniae | 5,490,229 | 30.94 (33.36) | 45.08 | 0.06% | 1.68 | 18.4 | -0.01% | 19,900 | 0 |
| E. coli | 5,085,571 | 28.73 (31.76) | 45.20 | 0.08% | 1.56 | 18.4 | -0.02% | 19,900 | 0 |
| S. aureus | 2,720,618 | 15.68 (16.86) | 46.10 | 0.06% | 0.84 | 18.6 | 0.14% | 19,900 | 0 |
| S. pneumoniae | 2,015,486 | 11.75 (12.50) | 46.62 | 0.25% | 0.62 | 18.9 | 0.03% | 19,900 | 0 |
| C. jejuni | 1,663,717 | 9.74 (10.68) | 46.83 | 0.11% | 0.50 | 19.4 | 0.20% | 19,900 | 0 |
| S. enterica | 4,682,649 | 26.54 (32.95) | 45.34 | 0.12% | 1.43 | 18.5 | -0.02% | 19,900 | 0 |

"Entropy floor" is log2 of the number of N-subsets of 2^64 plus 2 bits per base:
the least any exact encoding of a random-looking hashed set can take. The gzip -9
and xz -9 columns are over the first 5 genomes of each species
(`results/<sp>.compressors.tsv`). Why it cannot shrink: hashed identifiers are
random, so each costs about 64 - log2 N bits, about 43, whatever the layout.
Shorter hashes save little: below about 56 bits, false shared sites between two
5 million site genomes become expected (N_A N_B / 2^bits).

The C1 candidate text expected "a few thousand identifiers" and "tens of kB". That
was wrong by three orders of magnitude: S holds every single-copy site, not only
the variable ones.

### Derived alleles against the within-set majority consensus (step 4, feeds C2)

Consensus allele: most common among the genomes carrying the site (ties A < C < G
< T). Core site: carried by at least 100 of the 200 genomes. Per genome counts in
`results/<sp>.isolates.tsv`.

| Species | Core sites | Derived at core sites: median (5th to 95th pct; min to max) | Cluster members, median | Background, median | Non-core sites per genome, median |
|---|---|---|---|---|---|
| M. tuberculosis | 4,311,623 | 424 (370 to 813; 357 to 1,424) | 424 | 425 | 38,952 |
| K. pneumoniae | 4,796,405 | 11,932 (9,954 to 12,899; 9,689 to 13,409) | 11,908 | 12,314 | 1,212,333 |
| E. coli | 3,701,728 | 16,230 (8,223 to 29,141; 8,176 to 29,286) | 14,728 | 17,081 | 1,882,936 |
| S. aureus | 2,422,305 | 6,299 (3,730 to 14,218; 3,712 to 14,651) | 6,285 | 6,562 | 553,266 |
| S. pneumoniae | 1,768,619 | 4,624 (4,299 to 5,092; 4,231 to 5,428) | 4,585 | 4,852 | 463,310 |
| C. jejuni | 1,400,401 | 4,717 (3,133 to 10,290; 3,049 to 10,429) | 4,511 | 5,348 | 454,424 |
| S. enterica | 3,979,414 | 17,450 (13,444 to 22,405; 13,218 to 31,649) | 17,856 | 17,024 | 1,275,378 |

For C2: cluster members carry as many derived alleles as background genomes,
because the count is dominated by lineage-defining variants, not by the recent
ones that separate outbreak members. A derived-allele sketch against a species
consensus will mostly measure lineage. The consensus is built in-sample from the
same 200 genomes, which favours the method.

Only core sites are counted as "derived" here. Non-core sites (carried by under
half the genomes) are the bulk of each genome's object below. **Unverified
guess**: a large part of them are not accessory genes but "shadow" sites, because
one SNP changes the flank of the 30 sites around it, which then get new
identifiers carried only by the SNP's carriers.

### Carrier counts of derived variants (step 5, for C10)

A variant is a (site, derived base) pair, counted over core and non-core sites.
Full histogram in `results/<sp>.carriers.tsv`.

| Species | Variants | 1 carrier | 2 to 5 | more than 5 | Core-site variants with 1 carrier |
|---|---|---|---|---|---|
| M. tuberculosis | 15,221 | 55.6% | 8.5% | 35.8% | 55.7% |
| K. pneumoniae | 229,598 | 32.7% | 15.4% | 51.9% | 25.5% |
| E. coli | 424,622 | 36.4% | 12.6% | 51.0% | 26.1% |
| S. aureus | 126,245 | 32.7% | 11.6% | 55.8% | 27.4% |
| S. pneumoniae | 86,584 | 31.7% | 13.3% | 54.9% | 27.7% |
| C. jejuni | 92,412 | 30.1% | 14.4% | 55.5% | 23.6% |
| S. enterica | 291,869 | 30.4% | 8.9% | 60.7% | 26.5% |

The C10 kill criterion ("so singleton-dominated that no variant usefully names a
group") is not met in this sample. Two caveats bound that: clusters of 8 make any
cluster-private variant a 6 to 8 carrier variant, and the 1 to 5 carrier
variants that would name an outbreak are exactly the ones a 200 genome sample
undercounts. A random sample is needed before this is a finding.

### Delta object against a shared core codebook (not in the brief)

Tested because it is the obvious repair: publish the species core once, and per
genome only the absent core sites, the derived core sites (as codebook indices),
and the non-core sites in full. Exact `d` and `n` stay recoverable.

| Species | Codebook MB (once per species) | Delta object MB, median (max) | of which non-core sites MB, median | absent core MB | derived core MB |
|---|---|---|---|---|---|
| M. tuberculosis | 24.52 | 0.32 (2.07) | 0.25 | 0.05 | 0.00 |
| K. pneumoniae | 27.16 | 7.41 (9.28) | 7.16 | 0.30 | 0.02 |
| E. coli | 21.15 | 11.28 (18.71) | 10.99 | 0.30 | 0.02 |
| S. aureus | 14.01 | 3.46 (6.87) | 3.35 | 0.16 | 0.01 |
| S. pneumoniae | 10.34 | 2.95 (3.86) | 2.82 | 0.12 | 0.01 |
| C. jejuni | 8.24 | 2.86 (5.24) | 2.77 | 0.11 | 0.01 |
| S. enterica | 22.70 | 7.90 (18.87) | 7.52 | 0.33 | 0.02 |

Fails the 1 MB limit in every species but TB. The codebook makes the object
depend on a shared artefact, so even TB's pass is bought with the weak joint that
C2 has. The derived core part, which is what an outbreak call actually needs, is
10 to 20 kB.

## Reproduce

```
git clone https://github.com/antunderwood/cast && (cd cast && git checkout 9c69617 && cargo build --release --examples)
(cd c1_mutation_set && cargo build --release --examples && cargo test --release)
W=SOME_DIR; mkdir -p $W/pd
# metadata and cluster lists, releases in results/pd_releases.tsv
while read sp org pdg; do
  python3 -I cast/analysis/m4_exclusion_species/pd_fetch.py $org $pdg $W/pd/$sp.tsv
  curl -sS -o $W/pd/$sp.clusters.tsv https://ftp.ncbi.nlm.nih.gov/pathogen/Results/$org/latest_snps/Clusters/$pdg.reference_target.cluster_list.tsv
  mkdir -p $W/$sp
  python3 -I c1_mutation_set/select_genomes.py $sp $W/pd/$sp.tsv $W/pd/$sp.clusters.tsv $W/$sp/genomes.tsv
  python3 -I cast/analysis/m3_dominant_clone/download.py $W/$sp/genomes.tsv $W/$sp/asm 6
  CAST_DIR=$PWD/cast c1_mutation_set/run.sh $sp $W 4
done < c1_mutation_set/results/pd_releases.tsv
python3 -I c1_mutation_set/summarise.py c1_mutation_set/results
```

Machine: 4 CPUs, Intel Xeon @ 2.30GHz, 15 GB memory, rustc 1.97.0. About 15 to
25 minutes per species. `results/<sp>.genomes.tsv` lists the exact genomes, so a
later Pathogen Detection release does not change the set if that file is used in
place of the selection step.

## Limits

- Assemblies only, no read mask. Sizes are an upper bound; distances are
  unfiltered (no recombination filter, SPEC 4).
- The consensus and the codebook are in-sample, which favours steps 4, 5 and the
  delta object.
- Cluster-heavy sampling inflates carrier counts (step 5).
- Size per isolate depends on genome length; 200 genomes per species is not a
  survey of the species' size distribution.
