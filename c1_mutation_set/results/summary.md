## Full object (step 2, step 3)

| Species | Sites, median | Object MB, median (max) | Bits per site | Above entropy floor | gzip FASTA MB, median | Object / FASTA | gzip -9 gain | Pairs | Pairs with d or n different |
|---|---|---|---|---|---|---|---|---|---|
| M. tuberculosis | 4,305,916 | 24.48 (25.60) | 45.49 | 0.19% | 1.28 | 19.2 | 0.10% | 19,900 | 0 |
| K. pneumoniae | 5,490,229 | 30.94 (33.36) | 45.08 | 0.06% | 1.68 | 18.4 | -0.01% | 19,900 | 0 |
| E. coli | 5,085,571 | 28.73 (31.76) | 45.20 | 0.08% | 1.56 | 18.4 | -0.02% | 19,900 | 0 |
| S. aureus | 2,720,618 | 15.68 (16.86) | 46.10 | 0.06% | 0.84 | 18.6 | 0.14% | 19,900 | 0 |
| S. pneumoniae | 2,015,486 | 11.75 (12.50) | 46.62 | 0.25% | 0.62 | 18.9 | 0.03% | 19,900 | 0 |
| C. jejuni | 1,663,717 | 9.74 (10.68) | 46.83 | 0.11% | 0.50 | 19.4 | 0.20% | 19,900 | 0 |
| S. enterica | 4,682,649 | 26.54 (32.95) | 45.34 | 0.12% | 1.43 | 18.5 | -0.02% | 19,900 | 0 |

## Derived alleles against the within-set majority consensus (step 4)

Core site: carried by at least 100 of the 200 genomes. Derived: not the most common allele there.

| Species | Core sites | Derived at core sites: median (5th to 95th pct; min to max) | Cluster members, median | Background, median | Non-core sites per genome, median |
|---|---|---|---|---|---|
| M. tuberculosis | 4,311,623 | 424 (370 to 813; 357 to 1,424) | 424 | 425 | 38,952 |
| K. pneumoniae | 4,796,405 | 11,932 (9,954 to 12,899; 9,689 to 13,409) | 11,908 | 12,314 | 1,212,333 |
| E. coli | 3,701,728 | 16,230 (8,223 to 29,141; 8,176 to 29,286) | 14,728 | 17,081 | 1,882,936 |
| S. aureus | 2,422,305 | 6,299 (3,730 to 14,218; 3,712 to 14,651) | 6,285 | 6,562 | 553,266 |
| S. pneumoniae | 1,768,619 | 4,624 (4,299 to 5,092; 4,231 to 5,428) | 4,585 | 4,852 | 463,310 |
| C. jejuni | 1,400,401 | 4,717 (3,133 to 10,290; 3,049 to 10,429) | 4,511 | 5,348 | 454,424 |
| S. enterica | 3,979,414 | 17,450 (13,444 to 22,405; 13,218 to 31,649) | 17,856 | 17,024 | 1,275,378 |

## Carrier counts of derived variants (step 5)

A variant is a (site, derived allele) pair. Carriers among the 200 genomes.

| Species | Variants | 1 carrier | 2 to 5 | more than 5 | Core-site variants with 1 carrier |
|---|---|---|---|---|---|
| M. tuberculosis | 15,221 | 55.6% | 8.5% | 35.8% | 55.7% |
| K. pneumoniae | 229,598 | 32.7% | 15.4% | 51.9% | 25.5% |
| E. coli | 424,622 | 36.4% | 12.6% | 51.0% | 26.1% |
| S. aureus | 126,245 | 32.7% | 11.6% | 55.8% | 27.4% |
| S. pneumoniae | 86,584 | 31.7% | 13.3% | 54.9% | 27.7% |
| C. jejuni | 92,412 | 30.1% | 14.4% | 55.5% | 23.6% |
| S. enterica | 291,869 | 30.4% | 8.9% | 60.7% | 26.5% |

## Delta object against a shared core codebook (study only, not in the brief)

| Species | Codebook MB (once per species) | Delta object MB, median (max) | of which non-core sites MB, median | absent core MB | derived core MB |
|---|---|---|---|---|---|
| M. tuberculosis | 24.52 | 0.32 (2.07) | 0.25 | 0.05 | 0.00 |
| K. pneumoniae | 27.16 | 7.41 (9.28) | 7.16 | 0.30 | 0.02 |
| E. coli | 21.15 | 11.28 (18.71) | 10.99 | 0.30 | 0.02 |
| S. aureus | 14.01 | 3.46 (6.87) | 3.35 | 0.16 | 0.01 |
| S. pneumoniae | 10.34 | 2.95 (3.86) | 2.82 | 0.12 | 0.01 |
| C. jejuni | 8.24 | 2.86 (5.24) | 2.77 | 0.11 | 0.01 |
| S. enterica | 22.70 | 7.90 (18.87) | 7.52 | 0.33 | 0.02 |
