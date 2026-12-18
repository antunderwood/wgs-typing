# C20: finest stable public name level

Pre-registration: PREREGISTRATION.md (written before any run).

## Step 1: simulation (this folder)

Population, labels and metrics: sim_pop.py and schemes.py, copied from antunderwood/cast
analysis/stable_labels. Twin model: sim_levels.py. A twin's distance to every other genome
is the original d plus a shift resampled from the measured native vs downsampled shift of d
(C6/C16 pairs.tsv, arm asm, all species except S. aureus), by band of native d. This models
a lab with lower coverage (50x, 30x, 20x). Both isolates of each measured pair were
downsampled, so the shift is an upper bound for one twin. It is a coverage model only: it
says nothing about a different platform or assembler.

Reproduce (10 seeds, about 3,500 isolates each, 150 query isolates per seed per rule):

    for c in 50 30 20; do python3 sim_levels.py PAIRS_TSV $c results/s$c.json 10; done
    python3 summarise.py

PAIRS_TSV is typing-proposals/c6-c16/pairs.tsv. Output: results/summary.txt.
Rename = the level-t label differs for the twin. False split = simulated outbreak pair
(0 to 5 SNP wide point-source outbreaks) with d at most t and different level-t labels.

Status: simulation only. Real-data step (C18 profiles) not yet run.

## Step 2: real C18 distances, labels only (no twins)

real_levels.py on the C18 all-pairs tables (C. jejuni 169, E. coli 143, Salmonella 60 Illumina,
TB 63 isolates). Output: results/real_levels.tsv, results/real_summary.txt. Reproduce:

    python3 real_levels.py ALLPAIRS_DIR results

Caveats: d_f is NA above 300 unfiltered, so d is the unfiltered value there and the widths at
250 to 50 SNPs (e.g. 518 to 637 in C. jejuni) are artefacts of missing filtered d, not
chaining. Rename was not measured on real data (no twins); only the simulation covers it.
The n floor (0.5 of the species median n) refused 10 Salmonella isolates at every level.
