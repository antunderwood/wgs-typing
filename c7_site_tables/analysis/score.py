"""Score d_stable against NCBI Pathogen Detection pairwise SNP counts (C7).

Usage: python3 -I score.py STUDY_TSV NCBI_PAIRS_TSV RECOMB_PAIRS_TSV ORGANISM [OUT_TSV]

STUDY_TSV: `sitetab study` output. NCBI_PAIRS_TSV and RECOMB_PAIRS_TSV: the
cast repo's analysis/discordance/results/species_ncbi_vs_cast_pairs.tsv and
recomb_pairs.tsv. NCBI d = delta_positions_unambiguous (ncbi_d column).

Pair groups (NCBI is the comparator, not truth):
- recomb: the pairs of recomb_pairs.tsv for ORGANISM (NCBI 6 to 20, unfiltered
  CAST far above it).
- clonal: NCBI d <= 20 and unfiltered CAST d <= NCBI d + 3, so no sign of
  recombination between the two methods. Used to measure the loss of genuine
  SNPs: retained = sum d_stable / sum d over these pairs.
Columns per table and rule:
- recomb_pairs, recomb_le20 (pairs with d_stable <= 20), recomb_median_d_stable,
  recomb_max_d_stable, recomb_le20_filtered (F1 filter, for comparison)
- clonal_pairs, clonal_snps (sum d), clonal_retained (sum d_stable / sum d),
  clonal_retained_filtered (the same for the F1-filtered d)
- recomb_le20_scaled: recombinant pairs with d_stable / clonal_retained <= 20,
  that is, after correcting d_stable for the genuine SNPs the rule drops
- median_n_stable_kb over all pairs, min_n_stable_kb
- t5_both, t5_stable_only, t5_ncbi_only: pair calls at 5 SNPs, all pairs.
  t5_stable_only are new links that NCBI does not make (false-link risk).
"""
import csv, statistics, sys


def main(study, ncbi, recomb, org, out=None):
    nc = {}
    for r in csv.DictReader(open(ncbi), delimiter="\t"):
        if r["organism"] == org:
            nc[f"{r['genome_a']}|{r['genome_b']}"] = int(r["ncbi_d"])
    rc = set()
    for r in csv.DictReader(open(recomb), delimiter="\t"):
        if r["organism"] == org:
            rc.add(f"{r['genome_a']}|{r['genome_b']}")
            rc.add(f"{r['genome_b']}|{r['genome_a']}")
    rows = {}
    for r in csv.DictReader(open(study), delimiter="\t"):
        rows.setdefault((r["table"], r["rule"]), []).append(r)
    cols = ["table", "rule", "recomb_pairs", "recomb_le20", "recomb_le20_filtered",
            "recomb_median_d_stable", "recomb_max_d_stable", "recomb_le20_scaled", "clonal_pairs", "clonal_snps",
            "clonal_retained", "clonal_retained_filtered", "median_n_stable_kb", "min_n_stable_kb",
            "t5_both", "t5_stable_only", "t5_ncbi_only"]
    w = open(out, "w") if out else sys.stdout
    w.write("\t".join(cols) + "\n")
    for (table, rule), rs in rows.items():
        R = [r for r in rs if r["pair_id"] in rc]
        C = [r for r in rs if r["pair_id"] in nc and nc[r["pair_id"]] <= 20
             and int(r["d"]) <= nc[r["pair_id"]] + 3 and r["pair_id"] not in rc]
        ds = [int(r["d_stable"]) for r in R]
        csum = sum(int(r["d"]) for r in C)
        ns = [int(r["n_stable"]) / 1000 for r in rs]
        both = sum(1 for r in rs if int(r["d_stable"]) <= 5 and nc.get(r["pair_id"], 99) <= 5)
        so = sum(1 for r in rs if int(r["d_stable"]) <= 5 and nc.get(r["pair_id"], 99) > 5)
        no = sum(1 for r in rs if int(r["d_stable"]) > 5 and nc.get(r["pair_id"], 99) <= 5)
        vals = [table, rule, len(R), sum(d <= 20 for d in ds),
                sum(int(r["d_filtered"]) <= 20 for r in R),
                statistics.median(ds) if ds else "NA", max(ds) if ds else "NA",
                sum(d * csum <= 20 * ret for d in ds) if (ret := sum(int(r["d_stable"]) for r in C)) else "NA",
                len(C), csum,
                f"{sum(int(r['d_stable']) for r in C) / csum:.3f}" if csum else "NA",
                f"{sum(int(r['d_filtered']) for r in C) / csum:.3f}" if csum else "NA",
                f"{statistics.median(ns):.0f}", f"{min(ns):.0f}", both, so, no]
        w.write("\t".join(map(str, vals)) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
