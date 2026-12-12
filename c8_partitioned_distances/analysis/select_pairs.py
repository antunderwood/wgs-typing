"""Pairs to score: every sketch pair with 3 or fewer allele mismatches (about
3,000 SNPs or fewer) plus every pair the CAST discordance study took from an
NCBI SNP cluster.

Usage: python3 select_pairs.py HASH2ACC.tsv NCBI_PAIRS.tsv
Reads kleb.skd.tsv and saur.skd.tsv in the current directory; writes
kleb.pairs.tsv and saur.pairs.tsv (name_a, name_b; sorted).
"""
import sys


def main(h2a, ncbi):
    h = dict(l.rstrip("\n").split("\t") for l in open(h2a))
    for sp, org in (("kleb", "Klebsiella"), ("saur", "Staphylococcus_aureus")):
        pairs = set()
        for line in open(f"{sp}.skd.tsv"):
            x = line.rstrip("\n").split("\t")
            if x[0] != "spec_version" and int(x[7]) <= 3:
                pairs.add(tuple(sorted((h[x[1]], h[x[2]]))))
        for line in open(ncbi):
            x = line.split("\t")
            if x[0] == org:
                pairs.add(tuple(sorted((x[1], x[2]))))
        with open(f"{sp}.pairs.tsv", "w") as w:
            w.write("name_a\tname_b\n")
            for a, b in sorted(pairs):
                w.write(f"{a}\t{b}\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
