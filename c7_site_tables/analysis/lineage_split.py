"""Nearest pair genome for each panel genome, by CAST sketch mismatch rate (C7 arm B).

Usage: python3 -I lineage_split.py SKETCH_DIST_TSV HASH2ACC_TSV PANEL_TSV PAIR_GENOMES_TSV OUT_TSV

SKETCH_DIST_TSV: `cast sketch-dist` over the panel and pair genomes together.
HASH2ACC_TSV: profile hash, accession (from the `cast profile` logs).
PANEL_TSV, PAIR_GENOMES_TSV: first column asm_acc, with header.
OUT_TSV: asm_acc, nearest_test_mismatch_rate (lowest sketch mismatch rate to
any genome of a scored pair). Arm B keeps panel genomes with a rate of 0.002
or more, so no panel genome is within roughly 0.2% of a test genome.
"""
import csv, sys


def main(sk, h2a_path, panel_path, test_path, out):
    h2a = dict(l.split()[:2] for l in open(h2a_path))
    first = lambda p: {l.split("\t")[0].strip() for l in list(open(p))[1:]}
    panel, test = first(panel_path), first(test_path)
    best = {}
    for r in csv.DictReader(open(sk), delimiter="\t"):
        if r["mismatch_rate"] == "NA":
            continue
        a, b, m = h2a[r["a_hash"]], h2a[r["b_hash"]], float(r["mismatch_rate"])
        for x, y in ((a, b), (b, a)):
            if x in panel and y in test:
                best[x] = min(best.get(x, 9.0), m)
    with open(out, "w") as w:
        w.write("asm_acc\tnearest_test_mismatch_rate\n")
        for k in sorted(best):
            w.write(f"{k}\t{best[k]:.6f}\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
