"""Summarise the same-BioSample control.

Usage: python3 replicates.py REP.pairs.tsv REP.pairs_out.tsv REP.strict.tsv

For each pair: contig counts, d, d_f1, and the accessory difference by the
profile measure (sites absent from the other profile) and by the strict measure
(sites absent from the other whole assembly), summed over both directions in
the units score.py uses. Then the median and the count at or above 20 kb.
"""
import statistics
import sys


def rd(path):
    head, out = None, []
    for line in open(path):
        if line.startswith("#"):
            continue
        x = line.rstrip("\n").split("\t")
        if head is None:
            head = x
        else:
            out.append(dict(zip(head, x)))
    return out


def acc(r):
    return sum(int(r[k]) for k in ("acc_a_chrom", "acc_a_plas", "acc_b_chrom", "acc_b_plas"))


def main(pairs, out, strict):
    meta = {(r["name_a"], r["name_b"]): r for r in rd(pairs)}
    st = {(r["a"], r["b"]): r for r in rd(strict)}
    print("a\tb\tcontigs_a\tcontigs_b\td\td_f1\tacc_profile\tacc_strict")
    lp, ls = [], []
    for r in rd(out):
        k = (r["a"], r["b"])
        p, s = acc(r), acc(st[k])
        lp.append(p)
        ls.append(s)
        print(f"{r['a']}\t{r['b']}\t{meta[k]['contigs_a']}\t{meta[k]['contigs_b']}\t{r['d']}\t{r['d_f1']}\t{p}\t{s}")
    for name, v in (("profile", lp), ("strict", ls)):
        print(f"# {name}\tpairs {len(v)}\tmedian {statistics.median(v):.0f}\tge_20kb {sum(x >= 20000 for x in v)}")


if __name__ == "__main__":
    main(*sys.argv[1:])
