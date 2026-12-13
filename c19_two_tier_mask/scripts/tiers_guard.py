"""Guard C (pre-registered in guard/PREREG.md): read cluster guard on tier 1 bases.

A base is substitution-type if its tier is 1 or 2 and at least 10% of its reads carry
a different base (A, C, G or T): (depth - ref - del) / depth >= 0.10. A tier 1 base
becomes tier 2 if the 101-base window centred on it (same contig, clipped at the ends)
holds at least K substitution-type bases, counting itself. Writes one tiers file per K.
Usage: python3 -I tiers_guard.py tiers.fa masked.tsv.gz OUT_PREFIX K [K ...]
       (writes OUT_PREFIX{K}.fa, e.g. ont30.tiers_c3.fa)
"""
import bisect, gzip, sys
from collections import defaultdict

HALF = 50

def read_tiers(path):
    order, seqs, cur = [], {}, None
    for line in open(path):
        if line.startswith(">"):
            cur = line[1:].split()[0]; order.append(cur); seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
    return order, {k: "".join(v) for k, v in seqs.items()}

def main(tiers, tsv, prefix, *ks):
    order, seqs = read_tiers(tiers)
    sub = defaultdict(list)    # contig -> sorted 0-based positions of substitution-type bases
    tier1 = defaultdict(list)  # contig -> 0-based tier 1 positions
    with gzip.open(tsv, "rt") as fh:
        next(fh)
        for line in fh:
            ctg, pos, depth, ref, dele, tier = line.rstrip("\n").split("\t")
            p, depth, ref, dele, tier = int(pos) - 1, int(depth), int(ref), int(dele), int(tier)
            if tier == 1:
                tier1[ctg].append(p)
            if tier >= 1 and depth > 0 and (depth - ref - dele) / depth >= 0.10:
                sub[ctg].append(p)
    for v in sub.values():
        v.sort()
    for k in map(int, ks):
        demoted = 0
        out = {c: bytearray(s, "ascii") for c, s in seqs.items()}
        for ctg, ps in tier1.items():
            sp = sub.get(ctg, [])
            for p in ps:
                n = bisect.bisect_right(sp, p + HALF) - bisect.bisect_left(sp, p - HALF)
                if n >= k:
                    assert out[ctg][p] == ord("1")
                    out[ctg][p] = ord("2"); demoted += 1
        with open(f"{prefix}{k}.fa", "w") as fh:
            for c in order:
                fh.write(">" + c + "\n")
                s = out[c].decode()
                for i in range(0, len(s), 80):
                    fh.write(s[i:i + 80] + "\n")
        sys.stderr.write(f"K={k}\tdemoted\t{demoted}\n")

if __name__ == "__main__":
    main(*sys.argv[1:])
