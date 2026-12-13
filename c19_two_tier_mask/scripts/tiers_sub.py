"""Post-hoc flank rule (added after AJ292, see README): substitution-strict tiers.

A base keeps tier 1 only if the reads that disagree with the assembly base are mostly
deletions: depth >= 10, >= 50% of reads carry the assembly base, and < 10% of reads carry a
different base (A, C, G or T). Any other tier-1 base becomes tier 2. Read-level substitution
disagreement is the signature of collapsed repeats, which the strict flank mask was catching;
deletion disagreement is the signature of ONT homopolymer noise.
Usage: python3 -I tiers_sub.py tiers.fa masked.tsv.gz out.fa [THRESHOLD, default 0.10]
Threshold variants 0.15 and 0.20 (rules 1t15, 1t20) were added after the guard result; see guard/README.md.
"""
import gzip, sys

def main(tiers, tsv, out, th="0.10"):
    th = float(th)
    order, seqs, cur = [], {}, None
    for line in open(tiers):
        if line.startswith(">"):
            cur = line[1:].split()[0]; order.append(cur); seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
    seqs = {k: bytearray("".join(v), "ascii") for k, v in seqs.items()}
    demoted = 0
    with gzip.open(tsv, "rt") as fh:
        next(fh)
        for line in fh:
            ctg, pos, depth, ref, dele, tier = line.split("\t")
            if tier.strip() != "1":
                continue
            depth, ref, dele = int(depth), int(ref), int(dele)
            if (depth - ref - dele) / depth >= th:
                seqs[ctg][int(pos) - 1] = ord("2"); demoted += 1
    with open(out, "w") as fh:
        for k in order:
            fh.write(">" + k + "\n")
            s = seqs[k].decode()
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")
    sys.stderr.write(f"demoted\t{demoted}\n")

if __name__ == "__main__":
    main(*sys.argv[1:5])
