"""Technical control: pairs of assemblies of the same BioSample.

Usage: python3 select_replicates.py PD_METADATA.tsv N SEED OUT_PREFIX

Takes BioSamples with exactly two assemblies in the Pathogen Detection
metadata, both at contig or scaffold level, and draws N with seed SEED. Both
assemblies come from the same isolate record, so the accessory content between
them measures assembly and pipeline differences (and any change between
cultures), not transmission. Writes OUT_PREFIX.genomes.tsv (asm_acc) and
OUT_PREFIX.pairs.tsv (name_a, name_b, plus the contig counts).
"""
import collections
import random
import sys


def main(meta, n, seed, out):
    f = open(meta)
    h = f.readline().rstrip("\n").split("\t")
    I = {k: i for i, k in enumerate(h)}
    d = collections.defaultdict(list)
    for line in f:
        x = line.rstrip("\n").split("\t")
        a, b = x[I["asm_acc"]], x[I["biosample_acc"]]
        if a not in ("", "NULL") and b not in ("", "NULL"):
            d[b].append((a, x[I["asm_level"]], x[I["asm_stats_n_contig"]]))
    c = sorted((k, tuple(sorted(v))) for k, v in d.items()
               if len(v) == 2 and all(y[1] in ("Contig", "Scaffold") for y in v))
    pick = sorted(random.Random(int(seed)).sample(c, min(int(n), len(c))))
    with open(out + ".genomes.tsv", "w") as g, open(out + ".pairs.tsv", "w") as p:
        g.write("asm_acc\n")
        p.write("name_a\tname_b\tbiosample\tcontigs_a\tcontigs_b\n")
        for bs, ((a, _, ca), (b, _, cb)) in pick:
            g.write(f"{a}\n{b}\n")
            p.write(f"{a}\t{b}\t{bs}\t{ca}\t{cb}\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
