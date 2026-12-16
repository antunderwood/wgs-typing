"""Triples (A, B, F) for exclusion_geometry. Usage: triples.py POOL.tsv RUNS.txt PAIRS.tsv OUT.tsv OUT_ALL.tsv
For every ordered pair (A, B) of isolates: F = the 3 pool genomes with the smallest unfiltered d(B, F)
(ties by accession), the founders in B's public record. OUT_ALL.tsv lists every pool genome, a sensitivity set."""
import csv, sys
pool = [l.strip() for l in open(sys.argv[1]).read().split("\n")[1:] if l.strip()]
runs = [l.strip() for l in open(sys.argv[2]) if l.strip()]
P = set(pool); R = set(runs)
dist = {}
for r in csv.DictReader(open(sys.argv[3]), delimiter="\t"):
    if (r["a"] in P) != (r["b"] in P):
        f, x = (r["a"], r["b"]) if r["a"] in P else (r["b"], r["a"])
        dist[(x, f)] = int(r["d"])
near = {x: sorted(pool, key=lambda f: (dist.get((x, f), 10**9), f))[:3] for x in runs}
with open(sys.argv[4], "w") as o, open(sys.argv[5], "w") as oa:
    for a in runs:
        for b in runs:
            if a == b: continue
            for f in near[b]: o.write(f"{a}\t{b}\t{f}\n")
            for f in pool: oa.write(f"{a}\t{b}\t{f}\n")
with open(sys.argv[4] + ".nearest", "w") as o:
    for x in runs: o.write(x + "\t" + "\t".join(f"{f}:{dist.get((x, f))}" for f in near[x]) + "\n")
