"""Summarise the mutation set study per species (results/<sp>.*), as Markdown tables.

Usage: python3 -I summarise.py RESULTS_DIR > results/summary.md
Sizes are in bytes and megabytes (1 MB = 1,000,000 bytes).
"""
import csv
import gzip
import statistics
import sys

SPECIES = ["tb", "kleb", "ecoli", "saur", "pneu", "campy", "salm"]
NAMES = {"tb": "M. tuberculosis", "kleb": "K. pneumoniae", "ecoli": "E. coli",
         "saur": "S. aureus", "pneu": "S. pneumoniae", "campy": "C. jejuni",
         "salm": "S. enterica"}


def rows(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def q(v, p):
    v = sorted(v)
    return v[min(len(v) - 1, int(p * (len(v) - 1) + 0.5))]


def mb(x):
    return f"{x / 1e6:.2f}"


def main(d):
    have = [s for s in SPECIES if __import__("os").path.exists(f"{d}/{s}.summary.tsv")]
    print("## Full object (step 2, step 3)\n")
    print("| Species | Sites, median | Object MB, median (max) | Bits per site | Above entropy floor | gzip FASTA MB, median | Object / FASTA | gzip -9 gain | Pairs | Pairs with d or n different |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for s in have:
        z = rows(f"{d}/{s}.sizes.tsv")
        sites = [int(r["sites"]) for r in z]
        ob = [int(r["object_bytes"]) for r in z]
        ent = [float(r["entropy_bytes"]) for r in z]
        bps = statistics.median(float(r["bits_per_site"]) for r in z)
        over = statistics.median(o / e - 1 for o, e in zip(ob, ent))
        fa = [int(r["bytes"]) for r in rows(f"{d}/{s}.downloads.tsv")]
        c = rows(f"{d}/{s}.compressors.tsv")
        gain = statistics.median(1 - int(r["gzip9_bytes"]) / int(r["object_bytes"]) for r in c)
        chk = open(f"{d}/{s}.pair_check.txt").read().split()
        print(f"| {NAMES[s]} | {statistics.median(sites):,.0f} | {mb(statistics.median(ob))} ({mb(max(ob))}) | {bps:.2f} | "
              f"{100 * over:.2f}% | {mb(statistics.median(fa))} | {statistics.median(ob) / statistics.median(fa):.1f} | "
              f"{100 * gain:.2f}% | {int(chk[1]):,} | {int(chk[3])} |")
    print("\n## Derived alleles against the within-set majority consensus (step 4)\n")
    print("Core site: carried by at least 100 of the 200 genomes. Derived: not the most common allele there.\n")
    print("| Species | Core sites | Derived at core sites: median (5th to 95th pct; min to max) | Cluster members, median | Background, median | Non-core sites per genome, median |")
    print("|---|---|---|---|---|---|")
    for s in have:
        sm = rows(f"{d}/{s}.summary.tsv")[0]
        iso = rows(f"{d}/{s}.isolates.tsv")
        role = {r["asm_acc"]: r["role"] for r in rows(f"{d}/{s}.genomes.tsv")}
        dc = [int(r["derived_core"]) for r in iso]
        cl = [int(r["derived_core"]) for r in iso if role[r["name"]] == "cluster"]
        bg = [int(r["derived_core"]) for r in iso if role[r["name"]] == "background"]
        nc = [int(r["noncore"]) for r in iso]
        print(f"| {NAMES[s]} | {int(sm['core_sites']):,} | {statistics.median(dc):,.0f} ({q(dc, .05):,} to {q(dc, .95):,}; "
              f"{min(dc):,} to {max(dc):,}) | {statistics.median(cl):,.0f} | {statistics.median(bg):,.0f} | {statistics.median(nc):,.0f} |")
    print("\n## Carrier counts of derived variants (step 5)\n")
    print("A variant is a (site, derived allele) pair. Carriers among the 200 genomes.\n")
    print("| Species | Variants | 1 carrier | 2 to 5 | more than 5 | Core-site variants with 1 carrier |")
    print("|---|---|---|---|---|---|")
    for s in have:
        c = rows(f"{d}/{s}.carriers.tsv")
        tot = {k: 0 for k in ("1", "2-5", ">5")}
        core1 = core = 0
        for r in c:
            n = int(r["carriers"])
            v = int(r["core_variants"]) + int(r["noncore_variants"])
            tot["1" if n == 1 else "2-5" if n <= 5 else ">5"] += v
            core += int(r["core_variants"])
            if n == 1:
                core1 += int(r["core_variants"])
        t = sum(tot.values())
        print(f"| {NAMES[s]} | {t:,} | {100 * tot['1'] / t:.1f}% | {100 * tot['2-5'] / t:.1f}% | {100 * tot['>5'] / t:.1f}% | {100 * core1 / core:.1f}% |")
    print("\n## Delta object against a shared core codebook (study only, not in the brief)\n")
    print("| Species | Codebook MB (once per species) | Delta object MB, median (max) | of which non-core sites MB, median | absent core MB | derived core MB |")
    print("|---|---|---|---|---|---|")
    for s in have:
        sm = rows(f"{d}/{s}.summary.tsv")[0]
        iso = rows(f"{d}/{s}.isolates.tsv")
        db = [int(r["delta_bytes"]) for r in iso]
        f = lambda k: mb(statistics.median(int(r[k]) for r in iso))
        print(f"| {NAMES[s]} | {mb(int(sm['codebook_bytes']))} | {mb(statistics.median(db))} ({mb(max(db))}) | "
              f"{f('noncore_bytes')} | {f('absent_bytes')} | {f('derived_bytes')} |")


if __name__ == "__main__":
    main(sys.argv[1])
