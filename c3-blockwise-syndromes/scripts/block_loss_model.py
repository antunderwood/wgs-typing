"""Block loss and object size implied by real site-set differences.

Blocks are site_hash(id) mod B, a pseudorandom split, so the number of
symmetric-difference elements in one block is Binomial(D, 1/B), close to
Poisson(D/B), whatever the genomic clustering of the masked sites. A block
decodes if it holds at most c elements. So the expected fraction of blocks lost
depends only on D, B and c, and D for every pair of the nanopore study can be
read from its comparisons table: D = sites_A + sites_B - 2 n + 2 d.

Usage:
  python3 -I block_loss_model.py CAST/analysis/nanopore/results/comparisons.tsv [EVAL.tsv ...]
EVAL.tsv files (from `c3-syndrome eval`) are checked against the model.
Writes TSV tables to stdout.
"""
import csv, math, sys
from statistics import median

EXTRA = 1          # verification syndromes assumed in the size floor (the minimum that is safe)
LOSS_MAX = 0.30    # kill criterion of the brief
HEADER = 8 + 1 + 12 + 1 + 32 + 4 + 2


def p_le(lam, c):
    """P(Poisson(lam) <= c), summed in a fixed order."""
    if lam == 0:
        return 1.0
    term = math.exp(-lam)
    s = term
    for k in range(1, c + 1):
        term *= lam / k
        s += term
    return min(s, 1.0)


def lam_max(c):
    """Largest lambda with P(Poisson(lambda) <= c) >= 1 - LOSS_MAX (bisection)."""
    lo, hi = 0.0, 4.0 * c + 20
    for _ in range(100):
        mid = (lo + hi) / 2
        if p_le(mid, c) >= 1 - LOSS_MAX:
            lo = mid
        else:
            hi = mid
    return lo


LAM = {c: lam_max(c) for c in range(1, 64)}


def obj_bytes(blocks, c, extra):
    return HEADER + blocks * (4 + 8 * (c + extra))


def min_size(D):
    """Smallest object (bytes) with expected block loss <= LOSS_MAX, over c and B."""
    best = None
    for c in range(1, 64 - EXTRA + 1):
        B = max(1, math.ceil(D / LAM[c]))
        size = obj_bytes(B, c, EXTRA)
        if best is None or size < best[0]:
            best = (size, c, B)
    return best


def info_floor_bytes(D):
    """log2 C(2^62, D) / 8: no encoding of an arbitrary D-element difference is smaller."""
    return D * (62 - math.log2(D) + 1 / math.log(2)) / 8 if D > 0 else 0


def loss(D, B, c):
    return 1 - p_le(D / B, c)


def main():
    rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t") if r["mask"] == "uniqfirst"]
    if not rows:
        sys.exit("no uniqfirst rows")
    print("# Table A. Per pair of the nanopore study (primary analysis: single-copy filter on the unmasked assembly).")
    print("# D = symmetric difference of (site, allele) elements. Loss = expected fraction of blocks lost.")
    print("isolate\tA\tB\tD\td\tloss_B1000_c3\tloss_B1000_c5\tloss_B1000_c10\tmin_kB_for_loss_le_0.30\tbest_c\tbest_B")
    arms = {}
    for r in rows:
        a, b, n, d = int(r["sites_A"]), int(r["sites_B"]), int(r["n"]), int(r["d"])
        D = a + b - 2 * n + 2 * d
        size, c, B = min_size(D)
        arm = f'{r["A"]}-{r["B"]}'
        arms.setdefault(arm, []).append((D, size, loss(D, 1000, 10), info_floor_bytes(D)))
        print(f'{r["isolate"]}\t{r["A"]}\t{r["B"]}\t{D}\t{d}\t{loss(D,1000,3):.4f}\t{loss(D,1000,5):.4f}\t{loss(D,1000,10):.4f}\t{size/1000:.0f}\t{c}\t{B}')
    print()
    print("# Table B. Per arm: medians and ranges.")
    print("arm\tpairs\tD_median\tD_min\tD_max\tloss_B1000_c10_median\tmin_kB_median\tmin_kB_min\tmin_kB_max\tinfo_floor_kB_median")
    for arm, v in arms.items():
        Ds = [x[0] for x in v]; ks = [x[1] / 1000 for x in v]; ls = [x[2] for x in v]
        fl = [x[3] / 1000 for x in v]
        print(f"{arm}\t{len(v)}\t{median(Ds):.0f}\t{min(Ds)}\t{max(Ds)}\t{median(ls):.4f}\t{median(ks):.0f}\t{min(ks):.0f}\t{max(ks):.0f}\t{median(fl):.0f}")
    print()
    print("# Table D. Flag variant: drop every block that holds a site either isolate's mask removed.")
    print("# M = truth sites minus the arm's sites (sites the mask and assembly removed). Loss = 1 - exp(-M/B).")
    print("arm\tpairs\tM_median\tloss_B1000\tloss_B10000\tloss_B100000\tB_for_loss_le_0.30")
    marm = {}
    for r in rows:
        if r["B"] == "truth":
            M = int(r["sites_B"]) - int(r["sites_A"])
            marm.setdefault(r["A"], []).append(max(M, 0))
    for arm, v in marm.items():
        M = median(v)
        Bneed = math.ceil(M / -math.log(1 - LOSS_MAX))
        print(f"{arm}\t{len(v)}\t{M:.0f}\t{1-math.exp(-M/1000):.4f}\t{1-math.exp(-M/1e4):.4f}\t{1-math.exp(-M/1e5):.4f}\t{Bneed}")
    if len(sys.argv) > 2:
        print()
        print("# Table C. Model against measured decodes (c3-syndrome eval).")
        print("a\tb\tD\tblocks\tcapacity\tloss_measured\tloss_model\texact_in_decoded")
        for f in sys.argv[2:]:
            for r in csv.DictReader(open(f), delimiter="\t"):
                D, B, c = int(r["sym_diff"]), int(r["blocks"]), int(r["capacity"])
                print(f'{r["a"]}\t{r["b"]}\t{D}\t{B}\t{c}\t{float(r["frac_lost"]):.4f}\t{loss(D,B,c):.4f}\t{r["exact_in_decoded"]}')


main()
