"""C6 + C16 final summaries from analyse.py output (kind uf unless --kind).

Usage: python3 -I final.py RES_DIR OUT_DIR [KIND] [ARM]

Writes to OUT_DIR:
  shift_by_bin.tsv   same-level, same-cluster pairs by species, level and native-d bin:
                     pairs, sum d_nat, sum d_L, pairs down/up, median n_L/n_nat
  interval.tsv       same-level, same-cluster pairs: share with d_nat inside [d_L, d_high_point]
                     and [d_L, d_high_ub]; share of lost n explained by the mask (m_L)
                     versus by assembly (sites missing even from the raw assemblies)
  self.tsv           native against itself at L: isolates, isolates with d_self > 0, max d_self,
                     median n_self / sites_native
"""
import csv, os, statistics, sys
from collections import defaultdict

BINS = [(0, 0), (1, 2), (3, 5), (6, 10), (11, 20), (21, 10**9)]
SPECIES = ["tb", "kleb", "ecoli", "saur", "pneu", "campy", "salm"]
LEVELS = ["50", "30", "20", "15", "10"]


def binname(lo, hi):
    return f"{lo}" if lo == hi else (f"{lo}+" if hi > 10**8 else f"{lo}-{hi}")


def main(res, out, kind="uf", arm="asm"):
    os.makedirs(out, exist_ok=True)
    rows = [r for r in csv.DictReader(open(f"{res}/pairs.tsv"), delimiter="\t")
            if r["kind"] == kind and r["arm"] == arm and r["same_cluster"] == "1" and r["d_L"] != "NA"]
    # shift by bin
    g = defaultdict(list)
    for r in rows:
        dn = int(r["d_nat"])
        for lo, hi in BINS:
            if lo <= dn <= hi:
                g[(r["species"], r["level"], binname(lo, hi))].append(r)
    with open(f"{out}/shift_by_bin.tsv", "w") as f:
        f.write("species\tlevel\tnative_d\tpairs\tsum_d_nat\tsum_d_L\tdown\tup\tmedian_n_ratio\n")
        for sp in SPECIES:
            for L in LEVELS:
                for lo, hi in BINS:
                    b = binname(lo, hi); rs = g.get((sp, L, b))
                    if not rs:
                        continue
                    dn = [int(r["d_nat"]) for r in rs]; dl = [int(r["d_L"]) for r in rs]
                    nr = statistics.median(int(r["n_L"]) / int(r["n_nat"]) for r in rs)
                    f.write(f"{sp}\t{L}\t{b}\t{len(rs)}\t{sum(dn)}\t{sum(dl)}\t"
                            f"{sum(a < b_ for a, b_ in zip(dl, dn))}\t{sum(a > b_ for a, b_ in zip(dl, dn))}\t{nr:.3f}\n")
    # interval coverage and n-loss decomposition
    with open(f"{out}/interval.tsv", "w") as f:
        f.write("species\tlevel\tpairs\tpairs_d_nat_gt0\tin_point\tin_ub\tbelow_low\tabove_ub\t"
                "n_lost\tn_lost_mask\tshare_mask\n")
        for sp in SPECIES:
            for L in LEVELS:
                rs = [r for r in rows if r["species"] == sp and r["level"] == L]
                if not rs:
                    continue
                inp = inu = below = above = 0; lost = lost_m = 0
                for r in rs:
                    dn, dl = int(r["d_nat"]), int(r["d_L"])
                    hp, hu = float(r["d_high_point"]), float(r["d_high_ub"])
                    inp += dl <= dn <= hp; inu += dl <= dn <= hu
                    below += dn < dl; above += dn > hu
                    lost += int(r["n_nat_unf"]) - int(r["n_L_unf"]); lost_m += int(r["m_L"]) - int(r["m_nat"])
                pos = sum(int(r["d_nat"]) > 0 for r in rs)
                share = lost_m / lost if lost > 0 else float("nan")
                f.write(f"{sp}\t{L}\t{len(rs)}\t{pos}\t{inp}\t{inu}\t{below}\t{above}\t{lost}\t{lost_m}\t{share:.3f}\n")
    # self
    srows = [r for r in csv.DictReader(open(f"{res}/self.tsv"), delimiter="\t")
             if r["kind"] == kind and r["arm"] == arm and r["d_self"] != "NA"]
    with open(f"{out}/self.tsv", "w") as f:
        f.write("species\tlevel\tisolates\td_self_gt0\tsum_d_self\tmax_d_self\tmedian_n_frac\n")
        for sp in SPECIES:
            for L in LEVELS:
                rs = [r for r in srows if r["species"] == sp and r["level"] == L]
                if not rs:
                    continue
                d = [int(r["d_self"]) for r in rs]
                nf = statistics.median(int(r["n_self"]) / int(r["sites_native"]) for r in rs)
                f.write(f"{sp}\t{L}\t{len(rs)}\t{sum(x > 0 for x in d)}\t{sum(d)}\t{max(d)}\t{nf:.3f}\n")


if __name__ == "__main__":
    main(*sys.argv[1:5])
