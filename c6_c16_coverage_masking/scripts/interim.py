"""Interim summary on cluster rank 1: shift of d against loss of n, by species, kind, arm and level.

Usage: python3 -I interim.py PAIRS_TSV [MAX_RANK]
Same-level pairs only (both isolates at L), pairs inside one cluster. Sums over pairs:
  d_ratio = sum d_L / sum d_nat;  n_ratio = mean n_L / n_nat;  dens = d_ratio / n_ratio
  down/up = pairs with d_L below/above d_nat;  cov_pt / cov_ub = pairs with d_nat <= d_high_point / d_high_ub
"""
import csv, sys
from collections import defaultdict
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
maxr = int(sys.argv[2]) if len(sys.argv) > 2 else 1
g = defaultdict(list)
for p in rows:
    if p["same_cluster"] != "1" or int(p["rank_a"]) > maxr: continue
    g[(p["species"], p["kind"], p["arm"], int(p["level"]))].append(p)
print("species\tkind\tarm\tlevel\tpairs\tsum_d_nat\tsum_d_L\td_ratio\tn_ratio\tdens\tdown\tup\tcov_pt\tcov_ub\tmean_width_ub")
for k in sorted(g, key=lambda k: (k[0], k[1], k[2], -k[3])):
    v = g[k]; dn = sum(int(x["d_nat"]) for x in v); dl = sum(int(x["d_L"]) for x in v)
    nr = sum(int(x["n_L"]) / int(x["n_nat"]) for x in v) / len(v)
    dr = dl / dn if dn else float("nan")
    down = sum(int(x["d_L"]) < int(x["d_nat"]) for x in v); up = sum(int(x["d_L"]) > int(x["d_nat"]) for x in v)
    cpt = sum(int(x["d_L"]) <= int(x["d_nat"]) <= float(x["d_high_point"]) for x in v)
    cub = sum(int(x["d_L"]) <= int(x["d_nat"]) <= float(x["d_high_ub"]) for x in v)
    w = sum(float(x["d_high_ub"]) - int(x["d_L"]) for x in v) / len(v)
    print(*k, len(v), dn, dl, f"{dr:.2f}", f"{nr:.3f}", f"{dr/nr:.2f}", down, up, cpt, cub, f"{w:.1f}", sep="\t")
