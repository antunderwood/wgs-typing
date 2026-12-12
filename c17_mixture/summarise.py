"""Headline numbers for the README from results/*.tsv. Usage: python3 -I summarise.py > results/summary.tsv"""
import csv, statistics
from pathlib import Path
R = Path(__file__).parent / "results"
rd = lambda p: list(csv.DictReader(open(R / p), delimiter="\t"))
print("profile\tspecies\tminor_fraction\ttargets\tdelta_d_min\tdelta_d_max\tpairs_shift_ge2\td_to_minor\td_high_minus_d_major_min\td_high_minus_d_major_max")
for v in ("r7", "masked"):
    D = rd(f"distortion_{v}.tsv")
    for sp in ("tb", "saur", "kleb"):
        for f in ("0.05", "0.10", "0.20", "0.40"):
            rows = [r for r in D if r["species"] == sp and r["query"].endswith(f) and r["target_role"].startswith("rel")]
            mi = next(r for r in D if r["species"] == sp and r["query"].endswith(f) and r["target_role"] == "minor")
            dd = [int(r["delta_d"]) for r in rows]; hh = [int(r["d_high"]) - int(r["d_major"]) for r in rows]
            print(f"{v}\t{sp}\t{f}\t{len(rows)}\t{min(dd)}\t{max(dd)}\t{sum(x <= -2 for x in dd)}\t{mi['d']} (unmixed {mi['d_major']})\t{min(hh)}\t{max(hh)}")
print()
print("profile\tspecies\tunmixed_pairs_d_le_50\tn_compat_minor_median\tn_compat_minor_max\tn_incompatible_max")
for v in ("r7", "masked"):
    P = rd(f"pairs_unmixed_{v}.tsv")
    for sp in ("tb", "saur", "kleb"):
        x = [r for r in P if r["species"] == sp and int(r["d"]) <= 50]
        c = [int(r["n_compat_minor"]) for r in x]
        print(f"{v}\t{sp}\t{len(x)}\t{statistics.median(c)}\t{max(c)}\t{max(int(r['n_incompatible']) for r in x)}")
print()
det = rd("detection.tsv")
for k in ("mask", "pileup"):
    mix = [r for r in det if r["role"].startswith("mix")]; un = [r for r in det if not r["role"].startswith("mix")]
    print(f"detection_{k}\tmixtures_flagged\t{sum(r['flag_' + k] == '1' for r in mix)}/{len(mix)}\tunmixed_flagged\t{sum(r['flag_' + k] == '1' for r in un)}/{len(un)}\t" +
          ",".join(r["sample"] for r in un if r["flag_" + k] == "1"))
