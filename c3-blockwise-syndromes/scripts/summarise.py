"""Summary table of real decodes. Usage: python3 -I summarise.py EVAL.tsv [...] > summary.tsv
One row per pair and site filter: D, d and n from the full profiles, and the
measured block loss, d_decoded and n_decoded at 1,000 and 100,000 blocks, capacity 10."""
import csv, sys
rows = []
for f in sys.argv[1:]:
    rows += list(csv.DictReader(open(f), delimiter="\t"))
key = lambda r: (r["a"], r["b"], r.get("rule0007", "false"), r.get("max_hp_below", "0"))
seen = {}
for r in rows:
    seen.setdefault(key(r), {})[(int(r["blocks"]), int(r["capacity"]))] = r
print("a\tb\trule0007\tmax_hp_below\tsym_diff\td_full\tn_full\tloss_1k_c10_100kB\tloss_100k_c10_10MB\td_decoded_100k\tn_decoded_100k\tall_decoded_blocks_exact")
for k, v in seen.items():
    s1, s2 = v.get((1000, 10)), v.get((100000, 10))
    if not s1 or not s2:
        continue
    exact = all(r["exact_in_decoded"] == "true" for r in v.values())
    print("\t".join([*k, s1["sym_diff"], s1["d_full"], s1["n_full"], s1["frac_lost"], s2["frac_lost"], s2["d_decoded"], s2["n_decoded"], str(exact)]))
