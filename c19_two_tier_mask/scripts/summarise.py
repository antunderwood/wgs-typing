"""Summarise c19 eval output against the C19 claim.
Usage: python3 -I summarise.py RESULTS_DIR > summary.md
Reads arms.tsv, pairs.tsv, collisions.tsv (or collisions.tsv.gz). Rescued collisions are grouped into events:
sites of one arm on one contig whose offsets lie within 31 bases of the previous one.
An event is "distant" if no lifted locus of any of its sites lies on the home contig within
1,000 bases of the truth site with the same identifier; otherwise "local" (indel placement or
tandem repeat, where the assembly window equals truth at a nearby position).
"""
import csv, gzip, os, statistics as st, sys
from collections import defaultdict

D = sys.argv[1]
arms = list(csv.DictReader(open(f"{D}/arms.tsv"), delimiter="\t"))
pairs = list(csv.DictReader(open(f"{D}/pairs.tsv"), delimiter="\t"))
cp = f"{D}/collisions.tsv"
coll = list(csv.DictReader(open(cp) if os.path.exists(cp) else gzip.open(cp + ".gz", "rt"), delimiter="\t"))
NAMES = {"0": "current (strict flanks)", "1": "majority flanks (pre-registered)",
         "2": "no flank mask (ceiling)", "1s": "majority, substitution-strict (post hoc)",
         "1c": "guard C only (diagnostic)", "1w": "guard W only (diagnostic)",
         "1g": "guards C and W (pre-registered primary)", "1g2": "1g, cluster threshold 2 (sensitivity)",
         "1g4": "1g, cluster threshold 4 (sensitivity)",
         "1t15": "substitution threshold 0.15 (post hoc)", "1t20": "substitution threshold 0.20 (post hoc)"}


RULES = [r for r in NAMES if any(x["flank_rule"] == r for x in arms)]
ev = defaultdict(lambda: [0, 0, 0])  # (iso, arm, order, rule) -> sites, events, distant events
groups = defaultdict(list)
for r in coll:
    if r["rescued"] != "true":
        continue
    groups[(r["iso"], r["arm"], r["order"], r["flank_rule"], r["contig"])].append(
        (int(r["offset"]), int(r["min_dist"])))
for k, v in groups.items():
    v.sort()
    cur = None
    for off, md in v:
        e = ev[k[:4]]
        e[0] += 1
        far = md < 0 or md > 1000
        if cur is None or off - cur[0] > 31:
            e[1] += 1
            cur = [off, far]
            e[2] += far
        else:
            if far and not cur[1]:
                e[2] += 1
            cur[0] = off
            cur[1] = cur[1] or far

def med(xs):
    return st.median(xs) if xs else float("nan")

for order in ["r0007", "masked"]:
    print(f"## Order {order}\n")
    print("| Flank rule | Pairs | Sym diff cut, median (min to max) | ONT30 recovery, median (min to max) | Joint, median (min to max) | d ONT30 vs Illumina, sum | New discordant vs truth, sum | Rescued collisions vs truth: sites / events / distant events, max per genome |")
    print("|---|---|---|---|---|---|---|---|")
    for rule in RULES:
        P = [p for p in pairs if p["order"] == order and p["flank_rule"] == rule]
        A = [a for a in arms if a["order"] == order and a["flank_rule"] == rule]
        cut = [float(p["sym_diff_cut"]) for p in P]
        rec = [float(a["recovery"]) for a in A if a["arm"] == "ont30"]
        jf = [float(p["joint_frac"]) for p in P]
        d = sum(int(p["d"]) for p in P)
        nd = sum(int(a["new_disc_truth"]) for a in A)
        per = [ev[(a["iso"], a["arm"], order, rule)] for a in A]
        mx = [max(x[i] for x in per) if per else 0 for i in range(3)]
        print(f"| {NAMES[rule]} | {len(P)} | {med(cut):.1%} ({min(cut, default=0):.1%} to {max(cut, default=0):.1%}) | "
              f"{med(rec):.1%} ({min(rec, default=0):.1%} to {max(rec, default=0):.1%}) | "
              f"{med(jf):.1%} ({min(jf, default=0):.1%} to {max(jf, default=0):.1%}) | {d} | {nd} | {mx[0]} / {mx[1]} / {mx[2]} |")
    print()

print("## Per isolate, record 0007 order\n")
print("| Isolate | Rule | Sym diff | Cut | ONT30 recovery | Illumina recovery | Joint | d | New disc. vs truth | Rescued coll. ONT30 sites/events/distant | Rescued coll. Illumina sites/events/distant |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for p in pairs:
    if p["order"] != "r0007":
        continue
    iso, rule = p["iso"], p["flank_rule"]
    a = {x["arm"]: x for x in arms if x["iso"] == iso and x["order"] == "r0007" and x["flank_rule"] == rule}
    nd = sum(int(x["new_disc_truth"]) for x in a.values())
    eo = ev[(iso, "ont30", "r0007", rule)]; ei = ev[(iso, "ill", "r0007", rule)]
    print(f"| {iso} | {rule} | {int(p['sym_diff']):,} | {float(p['sym_diff_cut']):.1%} | {float(a['ont30']['recovery']):.1%} | "
          f"{float(a['ill']['recovery']):.1%} | {float(p['joint_frac']):.1%} | {p['d']} | {nd} | {eo[0]}/{eo[1]}/{eo[2]} | {ei[0]}/{ei[1]}/{ei[2]} |")

print("\n## Rescued sites and their identifiers, all 27 assemblies\n")
print("| Order | Flank rule | Rescued sites | Rescued, collide vs truth | Rescued, id not single copy in truth | Assemblies with any rescued collision |")
print("|---|---|---|---|---|---|")
for o in ["r0007", "masked"]:
    for f in RULES:
        s = [x for x in arms if x["order"] == o and x["flank_rule"] == f]
        res = sum(int(x["rescued"]) for x in s)
        col = sum(int(x["rescued_collide_truth"]) for x in s)
        unv = sum(int(x["rescued_unver_truth"]) for x in s)
        anyc = sum(int(x["rescued_collide_truth"]) > 0 for x in s)
        print(f"| {o} | {f} | {res:,} | {col:,} | {unv:,} | {anyc} of {len(s)} |")
print("\n## Mask amplification under the current rule (sites lost per masked base)\n")
print("| Arm | Assemblies | Masked bases, median (min to max) | Share tier 1, median | Sites lost per masked base, median (min to max) |")
print("|---|---|---|---|---|")
for a in ["ont30", "ill"]:
    s = [x for x in arms if x["order"] == "r0007" and x["flank_rule"] == "0" and x["arm"] == a]
    m = [int(x["masked_bases"]) for x in s]
    t = [int(x["tier1_bases"]) / max(1, int(x["masked_bases"])) for x in s]
    v = [float(x["lost_per_masked_base"]) for x in s]
    print(f"| {a} | {len(s)} | {st.median(m):,.0f} ({min(m):,} to {max(m):,}) | {st.median(t):.1%} | {st.median(v):.1f} ({min(v):.1f} to {max(v):.1f}) |")
