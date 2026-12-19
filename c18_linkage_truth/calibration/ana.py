"""C18 operating characteristic from the truth-set pairs.
Usage: ana.py sel.tsv WORK OUTDIR
Pairs: linked = two linked hosts of one group; hard negative = a linked host and a control matched to the
same group. 'strict' linked pairs exclude the flags listed in WEAK (as in build.py). Distances are SPEC 4
filtered d and n (d_filtered, n_filtered); raw d is kept too.
Mask tier of an isolate (fraction of assembly bases masked): 1 <= 1%, 2 <= 5%, 3 <= 20%, 4 > 20%
(the C6/C16 boundaries, fixed before these data were seen). A pair's tier is the worse of its two.
Confidence intervals: percentile bootstrap over groups (2,000 resamples, seed 20261214), because pairs in a
group are not independent."""
import csv, sys, os, glob, random, collections
sel, work, outd = sys.argv[1:4]
os.makedirs(outd, exist_ok=True)
WEAK = {"membership_identified_by_WGS_then_epi_confirmed", "polyclonal_outbreak", "zoonotic_multi_animal",
        "cluster_defined_by_MLVA_typing"}
S = {r["run_accession"]: r for r in csv.DictReader(open(sel), delimiter="\t")}
st = {}
for f in glob.glob(f"{work}/out/*.stats"):
    st[os.path.basename(f)[:-6]] = dict(l.rstrip("\n").split("\t") for l in open(f))
def tier(m):
    m = float(m)
    return 1 if m <= 0.01 else 2 if m <= 0.05 else 3 if m <= 0.20 else 4
rows = []
for f in sorted(glob.glob(f"{work}/dist/*.tsv")):
    # cast dist reports content hashes, pairs (i, j) with i < j in input order (pairs.sh writes GROUP.list)
    L = [os.path.basename(x).replace(".castp", "") for x in open(f[:-4] + ".list").read().split()]
    R = list(csv.DictReader(open(f), delimiter="\t"))
    assert len(R) == len(L) * (len(L) - 1) // 2, f
    h = {}
    k = 0
    for i in range(len(L)):
        for j in range(i + 1, len(L)):
            for x, y in ((L[i], R[k]["a_hash"]), (L[j], R[k]["b_hash"])):
                assert h.setdefault(x, y) == y, (f, x)
            k += 1
    k = 0
    for i in range(len(L)):
      for j in range(i + 1, len(L)):
        r = R[k]; k += 1
        a, b = L[i], L[j]
        A, B = S[a], S[b]
        if A["group_id"] != B["group_id"]: continue
        roles = {A["role"], B["role"]}
        if roles == {"linked"}: kind = "linked"
        elif roles == {"linked", "unlinked_matched_control"}: kind = "hard_negative"
        else: continue
        fl = set((A["flags"] + ";" + B["flags"]).split(";")) - {""}
        strict = kind == "hard_negative" or not (fl & WEAK)
        ma, mb = float(st[a]["masked_fraction"]), float(st[b]["masked_fraction"])
        rows.append({"sp": A["sp"], "group": A["group_id"], "a": a, "b": b, "kind": kind, "strict": int(strict),
                     "wgs_era": int("wgs_era_case_definition_possible" in fl), "flags": ";".join(sorted(fl)),
                     "d": int(r["d"]), "n": int(r["n"]),
                     "d_f": int(r["d_filtered"]), "n_f": int(r["n_filtered"]),
                     "mask_a": ma, "mask_b": mb, "tier": max(tier(ma), tier(mb)),
                     "platform": "|".join(sorted({A["platform"], B["platform"]}))})
cols = list(rows[0]) if rows else []
with open(f"{outd}/pairs.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows: fh.write("\t".join(str(r[c]) for c in cols) + "\n")
T = [0, 1, 2, 3, 4, 5, 7, 10, 15, 20, 25, 50, 100, 250]
def rate(prs, t, key="d_f"):
    return sum(p[key] <= t for p in prs) / len(prs) if prs else float("nan")
def boot(prs, t, key="d_f", B=2000, seed=20261214):
    g = collections.defaultdict(list)
    for p in prs: g[p["group"]].append(p)
    ks = sorted(g); rnd = random.Random(seed); v = []
    for _ in range(B):
        pick = [p for k in (rnd.choice(ks) for _ in ks) for p in g[k]]
        v.append(rate(pick, t, key))
    v.sort(); return v[int(0.025 * B)], v[int(0.975 * B) - 1]
def fmt(x): return "NA" if x != x else f"{x:.3f}"
# The operating characteristic uses Illumina pairs only (both isolates Illumina); pairs.tsv keeps every pair,
# and single-end Ion Torrent pairs are reported as their own platform stratum in the write-up.
ALL = rows
rows = [r for r in ALL if all(x.startswith("Illumina") for x in r["platform"].split("|"))]
with open(f"{outd}/oc.tsv", "w") as fh:
    fh.write("species\tstratum\tlinked_set\tt\tlinked_pairs\tlinked_groups\tsensitivity\tsens_lo\tsens_hi\tneg_pairs\tneg_groups\tfalse_inclusion\tfi_lo\tfi_hi\n")
    for sp in sorted({r["sp"] for r in rows}):
        for stratum in ["all", "tier1", "tier<=2", "tier3", "tier4"]:
            def ok(r):
                return {"all": True, "tier1": r["tier"] == 1, "tier<=2": r["tier"] <= 2, "tier3": r["tier"] == 3, "tier4": r["tier"] == 4}[stratum]
            for lset in ["strict", "strict_pre_wgs"]:
                L = [r for r in rows if r["sp"] == sp and r["kind"] == "linked" and r["strict"] and ok(r) and (lset == "strict" or not r["wgs_era"])]
                N = [r for r in rows if r["sp"] == sp and r["kind"] == "hard_negative" and ok(r)]
                if not L and not N: continue
                for t in T:
                    s = rate(L, t); f = rate(N, t)
                    sl, sh = boot(L, t) if L else (float("nan"),) * 2
                    fl_, fh_ = boot(N, t) if N else (float("nan"),) * 2
                    fh.write("\t".join(map(str, [sp, stratum, lset, t, len(L), len({r['group'] for r in L}), fmt(s), fmt(sl), fmt(sh),
                                                 len(N), len({r['group'] for r in N}), fmt(f), fmt(fl_), fmt(fh_)])) + "\n")
print(len(ALL), "pairs,", len(rows), "Illumina", collections.Counter((r["sp"], r["kind"]) for r in rows), file=sys.stderr)
# Distance quantiles: strict linked pairs and hard negatives, Illumina pairs of mask tier 3 or better.
def q(v, p):
    v = sorted(v); return v[min(len(v) - 1, int(p * len(v)))] if v else "NA"
with open(f"{outd}/quantiles.tsv", "w") as fh:
    fh.write("species\tlinked_pairs\tlinked_q50\tlinked_q80\tlinked_q90\tlinked_q95\tneg_pairs\tneg_min\tneg_q01\tneg_q05\tneg_q10\n")
    for sp in sorted({r["sp"] for r in rows}):
        L = [r["d_f"] for r in rows if r["sp"] == sp and r["kind"] == "linked" and r["strict"] and r["tier"] <= 3]
        N = [r["d_f"] for r in rows if r["sp"] == sp and r["kind"] == "hard_negative" and r["tier"] <= 3]
        fh.write("\t".join(map(str, [sp, len(L)] + [q(L, p) for p in (.5, .8, .9, .95)] + [len(N)] + [q(N, p) for p in (0, .01, .05, .10)])) + "\n")
# Per-isolate assembly and mask statistics for the selected isolates that finished.
K = ["sp", "layout", "bases_used", "depth_used", "contigs", "asm_length", "n50", "positions", "masked", "masked_depth",
     "masked_agreement", "masked_fraction", "asm_mode"]
with open(f"{outd}/isolate_stats.tsv", "w") as fh:
    fh.write("run_accession\t" + "\t".join(K) + "\n")
    for r in sorted(st):
        if r in S: fh.write(r + "\t" + "\t".join(st[r].get(k, "default" if k == "asm_mode" else "NA") for k in K) + "\n")
