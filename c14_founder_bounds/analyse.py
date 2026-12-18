"""C14 evaluation (rule and bar in PREREG.md). Usage: analyse.py WORK OUTDIR [SP ...]
Reads WORK/an/SP/{pairs.tsv,geom.tsv,triples.tsv} from run_species.sh, pipeline/sel_illumina.tsv and WORK/out/*.stats.
Writes OUTDIR/{eval_pairs.tsv, result.tsv, false_exclusions.tsv}."""
import csv, glob, math, os, sys, collections
here = os.path.dirname(os.path.abspath(__file__))
work, outd = sys.argv[1:3]; SPS = sys.argv[3:] or ["campy", "ecoli", "salm", "tb"]
os.makedirs(outd, exist_ok=True)
WEAK = {"membership_identified_by_WGS_then_epi_confirmed", "polyclonal_outbreak", "zoonotic_multi_animal",
        "cluster_defined_by_MLVA_typing"}
S = {r["run_accession"]: r for r in csv.DictReader(open(f"{here}/pipeline/sel_illumina.tsv"), delimiter="\t")}
ST = os.environ.get("ISOLATE_STATS", "/mnt/project-files/typing-proposals/c18-calibration/illumina-four-species/isolate_stats.tsv")
st = {r["run_accession"]: r for r in csv.DictReader(open(ST), delimiter="\t")}
tier1 = lambda m: 1 if m <= 0.01 else 2 if m <= 0.05 else 3 if m <= 0.20 else 4
CS = (1, 2, 3); TS = (2, 5); ALPHA = 0.01; MIN_CAL = 100; NFRAC = 0.5
COL = {1: "cap1_win10000", 2: "cap2_win10000", 3: "cap3_win10000", 0: "l_win10000"}

def cp_upper(k, n, a=0.05):  # Clopper-Pearson upper limit, bisection on the binomial CDF
    if n == 0: return float("nan")
    if k >= n: return 1.0
    lo, hi = 0.0, 1.0
    for _ in range(60):
        p = (lo + hi) / 2
        cdf = sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k + 1))
        lo, hi = (p, hi) if cdf > a else (lo, p)
    return hi

pairs = []   # ordered pairs of isolates with all quantities
for sp in SPS:
    d = f"{work}/an/{sp}"
    if not os.path.exists(f"{d}/geom.tsv"): print("skip", sp, file=sys.stderr); continue
    D = {}
    for r in csv.DictReader(open(f"{d}/pairs.tsv"), delimiter="\t"):
        if r["a"] in S and r["b"] in S:
            f = r["d_f_1000_0.001"]
            D[(r["a"], r["b"])] = D[(r["b"], r["a"])] = (int(f) if f != "NA" else int(r["d"]), int(r["d"]))
    G = collections.defaultdict(list)
    for r in csv.DictReader(open(f"{d}/geom.tsv"), delimiter="\t"):
        G[(r["a"], r["b"])].append(r)
    for (a, b), rows in G.items():
        A, B = S[a], S[b]; ga, gb = A["group_id"], B["group_id"]
        if (a, b) not in D: continue
        df, du = D[(a, b)]
        ma, mb = float(st[a]["masked_fraction"]), float(st[b]["masked_fraction"])
        tier = max(tier1(ma), tier1(mb))
        usable = [r for r in rows if int(r["n_af"]) >= NFRAC * int(r["sites_f"]) and int(r["n_bf"]) >= NFRAC * int(r["sites_f"])]
        refused = tier == 4 or not usable
        stat = {c: (max(int(r[COL[c]]) for r in usable) if usable else None) for c in (0,) + CS}
        if ga == gb:
            roles = {A["role"], B["role"]}
            kind = "linked" if roles == {"linked"} else "hard_negative" if roles == {"linked", "unlinked_matched_control"} else "control_control"
        else: kind = "cross"
        fl = set((A["flags"] + ";" + B["flags"]).split(";")) - {""}
        pairs.append(dict(sp=sp, a=a, b=b, ga=ga, gb=gb, kind=kind, strict=int(kind != "linked" or not (fl & WEAK)),
                          d_f=df, d_u=du, tier=tier, refused=int(refused), **{f"s{c}": stat[c] for c in (0,) + CS}))
if not pairs: sys.exit("no data")

def margin(cal, t, c, tier):
    """Smallest s >= 0 with at most ALPHA of the close calibration pairs of this tier above t + s."""
    def one(tr):
        v = sorted(p[f"s{c}"] for p in cal if p["tier"] == tr and p["d_f"] <= t and not p["refused"])
        if len(v) < MIN_CAL: return None, len(v)
        k = max(0, math.ceil(len(v) * (1 - ALPHA)) - 1)   # the (1 - ALPHA) empirical quantile
        return max(0, v[k] - t), len(v)
    s, n = one(tier)
    if s is not None: return s, True
    for tr in range(tier - 1, 0, -1):
        s2, _ = one(tr)
        if s2 is not None: return s2 + 2, False
    return 2, False

# Leave-outbreak-out: the margin for a pair is calibrated on pairs that touch neither of its groups.
cache = {}
for p in pairs:
    if p["refused"]: continue
    key = (frozenset((p["ga"], p["gb"])),)
    if key not in cache:
        cal = [q for q in pairs if q["ga"] not in key[0] and q["gb"] not in key[0]]
        cache[key] = {(t, c, tr): margin(cal, t, c, tr) for t in TS for c in CS for tr in (1, 2, 3)}
    for t in TS:
        for c in CS:
            s, calibrated = cache[key][(t, c, p["tier"])]
            p[f"m{c}_{t}"] = s; p[f"cal{c}_{t}"] = int(calibrated)
            p[f"x{c}_{t}"] = int(p[f"s{c}"] > t + s)

cols = list(pairs[0].keys()) + [k for k in pairs[-1] if k not in pairs[0]]
with open(f"{outd}/eval_pairs.tsv", "w") as fh:
    ks = sorted({k for p in pairs for k in p}); fh.write("\t".join(ks) + "\n")
    for p in pairs: fh.write("\t".join(str(p.get(k, "")) for k in ks) + "\n")

out = []; fe_rows = []
def stratum(sp_, tierset):
    return [p for p in pairs if (sp_ == "all" or p["sp"] == sp_) and p["tier"] in tierset]
for sp_ in SPS + ["all"]:
    for tn, tset in (("1-2", (1, 2)), ("3", (3,)), ("1-3", (1, 2, 3))):
        P = stratum(sp_, tset)
        for t in TS:
            close = [p for p in P if p["d_f"] <= t and not p["refused"]]
            far = [p for p in P if p["kind"] in ("hard_negative", "cross") and p["d_f"] > 2 * t + 10]
            hn = [p for p in far if p["kind"] == "hard_negative"]
            for c in CS:
                fe = [p for p in close if p[f"x{c}_{t}"]]
                gs = len({g for p in close for g in (p["ga"], p["gb"])})
                ex = lambda L: sum(p.get(f"x{c}_{t}", 0) for p in L if not p["refused"])
                out.append(dict(species=sp_, tiers=tn, t=t, C=c, close_pairs=len(close), groups=gs, false_excl=len(fe),
                                fe_upper95_pairs=round(cp_upper(len(fe), len(close)), 4),
                                far_pairs=len(far), saving=round(ex(far) / len(far), 3) if far else "NA",
                                hardneg_pairs=len(hn), saving_hardneg=round(ex(hn) / len(hn), 3) if hn else "NA",
                                refused_share=round(sum(p["refused"] for p in P) / len(P), 3) if P else "NA"))
                if sp_ != "all":
                    for p in fe: fe_rows.append(dict(species=sp_, t=t, C=c, **{k: p[k] for k in ("a", "b", "ga", "gb", "kind", "tier", "d_f", "d_u", "s%d" % c)}))
with open(f"{outd}/result.tsv", "w") as fh:
    fh.write("\t".join(out[0]) + "\n")
    for r in out: fh.write("\t".join(map(str, r.values())) + "\n")
with open(f"{outd}/false_exclusions.tsv", "w") as fh:
    ks = ["species", "t", "C", "a", "b", "ga", "gb", "kind", "tier", "d_f", "d_u", "s"]
    fh.write("\t".join(ks) + "\n")
    for r in fe_rows:
        s = [v for k, v in r.items() if k.startswith("s") and k != "species"][-1]
        fh.write("\t".join(str(r[k]) for k in ks[:-1]) + f"\t{s}\n")
print(len(pairs), "ordered pairs;", len(fe_rows), "false exclusions across species rows", file=sys.stderr)
