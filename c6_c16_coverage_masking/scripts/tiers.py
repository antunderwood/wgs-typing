"""C16 step 5 and the C6 kill criterion, part 2.

Usage: python3 -I tiers.py RES_DIR OUT_DIR [ARM]   (RES_DIR from analyse.py; ARM asm (default) or remask)

Quality tiers from the mask alone. Each isolate at each coverage level has frac_masked (share of
assembly bases the SPEC 7.2 mask hides). Tiers 1 (best) to 4 split frac_masked at 1%, 5% and 20%
(BOUNDS; fixed round numbers, not fitted, because quantiles over all levels put half of all
isolate-levels in tier 1 at up to 12% masked).

Pairs used: within-cluster pairs only (close by construction), profile kind uf (record 0007 order),
filtered d. A pair observation is (isolate X at level Lx, isolate Y at level Ly) with Lx, Ly each
native or one downsampled level (same-level pairs and native x level pairs), truth d_nat.
Inclusion call at threshold t: d_obs <= t. False inclusion (FI): d_nat > t and d_obs <= t.
FI rate(t) = FI / #(d_nat > t). False exclusion (FE) rate(t) = #(d_nat <= t, d_obs > t) / #(d_nat <= t).

Held-out split: whole SNP clusters (all species pooled) are shuffled with random.Random(SEED) and
split into two halves. Boundaries and per-tier-pair thresholds are fitted on the training half;
FI is reported on the test half at the fitted threshold.
Finest threshold for a tier pair: smallest t in 0..TMAX with at least MIN_N training pairs above t
such that training FI rate < 1% at t and at every larger t that has at least MIN_N pairs above it. FI upper bound: one-sided 95%
binomial (Clopper-Pearson) upper limit.

Kill criterion part 2: native pairs within clusters; disagreement = |d_nat - NCBI compatible
distance| > 2; wide = native interval width (d_high_ub_nat - d_nat) above the median width of the
species. Reports the 2x2 table and a one-sided Fisher exact p for enrichment, pooled and per species.
"""
import csv, math, os, random, sys
from collections import defaultdict

SEED, TMAX, MIN_N, FI_MAX = 20261213, 20, 30, 0.01
# Fixed tier boundaries on frac_masked (round numbers chosen before looking at FI); set to None to use
# training quantiles instead.
BOUNDS = [0.01, 0.05, 0.20]


def read(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def binom_upper(k, n, conf=0.95):
    if n == 0:
        return float("nan")
    if k >= n:
        return 1.0
    def cdf(p):  # P(X <= k)
        return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k + 1))
    lo, hi = k / n, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if cdf(mid) > 1 - conf: lo = mid
        else: hi = mid
    return hi


def fisher_greater(a, b, c, d):
    """One-sided Fisher exact p that the top-left cell a is this large or larger."""
    r1, c1, n = a + b, a + c, a + b + c + d
    def h(x):
        return math.comb(r1, x) * math.comb(n - r1, c1 - x) / math.comb(n, c1)
    return sum(h(x) for x in range(a, min(r1, c1) + 1))


def main(res, out, arm="asm"):
    os.makedirs(out, exist_ok=True)
    iso = {(r["sample"], r["arm"], int(r["level"])): r for r in read(os.path.join(res, "isolates.tsv"))}
    pairs = [r for r in read(os.path.join(res, "pairs.tsv")) if r["kind"] == "uf" and r["same_cluster"] == "1"]
    mixed = [r for r in read(os.path.join(res, "mixed.tsv")) if r["kind"] == "uf" and r["same_cluster"] == "1"]
    cluster = {}
    for r in iso.values():
        cluster[r["sample"]] = (r["species"], r["pds"])
    # observations: (species, cluster, x_key, y_key, d_nat, d_obs)
    d_nat, obs = {}, []
    for r in pairs:
        k = (r["a"], r["b"]); d_nat[k] = int(r["d_nat"])
    for k, dn in d_nat.items():
        obs.append((cluster[k[0]], (k[0], "native", 0), (k[1], "native", 0), dn, dn))
    seen = set()
    for r in pairs:
        if r["arm"] != arm or (r["a"], r["b"], r["level"]) in seen:
            continue
        seen.add((r["a"], r["b"], r["level"])); L = int(r["level"])
        obs.append((cluster[r["a"]], (r["a"], arm, L), (r["b"], arm, L), int(r["d_nat"]), int(r["d_L"])))
    for r in mixed:
        if r["arm"] != arm:
            continue
        k = tuple(sorted((r["native"], r["at_level"])))
        if k not in d_nat:
            continue
        obs.append((cluster[r["native"]], (r["native"], "native", 0), (r["at_level"], arm, int(r["level"])), d_nat[k], int(r["d"])))
    obs = [o for o in obs if o[1] in iso and o[2] in iso]
    clusters = sorted({o[0] for o in obs})
    rng = random.Random(SEED); rng.shuffle(clusters)
    train_c = set(clusters[: len(clusters) // 2])
    train = [o for o in obs if o[0] in train_c]; test = [o for o in obs if o[0] not in train_c]
    fm = lambda key: float(iso[key]["frac_masked"])
    keys_train = sorted({k for o in train for k in (o[1], o[2])})
    vals = sorted(fm(k) for k in keys_train)
    q = lambda p: vals[min(len(vals) - 1, int(p * len(vals)))]
    bounds = BOUNDS if BOUNDS else [q(0.50), q(0.75), q(0.90)]
    tier = lambda key: 1 + sum(fm(key) > b for b in bounds)
    def tp(o):
        a, b = sorted((tier(o[1]), tier(o[2]))); return f"{a}-{b}"
    def rates(rows, t):
        above = [o for o in rows if o[3] > t]; below = [o for o in rows if o[3] <= t]
        fi = sum(o[4] <= t for o in above); fe = sum(o[4] > t for o in below)
        return fi, len(above), fe, len(below)
    by_tr, by_te = defaultdict(list), defaultdict(list)
    for o in train: by_tr[tp(o)].append(o)
    for o in test: by_te[tp(o)].append(o)
    lines = ["tier_pair\ttrain_obs\ttest_obs\tfinest_t\ttrain_FI\ttrain_above\ttest_FI\ttest_above\ttest_FI_rate\ttest_FI_ub95\ttest_FE\ttest_below"]
    for g in sorted(set(by_tr) | set(by_te)):
        tr, te = by_tr.get(g, []), by_te.get(g, [])
        ok, testable = [], []
        for t in range(TMAX + 1):
            fi, na, _, _ = rates(tr, t)
            testable.append(na >= MIN_N); ok.append(na < MIN_N or fi / na < FI_MAX)
        finest = next((t for t in range(TMAX + 1) if testable[t] and all(ok[t:])), None)
        if finest is None:
            lines.append(f"{g}\t{len(tr)}\t{len(te)}\tnone\t\t\t\t\t\t\t\t"); continue
        fi, na, _, _ = rates(tr, finest); tfi, tna, tfe, tnb = rates(te, finest)
        lines.append(f"{g}\t{len(tr)}\t{len(te)}\t{finest}\t{fi}\t{na}\t{tfi}\t{tna}\t"
                     f"{tfi / tna if tna else float('nan'):.4f}\t{binom_upper(tfi, tna):.4f}\t{tfe}\t{tnb}")
    with open(os.path.join(out, f"tiers_{arm}.tsv"), "w") as fh:
        fh.write("# frac_masked tier boundaries: " + ", ".join(f"{b:.5f}" for b in bounds) + "\n")
        fh.write(f"# train clusters {len(train_c)}, test clusters {len(clusters) - len(train_c)}; train obs {len(train)}, test obs {len(test)}\n")
        fh.write("\n".join(lines) + "\n")
    # per-threshold FI curve for all observations, by tier pair (descriptive, both halves pooled)
    with open(os.path.join(out, f"fi_curve_{arm}.tsv"), "w") as fh:
        fh.write("tier_pair\tt\tFI\tabove\tFI_rate\tFE\tbelow\n")
        allg = defaultdict(list)
        for o in obs: allg[tp(o)].append(o)
        for g in sorted(allg):
            for t in range(TMAX + 1):
                fi, na, fe, nb = rates(allg[g], t)
                fh.write(f"{g}\t{t}\t{fi}\t{na}\t{fi / na if na else float('nan'):.4f}\t{fe}\t{nb}\n")
    # kill criterion part 2
    nat = {}
    for r in pairs:
        if r["pd_compat"] in ("NA", "") or r["d_high_ub_nat"] in ("NA", ""):
            continue
        nat[(r["a"], r["b"])] = (r["species"], int(r["d_nat"]), int(r["pd_compat"]), float(r["d_high_ub_nat"]) - int(r["d_nat"]))
    by_sp = defaultdict(list)
    for v in nat.values(): by_sp[v[0]].append(v)
    rows = ["scope\tpairs\twide_disagree\twide_agree\tnarrow_disagree\tnarrow_agree\tfisher_p_enriched"]
    tot = [0, 0, 0, 0]
    for sp in sorted(by_sp):
        v = by_sp[sp]; w = sorted(x[3] for x in v); med = w[len(w) // 2]
        cell = [0, 0, 0, 0]
        for _, dn, pc, wd in v:
            cell[(0 if wd > med else 2) + (0 if abs(dn - pc) > 2 else 1)] += 1
        tot = [a + b for a, b in zip(tot, cell)]
        rows.append(f"{sp}\t{len(v)}\t" + "\t".join(map(str, cell)) + f"\t{fisher_greater(*cell):.3g}")
    rows.append("pooled (species-wise median)\t" + str(sum(tot)) + "\t" + "\t".join(map(str, tot)) + f"\t{fisher_greater(*tot):.3g}")
    open(os.path.join(out, "kill2_disagreement.tsv"), "w").write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:4])
