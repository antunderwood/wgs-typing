"""C6 + C16: how coverage and the read mask move d and n. Builds the pair and isolate tables.

Usage: python3 -I analyse.py RUNS_DIR DIST_DIR META_DIR OUT_DIR

RUNS_DIR/<sp>/<sample>.<arm>.<L>.{mask,reads}.tsv   (iso.sh)
DIST_DIR/<sp>/{hashes.tsv, <arm>.<L>.masked.tsv, asm.<L>.raw.tsv}   (dist.sh)
META_DIR/sel_<sp>.tsv, pd_<sp>.tsv   (select_iso.py, pd_pairs.py)

Definitions (all from CAST d_filtered and n_filtered, the SPEC 4 default for clustering,
unless a column says _unf):
- truth for a pair: d and n with both isolates at native coverage (d_nat, n_nat). This is the
  same pipeline on all reads, not independent truth.
- same-level pair: both isolates downsampled to L (d_L, n_L).
- mixed pair: one isolate at native, the other at L (both orders, reported as the mean).
- mixed.tsv: each mixed pair in its own order (native side, level side).
- self pair: an isolate at native against itself at L (d_self should be 0).
- hidden sites m: sites shared by the two raw (unmasked) assemblies at L but not by the masked
  profiles, n_raw_L - n_L_unf. Computable by the two labs from their own data.
- interval: d_low = d_L; d_high_point = d_L + d_L / n_L * m (the brief's rule);
  d_high_ub = d_L + U95(d_L) / n_L * m with U95 the one-sided 95% Poisson upper limit
  (Garwood), which is not zero at d_L = 0.
"""
import csv, glob, math, os, sys
from collections import defaultdict

LEVELS = [50, 30, 20, 15, 10]
SPECIES = ["tb", "kleb", "ecoli", "saur", "pneu", "campy", "salm"]


def kv(path):
    out = {}
    if os.path.exists(path):
        for line in open(path):
            k, v = line.rstrip("\n").split("\t")
            out[k] = float(v) if v.replace(".", "", 1).replace("e-", "", 1).isdigit() else v
    return out


def poisson_upper(k, conf=0.95):
    """One-sided upper limit of a Poisson mean given k events: smallest mu with P(X <= k | mu) <= 1 - conf.
    Bisection on the CDF, no scipy."""
    target = 1 - conf
    def cdf(mu):
        term = math.exp(-mu); s = term
        for i in range(1, k + 1):
            term *= mu / i; s += term
        return s
    lo, hi = 0.0, 10.0 + 5 * k
    for _ in range(100):
        mid = (lo + hi) / 2
        if cdf(mid) > target: lo = mid
        else: hi = mid
    return hi


def read_dist(path, hmap):
    rows = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        a, b = hmap.get(r["a_hash"]), hmap.get(r["b_hash"])
        if a is None or b is None:
            continue
        rows.append((a, b, r))
    return rows


def main(runs, dist, meta, out):
    os.makedirs(out, exist_ok=True)
    iso_rows, pair_rows, self_rows, mixed_rows = [], [], [], []
    for sp in SPECIES:
        dd = os.path.join(dist, sp)
        if not os.path.exists(os.path.join(dd, "hashes.tsv")):
            continue
        sel = {r["sample"]: r for r in csv.DictReader(open(os.path.join(meta, f"sel_{sp}.tsv")), delimiter="\t")}
        hmaps, sites = defaultdict(dict), {}
        for line in open(os.path.join(dd, "hashes.tsv")):
            h, name, s_, x = line.rstrip("\n").split("\t")
            kind = name.rsplit(".", 1)[1]
            if h in hmaps[kind] and hmaps[kind][h] != name:
                print(f"{sp}: hash collision {hmaps[kind][h]} {name}", file=sys.stderr)
            hmaps[kind][h] = name; sites[name] = int(s_)
        # isolate table
        rd = os.path.join(runs, sp)
        for done in sorted(glob.glob(os.path.join(rd, "*.done"))):
            s = os.path.basename(done)[:-5]
            nat = kv(os.path.join(rd, f"{s}.native.reads.tsv"))
            g = nat.get("genome_size", float("nan"))
            for arm, L in [("native", 0)] + [(a, L) for L in LEVELS for a in ("asm", "remask")]:
                tag = "native" if arm == "native" else f"{arm}.{L}"
                mk = kv(os.path.join(rd, f"{s}.{tag}.mask.tsv"))
                if not mk:
                    continue
                rs = nat if arm == "native" else kv(os.path.join(rd, f"{s}.asm.{L}.reads.tsv"))
                raw = f"{s}.native.0.r" if arm in ("native", "remask") else f"{s}.asm.{L}.r"
                msk = f"{s}.{arm}.{L}.m"; ufn = f"{s}.{arm}.{L}.uf"
                iso_rows.append(dict(
                    species=sp, sample=s, pds=sel[s]["pds_acc"], rank=sel[s]["cluster_rank"], arm=arm, level=L,
                    native_cov=nat.get("native_cov"), cov=round(rs.get("bases", 0) / g, 1) if g == g else "NA",
                    asm_len=int(mk["positions"]), frac_masked=round(mk["masked"] / mk["positions"], 6),
                    masked_depth=int(mk["masked_depth"]), masked_agree=int(mk["masked_agree"]),
                    frac_agree_of_masked=round(mk["masked_agree"] / mk["masked"], 4) if mk["masked"] else 0,
                    mean_depth_resolved=mk["mean_depth_resolved"], frac_depth_lt10=mk["frac_depth_lt10"],
                    sites_raw=sites.get(raw, "NA"), sites_masked=sites.get(msk, "NA"),
                    sites_uf=sites.get(ufn, "NA"),
                    falsely_single_copy=sites[msk] - sites[ufn] if msk in sites and ufn in sites else "NA",
                    frac_sites_hidden=round(1 - sites[ufn] / sites[raw], 6) if ufn in sites and raw in sites else "NA",
                ))
        # pairs, per profile kind (uf = record 0007 order, primary; m = cast profile of the masked assembly)
        def parse(name):  # sample.arm.L.kind
            f = name.split(".")
            return f[0], f[1], int(f[2]), f[3]
        def val(r):
            return dict(d=int(r["d_filtered"]) if r["d_filtered"] != "NA" else int(r["d"]),
                        n=int(r["n_filtered"]) if r["n_filtered"] != "NA" else int(r["n"]),
                        d_unf=int(r["d"]), n_unf=int(r["n"]))
        pd = {}
        pp = os.path.join(meta, f"pd_{sp}.tsv")
        if os.path.exists(pp):
            for r in csv.DictReader(open(pp), delimiter="\t"):
                pd[tuple(sorted((r["genome_a"], r["genome_b"])))] = r
        raw_nat, rawL = {}, defaultdict(dict)
        for L in LEVELS:
            p = os.path.join(dd, f"asm.{L}.r.tsv")
            if not os.path.exists(p):
                continue
            for a, b, r in read_dist(p, hmaps["r"]):
                sa, sb = parse(a), parse(b)
                if sa[0] == sb[0]:
                    continue
                k = tuple(sorted((sa[0], sb[0])))
                if sa[1] == sb[1] == "native": raw_nat[k] = val(r)
                elif sa[1] != "native" and sb[1] != "native": rawL[L][k] = val(r)
        for kind in ("uf", "m"):
            nat_pairs, lvl, selfd = {}, defaultdict(dict), {}
            mixed = defaultdict(lambda: defaultdict(list))
            for L in LEVELS:
                for arm in ("asm", "remask"):
                    p = os.path.join(dd, f"{arm}.{L}.{kind}.tsv")
                    if not os.path.exists(p):
                        continue
                    for a, b, r in read_dist(p, hmaps[kind]):
                        sa, sb = parse(a), parse(b)
                        v = val(r); k = tuple(sorted((sa[0], sb[0])))
                        nats = (sa[1] == "native", sb[1] == "native")
                        if nats == (True, True):
                            nat_pairs[k] = v
                        elif sa[0] == sb[0]:
                            selfd[((arm, L), sa[0])] = v
                        elif nats == (False, False):
                            lvl[(arm, L)][k] = v
                        else:
                            mixed[(arm, L)][k].append(v)
                            nat_s, lvl_s = (sa[0], sb[0]) if nats[0] else (sb[0], sa[0])
                            mixed_rows.append(dict(species=sp, kind=kind, arm=arm, level=L, native=nat_s, at_level=lvl_s,
                                                   same_cluster=int(sel[nat_s]["pds_acc"] == sel[lvl_s]["pds_acc"]),
                                                   d=v["d"], n=v["n"]))
            for ((arm, L), s), v in selfd.items():
                self_rows.append(dict(species=sp, kind=kind, sample=s, arm=arm, level=L, d_self=v["d"], d_self_unf=v["d_unf"],
                                      n_self=v["n"], sites_native=sites.get(f"{s}.native.0.{kind}", "NA"),
                                      sites_level=sites.get(f"{s}.{arm}.{L}.{kind}", "NA")))
            for k, nv in sorted(nat_pairs.items()):
                pdr = pd.get(k); rn = raw_nat.get(k)
                m_nat = rn["n_unf"] - nv["n_unf"] if rn else None
                base = dict(species=sp, kind=kind, a=k[0], b=k[1], same_cluster=int(sel[k[0]]["pds_acc"] == sel[k[1]]["pds_acc"]),
                            rank_a=sel[k[0]]["cluster_rank"], rank_b=sel[k[1]]["cluster_rank"],
                            d_nat=nv["d"], n_nat=nv["n"], d_nat_unf=nv["d_unf"], n_nat_unf=nv["n_unf"],
                            m_nat=m_nat if m_nat is not None else "NA",
                            d_high_ub_nat=round(nv["d"] + poisson_upper(nv["d"]) / nv["n"] * m_nat, 2) if m_nat is not None and nv["n"] else "NA",
                            pd_d=pdr["delta_positions_unambiguous"] if pdr else "NA",
                            pd_compat=pdr["compatible_distance"] if pdr else "NA")
                for (arm, L), tab in sorted(lvl.items()):
                    lv = tab.get(k)
                    if lv is None:
                        continue
                    mx = mixed[(arm, L)].get(k, [])
                    row = dict(base, arm=arm, level=L, d_L=lv["d"], n_L=lv["n"], d_L_unf=lv["d_unf"], n_L_unf=lv["n_unf"],
                               d_mixed=round(sum(x["d"] for x in mx) / len(mx), 2) if mx else "NA",
                               n_mixed=round(sum(x["n"] for x in mx) / len(mx)) if mx else "NA",
                               d_mixed_max=max(x["d"] for x in mx) if mx else "NA",
                               d_mixed_min=min(x["d"] for x in mx) if mx else "NA")
                    rl = rawL[L].get(k) if arm == "asm" else rn
                    if rl and lv["n"]:
                        m = rl["n_unf"] - lv["n_unf"]
                        row.update(m_L=m, d_high_point=round(lv["d"] + lv["d"] / lv["n"] * m, 2),
                                   d_high_ub=round(lv["d"] + poisson_upper(lv["d"]) / lv["n"] * m, 2))
                    pair_rows.append(row)
    def write(name, rows):
        if not rows:
            return
        cols = []
        for r in rows:
            for c in r:
                if c not in cols: cols.append(c)
        with open(os.path.join(out, name), "w") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t", restval="NA", lineterminator="\n")
            w.writeheader(); w.writerows(rows)
    write("isolates.tsv", iso_rows)
    write("pairs.tsv", pair_rows)
    write("self.tsv", self_rows)
    write("mixed.tsv", mixed_rows)
    print(f"isolates {len(iso_rows)} pairs {len(pair_rows)} self {len(self_rows)}", file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:5])
