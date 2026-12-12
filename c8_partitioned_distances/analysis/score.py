"""Score partitioned distances for one species.

Usage: python3 score.py PAIRS_OUT.tsv PD_METADATA.tsv NCBI_PAIRS.tsv ORGANISM OUT_PREFIX [ACC_KB [STRICT.tsv]]

PAIRS_OUT.tsv: output of `partdist pairs`.
PD_METADATA.tsv: NCBI Pathogen Detection metadata (asm_acc, collection_date,
geo_loc_name columns used).
NCBI_PAIRS.tsv: species_ncbi_vs_cast_pairs.tsv of the CAST discordance study.
ACC_KB: accessory threshold in kb (default 20).
STRICT.tsv: optional output of `partdist accessory-strict`. Its accessory
columns replace those of PAIRS_OUT for the pairs it lists; every pair the
accessory sections use (d_f1 <= 10) must be listed.

The scalar distance is d_f1, the F1-filtered CAST d that SPEC 7 clusters on.
Accessory difference = sites of A absent from B plus sites of B absent from A,
counted in runs of at least min_run (see partdist), about base pairs.

Metadata proxy (not truth): a pair is "implausible" as a recent transmission
link when the two isolates have different countries and collection years at
least 5 apart; "plausible" when the country is the same and the years are at
most 1 apart; otherwise "unknown" (including missing metadata).
"""
import math
import sys


def year(s):
    s = (s or "").strip()
    return int(s[:4]) if len(s) >= 4 and s[:4].isdigit() else None


def country(s):
    s = (s or "").strip()
    if s in ("", "NULL", "missing", "not collected", "not applicable", "Unknown"):
        return None
    return s.split(":")[0].strip()


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)


def components(edges):
    parent = {}

    def f(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in edges:
        parent[f(a)] = f(b)
    return len({f(x) for x in list(parent)})


def read_tsv(path):
    head, out = None, []
    for line in open(path):
        if line.startswith("#"):
            continue
        x = line.rstrip("\n").split("\t")
        if head is None:
            head = x
        else:
            out.append(dict(zip(head, x)))
    return out


def main(pairs, meta, ncbi, org, out, acc_kb="20", strict=None):
    thr = float(acc_kb) * 1000
    acc_cols = ("acc_a_chrom", "acc_a_plas", "acc_b_chrom", "acc_b_plas")
    sacc = {}
    if strict:
        for r in read_tsv(strict):
            sacc[(r["a"], r["b"])] = {k: int(r[k]) for k in acc_cols}
    rows = []
    with open(pairs) as f:
        head = None
        for line in f:
            if line.startswith("#"):
                continue
            x = line.rstrip("\n").split("\t")
            if head is None:
                head = x
                continue
            r = dict(zip(head, x))
            for k in head[2:]:
                r[k] = int(r[k])
            if strict:
                if (r["a"], r["b"]) in sacc:
                    r.update(sacc[(r["a"], r["b"])])
                elif r["d_f1"] <= 10:
                    sys.exit(f"pair {r['a']} {r['b']} has d_f1 <= 10 but is missing from {strict}")
                else:
                    for k in acc_cols:
                        r[k] = -10**12  # never used: no accessory section reads pairs with d_f1 > 10
            r["acc"] = r["acc_a_chrom"] + r["acc_a_plas"] + r["acc_b_chrom"] + r["acc_b_plas"]
            r["acc_plas"] = r["acc_a_plas"] + r["acc_b_plas"]
            r["acc_chrom"] = r["acc_a_chrom"] + r["acc_b_chrom"]
            rows.append(r)
    md = {}
    with open(meta) as f:
        h = f.readline().rstrip("\n").split("\t")
        I = {k: i for i, k in enumerate(h)}
        for line in f:
            x = line.rstrip("\n").split("\t")
            md[x[I["asm_acc"]]] = (country(x[I["geo_loc_name"]]), year(x[I["collection_date"]]))
    nc = {}
    for line in open(ncbi):
        x = line.rstrip("\n").split("\t")
        if x[0] == org:
            nc[tuple(sorted((x[1], x[2])))] = int(x[3])

    def proxy(r):
        (ca, ya), (cb, yb) = md.get(r["a"], (None, None)), md.get(r["b"], (None, None))
        if None in (ca, cb, ya, yb):
            return "unknown"
        if ca != cb and abs(ya - yb) >= 5:
            return "implausible"
        if ca == cb and abs(ya - yb) <= 1:
            return "plausible"
        return "unknown"

    L = []
    L.append(f"# pairs scored\t{len(rows)}\n# accessory threshold bp\t{int(thr)}\n# accessory presence\t{'whole assembly, any copy (' + strict + ')' if strict else 'single-copy profile'}")
    # 1. Prevalence: pairs within t by d_f1 with accessory difference >= thr.
    L.append("\n## prevalence\nt\tpairs_within_t\tgenomes\tcomponents\tacc_ge_thr\tshare\tci95_low\tci95_high\tplas_acc_ge_thr\tchrom_acc_ge_thr\tmedian_acc_bp")
    for t in (2, 5, 10):
        s = [r for r in rows if r["d_f1"] <= t]
        k = sum(r["acc"] >= thr for r in s)
        kp = sum(r["acc_plas"] >= thr for r in s)
        kc = sum(r["acc_chrom"] >= thr for r in s)
        g = len({r["a"] for r in s} | {r["b"] for r in s})
        comp = components([(r["a"], r["b"]) for r in s])
        lo, hi = wilson(k, len(s))
        med = sorted(r["acc"] for r in s)[len(s) // 2] if s else 0
        L.append(f"{t}\t{len(s)}\t{g}\t{comp}\t{k}\t{k / len(s) if s else float('nan'):.3f}\t{lo:.3f}\t{hi:.3f}\t{kp}\t{kc}\t{med}")
    # 2. Calls the partition changes.
    L.append("\n## calls changed\nt\twithin_d_f1\twithin_d_chrom_f1\tnew_by_chrom\tlost_by_chrom\twithin_d_f1_and_acc_lt_thr\texcluded_by_acc\tpairs_with_plasmid_snps_within_t_chrom")
    for t in (2, 5, 10):
        a = {(r["a"], r["b"]) for r in rows if r["d_f1"] <= t}
        c = {(r["a"], r["b"]) for r in rows if r["d_chrom_f1"] <= t}
        x = {(r["a"], r["b"]) for r in rows if r["d_f1"] <= t and r["acc"] < thr}
        ps = sum(1 for r in rows if r["d_chrom_f1"] <= t and r["d_plas"] > 0)
        L.append(f"{t}\t{len(a)}\t{len(c)}\t{len(c - a)}\t{len(a - c)}\t{len(x)}\t{len(a - x)}\t{ps}")
    # 3. Metadata proxy among pairs within t by d_f1.
    L.append("\n## metadata proxy (not truth)\nt\tclass\tpairs\tacc_ge_thr\tshare")
    for t in (5, 10):
        s = [r for r in rows if r["d_f1"] <= t]
        for cl in ("implausible", "plausible", "unknown"):
            ss = [r for r in s if proxy(r) == cl]
            k = sum(r["acc"] >= thr for r in ss)
            L.append(f"{t}\t{cl}\t{len(ss)}\t{k}\t{k / len(ss) if ss else float('nan'):.3f}")
    # 4. Against NCBI on the pairs both report.
    L.append("\n## agreement with NCBI (pairs in an NCBI SNP cluster, NCBI d <= 20)\nmeasure\tpairs\texact\twithin_1\tmean_abs_diff")
    both = [(r, nc[(r["a"], r["b"])]) for r in rows if (r["a"], r["b"]) in nc and nc[(r["a"], r["b"])] <= 20]
    for m in ("d", "d_f1", "d_chrom", "d_chrom_f1"):
        if not both:
            break
        diffs = [abs(r[m] - v) for r, v in both]
        L.append(f"{m}\t{len(both)}\t{sum(d == 0 for d in diffs)}\t{sum(d <= 1 for d in diffs)}\t{sum(diffs) / len(diffs):.2f}")
    # 5. Plasmid SNP burden in close pairs.
    s = [r for r in rows if r["d_chrom_f1"] <= 10]
    L.append(f"\n## plasmid sites in pairs with d_chrom_f1 <= 10\npairs\t{len(s)}\nwith_d_plas_gt_0\t{sum(r['d_plas'] > 0 for r in s)}\n"
             f"median_n_plas\t{sorted(r['n_plas'] for r in s)[len(s) // 2] if s else 0}\nmax_d_plas\t{max((r['d_plas'] for r in s), default=0)}")
    text = "\n".join(L) + "\n"
    open(out + ".score.tsv", "w").write(text)
    print(text)
    with open(out + ".pairs_close.tsv", "w") as w:
        w.write("a\tb\td_f1\td_chrom_f1\td_plas\tn_plas\tacc_bp\tacc_plas_bp\tacc_chrom_bp\tncbi_d\tproxy\n")
        for r in rows:
            if r["acc"] < 0:
                r["acc"] = r["acc_plas"] = r["acc_chrom"] = "NA"
            if r["d_f1"] <= 10 or r["d_chrom_f1"] <= 10:
                w.write(f"{r['a']}\t{r['b']}\t{r['d_f1']}\t{r['d_chrom_f1']}\t{r['d_plas']}\t{r['n_plas']}\t{r['acc']}\t{r['acc_plas']}\t{r['acc_chrom']}\t{nc.get((r['a'], r['b']), 'NA')}\t{proxy(r)}\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
