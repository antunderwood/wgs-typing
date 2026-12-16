"""C20 step 1: simulated test of public name levels (research code).

Population, label rules and metrics come from sim_pop.py and schemes.py, copied
from antunderwood/cast analysis/stable_labels (credited there). New here: a twin
model. The twin of isolate g has distances D[g, x] + delta, where delta is resampled
from the measured shift of d between native and downsampled arms (C6/C16 pairs.tsv),
by band of the native d. Two couplings: 'indep' (delta drawn per pair) and 'shared'
(one quantile drawn per isolate and applied to every pair, the worst case for a
boundary). Usage: python3 sim_levels.py PAIRS_TSV COV OUT_JSON [seeds]
"""
import sys, json, numpy as np, pandas as pd
from sim_pop import simulate, incidence, version_weights, distances
from schemes import LEVELS, L, top_down, bottom_up, pair_metrics

BANDS = [-1, 5, 10, 25, 50, 100, 250, 10**9]


def delta_tables(path, cov):
    p = pd.read_csv(path, sep="\t")
    p = p[(p.arm == "asm") & (p.species != "saur") & p.d_L.notna() & p.d_nat.notna()]
    p = p[p.level == cov]
    p = p.assign(dl=(p.d_L - p.d_nat).astype(float), b=pd.cut(p.d_nat, BANDS, labels=False))
    return {int(b): np.sort(g.dl.values) for b, g in p.groupby("b")}


def twin_row(drow, tab, rng, mode, q_shared):
    out = drow.astype(float).copy()
    band = np.digitize(drow, BANDS[1:-1], right=True)
    for b in np.unique(band):
        idx = band == b
        v = tab.get(int(b))
        if v is None:
            continue
        q = np.full(idx.sum(), q_shared) if mode == "shared" else rng.random(idx.sum())
        out[idx] += np.quantile(v, q)
    return np.maximum(0, np.rint(out)).astype(int)


def build_cand(fnd):
    """Founder candidate lists per (level, parent founder), in public order (top-down)."""
    cand = {}
    for g in range(fnd.shape[0]):
        li0 = next((li for li in range(L) if fnd[g, li] == g), None)
        if li0 is None:
            continue
        parent = fnd[g, li0 - 1] if li0 > 0 else -1
        cand.setdefault((li0, int(parent)), []).append(g)
        for lj in range(li0 + 1, L):
            cand.setdefault((lj, g), []).append(g)
    return cand


def label_td(drow, cand, upto):
    """Top-down label of a query with distances drow to genomes with index < upto."""
    lab, parent = [], -1
    for li, t in enumerate(LEVELS):
        c = [x for x in cand.get((li, parent), []) if x < upto]
        hit = next((x for x in c if drow[x] <= t), None)
        if hit is None:
            lab += [-1] * (L - li)
            break
        lab.append(hit); parent = hit
    return np.array(lab)


def label_bu(drow, fnd, upto):
    """Bottom-up label: finest level with a founder within t; coarser labels inherited."""
    for li in range(L - 1, -1, -1):
        f = np.unique(fnd[:upto, li])
        f = f[f >= 0]
        f = f[(fnd[f, li] == f)]
        hit = f[drow[f] <= LEVELS[li]]
        if len(hit):
            h = int(hit.min())
            out = np.full(L, -1); out[: li + 1] = fnd[h, : li + 1]
            return out
    return np.full(L, -1)


def run(seed, tab, n_query=150):
    tr, tips, ob, mid, rng = simulate(seed)
    P = incidence(tr, tips)
    vis, rec = version_weights(tr, rng)
    err = rng.poisson(0.2, len(tips))
    D = distances(P, vis + rec, err)
    N = D.shape[0]
    lab_ob = np.array([ob.get(x, -1) for x in tips])
    OB = (lab_ob[:, None] == lab_ob[None, :]) & (lab_ob[:, None] >= 0)
    res = {"seed": seed, "N": N}
    for name, fnd in (("TD", top_down(D)), ("BU", bottom_up(D)[0])):
        pm = pair_metrics(D, fnd, mask_pairs=OB)
        cand = build_cand(fnd) if name == "TD" else None
        founders = np.array([all(fnd[g, li] == g for li in range(L)) or any(fnd[g] == g) for g in range(N)])
        q = rng.choice(np.flatnonzero(~founders & (np.arange(N) > N // 5)), n_query, replace=False)
        ren = {m: np.zeros(L) for m in ("indep", "shared")}
        for g in q:
            for m in ren:
                row = twin_row(D[g], tab, rng, m, rng.random())
                row[g] = 0
                new = label_td(row, cand, g) if name == "TD" else label_bu(row, fnd, g)
                old = fnd[g]
                ren[m] += (new != old)
        res[name] = dict(
            pair=pm,
            rename={m: (v / n_query).tolist() for m, v in ren.items()},
            n_query=n_query,
        )
    return res


if __name__ == "__main__":
    tab = delta_tables(sys.argv[1], int(sys.argv[2]))
    seeds = range(int(sys.argv[4]) if len(sys.argv) > 4 else 3)
    out = [run(s, tab) for s in seeds]
    json.dump(out, open(sys.argv[3], "w"))
