"""C20 step 2: labels on real C18 all-pairs distances (no twins).
Usage: python3 real_levels.py ALLPAIRS_DIR OUT_DIR
Rules: SPEC 7.3 top-down (TD) and bottom-up (BU) from schemes.py. Order: order_within_species.
d = d_f where present, else unfiltered d (d_f is NA above 300 unfiltered, so levels 250 can
miss filtered pairs). Isolates failing the n floor (n to the nearest founder under 0.5 of
the species median n) are reported as refused, not removed."""
import sys, gzip, numpy as np, pandas as pd
from schemes import LEVELS, top_down, bottom_up

ap, out = sys.argv[1], sys.argv[2]
iso = pd.read_csv(f"{ap}/isolates_order.tsv", sep="\t")
rows = []
for sp in ("campy", "ecoli", "salm", "tb"):
    I = iso[iso.sp == sp].sort_values("order_within_species").reset_index(drop=True)
    ix = {r: i for i, r in enumerate(I.run_accession)}
    p = pd.read_csv(f"{ap}/{sp}.tsv.gz", sep="\t", na_values="NA")
    p = p[p.a.isin(ix) & p.b.isin(ix)]
    N = len(I)
    D = np.zeros((N, N), int); Nn = np.zeros((N, N), float)
    a = p.a.map(ix).values; b = p.b.map(ix).values
    d = np.where(p.d_f.notna(), p.d_f, p.d).astype(int)
    D[a, b] = D[b, a] = d; Nn[a, b] = Nn[b, a] = p.n.values
    med = np.median(p.n)
    grp = I.group_id.to_numpy(dtype=object); role = I.role.to_numpy(dtype=object)
    linked = (role[:, None] == "linked") & (role[None, :] == "linked") & (grp[:, None] == grp[None, :])
    iu = np.triu_indices(N, 1)
    for name, fnd in (("TD", top_down(D)), ("BU", bottom_up(D)[0])):
        for li, t in enumerate(LEVELS):
            same = fnd[iu[0], li] == fnd[iu[1], li]
            lk = linked[iu]; dd = D[iu]
            close = lk & (dd <= t)
            # cluster bootstrap over linked groups for false-split rate
            gs = np.unique(grp[iu[0]][close]) if close.any() else []
            fs_by_g = {g: ((close & ~same & (grp[iu[0]] == g)).sum(), (close & (grp[iu[0]] == g)).sum()) for g in gs}
            rng = np.random.default_rng(1)
            bs = []
            for _ in range(500):
                if not len(gs): break
                s = rng.choice(len(gs), len(gs)); x = np.array([fs_by_g[gs[i]] for i in s])
                bs.append(x[:, 0].sum() / max(1, x[:, 1].sum()))
            nn = Nn[np.arange(N), np.array([fnd[g, li] for g in range(N)])]
            refused = int(((nn < 0.5 * med) & (fnd[:, li] != np.arange(N))).sum())
            lab = fnd[:, li]
            sm = same & ~lk & (dd > t)
            rows.append(dict(sp=sp, rule=name, t=int(t), isolates=N, linked_pairs_le_t=int(close.sum()),
                linked_groups=len(gs), false_split=int((close & ~same).sum()),
                fs_rate=round((close & ~same).sum() / max(1, close.sum()), 4),
                fs_lo=round(float(np.percentile(bs, 2.5)), 4) if bs else None,
                fs_hi=round(float(np.percentile(bs, 97.5)), 4) if bs else None,
                clusters=int(len(np.unique(lab))), largest_cluster=int(np.bincount(np.unique(lab, return_inverse=True)[1]).max()),
                max_d_in_label=int(dd[same].max()) if same.any() else 0,
                p99_d_in_label=float(np.percentile(dd[same], 99)) if same.any() else 0.0,
                false_links=int((same & (dd > t)).sum()), refused_low_n=refused))
pd.DataFrame(rows).to_csv(f"{out}/real_levels.tsv", sep="\t", index=False)
