"""Draw a geographically restricted or spread C7 build panel.

Usage: python3 -I select_panel_geo.py MODE METADATA_TSV CLUSTER_LIST_TSV SPECIES_PREFIX N SEED OUT_TSV TEST_GENOMES_TSV...

Same exclusion rules as ../../c7_site_tables/analysis/select_panel.py: GCA
assemblies of the species; no test genome; no genome in an NCBI SNP cluster
(PDS, version ignored) that holds a test genome; one genome per unit, where a
unit is one SNP cluster or one unclustered genome. Region comes from the
genome's own BioSample geo_loc_name (regions.py); genomes without a usable
country are never drawn.

MODE
  north  units with a genome in Europe or USA/Canada, drawn at random, so the
         panel keeps the archive's own mix inside the North.
  world  equal quota per region over all nine regions; a region with fewer
         units than its quota gives all of them and the rest is shared out
         over the others (water filling). Scarcest regions are filled first so
         a unit with genomes in two regions is used once.
  south  as world, over the seven regions other than Europe and USA/Canada.
Output columns: asm_acc, pds_acc, region, scientific_name, collection_date,
geo_loc_name, sorted by accession. A per-region count goes to stderr.
"""
import collections, csv, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from regions import NORTH, R, region  # noqa: E402


def quotas(avail, n):
    """Equal shares with water filling; deterministic remainder by region name."""
    q, left, open_ = {}, n, sorted(avail)
    while open_:
        share = left // len(open_)
        small = [r for r in open_ if avail[r] <= share]
        if not small:
            extra = left - share * len(open_)
            for i, r in enumerate(open_):
                q[r] = share + (1 if i < extra else 0)
            return q
        for r in small:
            q[r] = avail[r]; left -= avail[r]; open_.remove(r)
    if left > 0:
        raise SystemExit(f"only {n - left} units available, {n} asked")
    return q


def main(mode, meta, clusters, prefix, n, seed, out, *tests):
    n, seed = int(n), int(seed)
    test = set()
    for t in tests:
        with open(t) as f:
            next(f)
            test.update(line.split("\t")[0].strip() for line in f if line.strip())
    rows = [r for r in csv.DictReader(open(meta), delimiter="\t")
            if r["asm_acc"].startswith("GCA_") and r["scientific_name"].startswith(prefix)]
    base = lambda p: p.split(".")[0] if p and p != "NULL" else ""
    pds = {r["gencoll_acc"]: base(r["PDS_acc"]) for r in csv.DictReader(open(clusters), delimiter="\t")}
    for r in rows:
        r["PDS_acc"] = pds.get(r["asm_acc"], "")
        r["region"] = region(r["geo_loc_name"])
    bad = {r["PDS_acc"] for r in rows if r["asm_acc"] in test} - {""}
    units = collections.defaultdict(list)
    for r in rows:
        if r["asm_acc"] in test or r["PDS_acc"] in bad or r["region"] is None:
            continue
        units[r["PDS_acc"] or r["asm_acc"]].append(r)
    rng = random.Random(seed)
    picked = []
    if mode == "north":
        keys = sorted(k for k, v in units.items() if any(r["region"] in NORTH for r in v))
        for k in sorted(rng.sample(keys, n)):
            picked.append(rng.choice(sorted((r for r in units[k] if r["region"] in NORTH), key=lambda r: r["asm_acc"])))
    else:
        regs = sorted(R) if mode == "world" else sorted(set(R) - NORTH)
        by = {g: sorted(k for k, v in units.items() if any(r["region"] == g for r in v)) for g in regs}
        q = quotas({g: len(by[g]) for g in regs}, n)
        used = set()
        for g in sorted(regs, key=lambda g: (len(by[g]), g)):
            keys = [k for k in by[g] if k not in used]
            take = min(q[g], len(keys))
            for k in sorted(rng.sample(keys, take)):
                used.add(k)
                picked.append(rng.choice(sorted((r for r in units[k] if r["region"] == g), key=lambda r: r["asm_acc"])))
        if len(picked) != n:
            raise SystemExit(f"drew {len(picked)}, wanted {n}")
    picked.sort(key=lambda r: r["asm_acc"])
    with open(out, "w") as w:
        w.write("asm_acc\tpds_acc\tregion\tscientific_name\tcollection_date\tgeo_loc_name\n")
        for r in picked:
            w.write("\t".join([r["asm_acc"], r["PDS_acc"] or "-", r["region"], r["scientific_name"],
                               r["collection_date"], r["geo_loc_name"]]) + "\n")
    c = collections.Counter(r["region"] for r in picked)
    print(f"{mode} units {len(units)} drawn {len(picked)} " + " ".join(f"{g}={c[g]}" for g in sorted(c)), file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:])
