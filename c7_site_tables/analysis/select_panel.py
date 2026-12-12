"""Draw a site-table build panel that is disjoint from the test genomes (C7).

Usage: python3 -I select_panel.py METADATA_TSV CLUSTER_LIST_TSV SPECIES_PREFIX N SEED OUT_TSV TEST_GENOMES_TSV...

METADATA_TSV: pd_fetch.py output (../m4_exclusion_species/pd_fetch.py).
CLUSTER_LIST_TSV: latest_snps/Clusters/<PDG>.reference_target.cluster_list.tsv
(the metadata PDS_acc column is mostly empty; this list is used instead).
SPECIES_PREFIX: kept when scientific_name starts with it (for example
"Campylobacter jejuni").
TEST_GENOMES_TSV: genome lists of the test sets (first column asm_acc, with header).

Rules:
1. Keep GCA assemblies of the species.
2. Drop every test genome, and every genome whose SNP cluster (PDS, version
   ignored) holds a test genome. So no panel genome is in an NCBI SNP cluster
   with any test genome.
3. A unit is one SNP cluster or one unclustered genome. Draw N units at random
   (seed SEED), then one genome at random from each drawn cluster. One genome
   per cluster keeps a single outbreak from dominating the allele counts.
Output: asm_acc, pds_acc (or -), scientific_name, collection_date, geo_loc_name,
sorted by accession.
"""
import csv, random, sys


def main(meta, clusters, prefix, n, seed, out, *tests):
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
    bad_pds = {base(r["PDS_acc"]) for r in rows if r["asm_acc"] in test} - {""}
    units = {}
    for r in rows:
        if r["asm_acc"] in test or base(r["PDS_acc"]) in bad_pds:
            continue
        key = base(r["PDS_acc"]) or r["asm_acc"]
        units.setdefault(key, []).append(r)
    rng = random.Random(seed)
    keys = sorted(units)
    drawn = rng.sample(keys, n)
    picked = []
    for k in sorted(drawn):
        members = sorted(units[k], key=lambda r: r["asm_acc"])
        picked.append(rng.choice(members))
    picked.sort(key=lambda r: r["asm_acc"])
    with open(out, "w") as w:
        w.write("asm_acc\tpds_acc\tscientific_name\tcollection_date\tgeo_loc_name\n")
        for r in picked:
            w.write("\t".join([r["asm_acc"], base(r["PDS_acc"]) or "-", r["scientific_name"],
                               r["collection_date"], r["geo_loc_name"]]) + "\n")
    print(f"species rows {len(rows)} test genomes {len(test)} excluded clusters {len(bad_pds)} "
          f"units {len(keys)} drawn {len(picked)}", file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:])
