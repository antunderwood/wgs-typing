"""Draw 200 genomes of one species for the mutation set study (candidates C1, C10).

Usage: python3 -I select_genomes.py SPECIES METADATA.tsv CLUSTERS.tsv OUT.tsv

Same rule as ../m4_exclusion_species/select_genomes.py, with a new seed and
sizes chosen to give 200 genomes with close pairs:
1. Keep metadata rows with a GCA assembly whose species matches SPECIES.
2. Draw N_CLUSTERS Pathogen Detection SNP clusters (PDS) with at least
   MIN_SIZE kept assemblies, sorted by accession, with random.Random(SEED),
   and up to PER_CLUSTER assemblies from each.
3. Fill to N_TOTAL with background assemblies not in a drawn cluster.
Writes OUT.tsv: asm_acc, pds_acc (or "-"), role, sorted by asm_acc.
Salmonella is the whole species here (not Enteritidis alone, as in m4), and
E. coli excludes Shigella.
"""
import csv
import random
import sys

SEED = 20261212
MIN_SIZE = 8
N_CLUSTERS = 20
PER_CLUSTER = 8
N_TOTAL = 200

MATCH = {
    "tb": lambda r: r["scientific_name"].startswith("Mycobacterium tuberculosis")
    and "variant" not in r["scientific_name"] and "bovis" not in r["scientific_name"],
    "kleb": lambda r: r["scientific_name"].startswith("Klebsiella pneumoniae"),
    "ecoli": lambda r: r["scientific_name"].startswith("Escherichia coli"),
    "saur": lambda r: r["scientific_name"].startswith("Staphylococcus aureus"),
    "campy": lambda r: r["scientific_name"].startswith("Campylobacter jejuni"),
    "salm": lambda r: r["scientific_name"].startswith("Salmonella enterica"),
    "pneu": lambda r: r["scientific_name"].startswith("Streptococcus pneumoniae"),
}


def main(sp, meta, clusters, out):
    keep = set()
    for r in csv.DictReader(open(meta), delimiter="\t"):
        if r["asm_acc"].startswith("GCA_") and MATCH[sp](r):
            keep.add(r["asm_acc"])
    members = {}
    for r in csv.DictReader(open(clusters), delimiter="\t"):
        a = r["gencoll_acc"]
        if a in keep:
            members.setdefault(r["PDS_acc"], set()).add(a)
    big = sorted(p for p, m in members.items() if len(m) >= MIN_SIZE)
    rng = random.Random(SEED)
    chosen = rng.sample(big, N_CLUSTERS)
    rows, used = [], set()
    for p in sorted(chosen):
        m = sorted(members[p])
        for a in rng.sample(m, min(PER_CLUSTER, len(m))):
            rows.append((a, p, "cluster"))
        used |= set(m)
    pool = sorted(keep - used)
    for a in rng.sample(pool, N_TOTAL - len(rows)):
        rows.append((a, "-", "background"))
    with open(out, "w") as w:
        w.write("asm_acc\tpds_acc\trole\n")
        for r in sorted(rows):
            w.write("\t".join(r) + "\n")
    print(f"{sp}: kept {len(keep)}, clusters >= {MIN_SIZE}: {len(big)}, drawn {len(rows)}",
          file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:])
