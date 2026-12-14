"""Draw isolates with paired Illumina reads inside NCBI Pathogen Detection SNP clusters.
Usage: select_iso.py SPECIES METADATA_URL CLUSTERS_URL OUT.tsv
Rule: keep metadata rows of the species (MATCH) with Platform ILLUMINA and an SRR/ERR/DRR Run;
clusters (PDS) with at least PER kept members; draw N_CLUSTERS of them (sorted, random.Random(SEED)),
in draw order (cluster_rank), then PER members of each (sorted by run, random draw). Writes run, target_acc, pds_acc, asm_acc."""
import csv, io, random, sys, urllib.request
SEED, N_CLUSTERS, PER = 20261212, 4, 6
MATCH = {
    "tb": lambda r: r["scientific_name"].startswith("Mycobacterium tuberculosis") and "variant" not in r["scientific_name"],
    "kleb": lambda r: r["scientific_name"].startswith("Klebsiella pneumoniae"),
    "ecoli": lambda r: r["scientific_name"].startswith("Escherichia coli"),
    "saur": lambda r: r["scientific_name"].startswith("Staphylococcus aureus"),
    "pneu": lambda r: r["scientific_name"].startswith("Streptococcus pneumoniae"),
    "campy": lambda r: r["scientific_name"].startswith("Campylobacter jejuni"),
    "salm": lambda r: "serotype=Enteritidis" in r.get("computed_types", ""),
}
def rows(url):
    with urllib.request.urlopen(url) as r:
        t = io.TextIOWrapper(r, encoding="utf-8", errors="replace")
        h = t.readline().rstrip("\n").lstrip("#").split("\t")
        for line in t:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(h): yield dict(zip(h, f))
sp, meta, clus, out = sys.argv[1:5]
keep = {}
for r in rows(meta):
    run = r.get("Run", "")
    if r.get("Platform") == "ILLUMINA" and run[:3] in ("SRR", "ERR", "DRR") and "," not in run and MATCH[sp](r):
        keep[r["target_acc"]] = (run, r.get("asm_acc", "NULL"))
mem = {}
for r in rows(clus):
    if r["target_acc"] in keep: mem.setdefault(r["PDS_acc"], []).append(r["target_acc"])
ok = sorted(p for p, m in mem.items() if len(m) >= PER)
rng = random.Random(SEED)
pick = rng.sample(ok, min(N_CLUSTERS, len(ok)))
with open(out, "w") as fo:
    fo.write("sample\trun\ttarget_acc\tpds_acc\tasm_acc\tcluster_rank\n")
    for k, p in enumerate(pick):
        for t in sorted(rng.sample(sorted(mem[p]), PER)):
            run, asm = keep[t]; fo.write(f"{sp}_{run}\t{run}\t{t}\t{p}\t{asm}\t{k + 1}\n")
print(sp, "eligible clusters", len(ok), "drawn", len(pick), file=sys.stderr)
