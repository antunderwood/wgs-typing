"""Top up one cluster of a selection after twins were removed.
Usage: topup.py SPECIES METADATA_URL CLUSTERS_URL SEL.tsv PDS_ACC N
Same eligibility rule as select_iso.py. Draws N members of PDS_ACC not already in SEL.tsv
(sorted, random.Random(SEED + 1)) and prints them as SEL.tsv rows with that cluster's rank."""
import csv, random, sys
sys.path.insert(0, __import__("os").path.dirname(__file__))
from select_iso_lib import rows, MATCH
sp, meta, clus, sel, pds, n = sys.argv[1:7]
cur = list(csv.DictReader(open(sel), delimiter="\t"))
have = {r["target_acc"] for r in cur}; rank = next(r["cluster_rank"] for r in cur if r["pds_acc"] == pds)
keep = {}
for r in rows(meta):
    run = r.get("Run", "")
    if r.get("Platform") == "ILLUMINA" and run[:3] in ("SRR", "ERR", "DRR") and "," not in run and MATCH[sp](r):
        keep[r["target_acc"]] = (run, r.get("asm_acc", "NULL"))
mem = sorted(r["target_acc"] for r in rows(clus) if r["PDS_acc"] == pds and r["target_acc"] in keep and r["target_acc"] not in have)
print(f"{sp} {pds}: {len(mem)} further eligible members", file=sys.stderr)
for t in sorted(random.Random(20261212 + 1).sample(mem, min(int(n), len(mem)))):
    run, asm = keep[t]; print(f"{sp}_{run}\t{run}\t{t}\t{pds}\t{asm}\t{rank}")
