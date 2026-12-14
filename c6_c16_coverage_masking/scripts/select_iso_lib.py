"""Shared by select_iso.py and topup.py: eligibility rule and TSV reader."""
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
