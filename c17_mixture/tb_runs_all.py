"""Illumina paired runs for every TB genome in the NCBI PD pairs table (discordance study).
The first TB choice had no public short reads, so the triplet is chosen among genomes that have them.
Usage: python3 -I tb_runs_all.py > results/tb_runs_all.tsv"""
import csv, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_runs import ROOT, biosample, run_of
g = set()
for r in csv.DictReader(open(ROOT / "analysis/discordance/results/Mycobacterium_tuberculosis.pd_pairs.tsv"), delimiter="\t"):
    g.update((r["genome_a"], r["genome_b"]))
print("asm_acc\tbiosample\trun\tbase_count")
for a in sorted(g):
    bs = biosample(a); run, bc = run_of(bs) if bs else (None, None)
    print(f"{a}\t{bs}\t{run}\t{bc}", flush=True)
