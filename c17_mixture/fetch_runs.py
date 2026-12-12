"""Map each chosen assembly to its own Illumina paired run (NCBI assembly -> BioSample -> ENA read_run).

Writes samples.tsv: species, role, asm_acc, biosample, run, base_count. Roles: major, minor,
rel_major (PD SNP distance to major <= 15), rel_minor, control (background genomes of the
exclusion study, first 4 with a usable run). Usage: python3 -I fetch_runs.py > samples.tsv
"""
import csv, json, sys, time, urllib.request
from pathlib import Path

import os
ROOT = Path(os.environ.get("CAST_ROOT", "/home/user/cast"))  # antunderwood/cast checkout (prior work, read only)
SETS = {  # species: (major, minor, PD tag, exclusion-study genome table)
    "tb": ("Mycobacterium_tuberculosis", "GCA_000649755.1", "GCA_000650775.1"),  # first choice (GCA_061373955.1) had no public short reads; re-picked from results/tb_runs_all.tsv
    "saur": ("Staphylococcus_aureus", "GCA_027189425.1", "GCA_027189545.1"),
    "kleb": ("Klebsiella", "GCA_059408085.1", "GCA_060407235.1"),
}
N_CONTROL = 4

def get(url):
    for i in range(5):
        try:
            return urllib.request.urlopen(url, timeout=60).read().decode()
        except Exception:
            time.sleep(3 * (i + 1))
    raise RuntimeError(url)

def biosample(acc):
    ids = json.loads(get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=assembly&term={acc}&retmode=json"))["esearchresult"]["idlist"]
    if not ids:
        return None
    s = json.loads(get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=assembly&id={ids[0]}&retmode=json"))
    time.sleep(0.4)
    return s["result"][ids[0]]["biosampleaccn"]

def run_of(bs):
    t = get(f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={bs}&result=read_run"
            "&fields=run_accession,instrument_platform,library_layout,base_count&format=tsv")
    rows = [r for r in csv.DictReader(t.splitlines(), delimiter="\t")
            if r["instrument_platform"] == "ILLUMINA" and r["library_layout"] == "PAIRED" and r["base_count"]]
    rows.sort(key=lambda r: (-int(r["base_count"]), r["run_accession"]))
    return (rows[0]["run_accession"], rows[0]["base_count"]) if rows else (None, None)

def main():
    print("species\trole\tasm_acc\tbiosample\trun\tbase_count")
    for sp, (pd, M, m) in SETS.items():
        pairs = list(csv.DictReader(open(ROOT / f"analysis/discordance/results/{pd}.pd_pairs.tsv"), delimiter="\t"))
        dist = {}
        for r in pairs:
            dist[(r["genome_a"], r["genome_b"])] = dist[(r["genome_b"], r["genome_a"])] = int(r["delta_positions_unambiguous"])
        rel = lambda x: sorted(g for (a, g), v in dist.items() if a == x and v <= 15 and g not in (M, m))
        want = [("major", M), ("minor", m)] + [("rel_major", g) for g in rel(M)] + [("rel_minor", g) for g in rel(m)]
        bg = [r["asm_acc"] for r in csv.DictReader(open(ROOT / f"analysis/m4_exclusion_species/results/{sp}.genomes.tsv"), delimiter="\t")
              if r["role"] == "background"]
        for role, acc in want:
            bs = biosample(acc); run, bc = run_of(bs) if bs else (None, None)
            print(f"{sp}\t{role}\t{acc}\t{bs}\t{run}\t{bc}", flush=True)
        k = 0
        for acc in bg:
            if k == N_CONTROL:
                break
            bs = biosample(acc); run, bc = run_of(bs) if bs else (None, None)
            if run:
                print(f"{sp}\tcontrol\t{acc}\t{bs}\t{run}\t{bc}", flush=True); k += 1

if __name__ == "__main__":
    main()
