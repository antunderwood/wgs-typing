"""Choose the PLSDB records that go into one plasmid site table, and the
complete genomes held out of it for validation.

Usage: python3 select_plasmids.py PLSDB_DIR RANK TAXON HOLDOUT_SPECIES N SEED
           TEST_BIOSAMPLES OUT_PREFIX [CHROM_N]

PLSDB_DIR: nuccore.csv, taxonomy.csv, assembly.csv, biosample.csv of PLSDB
2024_05_31_v2 (figshare 10.6084/m9.figshare.27252609.v2).
RANK, TAXON: keep plasmids whose host has TAXONOMY_<RANK> == TAXON (family or
genus, for example family Enterobacteriaceae).
HOLDOUT_SPECIES: draw N complete genomes of this species (PLSDB taxonomy, for
example Klebsiella_pneumoniae) with seed SEED; all their plasmids are left out.
TEST_BIOSAMPLES: one BioSample accession per line; plasmids from these
BioSamples are left out too, so no test isolate is classified with its own
plasmids.
Writes OUT_PREFIX.include (NUCCORE accessions, sorted), OUT_PREFIX.holdout.tsv
(assembly accession, BioSample), OUT_PREFIX.summary.tsv and
OUT_PREFIX.chrom_panel.tsv: up to CHROM_N other complete genomes of
HOLDOUT_SPECIES (seed SEED, GenBank accessions), whose chromosomes make the
table that is subtracted from the plasmid table.
"""
import csv
import random
import sys

csv.field_size_limit(1 << 30)


def main(d, rank, taxon, hold_sp, n, seed, test_bs, out, chrom_n="200"):
    tax = {r["TAXONOMY_UID"]: r for r in csv.DictReader(open(f"{d}/taxonomy.csv"))}
    bs_acc = {r["BIOSAMPLE_UID"]: r["BIOSAMPLE_ACC"] for r in csv.DictReader(open(f"{d}/biosample.csv"))}
    asm = {r["ASSEMBLY_UID"]: r for r in csv.DictReader(open(f"{d}/assembly.csv"))}
    tests = {l.strip() for l in open(test_bs) if l.strip()}
    recs = []
    for r in csv.DictReader(open(f"{d}/nuccore.csv")):
        t = tax.get(r["TAXONOMY_UID"], {})
        if t.get(f"TAXONOMY_{rank}") != taxon:
            continue
        a = asm.get(r["ASSEMBLY_UID"], {})
        recs.append((r["NUCCORE_ACC"], bs_acc.get(r["BIOSAMPLE_UID"], ""),
                     a.get("ASSEMBLY_ACC", ""), a.get("ASSEMBLY_Status", ""),
                     t.get("TAXONOMY_species", ""), int(r["NUCCORE_Length"])))
    cands = sorted({(a, b) for _, b, a, st, sp, _ in recs
                    if st == "Complete Genome" and sp == hold_sp and a and b and b not in tests})
    hold = sorted(random.Random(int(seed)).sample(cands, int(n)))
    hold_bs = {b for _, b in hold}
    keep, drop_test, drop_hold, bp = [], 0, 0, 0
    for acc, b, *_rest in recs:
        if b in tests:
            drop_test += 1
        elif b in hold_bs:
            drop_hold += 1
        else:
            keep.append(acc)
            bp += _rest[-1]
    with open(out + ".include", "w") as w:
        w.write("\n".join(sorted(keep)) + "\n")
    with open(out + ".holdout.tsv", "w") as w:
        w.write("assembly\tbiosample\n")
        for a, b in hold:
            w.write(f"{a}\t{b}\n")
    rest = [c for c in cands if c not in set(hold)]
    panel = sorted(random.Random(int(seed) + 1).sample(rest, min(int(chrom_n), len(rest))))
    with open(out + ".chrom_panel.tsv", "w") as w:
        w.write("asm_acc\n")
        for a, _ in panel:
            w.write(a.replace("GCF_", "GCA_") + "\n")
    with open(out + ".summary.tsv", "w") as w:
        w.write(f"rank\t{rank}\ntaxon\t{taxon}\nplasmids_in_taxon\t{len(recs)}\n"
                f"left_out_test_biosample\t{drop_test}\nleft_out_holdout\t{drop_hold}\n"
                f"kept\t{len(keep)}\nkept_bp\t{bp}\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
