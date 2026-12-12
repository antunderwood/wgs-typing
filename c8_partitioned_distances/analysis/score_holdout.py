"""Score the contig classifier on shredded held-out complete genomes.

Usage: python3 score_holdout.py OUT.tsv SPECIES:SPLIT_DIR:TRUTH_DIR:ACC_LIST[:PIECES] ...

For each genome and piece length, compares SPLIT_DIR/<acc>.<piece>.contigs.tsv
(the classes partdist split gave) with TRUTH_DIR/<acc>.<piece>.truth.tsv, in
profile sites. Writes per genome rows and a pooled row per species and piece:
plasmid_recall = plasmid-replicon sites classed plasmid / plasmid-replicon sites;
chrom_false = chromosomal sites classed plasmid / chromosomal sites.
"""
import sys


def read(path, skip_hash=True):
    rows = [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("#")]
    return rows[1:]


def main(out, *specs):
    lines = ["species\tgenome\tpiece_bp\tplasmid_sites\tplasmid_called\tchrom_sites\tchrom_called_plasmid\tplasmid_recall\tchrom_false"]
    for spec in specs:
        sp, sd, td, lst, *rest = spec.split(":")
        pieces = rest[0].split(",") if rest else ["0", "50000", "10000"]
        accs = [l.strip() for l in open(lst) if l.strip() and l.strip() != "asm_acc"]
        for pc in pieces:
            tot = [0, 0, 0, 0]
            for acc in accs:
                truth = {int(r[0]): r[1] for r in read(f"{td}/{acc}.{pc}.truth.tsv")}
                ps = pc_ = cs = cc = 0
                for r in read(f"{sd}/{acc}.{pc}.contigs.tsv"):
                    c, sites, cls = int(r[0]), int(r[1]), r[3]
                    if truth[c] == "plasmid":
                        ps += sites
                        pc_ += sites if cls == "plasmid" else 0
                    else:
                        cs += sites
                        cc += sites if cls == "plasmid" else 0
                for i, v in enumerate((ps, pc_, cs, cc)):
                    tot[i] += v
                lines.append(f"{sp}\t{acc}\t{pc}\t{ps}\t{pc_}\t{cs}\t{cc}\t{pc_ / ps if ps else float('nan'):.4f}\t{cc / cs:.5f}")
            ps, pc_, cs, cc = tot
            lines.append(f"{sp}\tALL\t{pc}\t{ps}\t{pc_}\t{cs}\t{cc}\t{pc_ / ps:.4f}\t{cc / cs:.5f}")
    open(out, "w").write("\n".join(lines) + "\n")
    print("\n".join(l for l in lines if "\tALL\t" in l or l.startswith("species")))


if __name__ == "__main__":
    main(*sys.argv[1:])
