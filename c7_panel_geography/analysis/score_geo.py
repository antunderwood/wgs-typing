"""Score the same pairs under site tables built from different panels.

Usage: python3 -I score_geo.py STUDY_TSV NCBI_PAIRS_TSV RECOMB_PAIRS_TSV ORGANISM METADATA_TSV OUT_PREFIX

STUDY_TSV: `sitetab study` output with tables labelled <sp>-<panel>-<date>.
NCBI_PAIRS_TSV, RECOMB_PAIRS_TSV: the cast repo's
analysis/discordance/results/species_ncbi_vs_cast_pairs.tsv and recomb_pairs.tsv.
METADATA_TSV: pd_fetch.py output, for the region of each test genome.
NCBI d (ncbi_d) is the comparator, not the truth.

Pair groups: recomb (recomb_pairs.tsv), clonal (NCBI d <= 20 and unfiltered
CAST d <= NCBI d + 3, not recomb), other. Pair origin: N when both genomes are
in Europe or USA/Canada, S when both have a country outside it, mixed, or
unknown when either has no usable country.

Writes OUT_PREFIX.summary.tsv: per panel and rule, recombinant pairs at 20 or
fewer, share of clonal SNPs kept, and calls against NCBI at 5, 10 and 20.
Writes OUT_PREFIX.flips.tsv: per rule, panel pair X/Y, threshold t, pair group
and origin: pairs scored, pairs whose call (d_stable <= t) differs, pairs
linked under X only and under Y only, and of each, how many NCBI links
(ncbi_d <= t). Also the share of pairs whose d_stable differs at all, and
of those, how many are larger under X.
"""
import collections, csv, itertools, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from regions import NORTH, region  # noqa: E402

T = (5, 10, 20)


def main(study, ncbi, recomb, org, meta, out):
    nc = {}
    for r in csv.DictReader(open(ncbi), delimiter="\t"):
        if r["organism"] == org:
            nc[f"{r['genome_a']}|{r['genome_b']}"] = int(r["ncbi_d"])
    rc = set()
    for r in csv.DictReader(open(recomb), delimiter="\t"):
        if r["organism"] == org:
            rc.add(f"{r['genome_a']}|{r['genome_b']}"); rc.add(f"{r['genome_b']}|{r['genome_a']}")
    reg = {r["asm_acc"]: region(r["geo_loc_name"]) for r in csv.DictReader(open(meta), delimiter="\t")}
    S = collections.defaultdict(dict)  # (rule, panel) -> pair -> row
    for r in csv.DictReader(open(study), delimiter="\t"):
        S[(r["rule"], r["table"].split("-")[1])][r["pair_id"]] = r

    def group(p, r):
        if p in rc:
            return "recomb"
        if nc[p] <= 20 and int(r["d"]) <= nc[p] + 3:
            return "clonal"
        return "other"

    def origin(p):
        g = [reg.get(a) for a in p.split("|")]
        if None in g:
            return "unknown"
        n = sum(x in NORTH for x in g)
        return "N" if n == 2 else "S" if n == 0 else "mixed"

    rules = sorted({k[0] for k in S}); panels = [p for p in ("north", "north2", "world", "south") if any(k[1] == p for k in S)]
    with open(out + ".summary.tsv", "w") as w:
        w.write("rule\tpanel\tpairs\trecomb_pairs\trecomb_le20\tclonal_snps\tclonal_retained\t"
                + "\t".join(f"t{t}_both\tt{t}_new\tt{t}_lost" for t in T) + "\n")
        for rule in rules:
            for pn in panels:
                rows = S[(rule, pn)]
                R = [r for p, r in rows.items() if group(p, r) == "recomb"]
                C = [r for p, r in rows.items() if group(p, r) == "clonal"]
                cs = sum(int(r["d"]) for r in C)
                v = [rule, pn, len(rows), len(R), sum(int(r["d_stable"]) <= 20 for r in R), cs,
                     f"{sum(int(r['d_stable']) for r in C) / cs:.4f}"]
                for t in T:
                    v += [sum(int(r["d_stable"]) <= t and nc[p] <= t for p, r in rows.items()),
                          sum(int(r["d_stable"]) <= t and nc[p] > t for p, r in rows.items()),
                          sum(int(r["d_stable"]) > t and nc[p] <= t for p, r in rows.items())]
                w.write("\t".join(map(str, v)) + "\n")
    with open(out + ".flips.tsv", "w") as w:
        w.write("rule\tx\ty\tt\tgroup\torigin\tpairs\td_differs\td_larger_in_x\tcall_differs\t"
                "linked_x_only\tlinked_x_only_ncbi_link\tlinked_y_only\tlinked_y_only_ncbi_link\n")
        for rule in rules:
            for x, y in itertools.combinations(panels, 2):
                X, Y = S[(rule, x)], S[(rule, y)]
                for t in T:
                    cells = collections.defaultdict(lambda: [0] * 8)
                    for p in sorted(X):
                        dx, dy = int(X[p]["d_stable"]), int(Y[p]["d_stable"])
                        for g in (group(p, X[p]), "all"):
                            for o in (origin(p), "all"):
                                c = cells[(g, o)]
                                c[0] += 1; c[1] += dx != dy; c[2] += dx > dy
                                lx, ly = dx <= t, dy <= t
                                c[3] += lx != ly
                                c[4] += lx and not ly; c[5] += lx and not ly and nc[p] <= t
                                c[6] += ly and not lx; c[7] += ly and not lx and nc[p] <= t
                    for (g, o), c in sorted(cells.items()):
                        w.write("\t".join(map(str, [rule, x, y, t, g, o] + c)) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
