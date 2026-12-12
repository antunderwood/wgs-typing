"""Three-state sites: positions the mask removed because the reads carry two or more alleles.

A position is an ambiguous site when: depth >= 10, it failed the 90% agreement rule, at least two
of A, C, G, T are each carried by >= 2 reads and >= 5% of reads (the allele set S), and all 30
flank bases are unmasked A, C, G or T. Its site identifier is the one CAST would give it: we
write a copy of the masked assembly with the position set to S's most common base, profile it
with `cast profile`, and keep only the sites whose (contig, offset) is an eligible position, so the
single-copy filter and canonicalisation are cast's own. The other alleles of S are mapped to the
same strand. Output TSV: site, alleles (canonical bases), fractions (same order), depth.
Usage: python3 -I ambig_sites.py masked.fa alleles.tsv CAST_BIN out.amb.tsv
"""
import csv, os, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import castp

F, MIN_READS, MIN_FRAC = 15, 2, 0.05
CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
BASES = "ACGT"

def main(fa, tsv, cast, out):
    order, seqs, cur = [], {}, None
    for line in open(fa):
        if line.startswith(">"):
            cur = line[1:].split()[0]; order.append(cur); seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
    seqs = {k: bytearray("".join(v), "ascii") for k, v in seqs.items()}
    idx = {c: i for i, c in enumerate(order)}
    elig = {}
    for r in csv.DictReader(open(tsv), delimiter="\t"):
        if r["masked"] != "1":
            continue
        dp = int(r["depth"]); s = seqs[r["contig"]]; p = int(r["pos"]) - 1
        S = sorted(((int(r[b]), b) for b in BASES if int(r[b]) >= MIN_READS and int(r[b]) / dp >= MIN_FRAC), reverse=True)
        if len(S) < 2 or p < F or p + F >= len(s):
            continue
        fl = s[p - F:p] + s[p + 1:p + F + 1]
        if any(c not in b"ACGT" for c in fl):
            continue
        elig[(idx[r["contig"]], p)] = ([b for _, b in S], [c / dp for c, _ in S], dp)
    for (ci, p), (S, _, _) in elig.items():
        seqs[order[ci]][p] = ord(S[0])
    with tempfile.TemporaryDirectory() as td:
        v = os.path.join(td, "v.fa")
        with open(v, "w") as fh:
            for k in order:
                fh.write(f">{k}\n{seqs[k].decode()}\n")
        subprocess.run([cast, "profile", v, "-o", os.path.join(td, "v.castp")], check=True, stdout=subprocess.DEVNULL)
        _, _, rows = castp.read(os.path.join(td, "v.castp"), positions=True)
    comp = {0: 3, 1: 2, 2: 1, 3: 0}
    n = 0
    with open(out, "w") as fh:
        fh.write("site\talleles\tfractions\tdepth\n")
        for site, allele, ci, off in rows:
            e = elig.get((ci, off))
            if e is None:
                continue
            S, fr, dp = e
            fwd = allele == CODE[S[0]]
            al = "".join(b if fwd else BASES[comp[CODE[b]]] for b in S)
            fh.write(f"{site}\t{al}\t{','.join(f'{x:.3f}' for x in fr)}\t{dp}\n"); n += 1
    sys.stderr.write(f"eligible_positions\t{len(elig)}\nambiguous_sites\t{n}\n")

if __name__ == "__main__":
    main(*sys.argv[1:5])
