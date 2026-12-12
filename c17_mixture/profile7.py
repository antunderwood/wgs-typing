"""Profile in the record 0007 order (CAST SPEC 2.3): the single-copy filter runs on the UNMASKED
assembly, then the mask removes every site whose 31-base window holds a masked base.

`cast profile` on a masked FASTA (as cast's mask_one.sh does) counts copies after masking, so a
repeat with one masked copy can pass as single-copy. This script profiles the raw assembly with
`cast profile` and drops sites by window, so the single-copy decision is cast's own on the raw
assembly. Also writes the eligible ambiguous sites (three-state) in the same order:
a masked middle base whose site is single-copy in the raw assembly, all 30 flank bases unmasked,
depth >= 10, and >= 2 of A, C, G, T each with >= 2 reads and >= 5% of reads.
Usage: python3 -I profile7.py raw.fa masked.fa alleles.tsv CAST_BIN out.castp out.amb.tsv
"""
import csv, os, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import castp
F = 15; BASES = "ACGT"; CODE = {b: i for i, b in enumerate(BASES)}

def fasta(p):
    order, s, cur = [], {}, None
    for line in open(p):
        if line.startswith(">"):
            cur = line[1:].split()[0]; order.append(cur); s[cur] = []
        else:
            s[cur].append(line.strip())
    return order, {k: "".join(v).upper() for k, v in s.items()}

def main(raw, masked, alleles, cast, out, amb_out):
    order, ms = fasta(masked)
    with tempfile.TemporaryDirectory() as td:
        rp = os.path.join(td, "raw.castp")
        subprocess.run([cast, "profile", raw, "-o", rp], check=True, stdout=subprocess.DEVNULL)
        _, _, rows = castp.read(rp, positions=True)
        # prefix sums of masked bases per contig
        pref = []
        for k in order:
            acc = [0]; t = 0
            for c in ms[k]:
                t += c not in "ACGT"; acc.append(t)
            pref.append(acc)
        keep = [r for r in rows if pref[r[2]][r[3] + F + 1] - pref[r[2]][r[3] - F] == 0]
        castp.write_like(rp, out, keep)
        bypos = {(c, o): (s, a) for s, a, c, o in rows}
    idx = {k: i for i, k in enumerate(order)}
    comp = {0: 3, 1: 2, 2: 1, 3: 0}; n = 0; res = []
    for r in csv.DictReader(open(alleles), delimiter="\t"):
        if r["masked"] != "1":
            continue
        ci = idx[r["contig"]]; p = int(r["pos"]) - 1; dp = int(r["depth"])
        hit = bypos.get((ci, p))
        if hit is None or r["asm"] not in CODE:
            continue
        if (pref[ci][p + F + 1] - pref[ci][p - F]) != 1:  # only the middle base may be masked
            continue
        S = sorted(((int(r[b]), b) for b in BASES if int(r[b]) >= 2 and int(r[b]) / dp >= 0.05), reverse=True)
        if len(S) < 2:
            continue
        site, al = hit; fwd = al == CODE[r["asm"]]
        res.append((site, "".join(b if fwd else BASES[comp[CODE[b]]] for _, b in S), ",".join(f"{c / dp:.3f}" for c, _ in S), dp))
    res.sort()
    with open(amb_out, "w") as fh:
        fh.write("site\talleles\tfractions\tdepth\n")
        for x in res:
            fh.write("\t".join(map(str, x)) + "\n")
    sys.stderr.write(f"r7_sites\t{len(keep)}\nr7_raw_sites\t{len(rows)}\nr7_ambiguous_sites\t{len(res)}\n")

if __name__ == "__main__":
    main(*sys.argv[1:7])
