"""Per-base mask tiers for candidate C19. Reads `samtools mpileup -a -B -q 1 -Q 0 -d 0` on stdin.

Tier of each assembly base (depth counts A, C, G, T and deletions '*', as in cast's
analysis/nanopore/scripts/mask.py):
  0  depth >= 10 and >= 90% of reads carry the assembly base (passes the SPEC 7.2 agreement mask)
  1  depth >= 10 and >= 50% of reads carry the assembly base (fails 7.2, passes the majority rule)
  2  anything else (depth < 10, or the assembly base is carried by < 50% of reads)

Writes:
  argv[2]  masked FASTA under the SPEC 7.2 agreement rule (tier != 0 -> N); byte-identical to
           mask.py's agreement output
  argv[3]  tier FASTA: same contigs and line layout, one digit per base
  argv[4]  TSV (gzip) of every base with tier != 0: contig, pos (1-based), depth, ref, del, tier
stderr: positions, tier1, tier2
Usage: samtools mpileup ... | python3 -I mask_tiers.py assembly.fa strict.fa tiers.fa masked.tsv.gz
"""
import gzip, re, sys
MIN_DEPTH, STRICT, MAJORITY = 10, 0.90, 0.50
STRIP = re.compile(r"\^.|\$")
INDEL = re.compile(r"[+-](\d+)")


def clean(s):
    s = STRIP.sub("", s)
    out, i = [], 0
    for m in INDEL.finditer(s):
        out.append(s[i:m.start()]); i = m.end() + int(m.group(1))
    out.append(s[i:])
    return "".join(out)


def main(asm, strict_out, tier_out, tsv_out):
    seqs, order, cur = {}, [], None
    for line in open(asm):
        if line.startswith(">"):
            cur = line[1:].split()[0]; order.append(cur); seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
    seqs = {k: bytearray("".join(v).upper(), "ascii") for k, v in seqs.items()}
    # Every base starts as tier 2; mpileup -a reports every position, so each is overwritten.
    tiers = {k: bytearray(b"2" * len(v)) for k, v in seqs.items()}
    n1 = n2 = total = 0
    tsv = gzip.open(tsv_out, "wt", compresslevel=6)
    tsv.write("contig\tpos\tdepth\tref\tdel\ttier\n")
    for line in sys.stdin:
        ctg, pos, ref, dp, bases = line.split("\t")[:5]
        b = clean(bases) if dp != "0" else ""
        n = len(b); total += 1
        ref_n = b.count(".") + b.count(",")
        t = 2
        if n >= MIN_DEPTH:
            if ref_n / n >= STRICT:
                t = 0
            elif ref_n / n >= MAJORITY:
                t = 1
        tiers[ctg][int(pos) - 1] = ord("0") + t
        if t:
            n1 += t == 1; n2 += t == 2
            tsv.write(f"{ctg}\t{pos}\t{n}\t{ref_n}\t{b.count('*')}\t{t}\n")
    tsv.close()
    for k in order:
        s, t = seqs[k], tiers[k]
        for i in range(len(s)):
            if t[i] != ord("0"):
                s[i] = ord("N")
    for path, d in ((strict_out, seqs), (tier_out, tiers)):
        with open(path, "w") as fh:
            for k in order:
                fh.write(">" + k + "\n")
                s = d[k].decode()
                for i in range(0, len(s), 80):
                    fh.write(s[i:i + 80] + "\n")
    sys.stderr.write(f"positions\t{total}\ntier1\t{n1}\ntier2\t{n2}\n")


if __name__ == "__main__":
    main(*sys.argv[1:5])
