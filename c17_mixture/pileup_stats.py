"""Per-base mask (CAST SPEC 7.2, assembly-agreement rule) plus the allele counts the mask throws away.

Reads `samtools mpileup -a -B -q 1 -Q 0 -d 0` on stdin. Same rule as cast's
analysis/nanopore/scripts/mask.py: a base becomes N if depth < 10 or fewer than 90% of the
reads that cover it carry the assembly base. Depth counts A, C, G, T and deletions ('*').

Writes:
  argv[2]  masked FASTA (identical to mask.py's agreement output; checked by test_pileup_stats.sh)
  argv[3]  TSV of every position with depth >= 10 whose second most common allele has >= 2 reads,
           whether it passed the mask or not: contig, pos (1-based), asm base, depth, A, C, G, T, del, masked
stderr: positions, masked, masked_depth (depth < 10), masked_agreement (depth >= 10 but < 90% agree)
Usage: samtools mpileup ... | python3 -I pileup_stats.py assembly.fa masked.fa alleles.tsv
"""
import re, sys
MIN_DEPTH, MIN_AGREE = 10, 0.90
STRIP = re.compile(r"\^.|\$")
INDEL = re.compile(r"[+-](\d+)")

def clean(s):
    s = STRIP.sub("", s)
    out, i = [], 0
    for m in INDEL.finditer(s):
        out.append(s[i:m.start()]); i = m.end() + int(m.group(1))
    out.append(s[i:])
    return "".join(out)

seqs, order, cur = {}, [], None
for line in open(sys.argv[1]):
    if line.startswith(">"):
        cur = line[1:].split()[0]; order.append(cur); seqs[cur] = []
    else:
        seqs[cur].append(line.strip())
seqs = {k: bytearray("".join(v).upper(), "ascii") for k, v in seqs.items()}
total = m_depth = m_agree = 0
out = open(sys.argv[3], "w")
out.write("contig\tpos\tasm\tdepth\tA\tC\tG\tT\tdel\tmasked\n")
for line in sys.stdin:
    ctg, pos, ref, dp, bases = line.split("\t")[:5]
    b = clean(bases) if dp != "0" else ""
    n = len(b); total += 1
    if n < MIN_DEPTH:
        seqs[ctg][int(pos) - 1] = ord("N"); m_depth += 1
        continue
    ref = ref.upper()
    ref_n = b.count(".") + b.count(",")
    cnt = {c: b.count(c) + b.count(c.lower()) for c in "ACGT"}
    if ref in cnt:
        cnt[ref] += ref_n
    dl = b.count("*")
    masked = ref_n / n < MIN_AGREE
    if masked:
        seqs[ctg][int(pos) - 1] = ord("N"); m_agree += 1
    srt = sorted(list(cnt.values()) + [dl], reverse=True)
    if srt[1] >= 2:
        out.write(f"{ctg}\t{pos}\t{ref}\t{n}\t{cnt['A']}\t{cnt['C']}\t{cnt['G']}\t{cnt['T']}\t{dl}\t{int(masked)}\n")
with open(sys.argv[2], "w") as fh:
    for k in order:
        fh.write(">" + k + "\n")
        s = seqs[k].decode()
        for i in range(0, len(s), 80):
            fh.write(s[i:i + 80] + "\n")
sys.stderr.write(f"positions\t{total}\nmasked\t{m_depth + m_agree}\nmasked_depth\t{m_depth}\nmasked_agreement\t{m_agree}\n")
