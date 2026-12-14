"""SPEC 7.2 per-base mask, agreement rule (record 0007), with reasons.
Same rule as analysis/nanopore/scripts/mask.py (agreement output): a base becomes N if
depth < 10 or fewer than 90% of covering reads carry the assembly base. Depth counts matches,
mismatches and deletions. Reads samtools mpileup on stdin.
Usage: mask_stats.py assembly.fa masked_out.fa stats_out.tsv
stats: positions, masked, masked_depth (depth<10), masked_agree (depth>=10, agreement<0.90),
mean_depth_all, mean_depth_resolved, median_depth_all, frac_depth_lt10, frac_depth_lt20"""
import re, sys
MIN_DEPTH, MIN_FRAC = 10, 0.90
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
hist = {}
sum_all = sum_res = n_res = 0
for line in sys.stdin:
    ctg, pos, ref, dp, bases = line.split("\t")[:5]
    b = clean(bases) if dp != "0" else ""
    n = len(b); total += 1; sum_all += n
    hist[n] = hist.get(n, 0) + 1
    if n < MIN_DEPTH:
        seqs[ctg][int(pos) - 1] = ord("N"); m_depth += 1; continue
    ref_n = b.count(".") + b.count(",")
    if ref_n / n < MIN_FRAC:
        seqs[ctg][int(pos) - 1] = ord("N"); m_agree += 1; continue
    sum_res += n; n_res += 1
with open(sys.argv[2], "w") as fh:
    for k in order:
        fh.write(">" + k + "\n"); s = seqs[k].decode()
        for i in range(0, len(s), 80): fh.write(s[i:i + 80] + "\n")
def median(h, tot):
    c = 0
    for k in sorted(h):
        c += h[k]
        if c * 2 >= tot: return k
    return 0
lt = lambda t: sum(v for k, v in hist.items() if k < t) / max(total, 1)
st = dict(positions=total, masked=m_depth + m_agree, masked_depth=m_depth, masked_agree=m_agree,
          mean_depth_all=round(sum_all / max(total, 1), 2), mean_depth_resolved=round(sum_res / max(n_res, 1), 2),
          median_depth_all=median(hist, total), frac_depth_lt10=round(lt(10), 6), frac_depth_lt20=round(lt(20), 6))
with open(sys.argv[3], "w") as fh:
    for k, v in st.items(): fh.write(f"{k}\t{v}\n")
