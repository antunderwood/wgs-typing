"""Stream an NCBI PD metadata TSV (URL) and keep asm_acc, Run, Platform, PDS_acc, total_bases? for given GCAs.
Usage: pd_runs.py URL gca_list out.tsv"""
import sys, urllib.request, io
url, gl, out = sys.argv[1:4]
want = set(l.strip() for l in open(gl) if l.strip())
cols = ["asm_acc", "Run", "Platform", "PDS_acc", "asm_stats_length_bp", "asm_stats_n50", "asm_stats_contig_n50", "assembly_method", "sra_center"]
with urllib.request.urlopen(url) as r, open(out, "w") as fo:
    t = io.TextIOWrapper(r, encoding="utf-8", errors="replace")
    h = t.readline().rstrip("\n").lstrip("#").split("\t")
    idx = {c: h.index(c) for c in cols if c in h}
    fo.write("\t".join(c for c in cols if c in idx) + "\n")
    for line in t:
        f = line.rstrip("\n").split("\t")
        if len(f) <= idx["asm_acc"] or f[idx["asm_acc"]] not in want: continue
        fo.write("\t".join(f[idx[c]] for c in cols if c in idx) + "\n")
