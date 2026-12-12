"""C17 analysis: mixture statistic, detection, distance distortion, three-state distance.

Usage: python3 -I analyse.py WORK  (writes results/*.tsv; CAST_BIN overrides the cast binary)

Detection rule, fixed on 2026-12-12 before any mixture result was looked at:
  candidate site = depth >= 10, the two most common of A, C, G, T hold >= 95% of reads, and the
  second holds >= 3 reads with fraction q in [0.05, 0.45].
  Two versions: "mask" counts only candidates the mask removed (what the published mask alone
  shows); "pileup" counts all candidates (needs the lab's own pileup).
  A sample is flagged when its count exceeds 3 times the median count of the OTHER unmixed
  samples of its species and exceeds that median by at least 10.
Three-state distance, for profiles A and B with ambiguous-site tables (ambig_sites.py):
  d, n           as CAST (fixed against fixed), unfiltered
  n_compatible   site fixed in one, ambiguous in the other, fixed allele in the allele set
  n_incompatible site fixed in one, ambiguous in the other, fixed allele not in the set
  n_both_amb     ambiguous in both
  n_compat_minor the subset of n_compatible where the fixed allele is NOT the ambiguous site's
                 majority allele (added after the first TB result showed that n_compatible is
                 dominated by noise sites where the fixed allele is the majority allele)
  d_high = d + n_compat_minor
"""
import csv, gzip, os, statistics, subprocess, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import castp

HERE = Path(__file__).resolve().parent
CAST = os.environ.get("CAST_BIN", "/home/user/cast/target/release/cast")
BASES = "ACGT"
BINS = [i / 100 for i in range(0, 51, 5)]
# PROFILE=r7 uses the record 0007 profiles (profile7.py); default "masked" is cast profile on the masked FASTA
V = os.environ.get("PROFILE", "masked"); EXT = ".r7" if V == "r7" else ""

def samples(out):
    s = {}
    for r in csv.DictReader(open(HERE / "samples.tsv"), delimiter="\t"):
        name = f"{r['species']}_{r['role']}_{r['asm_acc']}"
        if (out / f"{name}.amb.tsv").exists():
            s[name] = (r["species"], r["role"], r["asm_acc"])
    for sp in ("tb", "saur", "kleb"):
        for f in ("0.05", "0.10", "0.20", "0.40"):
            name = f"{sp}_mix_f{f}"
            if (out / f"{name}.amb.tsv").exists():
                s[name] = (sp, "mix", f)
    return s

def site_stats(path):
    """Candidate counts (mask, pileup) and the q histogram of masked biallelic sites."""
    cm = cp = 0; hist_m = [0] * (len(BINS) - 1); hist_p = [0] * (len(BINS) - 1)
    for r in csv.DictReader(gzip.open(path, "rt"), delimiter="\t"):
        dp = int(r["depth"]); c = sorted((int(r[b]) for b in BASES), reverse=True)
        if c[0] + c[1] < 0.95 * dp or c[1] < 3:
            continue
        q = c[1] / dp
        h = min(int(q * 20), len(hist_m) - 1) if q < 0.5 else None
        if h is not None:
            hist_p[h] += 1
            if r["masked"] == "1":
                hist_m[h] += 1
        if 0.05 <= q <= 0.45:
            cp += 1; cm += r["masked"] == "1"
    return cm, cp, hist_m, hist_p

def load(out, name):
    _, prof = castp.read(out / f"{name}{EXT}.castp")
    ids = np.fromiter(prof.keys(), dtype=np.uint64, count=len(prof))
    al = np.fromiter(prof.values(), dtype=np.uint8, count=len(prof))
    o = np.argsort(ids); ids, al = ids[o], al[o]
    amb_ids, amb_mask = [], []
    for r in csv.DictReader(open(out / f"{name}{EXT}.amb.tsv"), delimiter="\t"):
        # bits 0-3: allele set; bits 4-5: the majority allele (alleles are written most common first)
        amb_ids.append(int(r["site"])); amb_mask.append(sum(1 << BASES.index(b) for b in r["alleles"]) | BASES.index(r["alleles"][0]) << 4)
    a_ids = np.array(amb_ids, dtype=np.uint64); a_m = np.array(amb_mask, dtype=np.uint8)
    o = np.argsort(a_ids)
    return ids, al, a_ids[o], a_m[o]

def three_state(A, B):
    ia, aa, xa, ma = A; ib, ab, xb, mb = B
    _, i, j = np.intersect1d(ia, ib, assume_unique=True, return_indices=True)
    d = int((aa[i] != ab[j]).sum()); n = len(i)
    comp = inc = cmin = 0
    for fid, fal, xid, xm in ((ia, aa, xb, mb), (ib, ab, xa, ma)):
        _, i, j = np.intersect1d(fid, xid, assume_unique=True, return_indices=True)
        hit = (xm[j] >> fal[i]) & 1
        comp += int(hit.sum()); inc += int(len(i) - hit.sum())
        cmin += int((hit.astype(bool) & ((xm[j] >> 4) != fal[i])).sum())
    both = len(np.intersect1d(xa, xb, assume_unique=True))
    return d, n, comp, inc, both, cmin

def cast_dist(out, a, b):
    t = subprocess.run([CAST, "dist", str(out / f"{a}{EXT}.castp"), str(out / f"{b}{EXT}.castp")], capture_output=True, text=True, check=True).stdout
    h, v = t.strip().split("\n")[:2]
    return dict(zip(h.split("\t"), v.split("\t")))

def main(work):
    out = Path(work) / "out"; res = HERE / "results"; res.mkdir(exist_ok=True)
    S = samples(out)
    st = {k: site_stats(out / f"{k}.alleles.tsv.gz") for k in S}
    meta = {}
    for k in S:
        m = dict(l.split("\t") for l in open(out / f"{k}.mask.txt").read().split("\n") if l)
        a = dict(l.split("\t") for l in open(out / f"{k}.asm.txt").read().split("\n") if l)
        meta[k] = {**m, **a}
    with open(res / "detection.tsv", "w") as fh:
        fh.write("sample\tspecies\trole\tcontigs\tlength\tmasked_agreement\tambiguous_sites\tcand_mask\tcand_pileup\t"
                 "ref_median_mask\tref_median_pileup\tflag_mask\tflag_pileup\n")
        for k, (sp, role, x) in S.items():
            others = [o for o, (s2, r2, _) in S.items() if s2 == sp and r2 != "mix" and o != k]
            row = [k, sp, role if role != "mix" else f"mix_{x}", meta[k]["contigs"], meta[k]["length"], meta[k]["masked_agreement"], meta[k]["ambiguous_sites"]]
            row += [st[k][0], st[k][1]]
            flags = []
            for v in (0, 1):
                if len(others) < 3:
                    row.append("NA"); flags.append("NA"); continue
                med = statistics.median(st[o][v] for o in others)
                row.append(med); flags.append(int(st[k][v] > 3 * med and st[k][v] >= med + 10))
            fh.write("\t".join(map(str, row + flags)) + "\n")
    with open(res / "minor_fraction_hist.tsv", "w") as fh:
        fh.write("sample\tset\t" + "\t".join(f"q{BINS[i]:.2f}_{BINS[i+1]:.2f}" for i in range(len(BINS) - 1)) + "\n")
        for k in S:
            fh.write(f"{k}\tmasked\t" + "\t".join(map(str, st[k][2])) + "\n")
            fh.write(f"{k}\tall\t" + "\t".join(map(str, st[k][3])) + "\n")
    with open(res / f"distortion_{V}.tsv", "w") as fh:
        cols = ["species", "query", "target", "target_role", "d", "n", "d_filtered", "n_filtered",
                "d_major", "n_major", "d_filtered_major", "delta_d", "delta_d_filtered", "n_compatible", "n_incompatible", "n_both_amb", "n_compat_minor", "d_high",
                "n_compatible_major", "n_compat_minor_major", "d_high_major"]
        fh.write("\t".join(cols) + "\n")
        for sp in ("tb", "saur", "kleb"):
            mixes = sorted(k for k, v in S.items() if v[0] == sp and v[1] == "mix")
            major = [k for k, v in S.items() if v[0] == sp and v[1] == "major"]
            if not mixes or not major:
                continue
            major = major[0]
            targets = [k for k, v in S.items() if v[0] == sp and v[1] in ("major", "minor", "rel_major", "rel_minor")]
            cache = {t: load(out, t) for t in targets}
            base = {}
            for t in targets:
                if t == major:
                    continue
                base[t] = (cast_dist(out, major, t), three_state(cache[major], cache[t]))
            for q in mixes:
                Q = load(out, q)
                for t in targets:
                    c = cast_dist(out, q, t); d, n, comp, inc, both, cmin = three_state(Q, cache[t])
                    assert (d, n) == (int(c["d"]), int(c["n"])), (q, t, d, n, c)
                    if t == major:
                        b = {"d": "0", "n": "NA", "d_filtered": "0"}; bc, bm, bh = "NA", "NA", "NA"
                    else:
                        b, (bd, _, bc, _, _, bm) = base[t]; bh = bd + bm
                    df = lambda x: "NA" if x == "NA" else int(x)
                    fh.write("\t".join(map(str, [sp, q, t, S[t][1], d, n, c["d_filtered"], c["n_filtered"], b["d"], b["n"], b["d_filtered"],
                                                  d - int(b["d"]), df(c["d_filtered"]) - df(b["d_filtered"]) if c["d_filtered"] != "NA" and b["d_filtered"] != "NA" else "NA",
                                                  comp, inc, both, cmin, d + cmin, bc, bm, bh])) + "\n")

def unmixed_pairs(out, S, res):
    """Null distribution of the three-state counts: every pair of unmixed isolates of a species."""
    with open(res / f"pairs_unmixed_{V}.tsv", "w") as fh:
        fh.write("species\ta\tb\td\tn\tn_compatible\tn_incompatible\tn_both_amb\tn_compat_minor\n")
        for sp in ("tb", "saur", "kleb"):
            names = sorted(k for k, v in S.items() if v[0] == sp and v[1] != "mix")
            cache = {k: load(out, k) for k in names}
            for i, a in enumerate(names):
                for b in names[i + 1:]:
                    fh.write("\t".join(map(str, [sp, a, b, *three_state(cache[a], cache[b])])) + "\n")

if __name__ == "__main__":
    main(sys.argv[1])
    out = Path(sys.argv[1]) / "out"; unmixed_pairs(out, samples(out), HERE / "results")
