"""For each difference between the major and a target that the mixture no longer shows, say what
happened to the site in the mixture (ambiguous, absent, same allele as target) and which allele the
minor carries there. Usage: python3 -I explain_lost.py WORK SPECIES > results/lost_SPECIES.tsv"""
import csv, os, sys
from pathlib import Path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import castp
BASES = "ACGT"
work, sp = Path(sys.argv[1]) / "out", sys.argv[2]
S = [r for r in csv.DictReader(open(Path(__file__).parent / "samples.tsv"), delimiter="\t") if r["species"] == sp]
name = lambda r: f"{sp}_{r['role']}_{r['asm_acc']}"
major = next(name(r) for r in S if r["role"] == "major"); minor = next(name(r) for r in S if r["role"] == "minor")
EXT = ".r7" if os.environ.get("PROFILE") == "r7" else ""
P = lambda n: castp.read(work / f"{n}{EXT}.castp")[1]
amb = lambda n: {int(r["site"]): r["alleles"] for r in csv.DictReader(open(work / f"{n}{EXT}.amb.tsv"), delimiter="\t")}
M, m = P(major), P(minor)
print("mixture\ttarget\tsite\tmajor\ttarget_allele\tminor\tin_mixture")
for f in ("0.05", "0.10", "0.20", "0.40"):
    mix = f"{sp}_mix_f{f}"
    if not (work / f"{mix}{EXT}.castp").exists():
        continue
    X, A = P(mix), amb(mix)
    for r in S:
        if r["role"] not in ("rel_major", "rel_minor"):
            continue
        t = name(r)
        if not (work / f"{t}{EXT}.castp").exists():
            continue
        T = P(t)
        for s, a in M.items():
            if s in T and T[s] != a and not (s in X and X[s] != T[s]):
                state = f"ambiguous:{A[s]}" if s in A else ("absent" if s not in X else "target_allele")
                mm = BASES[m[s]] if s in m else ("amb" if s in amb(minor) else "absent")
                print(f"{mix}\t{t}\t{s}\t{BASES[a]}\t{BASES[T[s]]}\t{mm}\t{state}")
