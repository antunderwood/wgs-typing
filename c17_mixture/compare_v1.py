"""Rebuilt samples must give the same masked-FASTA profile as the first build (same seeded reads).
Usage: python3 -I compare_v1.py WORK"""
import filecmp, sys
from pathlib import Path
w = Path(sys.argv[1]); same = diff = 0
for p in sorted((w / "out_v1").glob("*.castp")):
    q = w / "out" / p.name
    if not q.exists():
        print("missing", p.name); continue
    ok = filecmp.cmp(p, q, shallow=False); same += ok; diff += not ok
    if not ok:
        print("differs", p.name)
print(f"identical {same}, different {diff}")
