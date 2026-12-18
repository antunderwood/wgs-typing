"""Print the C20 simulation tables from results/s{50,30,20}.json."""
import json, numpy as np
L = [250, 100, 50, 25, 10, 5]
def pct(x): return " ".join(f"{100*v:5.1f}" for v in x[:6])
print("level            ", " ".join(f"{t:5d}" for t in L))
for c in (50, 30, 20):
    r = json.load(open(f"results/s{c}.json"))
    for s in ("TD", "BU"):
        for m in ("indep", "shared"):
            print(f"{c}x {s} rename {m:6s}", pct(np.mean([x[s]["rename"][m] for x in r], axis=0)))
for s in ("TD", "BU"):
    r = json.load(open("results/s30.json"))
    fs = np.mean([[p["false_split"] / max(1, p["close_pairs"]) for p in x[s]["pair"]] for x in r], axis=0)
    print(f"{s} false split, outbreak pairs d<=t   ", pct(fs))
