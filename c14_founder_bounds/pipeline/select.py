"""Choose the isolates for the C18 calibration run from results/isolates.tsv.
Four species (decision 13 Dec 2026): C. jejuni, E. coli, Salmonella enterica, M. tuberculosis.
- one run per host per group (TB patients with several isolates: the first run accession);
- linked hosts: at most CAP per group, chosen by a fixed hash of the run accession so the choice is
  reproducible and blind to any genomic result;
- controls: every control matched to a group that has at least 2 selected linked hosts.
Usage: select.py isolates.tsv CAP out.tsv"""
import csv, hashlib, sys, collections
SP = {"Campylobacter jejuni": "campy", "Escherichia coli": "ecoli", "Salmonella enterica": "salm",
      "Mycobacterium tuberculosis": "tb"}
rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t") if r["species"] in SP]
cap = int(sys.argv[2])
h = lambda s: hashlib.sha256(s.encode()).hexdigest()
host = {}
for r in sorted(rows, key=lambda r: r["run_accession"]):
    host.setdefault((r["group_id"], r["role"], r["isolate_or_host"]), r)
by = collections.defaultdict(lambda: {"linked": [], "unlinked_matched_control": []})
for (g, role, _), r in host.items(): by[g][role].append(r)
out = []
for g in sorted(by):
    L = sorted(by[g]["linked"], key=lambda r: h(r["run_accession"]))[:cap]
    if len(L) < 2: continue
    out += L + sorted(by[g]["unlinked_matched_control"], key=lambda r: r["run_accession"])
cols = ["sp", "run_accession", "species", "study_id", "group_id", "role", "isolate_or_host", "flags", "platform", "layout", "base_count"]
with open(sys.argv[3], "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in out: fh.write("\t".join([SP[r["species"]]] + [r[c] for c in cols[1:]]) + "\n")
c = collections.Counter((SP[r["species"]], r["role"]) for r in out)
for k in sorted(c): print(*k, c[k], file=sys.stderr)
gb = collections.Counter(); 
for r in out: gb[SP[r["species"]]] += int(r["base_count"] or 0)
print({k: round(v / 1e9, 1) for k, v in gb.items()}, "Gbases", file=sys.stderr)
