"""Combine per-study isolate tables, join ENA run metadata, and count linked and unlinked pairs per species.
Usage: build.py OUTDIR ENA_RUNS.tsv TABLE.tsv...
Pair rules:
  linked pair      = two isolates with role 'linked', same group_id, different host (isolate_name used as host id).
  strict linked    = linked pair where neither isolate carries a flag in WEAK (membership or cluster defined partly
                     by genome or by non-epidemiological typing, or a polyclonal/zoonotic source).
  strict pre-WGS   = strict linked pair where neither outbreak code dates from 2019 or later, when PulseNet case
                     definitions could themselves use genomic distance (flag wgs_era_case_definition_possible).
  hard negative    = one 'linked' isolate and one 'unlinked_matched_control' sharing group_id (the control was
                     matched to that outbreak by typing, serotype or phage type, but has no epidemiological link).
                     Controls of a different sequence type are trivial negatives and are not counted.
Within-host pairs are excluded throughout: a host contributes once per group."""
import sys, csv, collections, itertools
outdir, ena_path, tables = sys.argv[1], sys.argv[2], sys.argv[3:]
COLS = ["study_id", "species", "doi", "group_id", "role", "evidence", "source", "collection_date_paper", "location",
        "isolate_or_host", "biosample_paper", "run_accession", "flags"]
WEAK = {"membership_identified_by_WGS_then_epi_confirmed", "polyclonal_outbreak", "zoonotic_multi_animal",
        "cluster_defined_by_MLVA_typing"}
ena = {r["run_accession"]: r for r in csv.DictReader(open(ena_path), delimiter="\t")}
rows = []
for t in tables:
    for line in open(t):
        if not line.strip(): continue
        r = dict(zip(COLS, line.rstrip("\n").split("\t")))
        e = ena.get(r["run_accession"], {})
        r.update({"ena_sample": e.get("sample_accession", ""), "ena_study": e.get("study_accession", ""),
                  "platform": e.get("instrument_model", ""), "layout": e.get("library_layout", ""),
                  "collection_date_ena": e.get("collection_date", ""), "country_ena": e.get("country", ""),
                  "read_count": e.get("read_count", ""), "base_count": e.get("base_count", ""),
                  "ena_found": "yes" if e and e.get("sample_accession") not in ("", "NOT_FOUND") else "no"})
        rows.append(r)
rows.sort(key=lambda r: (r["species"], r["study_id"], r["group_id"], r["role"], r["run_accession"]))
# twin check: identical read and base counts, or same ENA sample, across the whole table
key = collections.defaultdict(list)
for r in rows:
    if r["read_count"]: key[(r["read_count"], r["base_count"])].append(r["run_accession"])
    if r["ena_sample"]: key[("sample", r["ena_sample"])].append(r["run_accession"])
twins = {a for v in key.values() if len(set(v)) > 1 for a in v}
for r in rows:
    if r["run_accession"] in twins: r["flags"] = ";".join(x for x in [r["flags"], "possible_twin_or_same_sample"] if x)
OUT = COLS + ["ena_found", "ena_sample", "ena_study", "platform", "layout", "collection_date_ena", "country_ena", "read_count", "base_count"]
with open(f"{outdir}/isolates.tsv", "w") as fh:
    fh.write("\t".join(OUT) + "\n")
    for r in rows: fh.write("\t".join(r[c] for c in OUT) + "\n")
# one representative isolate per (group, host, role)
hosts = collections.OrderedDict()
for r in rows:
    k = (r["species"], r["study_id"], r["group_id"], r["role"], r["isolate_or_host"])
    if k not in hosts: hosts[k] = r
def weak(r): return bool(set(r["flags"].split(";")) & WEAK)
stat = collections.defaultdict(lambda: collections.Counter())
per_study = collections.defaultdict(lambda: collections.Counter())
groups = collections.defaultdict(lambda: {"linked": [], "unlinked_matched_control": []})
for (sp, st, g, role, h), r in hosts.items():
    groups[(sp, st, g)][role].append(r)
for (sp, st, g), d in groups.items():
    L, C = d["linked"], d["unlinked_matched_control"]
    lp = len(L) * (len(L) - 1) // 2
    sl = [r for r in L if not weak(r)]
    sp_ = len(sl) * (len(sl) - 1) // 2
    hn = len(L) * len([r for r in C if "different_ST_trivial_negative" not in r["flags"]])
    for c in (stat[sp], per_study[(sp, st)]):
        c["linked_isolates"] += len(L); c["control_isolates"] += len(C)
        c["epi_groups"] += 1 if len(L) >= 2 else 0
        c["strict_epi_groups"] += 1 if len(sl) >= 2 else 0
        c["linked_pairs"] += lp; c["strict_linked_pairs"] += sp_; c["hard_negative_pairs"] += hn
        pre = [r for r in sl if "wgs_era_case_definition_possible" not in r["flags"]]
        c["strict_pre_wgs_groups"] += 1 if len(pre) >= 2 else 0
        c["strict_pre_wgs_pairs"] += len(pre) * (len(pre) - 1) // 2
F = ["linked_isolates", "epi_groups", "linked_pairs", "strict_epi_groups", "strict_linked_pairs", "strict_pre_wgs_groups",
     "strict_pre_wgs_pairs", "control_isolates", "hard_negative_pairs"]
with open(f"{outdir}/counts_by_species_extracted.tsv", "w") as fh:
    fh.write("species\t" + "\t".join(F) + "\n")
    for sp in sorted(stat): fh.write(sp + "\t" + "\t".join(str(stat[sp][f]) for f in F) + "\n")
with open(f"{outdir}/counts_by_study_extracted.tsv", "w") as fh:
    fh.write("species\tstudy_id\t" + "\t".join(F) + "\n")
    for (sp, st) in sorted(per_study): fh.write(f"{sp}\t{st}\t" + "\t".join(str(per_study[(sp, st)][f]) for f in F) + "\n")
print(len(rows), "isolate rows;", len(twins), "runs flagged as possible twins", file=sys.stderr)
