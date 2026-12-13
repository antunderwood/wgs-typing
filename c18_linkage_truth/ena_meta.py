"""Fetch ENA run metadata for every run in the isolate tables. Usage: ena_meta.py OUT.tsv TABLE.tsv..."""
import sys, csv, time, urllib.request, urllib.parse
out, tables = sys.argv[1], sys.argv[2:]
runs = sorted({l.rstrip('\n').split('\t')[11] for t in tables for l in open(t) if l.strip()})
F = "run_accession,sample_accession,secondary_sample_accession,study_accession,instrument_platform,instrument_model,library_layout,collection_date,country,read_count,base_count,first_public,scientific_name"
rows = {}
for i in range(0, len(runs), 100):
    chunk = runs[i:i+100]
    q = " OR ".join(f'run_accession="{r}"' for r in chunk)
    data = urllib.parse.urlencode({"result": "read_run", "query": q, "fields": F, "format": "tsv", "limit": 0}).encode()
    for attempt in range(5):
        try:
            txt = urllib.request.urlopen("https://www.ebi.ac.uk/ena/portal/api/search", data, timeout=120).read().decode()
            if txt.startswith("run_accession"): break
        except Exception as e:
            txt = ""
        time.sleep(3 * (attempt + 1))
    for r in csv.DictReader(txt.splitlines(), delimiter="\t"):
        rows[r["run_accession"]] = r
with open(out, "w") as fh:
    fh.write(F.replace(",", "\t") + "\n")
    for r in runs:
        if r in rows: fh.write("\t".join(rows[r][k] for k in F.split(",")) + "\n")
        else: fh.write(r + "\t" + "\t".join(["NOT_FOUND"] + [""] * (len(F.split(",")) - 2)) + "\n")
print(len(runs), "runs;", len(rows), "found in ENA", file=sys.stderr)
