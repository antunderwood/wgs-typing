"""Parse WGS-standards-and-analysis/datasets TSVs (Timme et al. 2017 PeerJ, doi 10.7717/peerj.3893).
Usage: timme2017.py FILE STUDY_ID SPECIES"""
import sys
path, sid, species = sys.argv[1:4]
meta, rows, hdr = {}, [], None
for line in open(path):
    f = [x.strip() for x in line.rstrip("\n").split("\t")]
    if hdr is None:
        if f[0] == "biosample_acc": hdr = f; continue
        if f[0]: meta[f[0].lower()] = f[1] if len(f) > 1 else ""
        continue
    if not f[0]: continue
    r = dict(zip(hdr, f))
    ob = meta.get("outbreak", "").split(" ")[0]
    linked = r["outbreak"] != "outgroup"
    srr = r.get("SRArun_acc", "-")
    if srr in ("", "-"): continue  # assembly-only entries have no reads
    role = "linked" if linked else "unlinked_matched_control"
    ev = ("CDC/FDA epi-validated outbreak " + ob) if linked else ("outgroup chosen by curators as related but outside outbreak " + ob + "; epi status not individually documented")
    flag = "" if linked else "outgroup_selection_criteria_not_documented"
    print("\t".join([sid, species, "10.7717/peerj.3893", sid + "_" + ob, role, ev, "", "", "USA", r["strain"], r["biosample_acc"], srr, flag]))
