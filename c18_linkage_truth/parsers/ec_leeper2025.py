"""Parse Supplementary Table S1 of the PulseNet 2.0 STEC validation study (Microorganisms 2025, 13:1310,
doi 10.3390/microorganisms13061310). Sporadic isolates were matched to each outbreak by serotype and collection
date within 6 months (paper Methods)."""
import sys, openpyxl
ws = openpyxl.load_workbook(sys.argv[1], read_only=True).worksheets[0]
for i, r in enumerate(ws.iter_rows(values_only=True)):
    if i < 2 or not r[0]: continue
    grp, wid, bios, srr = r[:4]
    n, code, kind = grp.split("_", 2)
    code = code if code.endswith("-1") else code + "-1"
    yy = int(code[:2])
    flags = ["wgs_era_case_definition_possible"] if yy >= 19 else []
    if kind.lower().startswith("outbreak"):
        role, ev = "linked", "PulseNet STEC outbreak " + code + ", epidemiologically linked cases"
    else:
        role, ev = "unlinked_matched_control", "PulseNet sporadic isolate matched to outbreak " + code + " by serotype and date within 6 months"
    print("\t".join(["EC_Leeper2025", "Escherichia coli", "10.3390/microorganisms13061310", "ECPN_" + code, role, ev,
                     "", "20" + code[:2], "USA", wid, bios, srr, ";".join(flags)]))
