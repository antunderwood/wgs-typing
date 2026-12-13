"""Parse Supplemental Table 1 of Joseph et al. 2023 Microb Genom (doi 10.1099/mgen.0.001012).
Input: text extracted from mgen-9-1012-s001.pdf. Output rows on stdout (TSV)."""
import re, sys
POLY = {"1506UTDBR-1","1607CADBR-1","1707MADBR-1","1708FLDBR-1","1906NVDBR-1"}  # split into clades in paper Table 1
ZOO = {"1708FLDBR-1","1906NVDBR-1"}
SRC = {"0810PADBR-1":"raw milk","1008MTDBR-1":"water","1302AKDBB-1":"raw milk","1506UTDBR-1":"irrigation water",
 "1509VTDBR-1":"poultry","1510WIDBR-1":"church fundraiser meal","1602VTDBR-1":"chicken liver","1607CADBR-1":"restaurant",
 "1609CODBR-1":"not stated in Table 1","1612OHDBR-1":"raw milk","1707MADBR-1":"chicken liver","1708FLDBR-1":"pet store puppies",
 "1802VADBR-1":"chicken liver","1906NVDBR-1":"pet store puppies","1907VTDBR-1":"poultry","2102NHDBR-1":"raw milk"}
for line in open(sys.argv[1]):
    f = line.split()
    if len(f) < 10 or not f[-1].startswith("SRR"): continue
    ob, strain, state, sp, year = f[0], f[1], f[2], f[3], f[4]
    srr, bios = f[-1], f[-2]
    src = " ".join(f[5:-5])
    ob = ob.replace("Non-0810PADBR01", "Non-0810PADBR-1")
    if ob.startswith("Non-"):
        grp, role = ob[4:], "unlinked_matched_control"
        ev = "PulseNet sporadic case matched to outbreak by PFGE and/or 7-gene MLST; no epidemiological link"
        flag = ""
    else:
        grp, role = ob, "linked"
        ev = "foodborne/zoonotic outbreak, epidemiologically linked cases with confirmed source (" + SRC.get(ob, "?") + ")"
        flag = ";".join(x for x in ["polyclonal_outbreak" if ob in POLY else "", "zoonotic_multi_animal" if ob in ZOO else "",
                                    "wgs_era_case_definition_possible" if int(ob[:2]) >= 19 else ""] if x)
    species = {"jejuni": "Campylobacter jejuni", "coli": "Campylobacter coli"}.get(sp, sp)
    print("\t".join(["CJ_Joseph2023", species, "10.1099/mgen.0.001012", "CJUS_" + grp, role, ev, src, year, state + ", USA", strain, bios, srr, flag]))
