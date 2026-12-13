"""Parse Supplementary Table 1 of the nosocomial 9V pneumococcal outbreak report, J Clin Microbiol 2017
(doi 10.1128/jcm.02405-16). Outbreak: three London respiratory-ward patients in 2015 (PHESPV1509, 1510, 1524),
cluster suspected from ward co-location within 6 days and an unusual resistance pattern. Controls: other 9V ST156
isolates from English national surveillance 2003-2015 (same clone, different place and/or year).
Usage: sp_9v2017.py ERS_LIST RUNMAP"""
import sys
OUT = {"PHESPV1509", "PHESPV1510", "PHESPV1524"}
runmap = {}
for l in open(sys.argv[2]):
    f = l.rstrip("\n").split("\t")
    if f[0].startswith("ERR"): runmap[f[2]] = f[0]
for l in open(sys.argv[1]):
    sid, ers, _, _, yr = l.split()
    if sid in OUT:
        role, ev, flag = "linked", "nosocomial cluster on one adult respiratory ward, cases within 6 days", "suspicion_partly_from_resistance_phenotype"
    else:
        role, ev, flag = "unlinked_matched_control", "same serotype and ST (9V ST156) from national surveillance, other years or regions", "control_matched_by_serotype_ST"
    print("\t".join(["SP_Jauneikaite2017", "Streptococcus pneumoniae", "10.1128/jcm.02405-16", "SP9V_London2015", role, ev, "", yr, "England", sid, ers, runmap.get(ers, "NO_RUN"), flag]))
