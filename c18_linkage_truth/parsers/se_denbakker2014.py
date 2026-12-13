"""Parse the Technical Appendix table of den Bakker et al. 2014 Emerg Infect Dis (doi 10.3201/eid2008.131399).
Outbreak isolates: long-term care facility (LTCF, 2010) and ground beef (2012), New York State.
Controls: 'Current study' sporadic isolates; matched to an outbreak when their PFGE first-enzyme pattern equals the
outbreak's (JEGX01.0004 for LTCF, JEGX01.0009 for beef)."""
import re, sys
PF2G = {"JEGX01.0004": "SEDB_LTCF", "JEGX01.0009": "SEDB_Beef"}
WGS_ADDED = {"12_18137", "12_21314"}  # distinct PFGE, added to the beef outbreak after WGS (paper text)
for line in open(sys.argv[1]):
    m = re.match(r'^(\S+) (.*?) (\d{4}) ([A-Z][a-z]{2}) (\d+) (JEGX?01\.\d{4})\S* (\S+) (\d+) (SRR\d+),? (\S+) (LTCF|Beef|Sporadic) Current study', line.strip())
    if not m: continue
    iid, locsrc, yr, mon, day, pfge, mlva, bp, srr, clade, kind = m.groups()
    if kind == "Sporadic":
        grp = PF2G.get(pfge, "SEDB_unmatched_" + pfge)
        role, ev, flag = "unlinked_matched_control", "sporadic case in NY/CT surveillance with same PFGE pattern, not epidemiologically linked", "control_matched_by_PFGE"
    else:
        grp, role = "SEDB_" + kind, "linked"
        ev = {"LTCF": "outbreak in a long-term care facility (epidemiological investigation)", "Beef": "outbreak linked to contaminated ground beef"}[kind]
        flag = "membership_identified_by_WGS_then_epi_confirmed" if iid in WGS_ADDED else ""
    print("\t".join(["SE_denBakker2014", "Salmonella enterica", "10.3201/eid2008.131399", grp, role, ev, locsrc,
                     f"{yr}-{mon}-{int(day):02d}", "New York/Connecticut, USA", iid, "", srr, flag]))
