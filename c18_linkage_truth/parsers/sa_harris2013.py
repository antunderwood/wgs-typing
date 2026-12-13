"""Parse Table S2 of Harris et al. 2013 Lancet Infect Dis (doi 10.1016/S1473-3099(12)70268-2), text of mmc1.pdf.
Infection control suspected 12 SCBU infants (paper: patient 2, 4-13, plus 14). The remaining outbreak members were
found by WGS and then epidemiologically followed up, so their membership is genome-first (flagged)."""
import re, sys
EPI_FIRST = {"P2"} | {f"P{i}" for i in range(4, 15)}
t = open(sys.argv[1]).read()
for m in re.finditer(r'^(P\d+) (ST\d+) (ERR\d+) (Yes|No)', t, re.M):
    p, st, err, yn = m.groups()
    flag = "" if p in EPI_FIRST else "membership_identified_by_WGS_then_epi_confirmed"
    ev = "SCBU (neonatal unit) infant cluster suspected by infection control" if p in EPI_FIRST else "outbreak member found by WGS, epidemiological link (SCBU, postnatal ward, community household) established afterwards"
    print("\t".join(["SA_Harris2013", "Staphylococcus aureus", "10.1016/S1473-3099(12)70268-2", "SAHARRIS_ST2371", "linked", ev, "", "2011", "Cambridge, UK", p, "", err, flag]))
# non-outbreak comparators: different STs, chosen by antibiogram similarity; trivial negatives
for m in re.finditer(r'^(ST(?!2371)\d+) (ERR\d+) No', t, re.M):
    st, err = m.groups()
    print("\t".join(["SA_Harris2013", "Staphylococcus aureus", "10.1016/S1473-3099(12)70268-2", "SAHARRIS_ST2371", "unlinked_matched_control", "MRSA from same hospital, antibiogram similar, judged non-outbreak", "", "2011", "Cambridge, UK", st + "_" + err, "", err, "different_ST_trivial_negative"]))
