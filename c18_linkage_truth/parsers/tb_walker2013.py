"""Parse supplementary table S2 (household collection C-3) of Walker et al. 2013 Lancet Infect Dis
(doi 10.1016/S1473-3099(12)70277-3) from text extracted from mmc1.pdf. Household membership is from
surveillance records, independent of sequencing (paper Methods)."""
import re, sys
pat = re.compile(r'^C-3 (?:Household )?([A-Y]) .*?(ERR\d+) (P\d+) (\d{4})')
for line in open(sys.argv[1]):
    m = pat.match(line.strip())
    if not m: continue
    hh, err, pid, yr = m.groups()
    print("\t".join(["TB_Walker2013", "Mycobacterium tuberculosis", "10.1016/S1473-3099(12)70277-3", "TBWALKER_HH_" + hh,
                     "linked", "household outbreak known to surveillance (Midlands, England)", "sputum", yr, "Oxfordshire/Midlands, UK",
                     pid, "", err, "multiple_isolates_per_patient_possible"]))
