"""Parse Table 1 of Leekitcharoenphon et al. 2014 PLoS One (doi 10.1371/journal.pone.0087991) from PMC XML."""
import re, sys
# background isolates were chosen to share phage type with an outbreak (paper Methods); map to that outbreak
PT2OB = {("Typhimurium","U292"):"Outbreak_1",("Typhimurium","DT135"):"Outbreak_2",("Typhimurium","DT3"):"Outbreak_3",
 ("Typhimurium","DT104"):"Outbreak_4",("Typhimurium","DT12"):"Outbreak_5",("Typhimurium","DT120"):"Outbreak_6",
 ("Enteritidis","PT8"):"Enteritidis_1",("Enteritidis","PT13a"):"Enteritidis_2",("Derby","\u2013"):"Derby_outbreak"}
x = open(sys.argv[1]).read()
tw = [t for t in re.findall(r'<table-wrap.*?</table-wrap>', x, re.S) if 'ERR277220' in t][0]
for tr in re.findall(r'<tr.*?</tr>', tw, re.S)[1:]:
    c = [re.sub(r'<[^>]+>', '', v).strip() for v in re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>', tr, re.S)]
    iid, sero, date, ob_bg, obno, pt, mlva, acc = c[0], c[1], c[2], c[3], c[4], c[5], c[11], c[12]
    m, d, y = date.split('/'); yyyy = ('20' if int(y) < 50 else '19') + y
    iso = f"{yyyy}-{int(m):02d}-{int(d):02d}"
    if ob_bg.startswith('Background'):
        grp = "SELEEK_" + PT2OB.get((sero.split()[0] if sero[0] != 'O' else 'Typhimurium', pt), "unmatched")
        role, ev = "unlinked_matched_control", "background isolate from Danish surveillance, same phage type as an outbreak, expected epidemiologically unrelated"
        flag = "control_matched_by_phage_type_not_individually_investigated"
    else:
        grp = "SELEEK_" + obno.replace(' ', '_')
        role = "linked"
        ev = "Danish national outbreak/cluster; Typhimurium outbreaks primarily defined by MLVA plus epidemiology"
        flag = "cluster_defined_by_MLVA_typing" if 'Typh' in sero or 'O:4' in sero else ""
    print("\t".join(["SE_Leekitcharoenphon2014", "Salmonella enterica", "10.1371/journal.pone.0087991", grp, role, ev, "human", iso, "Denmark", iid, "", acc, flag]))
