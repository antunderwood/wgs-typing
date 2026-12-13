#!/usr/bin/env bash
# Rebuild the C18 linkage truth set from public sources.
# Usage: bash make_all.sh WORKDIR   (needs curl, git, python3 with openpyxl and pdfplumber)
# Downloaded files are untrusted data: they are only parsed, never executed.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); W=${1:?workdir}; mkdir -p "$W"/src "$W"/out; cd "$W"
supp() { # supp KEY PMCID : Europe PMC supplementary files
  mkdir -p src/$1
  for i in 1 2 3 4; do [ -s src/$1/sf.zip ] && unzip -tq src/$1/sf.zip >/dev/null 2>&1 && break; curl -sf -m 600 "https://www.ebi.ac.uk/europepmc/webservices/rest/$2/supplementaryFiles" -o src/$1/sf.zip || sleep $((i*10)); done
  (cd src/$1 && unzip -o -q sf.zip); }
pdftxt() { python3 -I -c "import pdfplumber,sys; p=pdfplumber.open(sys.argv[1]); open(sys.argv[2],'w').write('\n'.join((g.extract_text() or '') for g in p.pages))" "$1" "$2"; }
# 1. CDC/FDA benchmark datasets (Timme et al. 2017)
[ -d src/ws ] || git clone -q --depth 1 https://github.com/WGS-standards-and-analysis/datasets.git src/ws
D=src/ws/datasets
python3 -I "$HERE"/parsers/timme2017.py $D/Salmonella_enterica_1203NYJAP-1.tsv SE_Timme2017 "Salmonella enterica" > out/se_timme.tsv
python3 -I "$HERE"/parsers/timme2017.py $D/Escherichia_coli_1405WAEXK-1.tsv EC_Timme2017 "Escherichia coli" > out/ec_timme.tsv
# (the Timme C. jejuni set 0810PADBR-1 is a subset of Joseph et al. 2023 and is not parsed separately)
# 2. Joseph et al. 2023, Campylobacter
supp CJ PMC10272873; pdftxt src/CJ/mgen-9-1012-s001.pdf src/CJ/s1.txt
python3 -I "$HERE"/parsers/cj_joseph2023.py src/CJ/s1.txt > out/cj_joseph2023.tsv
# 3. Walker et al. 2013, TB households
supp TBW PMC3556524; pdftxt src/TBW/mmc1.pdf src/TBW/mmc1.txt
python3 -I "$HERE"/parsers/tb_walker2013.py src/TBW/mmc1.txt > out/tb_walker.tsv
# 4. Harris et al. 2013, MRSA SCBU
supp SAH PMC3556525; pdftxt src/SAH/mmc1.pdf src/SAH/s.txt
python3 -I "$HERE"/parsers/sa_harris2013.py src/SAH/s.txt > out/sa_harris.tsv
# 5. Leekitcharoenphon et al. 2014, Salmonella Denmark (Table 1 in article XML)
[ -s src/leek.xml ] || curl -sf -m 120 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=3913712&rettype=xml" -o src/leek.xml
python3 -I "$HERE"/parsers/se_leek2014.py src/leek.xml > out/se_leek.tsv
# 6. Leeper et al. 2025, STEC PulseNet
supp ECL PMC12195096; (cd src/ECL && mkdir -p s && unzip -o -q microorganisms-13-01310-s001.zip -d s)
python3 -I "$HERE"/parsers/ec_leeper2025.py "src/ECL/s/Supplemental Tables/Table S1_Isolate accession numbers.xlsx" > out/ec_leeper2025.tsv
# 7. den Bakker et al. 2014, Salmonella Enteritidis
supp SED PMC4111163; pdftxt src/SED/13-1399-Techapp-s1.pdf src/SED/t.txt
python3 -I "$HERE"/parsers/se_denbakker2014.py src/SED/t.txt > out/se_denbakker.tsv
# 8. Jauneikaite et al. 2017, pneumococcal 9V (sample accessions mapped to runs through ENA)
supp SPJ PMC5328445; pdftxt src/SPJ/JCM.02405-16_zjm999095371s1.pdf src/SPJ/t.txt
grep -oE '^PHESP[DV][0-9]+ ERS[0-9]+ 9V 156 [0-9]{4}' src/SPJ/t.txt > src/SPJ/ers.txt
q=$(awk '{printf "%ssecondary_sample_accession=\"%s\"", (NR>1?" OR ":""), $2}' src/SPJ/ers.txt)
curl -sf -m 120 --data-urlencode result=read_run --data-urlencode "query=$q" --data-urlencode fields=run_accession,sample_accession,secondary_sample_accession --data-urlencode format=tsv https://www.ebi.ac.uk/ena/portal/api/search > src/SPJ/runs.tsv
python3 -I "$HERE"/parsers/sp_jauneikaite2017.py src/SPJ/ers.txt src/SPJ/runs.tsv > out/sp_jauneikaite2017.tsv
# 9. ENA metadata, twin check and counts
T=$(ls out/*.tsv | grep -vE 'ena_runs|isolates|counts_')
python3 -I "$HERE"/ena_meta.py out/ena_runs.tsv $T
python3 -I "$HERE"/build.py out out/ena_runs.tsv $T
echo "done: $W/out/isolates.tsv"
