#!/usr/bin/env bash
# After the spare E. coli cluster: retry the high-depth Salmonella isolate with more SKESA memory,
# then distances for kleb, ecoli and salm. Logs to dist/dist_all.log.
W=${WORK:-$PWD}; cd "$W"
until grep -q EXTRA2_DONE runs/supervise.log 2>/dev/null; do sleep 60; done
setsid scripts/dist_all.sh kleb ecoli &
t0=$(date +%s); THREADS=2 SKESA_MEM=9 scripts/iso.sh salm_SRR19787690 SRR19787690 $W/runs/salm < /dev/null; rc=$?
echo -e "$(date -u +%FT%TZ)\tsalm\tsalm_SRR19787690\tSRR19787690\trc=$rc\t$(( $(date +%s) - t0 ))s (SKESA_MEM=9)" >> runs/queue.log
scripts/dist_all.sh salm
wait; echo CHAIN_DONE >> dist/dist_all.log
