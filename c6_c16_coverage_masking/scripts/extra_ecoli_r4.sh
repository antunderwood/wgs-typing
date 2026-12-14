#!/usr/bin/env bash
# E. coli cluster rank 1 lost 3 of 6 isolates to twins and has no further eligible members,
# so E. coli also runs its spare cluster (rank 4). Run after supervise.sh finishes.
W=${WORK:-$PWD}; cd "$W"; export THREADS=2
R=$W/runs
awk -F'\t' 'NR>1 && $6==4 {print $1"\t"$2}' meta/sel_ecoli.tsv > $R/ecoli_r4.list
work() { while IFS=$'\t' read s run; do t0=$(date +%s); scripts/iso.sh "$s" "$run" $R/ecoli < /dev/null; rc=$?
  echo -e "$(date -u +%FT%TZ)\tecoli\t$s\t$run\trc=$rc\t$(( $(date +%s) - t0 ))s" >> $R/queue.log; done; }
sed -n '1~2p' $R/ecoli_r4.list | work & sed -n '2~2p' $R/ecoli_r4.list | work & wait
echo EXTRA2_DONE >> $R/supervise.log
