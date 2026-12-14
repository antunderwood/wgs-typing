#!/usr/bin/env bash
# Run iso.sh over the selection, cluster rank by cluster rank, species interleaved.
# Usage: queue.sh META_DIR OUT_ROOT MAX_RANK [WORKERS]   (each worker uses THREADS, default 4/WORKERS)
set -uo pipefail
meta=$1 root=$2 maxr=${3:-3}; W=${4:-1}; export THREADS=${THREADS:-$((4 / W))}; SC=$(cd "$(dirname "$0")" && pwd)
exec 9> "$root/queue.lock"; flock -n 9 || { echo "queue already running" >&2; exit 1; }
rm -rf "$root"/*/lock_* "$root"/*/tmp_*   # left by a killed run; the lock above makes this safe
work() {
for r in $(seq 1 $maxr); do for sp in tb kleb ecoli saur pneu campy salm; do
  awk -F'\t' -v r=$r 'NR>1 && $6==r {print $1"\t"$2}' $meta/sel_$sp.tsv | while IFS=$'\t' read s run; do
    [[ -e $root/$sp/$s.done ]] && continue
    t0=$(date +%s); "$SC/iso.sh" "$s" "$run" "$root/$sp" < /dev/null; rc=$?
    echo -e "$(date -u +%FT%TZ)\t$sp\t$s\t$run\trc=$rc\t$(( $(date +%s) - t0 ))s" >> $root/queue.log
  done; done; done
}
for i in $(seq 1 $W); do work & sleep 5; done; wait
echo QUEUE_DONE >> $root/queue.log
