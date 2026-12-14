#!/usr/bin/env bash
# Re-run queue.sh until a pass finishes nothing new (retries runs that failed, e.g. on a full disk).
# Usage: supervise.sh META_DIR OUT_ROOT MAX_RANK WORKERS [MAX_PASSES]
meta=$1 root=$2 maxr=$3 W=$4 P=${5:-4}; SC=$(cd "$(dirname "$0")" && pwd)
count() { ls "$root"/*/*.done "$root"/*/*.dup 2>/dev/null | wc -l; }
flock "$root/queue.lock" true   # wait for any running queue to finish
for p in $(seq 1 $P); do
  before=$(count); "$SC/queue.sh" "$meta" "$root" "$maxr" "$W"; after=$(count)
  echo -e "$(date -u +%FT%TZ)\tpass $p\t$before -> $after" >> "$root/supervise.log"
  [[ $after -gt $before ]] || break
done
echo SUPERVISE_DONE >> "$root/supervise.log"
