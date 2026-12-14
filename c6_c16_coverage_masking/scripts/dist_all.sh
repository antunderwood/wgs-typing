#!/usr/bin/env bash
# Usage: dist_all.sh SPECIES...   (runs dist.sh per species from the working directory; logs to dist/dist_all.log)
cd "$(dirname "$0")/.."
for sp in "$@"; do t0=$(date +%s); scripts/dist.sh runs/$sp dist/$sp > dist/$sp.log 2>&1
  echo -e "$(date -u +%FT%TZ)\t$sp\trc=$?\t$(( $(date +%s)-t0 ))s" >> dist/dist_all.log; done
echo DIST_DONE >> dist/dist_all.log
