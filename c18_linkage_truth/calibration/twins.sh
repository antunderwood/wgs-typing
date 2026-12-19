#!/usr/bin/env bash
# Downsampled twins: rerun iso.sh on the same run at read caps 50 and 30 (rasusa seed 42), into WORK/twins50 and
# WORK/twins30. Usage: twins.sh LIST WORK [JOBS]   (LIST lines: "SP RUN")
set -uo pipefail
list=$1; w=$2; J=${3:-2}; here="$(cd "$(dirname "$0")" && pwd)"; export THREADS=2
for c in 50 30; do awk -v c=$c '{print c" "$1" "$2}' "$list"; done \
  | xargs -P "$J" -L 1 sh -c 'mkdir -p "'"$w"'/twins$0/log"; [ -s "'"$w"'/twins$0/out/$2.stats" ] || CAP=$0 "'"$here"'/iso.sh" "$1" "$2" "'"$w"'/twins$0" > "'"$w"'/twins$0/log/$2.log" 2>&1 || echo "FAIL $0 $2" >> "'"$w"'/twins_failed.txt"'
