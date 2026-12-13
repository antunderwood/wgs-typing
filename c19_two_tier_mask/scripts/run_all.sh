#!/bin/bash
# Run assemble.sh on every isolate whose reads are verified, in file order, until all are done.
HERE=$(cd $(dirname $0) && pwd); R=${ONT_ROOT:-/home/user/ont}; cd $R
isos=$(tail -n +2 meta/samples.tsv | cut -f1)
while true; do
  left=0
  for i in $isos; do
    grep -q "$i C19 ALL DONE" run.log 2>/dev/null && continue
    [ "$(grep -c "^FAILED $i\$" run.log 2>/dev/null)" -ge 2 ] && continue
    left=1
    if [ -f reads/$i.ready ]; then $HERE/assemble.sh $i || echo "FAILED $i" >> run.log; fi
  done
  [ $left = 0 ] && break
  sleep 60
done
echo "C19 RUN_ALL DONE" >> run.log
