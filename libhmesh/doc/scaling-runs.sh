#!/bin/sh
# scaling-runs.sh: the runs behind doc/remesh.tex, sections 14.10
# ("the whole loop, hm_remesh ()") and 14.11 ("predicted against
# measured"). Read by scaling-model.py.
#   sh doc/scaling-runs.sh [output directory]      (about 90 minutes;
#   free the CPU first)
# Writes, in the output directory (default $TMPDIR/scaling):
#   {strong,weak}{0,1}/np$p-$r.txt   hm_remesh on p = 1 2 4 8 processes,
#                                    three runs; 0 without the volume, 1
#                                    with (tests/bench_part_remesh.sh,
#                                    -DBENCH_REMESH, strong: STRONG=4)
#   control/{strong,weak}$v-x$p-r$r-$i.txt
#                                    p independent one-process copies at
#                                    once, copy i pinned to core i, three
#                                    runs: the machine's own slowdown.
#                                    Strong copies are skipped where p of
#                                    them would not fit in 11 GB
set -e
lib=$(cd "$(dirname "$0")/.." && pwd)
out=${1:-${TMPDIR:-/tmp}/scaling}
mkdir -p "$out/control"

for mode in strong weak; do
  for v in 0 1; do
    if [ $mode = strong ]; then s=4; else s=; fi
    EXTRA=-DBENCH_REMESH REMESH_VOL=$v STRONG=$s CONTROL=0 REPEAT=3 \
      sh "$lib/tests/bench_part_remesh.sh" "$out/$mode$v" |
      grep "op=remesh" | sed "s/^/$mode vol=$v: /"
  done
done

# the control: the binary of the last set (the same build for every set)
bin=$out/weak1/bench
STRONG=4 REMESH_VOL=1 /usr/bin/time -v taskset -c 0 "$bin" \
  > "$out/control/mem.txt" 2> "$out/control/mem.err"
rss=$(grep "Maximum resident" "$out/control/mem.err" | awk '{print $NF}')
echo "one strong copy: $rss kB"
for mode in strong weak; do
  for v in 0 1; do
    for r in 1 2 3; do
      for np in 1 2 4 8; do
        if [ $mode = strong ] && [ $((rss * np)) -gt 11000000 ]; then
          echo "control: $mode x$np skipped (memory)"
          continue
        fi
        i=0
        while [ $i -lt $np ]; do
          if [ $mode = strong ]; then
            STRONG=4 REMESH_VOL=$v taskset -c $i "$bin" \
              > "$out/control/$mode$v-x$np-r$r-$i.txt" &
          else
            REMESH_VOL=$v taskset -c $i "$bin" \
              > "$out/control/$mode$v-x$np-r$r-$i.txt" &
          fi
          i=$((i + 1))
        done
        wait
      done
    done
  done
done
echo "done: python3 $lib/doc/scaling-model.py $out"
