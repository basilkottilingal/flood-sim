#!/bin/sh
# Weak scaling of remeshing a partitioned mesh (bench_part_remesh.c):
# built with real MPI, -O2, no sanitizers; run on NPES processes (default
# "1 2 4 8"), REPEAT times each (default 3), pinned to cores; then the
# same number of independent one-process runs at once (CONTROL=1), which
# share the machine as the processes do but exchange nothing.
#   sh tests/bench_part_remesh.sh [output directory]
# Environment: TRI, DEPTH, STRONG (passed on), NPES, REPEAT, CONTROL;
# EXTRA, more flags for the build (-DBENCH_DEFERRED: one refresh after
# the split, collapse and flip calls, timed alone).
# Strong scaling: STRONG=k (the whole mesh of the weak run on k
# processes) and CONTROL=0.
set -e
lib=$(cd "$(dirname "$0")/.." && pwd); amr=$lib/../libb-amr
out=${1:-${TMPDIR:-/tmp}/bench-part-remesh}; mkdir -p "$out"
cwrap=$lib/../libc-pp/build/cwrap
[ -x "$cwrap" ] || cwrap=cwrap
src="$lib/hmesh.c $lib/../libutils/bits.c $lib/../libutils/heap.c \
  $lib/hmesh-clip.c \
  $lib/hmesh-morton.c $lib/hmesh-tree.c $lib/hmesh-vof.c \
  $lib/hmesh-implicit.c $lib/hmesh-mpi.c $lib/hmesh-output.c \
  $lib/hmesh-remesh.c $amr/tree.c $amr/grid-scalar.c $amr/memindex.c \
  $amr/voxel-memindex.c $amr/nano-vdb.c $amr/pool.c $amr/block-ghosts.c \
  $amr/adapt.c $amr/tree-mpi.c"
$cwrap -dimension=3 -D_GNU_SOURCE -std=gnu11 -O2 -DNDEBUG -D_MPI $EXTRA \
  -DEULERIAN_LAGRANGIAN -I$lib -I$lib/.. -I$amr $(mpicc -showme:compile) \
  $lib/tests/bench_part_remesh.c $src $(mpicc -showme:link) -lm \
  -o "$out/bench" 2>&1 | grep -v 'mem_destroy' || true
[ -x "$out/bench" ] || { echo "build failed"; exit 1; }
for np in ${NPES:-1 2 4 8}; do
  r=1
  while [ $r -le ${REPEAT:-3} ]; do
    mpirun -np $np --bind-to core --map-by core "$out/bench" \
      > "$out/np$np-$r.txt"
    grep -h "op=\|check" "$out/np$np-$r.txt" | sed "s/^/run $r: /"
    r=$((r + 1))
  done
  if [ "${CONTROL:-1}" = 1 ] && [ $np -gt 1 ]; then
    i=0
    while [ $i -lt $np ]; do
      taskset -c $i "$out/bench" > "$out/control$np-$i.txt" &
      i=$((i + 1))
    done
    wait
    grep -h "op=" "$out/control$np-0.txt" | sed "s/^/control x$np: /"
  fi
done
