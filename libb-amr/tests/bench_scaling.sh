#!/bin/sh
# Strong and weak scaling of libb-amr alone (tests/bench_scaling.c), 2D:
# built with real MPI, -O2, no sanitizers. Run from libb-amr:
#   sh tests/bench_scaling.sh build [dir]   the binaries only
#   sh tests/bench_scaling.sh runs  [dir]   the timed runs (free the CPU)
# dir: default $TMPDIR/bench-scaling. Then
#   python3 doc/scaling/scaling-model.py dir
# The runs (REPEAT, default 3, times each), every process pinned to a core:
# Every phase of the bench (ghosts, adapt, ghosts2, repart, mg, output,
# restart, pingpong; PHASES to choose) in each run:
#   strong/np$p-$r.txt    LEVEL=$STRONG (default 11) on p = 1 2 4 8
#   weak/np$p-$r.txt      LEVEL=$WEAK + log2 p (default 8: 8, 9, 10, 11)
#   control/L$l-x$c-r$r-$i.txt
#                         c independent one-process copies of LEVEL=l at
#                         once, copy i pinned to core i: the machine's
#                         own slowdown. CONTROL, the "l:c" pairs (default
#                         8:1 8:2 8:4 8:8 9:1 9:4 10:1 10:2 11:1): the weak
#                         base (8) on 1 to 8 copies, and each strong
#                         share (11 - log2 p on p) alone and p at once
set -e
lib=$(pwd)
what=${1:-build}
out=${2:-${TMPDIR:-/tmp}/bench-scaling}
mkdir -p "$out/strong" "$out/weak" "$out/control"
cwrap=$lib/../libc-pp/build/cwrap
[ -x "$cwrap" ] || cwrap=cwrap
src="$lib/tree.c $lib/tree-mpi.c $lib/grid-scalar.c $lib/memindex.c \
  $lib/voxel-memindex.c $lib/nano-vdb.c $lib/pool.c $lib/block-ghosts.c \
  $lib/adapt.c $lib/tree-output.c $lib/../libutils/bits.c \
  $lib/../liblinear-algebra/multigrid.c"
wrap="-Wl,--wrap=ghosts_update_scalars,--wrap=ghosts_update_list,--wrap=tree_mpi_refine,--wrap=tree_refine"
wrap="$wrap,--wrap=tree_mpi_coarsen,--wrap=tree_coarsen"
wrap="$wrap,--wrap=tree_mpi_redistribute,--wrap=tree_mpi_repartition"
wrap="$wrap,--wrap=tree_mpi_exchange,--wrap=tree_mpi_build"
wrap="$wrap,--wrap=ghosts_update_level,--wrap=tree_prolong_level"
wrap="$wrap,--wrap=tree_restrict"
flags="-D_GNU_SOURCE -std=gnu11 -O2 -DNDEBUG -D_MPI -I$lib -I$lib/.."

if [ "$what" = build ]; then
  $cwrap -dimension=2 $flags $(mpicc -showme:compile) \
    tests/bench_scaling.c $src $(mpicc -showme:link) $wrap -lm \
    -o "$out/bench" 2>&1 | grep -v 'mem_destroy' || true
  [ -x "$out/bench" ] || { echo "build failed"; exit 1; }
  echo "built: $out/bench"
  exit 0
fi

bin=$out/bench
log2 () { case $1 in 1) echo 0;; 2) echo 1;; 4) echo 2;; 8) echo 3;; esac; }
STRONG=${STRONG:-11} WEAK=${WEAK:-8} NPES=${NPES:-1 2 4 8}
# BLOCKDEPTH, MINLEVEL: passed on to the processes when set (blocks of
# 32^2: BLOCKDEPTH=5 MINLEVEL=2 STRONG=10 WEAK=7 and CONTROL's levels one
# less, the same cells)
xenv=
if [ -n "$BLOCKDEPTH" ]; then xenv="$xenv -x BLOCKDEPTH"; fi
if [ -n "$MINLEVEL" ]; then xenv="$xenv -x MINLEVEL"; fi

if [ "$what" = runs ]; then
  for r in $(seq 1 ${REPEAT:-3}); do
    for np in $NPES; do
      LEVEL=$STRONG mpirun -np $np --bind-to core --map-by core \
        -x LEVEL $xenv "$bin" > "$out/strong/np$np-$r.txt"
      grep -h "op=[a-z0-9]* level" "$out/strong/np$np-$r.txt" |
        sed "s/^/strong run $r: /" | cut -c1-120
      LEVEL=$((WEAK + $(log2 $np))) mpirun -np $np --bind-to core \
        --map-by core -x LEVEL $xenv "$bin" > "$out/weak/np$np-$r.txt"
      grep -h "op=[a-z0-9]* level" "$out/weak/np$np-$r.txt" |
        sed "s/^/weak run $r: /" | cut -c1-120
    done
  done
  # the control: "level:copies", the copies at once, each pinned
  for r in $(seq 1 ${REPEAT:-3}); do
    for lc in ${CONTROL:-8:1 8:2 8:4 8:8 9:1 9:4 10:1 10:2 11:1}; do
      l=${lc%:*} c=${lc#*:} i=0
      while [ $i -lt $c ]; do
        LEVEL=$l taskset -c $i "$bin" > "$out/control/L$l-x$c-r$r-$i.txt" &
        i=$((i + 1))
      done
      wait
      grep -h "op=ghosts level" "$out/control/L$l-x$c-r$r-0.txt" |
        sed "s/^/control L$l x$c run $r: /" | cut -c1-120
    done
  done
  echo "done: python3 $lib/doc/scaling/scaling-model.py $out"
fi
