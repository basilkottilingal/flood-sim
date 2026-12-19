#!/bin/sh
# Builds of tests/bench_scaling.c for profiling (tests/prof/prof.c, gcc's
# -finstrument-functions), from libb-amr:
#   sh tests/bench_profile.sh [dir]
# Writes in dir (default $TMPDIR/bench-profile):
#   bench-count     double, every function of the library and the bench
#                   instrumented: the calls
#   bench-prof      double, all but the tiny helpers (list below): the times
#   bench-prof-f    the same, float (-DBAMR_SINGLE)
#   bench-plain     double, not instrumented: the totals to compare with
#   bench-plain-f   float, not instrumented
# All -O2 -g -DNDEBUG -fno-omit-frame-pointer -no-pie, with real MPI.
# Run one with PROF_OUT=path (each process writes path.<rank>), then
#   python3 doc/scaling/profile.py binary path.0 [path.1 ...]
set -e
lib=$(pwd)
what=build
case "$1" in build|runs|phases) what=$1; shift;; esac
out=${1:-${TMPDIR:-/tmp}/bench-profile}
mkdir -p "$out"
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
flags="-D_GNU_SOURCE -std=gnu11 -O2 -g -DNDEBUG -D_MPI -fno-omit-frame-pointer \
  -I$lib -I$lib/.."
if [ $what = build ]; then
build () {   # name, extra flags, extra sources
  $cwrap -dimension=2 $flags $2 $(mpicc -showme:compile) \
    tests/bench_scaling.c $src $3 $(mpicc -showme:link) $wrap -no-pie -lm \
    -o "$out/$1" 2>&1 | grep -v 'mem_destroy' || true
  [ -x "$out/$1" ] || { echo "build $1 failed"; exit 1; }
}
# the profiler: plain C, by gcc (cwrap's parser does not read
# x86intrin.h), not instrumented (its functions are marked)
gcc -std=gnu11 -O2 -Wall -Wextra -Werror -c "$lib/tests/prof/prof.c" \
  -o "$out/prof.o"
# bench-count: every function instrumented, for the calls (its times are
# distorted by the tiny ones: block_at (), the index's lookups); bench-prof:
# those tiny helpers not instrumented, their time their callers', for the
# times. -finstrument-functions-exclude-function-list matches substrings.
tiny="block_at,block_data,block_round_up,block_shape_aligned,tree_block_shape"
tiny="$tiny,tree_get_block_m,block_stride,index_child,index_parent,mem_get"
tiny="$tiny,mem_allocated,mem_assign,scalar_get_ops,scalar_location"
tiny="$tiny,ghost_op_uses,block_halo,tree_get_origin,tree_get_size"
tiny="$tiny,scalar_get_boundary,tree_child_touches,index_node,index_is_allocated"
tiny="$tiny,tree_has_children,block_level_clamp,bits_,tree_morton_key"
build bench-count "-finstrument-functions" "$out/prof.o"
build bench-prof "-finstrument-functions \
  -finstrument-functions-exclude-function-list=$tiny" "$out/prof.o"
build bench-prof-f "-finstrument-functions -DBAMR_SINGLE \
  -finstrument-functions-exclude-function-list=$tiny" "$out/prof.o"
build bench-plain ""
build bench-plain-f "-DBAMR_SINGLE"
echo "built: $out/bench-count $out/bench-prof $out/bench-prof-f $out/bench-plain $out/bench-plain-f"
gcc -std=gnu11 -O2 -march=native -Wall -Wextra -Werror \
  -o "$out/stream" "$lib/tests/prof/stream.c"
exit 0
fi

# ---------------------------------------------------------------------
# sh tests/bench_profile.sh runs [dir]: the cases (free the CPU first).
# Each case: REPEAT (3) runs of the plain build (the totals, median), one
# of bench-prof (the functions' times), and for the main ones one of
# bench-count (the calls). Copies at once are pinned to cores 0 .. c-1.
# The clock of cores 0-7 is sampled every 0.2 s during each case
# (clock.txt). Every file in dir/<case>/.

G=${GREPS:-20} S=${STEPS:-10} R=${REPEAT:-3} DL=${DL:-0}   # DL: levels less
clock () {   # samples the clock of cores 0-7 until the file $1.stop exists
  while [ ! -e "$1.stop" ]; do
    for c in 0 1 2 3 4 5 6 7; do
      printf "%s " $(cat /sys/devices/system/cpu/cpu$c/cpufreq/scaling_cur_freq)
    done
    echo
    sleep 0.2
  done > "$1"
}
# one case: name, copies, binary suffix (""/-f), count (1/0), env...
one () {
  name=$1 c=$2 suf=$3 cnt=$4; shift 4
  d="$out/$name"; mkdir -p "$d"; pids=
  clock "$d/clock.txt" & cpid=$!
  for r in $(seq 1 $R); do
    i=0
    while [ $i -lt $c ]; do
      env GREPS=$G STEPS=$S "$@" taskset -c $i "$out/bench-plain$suf" \
        > "$d/plain-r$r-$i.txt" &
      pids="$pids $!"; i=$((i + 1))
    done
    wait $pids; pids=
  done
  i=0
  while [ $i -lt $c ]; do
    env GREPS=$G STEPS=$S PROF_OUT="$d/prof-$i" "$@" taskset -c $i \
      "$out/bench-prof$suf" > "$d/prof-$i.txt" &
    pids="$pids $!"; i=$((i + 1))
  done
  wait $pids; pids=
  if [ $cnt = 1 ]; then
    env GREPS=$G STEPS=$S PROF_OUT="$d/count" "$@" taskset -c 0 \
      "$out/bench-count" > "$d/count.txt"
  fi
  : > "$d/clock.txt.stop"; wait $cpid 2>/dev/null || true
  echo "$name: $(grep -h "op=ghosts level\|op=adapt level" "$d/plain-r1-0.txt" |
    sed 's/.*op=\([a-z]*\).*time=\([0-9.]*\).*/\1 \2/' | tr '\n' ' ')"
}

if [ $what = runs ]; then
  P="PHASES=ghosts,adapt"
  one base 1 "" 1 $P LEVEL=$((10 - DL))
  one x2 2 "" 0 $P LEVEL=$((10 - DL))
  one x4 4 "" 0 $P LEVEL=$((10 - DL))
  one x8 8 "" 0 $P LEVEL=$((10 - DL))
  one m32 1 "" 1 $P LEVEL=$((9 - DL)) BLOCKDEPTH=5
  one m64 1 "" 1 $P LEVEL=$((8 - DL)) BLOCKDEPTH=6
  one m32-x8 8 "" 0 $P LEVEL=$((9 - DL)) BLOCKDEPTH=5
  one nscal1 1 "" 0 PHASES=ghosts LEVEL=$((10 - DL)) NSCAL=1
  one nscal2 1 "" 0 PHASES=ghosts LEVEL=$((10 - DL)) NSCAL=2
  one uniform 1 "" 1 PHASES=ghosts LEVEL=$((7 - DL)) UNIFORM=1
  one uniform-x8 8 "" 0 PHASES=ghosts LEVEL=$((7 - DL)) UNIFORM=1
  one float 1 -f 0 $P LEVEL=$((10 - DL))
  one float-x8 8 -f 0 $P LEVEL=$((10 - DL))
  one L8 1 "" 0 $P LEVEL=$((8 - DL))
  one L9 1 "" 0 $P LEVEL=$((9 - DL))
  one L11 1 "" 0 $P LEVEL=$((11 - DL))
  # 8 processes, MPI: plain (the totals) and profiled
  d="$out/mpi8"; mkdir -p "$d"
  for r in $(seq 1 $R); do
    GREPS=$G STEPS=$S PHASES=ghosts,adapt LEVEL=$((11 - DL)) mpirun -np 8 \
      --bind-to core --map-by core -x GREPS -x STEPS -x PHASES -x LEVEL \
      "$out/bench-plain" > "$d/plain-r$r-0.txt"
  done
  GREPS=$G STEPS=$S PHASES=ghosts,adapt LEVEL=$((11 - DL)) PROF_OUT="$d/prof" \
    mpirun -np 8 --bind-to core --map-by core -x GREPS -x STEPS -x PHASES \
    -x LEVEL -x PROF_OUT "$out/bench-prof" > "$d/prof.txt"
  echo "mpi8: done"
  # the memory's bandwidth, 1 to 8 cores
  d="$out/bandwidth"; mkdir -p "$d"
  for c in 1 2 4 8; do
    i=0
    while [ $i -lt $c ]; do
      taskset -c $i "$out/stream" > "$d/x$c-$i.txt" &
      i=$((i + 1))
    done
    wait
    echo "stream x$c: $(cat "$d/x$c-0.txt")"
  done
fi

# ---------------------------------------------------------------------
# sh tests/bench_profile.sh phases [dir]: every phase of the bench
# (ghosts, adapt, ghosts2, repart, mg, output, restart) profiled, the
# strong case (LEVEL 11, the bench's defaults: GREPS 50, STEPS 20) on
# NPES (1 2 4 8) processes, one run of bench-prof each, pinned:
# dir/phases/np$p/prof.<rank> and prof.txt. The totals to apply the
# shares to: bench_scaling.sh's runs (doc/scaling/phases.py).
if [ $what = phases ]; then
  for np in ${NPES:-1 2 4 8}; do
    d="$out/phases/np$np"; mkdir -p "$d"
    LEVEL=${LEVEL:-11} PROF_OUT="$d/prof" mpirun -np $np --bind-to core \
      --map-by core -x LEVEL -x PROF_OUT "$out/bench-prof" > "$d/prof.txt"
    echo "phases np$np: $(grep -h "^npe=.* op=[a-z0-9]* level" "$d/prof.txt" |
      sed 's/.*op=\([a-z0-9]*\).*time=\([0-9.]*\).*/\1 \2/' | tr '\n' ' ')"
  done
fi
