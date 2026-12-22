#!/bin/sh
# H6 of doc/remesh.tex (MPI and OpenMP): processes x threads on one node.
# Run from libhmesh on an idle machine, on mains power:
#   sh tests/bench_hybrid.sh [output directory]
# then python3 tests/bench_hybrid.py <output directory> for the tables.
#
# Three builds, -O2, real MPI, 3D, -DEULERIAN_LAGRANGIAN:
#   before  libhmesh as at BEFORE (default b239d47, before H1 and H2),
#           without OpenMP: what H2's reshaping costs on one thread
#   serial  libhmesh now, without OpenMP
#   omp     libhmesh now, with -fopenmp
# The remeshing step: bench_part_remesh.c, STEADY=10 STRONG=4 (H0's
# case), each layout PxT (P processes, T threads a process) REPEAT times,
# the layouts interleaved (run 1 of every layout, then run 2, ...):
#   before, serial: 1x1 8x1
#   omp:            LAYOUTS (default 1x1 1x2 1x4 1x8 2x4 4x2 8x1)
# Each process bound to T cores (Open MPI: --map-by slot:PE=T
# --bind-to core), OMP_NUM_THREADS=T, OMP_PLACES=cores,
# OMP_PROC_BIND=close (a core is 2 hardware threads here: never the
# default count).
# The advection alone: bench_advect.c, phase by phase, one process, the
# serial build and omp on 1 2 4 8 threads (taskset on cores 0..T-1),
# levels L2 (default 15) and L3 (default 5), M0's largest.
# Environment: REPEAT, STEADY, STRONG, TRI, LAYOUTS, BEFORE, L2, L3,
# ADVECT=0 (no advection runs), PART=0 (no remeshing runs).
set -e
lib=$(cd "$(dirname "$0")/.." && pwd); root=$lib/..; amr=$root/libb-amr
out=${1:-${TMPDIR:-/tmp}/bench-hybrid}; mkdir -p "$out"
cwrap=$root/libc-pp/build/cwrap
[ -x "$cwrap" ] || cwrap=cwrap
before=${BEFORE:-b239d47}
export STEADY=${STEADY:-10} STRONG=${STRONG:-4}
[ -n "$TRI" ] && export TRI

# the tree before: BEFORE's libhmesh sources, today's benches and the
# libraries beside it
bdir=$out/before-src
rm -rf "$bdir"; mkdir -p "$bdir/libhmesh/tests"
git -C "$root" archive "$before" libhmesh | tar -x -C "$bdir" \
  --wildcards 'libhmesh/*.c' 'libhmesh/*.h'
cp "$lib/tests/bench_part_remesh.c" "$lib/tests/bench_advect.c" \
  "$bdir/libhmesh/tests/"
for l in libutils libb-amr libc-pp; do ln -s "$root/$l" "$bdir/$l"; done

part_build () {   # name, libhmesh, flags...
  n=$1 L=$2
  shift 2
  src="$L/hmesh.c $L/../libutils/bits.c $L/../libutils/heap.c \
    $L/hmesh-clip.c $L/hmesh-morton.c $L/hmesh-tree.c $L/hmesh-vof.c \
    $L/hmesh-implicit.c $L/hmesh-mpi.c $L/hmesh-output.c \
    $L/hmesh-remesh.c $amr/tree.c $amr/grid-scalar.c $amr/memindex.c \
    $amr/voxel-memindex.c $amr/nano-vdb.c $amr/pool.c $amr/block-ghosts.c \
    $amr/adapt.c $amr/tree-mpi.c"
  "$cwrap" -dimension=3 -D_GNU_SOURCE -std=gnu11 -O2 -DNDEBUG -D_MPI \
    -DEULERIAN_LAGRANGIAN -I$L -I$L/.. -I$amr $(mpicc -showme:compile) \
    "$@" $L/tests/bench_part_remesh.c $src $(mpicc -showme:link) -lm \
    -o "$out/part-$n" 2> "$out/part-$n.log" || true
  [ -x "$out/part-$n" ] || { cat "$out/part-$n.log"; echo "build $n failed"; exit 1; }
}

advect_build () {   # name, dimension, flags...
  n=$1 d=$2
  shift 2
  src="$lib/hmesh.c $root/libutils/bits.c $root/libutils/heap.c \
    $lib/hmesh-clip.c $lib/hmesh-morton.c $lib/hmesh-tree.c $lib/hmesh-vof.c \
    $lib/hmesh-implicit.c $amr/tree.c $amr/grid-scalar.c $amr/memindex.c \
    $amr/voxel-memindex.c $amr/nano-vdb.c $amr/pool.c $amr/block-ghosts.c \
    $amr/adapt.c"
  "$cwrap" -dimension=$d -D_GNU_SOURCE -std=gnu11 -I$lib -I$root -I$amr \
    -O2 -DHM_ADVECT_TIMES "$@" $lib/tests/bench_advect.c $src -lm \
    -o "$out/advect-$n$d" 2> "$out/advect-$n$d.log" || true
  [ -x "$out/advect-$n$d" ] || { cat "$out/advect-$n$d.log"; echo "build advect $n failed"; exit 1; }
}

run_part () {   # build, layout PxT, repeat
  b=$1 P=${2%x*} T=${2#*x} r=$3
  if [ "$T" = 1 ]; then map="--bind-to core --map-by core"
  else map="--map-by slot:PE=$T --bind-to core"; fi
  mpirun -np $P $map -x OMP_NUM_THREADS=$T -x OMP_PLACES=cores \
    -x OMP_PROC_BIND=close -x STEADY -x STRONG ${TRI:+-x TRI} \
    "$out/part-$b" > "$out/$b-$2-$r.txt"
  echo "$b $2 run $r: $(grep -h 'steady lminf' "$out/$b-$2-$r.txt")"
}

if [ "${PART:-1}" = 1 ]; then
  part_build before "$bdir/libhmesh"
  part_build serial "$lib"
  part_build omp "$lib" -fopenmp -foffload=disable
fi
if [ "${ADVECT:-1}" = 1 ]; then
  for d in 2 3; do
    advect_build serial $d
    advect_build omp $d -fopenmp -foffload=disable
  done
fi
echo "built in $out; started $(date +%T)"

if [ "${PART:-1}" = 1 ]; then
  r=1
  while [ $r -le ${REPEAT:-3} ]; do
    for l in 1x1 8x1; do run_part before $l $r; run_part serial $l $r; done
    for l in ${LAYOUTS:-1x1 1x2 1x4 1x8 2x4 4x2 8x1}; do run_part omp $l $r; done
    r=$((r + 1))
  done
fi

if [ "${ADVECT:-1}" = 1 ]; then
  for d in 2 3; do
    if [ $d = 2 ]; then lv=${L2:-15}; else lv=${L3:-5}; fi
    r=1
    while [ $r -le ${REPEAT:-3} ]; do
      taskset -c 0 "$out/advect-serial$d" $lv > "$out/advect-serial$d-1-$r.txt"
      for T in 1 2 4 8; do
        OMP_NUM_THREADS=$T OMP_PLACES=cores OMP_PROC_BIND=close \
          taskset -c 0-$((T - 1)) "$out/advect-omp$d" $lv \
          > "$out/advect-omp$d-$T-$r.txt"
      done
      r=$((r + 1))
    done
    echo "advect ${d}D done"
  done
fi
echo "finished $(date +%T)"
