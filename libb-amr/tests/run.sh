#!/bin/sh
# libb-amr's tests, in 1, 2 and 3 dimensions, double and float, under
# AddressSanitizer and UBSan. Run from libb-amr:  sh tests/run.sh
# CWRAP: the cwrap to build with (default ../libc-pp/build/cwrap).
# JOBS: the tests built and run at once (default: the processors).
# QUICK=1: the pool, then tree, blocks, ghosts, adapt, stencil, faces,
# vertices, reflux, partition (tree-mpi.h), morton (keys), output and restart
# (tree-output.h) and mpi (with tree_start, output, restart) (-D_MPI, on 1
# and 3 processes
# forked by tests/mpi-fork) in 1, 2
# and 3 dimensions, double and float, only: no OpenMP, alignment, other
# level indices or MADV_FREE. After each change; the whole before a commit,
# with tests/bit/compare.sh (every cell bit for bit against HEAD).
# GPU=1: only the offload builds, every test but the pool and index in 1,
# 2 and 3 dimensions, double and float, run on an NVIDIA GPU (gcc's nvptx
# offload compiler, gcc-NN-offload-nvptx); no sanitizers, which offload
# does not take. GPU_ARCH: the PTX target (default sm_80, gcc 13's newest).
cwrap=${CWRAP:-$(pwd)/../libc-pp/build/cwrap}
lib=$(pwd)
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
# libutils (bits.h) is a sibling of libb-amr: included as "libutils/bits.h"
src="$lib/grid-scalar.c $lib/memindex.c $lib/voxel-memindex.c $lib/nano-vdb.c $lib/pool.c $lib/block-ghosts.c $lib/adapt.c $lib/../libutils/bits.c"
flags="-D_GNU_SOURCE -std=gnu11 -O1 -g -Wall -Wextra -Wno-unused-parameter -fsanitize=address,undefined -I$lib -I$lib/.."
fails=0
# test_ghosts.c has operators of its own: it is the file that dispatches,
# in place of block-ghosts.c (block-ghosts.h)
gsrc=$(echo "$src" | sed "s| $lib/block-ghosts.c||")

# Each library source is built once per build (dimension and flags), its
# object shared by the tests of that build; the tests are built and run
# JOBS at a time (default: the number of processors), their results
# printed in order as they come.
jobs=${JOBS:-$(nproc 2>/dev/null || echo 4)}
n=0 printed=0 pids=
runenv=          # the environment of a test run: MPI_FORK_NP=3

build_key () {   # dimension, extra flags: a directory per build
  echo "$1 $flags $2" | cksum | cut -d' ' -f1
}

objects () {   # dimension, extra flags, sources...: built if not yet, in parallel
  d=$1 extra=$2; shift 2
  o=$dir/o$(build_key "$d" "$extra"); mkdir -p "$o"
  own=
  for f in "$@"; do
    b=$o/$(basename "$f" .c)
    [ -e "$b.done" ] && continue
    ( "$cwrap" -dimension=$d $flags $extra -c "$f" -o "$b.o" 2> "$b.log"
      : > "$b.done" ) &
    own="$own $!"
  done
  [ -n "$own" ] && wait $own
}

drain () {   # print the results that are in, in order
  while [ "$printed" -lt "$n" ] && [ -e "$dir/r$((printed + 1))" ]; do
    printed=$((printed + 1))
    cat "$dir/r$printed"
  done
}

run () {   # name, dimension, extra flags, the test, library sources...
  name=$1 d=$2 extra=$3 test=$4; shift 4
  objects "$d" "$extra" "$@"
  o=$dir/o$(build_key "$d" "$extra")
  objs= logs=
  for f in "$@"; do
    b=$o/$(basename "$f" .c)
    objs="$objs $b.o" logs="$logs $b.log"
  done
  n=$((n + 1))
  r=$dir/r$n label="$name, ${d}D ${extra:-double}${runenv:+ $runenv}"
  (
    cat $logs > "$r.log"
    out=
    if "$cwrap" -dimension=$d $flags $extra "$test" $objs -lm -o "$r.t" 2>> "$r.log" &&
       ! grep -v 'mem_destroy\|^In file\|^ *[0-9]* |\|^ *|' "$r.log" | grep -q 'warning\|error' &&
       out=$(env $runenv "$r.t" 2>&1); then
      echo "ok   $label: $(echo "$out" | tail -1)" > "$r.tmp"
    else
      { echo "FAIL $label"; cat "$r.log"; echo "$out" | tail -5; } > "$r.tmp"
    fi
    rm -f "$r.t"
    mv "$r.tmp" "$r"
  ) &
  pids="$pids $!"
  set -- $pids
  if [ $# -ge "$jobs" ]; then
    wait "$1"; shift; pids="$*"
  fi
  drain
}

# tree_output ()'s files, after the runs: the serial build's the same as
# those of 1 and 3 (13) processes, byte for byte, and read by tools/bamr.py
outputs () {
  for prec in "" "-DBAMR_SINGLE"; do
    for d in 1 2 3; do
      s=$dir/out-${d}D$prec.bamr ok=1
      for f in "$dir/out-${d}D$prec"-np*.bamr; do
        if ! [ -e "$s" ] || ! [ -e "$f" ] || ! cmp -s "$s" "$f"; then
          echo "FAIL output, ${d}D ${prec:-double}: $(basename "$f") not the serial file"
          ok=0
        fi
      done
      if ! python3 -I tools/bamr.py "$s" --verify > "$dir/bamr.log" 2>&1; then
        echo "FAIL output, ${d}D ${prec:-double}: tools/bamr.py"; cat "$dir/bamr.log"
        ok=0
      fi
      if [ $ok = 1 ]; then
        echo "ok   output, ${d}D ${prec:-double}: the serial file = the processes', byte for byte; tools/bamr.py verified"
      else
        fails=$((fails + 1))
      fi
    done
  done
}

finish () {   # wait for every test, print the rest, count the failures
  wait
  drain
  i=0
  while [ "$i" -lt "$n" ]; do
    i=$((i + 1))
    head -1 "$dir/r$i" | grep -q '^FAIL' && fails=$((fails + 1))
  done
}

# GPU=1: the offload builds alone. The host and the device must give the
# same bits, as the tests compare with memcmp:
#   - -ffp-contract=off: gcc fuses a * b + c into one fma, rounded once,
#     on the device, where it is the default (the flag is read where the
#     host compiles, not from -foffload-options);
#   - GOMP_NVPTX_JIT=-O0: gcc then writes mul and add without a rounding
#     modifier, which the driver's PTX compiler may fuse again at -O1 and
#     up (PTX ISA, "mul", "add"), and does: 3D blocks failed 32 checks.
# OMP_TARGET_OFFLOAD=MANDATORY: no device is a failure, not the host.
# -fcf-protection=none, -fno-stack-protector: Ubuntu's defaults, which
# nvptx refuses; -no-pie: the offload table is not position independent.
if [ -n "$GPU" ]; then
  flags="-D_GNU_SOURCE -std=gnu11 -O2 -g -Wall -Wextra -Wno-unused-parameter -I$lib -I$lib/.."
  flags="$flags -fopenmp -foffload=nvptx-none -foffload-options=nvptx-none=-misa=${GPU_ARCH:-sm_80}"
  flags="$flags -ffp-contract=off -fcf-protection=none -fno-stack-protector -no-pie"
  export OMP_TARGET_OFFLOAD=MANDATORY GOMP_NVPTX_JIT=${GOMP_NVPTX_JIT:--O0} OMP_NUM_THREADS=4
  for prec in "" "-DBAMR_SINGLE"; do
    for d in 1 2 3; do
      run tree   $d "$prec" tests/test_tree.c $src
      run blocks $d "$prec" tests/test_blocks.c "$lib/tree.c" $src
      run ghosts $d "$prec" tests/test_ghosts.c "$lib/tree.c" $gsrc
      run adapt  $d "$prec" tests/test_adapt.c "$lib/tree.c" $src
      run stencil $d "$prec" tests/test_stencil.c "$lib/tree.c" $src
      run faces $d "$prec" tests/test_faces.c "$lib/tree.c" $src
      run vertices $d "$prec" tests/test_vertices.c "$lib/tree.c" $src
    done
  done
  finish
  [ "$fails" = 0 ] && echo "all passed (GPU)"
  exit "$fails"
fi

# the pool, giving memory back either way: MADV_DONTNEED (1) or MADV_FREE (0)
for madv in 1 0; do
  def="-D_BAMR_MADV_DONTNEED_RECOMMENDED_=$madv"
  if gcc -O2 -Wall -Wextra -Werror $def -I"$lib" tests/test_pool.c "$lib/pool.c" -o "$dir/pool" 2> "$dir/pool.log" &&
     "$dir/pool" > "$dir/pool.log" 2>&1; then
    echo "ok   pool $def: $(tail -1 "$dir/pool.log")"; sed 's/^/       /' "$dir/pool.log" | sed -n 2,4p
  else echo "FAIL pool $def"; cat "$dir/pool.log"; fails=$((fails + 1)); fi
done

for prec in "" "-DBAMR_SINGLE"; do
  for d in 1 2 3; do
    run tree   $d "$prec" tests/test_tree.c $src
    run blocks $d "$prec" tests/test_blocks.c "$lib/tree.c" $src
    run ghosts $d "$prec" tests/test_ghosts.c "$lib/tree.c" $gsrc
    run adapt  $d "$prec" tests/test_adapt.c "$lib/tree.c" $src
    run stencil $d "$prec" tests/test_stencil.c "$lib/tree.c" $src
    run faces $d "$prec" tests/test_faces.c "$lib/tree.c" $src
    run vertices $d "$prec" tests/test_vertices.c "$lib/tree.c" $src
    run reflux $d "$prec" tests/test_reflux.c "$lib/tree.c" $src
    run partition $d "$prec" tests/test_partition.c "$lib/tree.c" "$lib/tree-mpi.c" $src
    run morton $d "$prec" tests/test_morton.c "$lib/tree.c" $src
    runenv="BAMR_OUT=$dir/out-${d}D$prec.bamr"
    run output $d "$prec" tests/test_output.c "$lib/tree.c" "$lib/tree-output.c" $src
    runenv="BAMR_OUT=$dir/restart-${d}D$prec.bamr"
    run restart $d "$prec" tests/test_restart.c "$lib/tree.c" "$lib/tree-output.c" $src
    runenv=
    # with -D_MPI, on processes forked by the stand-in tests/mpi-fork
    # 1D on 13 processes too: more than its 12 leaves, some own none
    for np in 1 2 3 4; do
      runenv=MPI_FORK_NP=$np
      run reflux $d "$prec -D_MPI -I$lib/tests/mpi-fork" tests/test_reflux.c \
        "$lib/tree.c" "$lib/tree-mpi.c" $src "$lib/tests/mpi-fork/mpi.c"
      runenv=
    done
    nps="1 3"; [ "$d" = 1 ] && nps="1 3 13"
    for np in $nps; do
      runenv=MPI_FORK_NP=$np
      run mpi $d "$prec -D_MPI -I$lib/tests/mpi-fork" tests/test_mpi.c "$lib/tree.c" \
        "$lib/tree-mpi.c" $src "$lib/tests/mpi-fork/mpi.c"
      run tree_mpi $d "$prec -D_MPI -I$lib/tests/mpi-fork" tests/test_tree_mpi.c \
        "$lib/tree.c" "$lib/tree-mpi.c" $src "$lib/tests/mpi-fork/mpi.c"
      run adapt_mpi $d "$prec -D_MPI -I$lib/tests/mpi-fork" tests/test_adapt_mpi.c \
        "$lib/tree.c" "$lib/tree-mpi.c" $src "$lib/tests/mpi-fork/mpi.c"
      run tree_start $d "$prec -D_MPI -I$lib/tests/mpi-fork" tests/test_tree_start.c \
        "$lib/tree.c" "$lib/tree-mpi.c" $src "$lib/tests/mpi-fork/mpi.c"
      runenv="MPI_FORK_NP=$np BAMR_OUT=$dir/out-${d}D$prec-np$np.bamr"
      run output_mpi $d "$prec -D_MPI -I$lib/tests/mpi-fork" tests/test_output.c \
        "$lib/tree.c" "$lib/tree-mpi.c" "$lib/tree-output.c" $src "$lib/tests/mpi-fork/mpi.c"
      runenv="MPI_FORK_NP=$np BAMR_OUT=$dir/restart-${d}D$prec-np$np.bamr"
      run restart_mpi $d "$prec -D_MPI -I$lib/tests/mpi-fork" tests/test_restart.c \
        "$lib/tree.c" "$lib/tree-mpi.c" "$lib/tree-output.c" $src "$lib/tests/mpi-fork/mpi.c"
      runenv=
    done
  done
done
if [ -n "$QUICK" ]; then
  finish
  outputs
  [ "$fails" = 0 ] && echo "all passed (quick)"
  exit "$fails"
fi
# with OpenMP: threads, simd and the offload pragmas (run on the host here:
# -foffload=disable, as a gcc built with --enable-offload-defaulted
# offloads to every offload compiler installed; GPU=1 for the device).
# OMP_TARGET_OFFLOAD=DISABLED: libgomp still loads its CUDA plugin at the
# first target region, and with a GPU present cuInit fails under ASan
# ("libgomp: cuInit error: out of memory": test_blocks' gpu_cells)
flags="$flags -fopenmp -foffload=disable"
export OMP_NUM_THREADS=4 OMP_TARGET_OFFLOAD=DISABLED
for d in 2 3; do
  run blocks $d "-fopenmp" tests/test_blocks.c "$lib/tree.c" $src
  run ghosts $d "-fopenmp" tests/test_ghosts.c "$lib/tree.c" $gsrc
  run adapt  $d "-fopenmp" tests/test_adapt.c "$lib/tree.c" $src
  run stencil $d "-fopenmp" tests/test_stencil.c "$lib/tree.c" $src
  run faces $d "-fopenmp" tests/test_faces.c "$lib/tree.c" $src
  run reflux $d "-fopenmp" tests/test_reflux.c "$lib/tree.c" $src
  run vertices $d "-fopenmp" tests/test_vertices.c "$lib/tree.c" $src
done
# stored blocks in the aligned layout: rows on 4 Reals
for d in 1 2 3; do
  run blocks $d "-DBAMR_ALIGN=4" tests/test_blocks.c "$lib/tree.c" $src
  run ghosts $d "-DBAMR_ALIGN=4" tests/test_ghosts.c "$lib/tree.c" $gsrc
  run adapt  $d "-DBAMR_ALIGN=4" tests/test_adapt.c "$lib/tree.c" $src
  run stencil $d "-DBAMR_ALIGN=4" tests/test_stencil.c "$lib/tree.c" $src
  run faces $d "-DBAMR_ALIGN=4" tests/test_faces.c "$lib/tree.c" $src
  run vertices $d "-DBAMR_ALIGN=4" tests/test_vertices.c "$lib/tree.c" $src
done
# the level indices side by side: memindex, voxel-memindex, nano-vdb
isrc="$lib/memindex.c $lib/voxel-memindex.c $lib/nano-vdb.c $lib/pool.c"
for d in 1 2 3; do
  run index $d "" tests/test_index.c $isrc
  run index $d "-DNVDB_COMPACT" tests/test_index.c $isrc
done
# the tree on the other level indices (level-index.h): voxel, nano-vdb
for idx in "2" "3" "3 -DNVDB_COMPACT"; do
  for d in 2 3; do
    run tree   $d "-DBAMR_INDEX=$idx" tests/test_tree.c $src
    run blocks $d "-DBAMR_INDEX=$idx" tests/test_blocks.c "$lib/tree.c" $src
    run ghosts $d "-DBAMR_INDEX=$idx" tests/test_ghosts.c "$lib/tree.c" $gsrc
    run adapt  $d "-DBAMR_INDEX=$idx" tests/test_adapt.c "$lib/tree.c" $src
  done
done
# levels are the bits of a uint32_t: BAMR_MAX_DEPTH 32 must not build
if "$cwrap" -dimension=2 $flags -DBAMR_MAX_DEPTH=32 -c "$lib/tree.c" -o "$dir/t.o" 2> "$dir/log"; then
  echo "FAIL tree.c built with BAMR_MAX_DEPTH=32"; fails=$((fails + 1))
elif grep -q "BAMR_MAX_DEPTH must be below 32" "$dir/log"; then
  echo "ok   tree.c refuses BAMR_MAX_DEPTH=32"
else
  echo "FAIL tree.c with BAMR_MAX_DEPTH=32: not the #error"; cat "$dir/log"; fails=$((fails + 1))
fi
# the tree on a pool that gives memory back with MADV_FREE
for d in 2 3; do
  run ghosts $d "-D_BAMR_MADV_DONTNEED_RECOMMENDED_=0" tests/test_ghosts.c "$lib/tree.c" $gsrc
  run adapt  $d "-D_BAMR_MADV_DONTNEED_RECOMMENDED_=0" tests/test_adapt.c "$lib/tree.c" $src
done
finish
outputs
[ "$fails" = 0 ] && echo "all passed"
exit "$fails"
