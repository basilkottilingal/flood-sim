#!/bin/sh
# The video of remeshing a partitioned surface, every round of every stage
# (README.md here): builds the case with the rounds traced and without,
# runs both, checks that they made the same mesh, then draws the trace.
#
#   sh tools/remesh-video/run.sh [DIR]     DIR: the traces, the video
#                                          (default remesh-video.out here)
#
# Environment: NP (processes, 4), CHECK=1 (also the trace on 1 process: the
# same rounds and winners, and the held sets checked every round), STILLS
# (frames to write as .png instead of the video, "10 200"), JOBS
# (processes drawing, 3/4 of the cores), and trace.c's.
# Needs numpy, PIL and GStreamer (vp9enc, webmmux).
set -e
here=$(cd "$(dirname "$0")" && pwd); lib=$(cd "$here/../.." && pwd)
amr=$lib/../libb-amr
out=${1:-$here/remesh-video.out}; mkdir -p "$out"; out=$(cd "$out" && pwd)
np=${NP:-4}
cwrap=$lib/../libc-pp/build/cwrap
[ -x "$cwrap" ] || cwrap=cwrap
src="$lib/hmesh.c $lib/../libutils/bits.c $lib/../libutils/heap.c \
  $lib/hmesh-clip.c $lib/hmesh-morton.c $lib/hmesh-tree.c $lib/hmesh-vof.c \
  $lib/hmesh-implicit.c $lib/hmesh-mpi.c $lib/hmesh-output.c \
  $lib/hmesh-remesh.c $amr/tree.c $amr/grid-scalar.c $amr/memindex.c \
  $amr/voxel-memindex.c $amr/nano-vdb.c $amr/pool.c $amr/block-ghosts.c \
  $amr/adapt.c $amr/tree-mpi.c $amr/tests/mpi-fork/mpi.c"

build () {   # program, flags...
  prog=$1; shift
  "$cwrap" -dimension=3 -D_GNU_SOURCE -std=gnu11 -O2 -Wall -Wextra \
    -Wno-unused-parameter -D_MPI -DEULERIAN_LAGRANGIAN "$@" -I"$lib" \
    -I"$lib/.." -I"$amr" -I"$amr/tests/mpi-fork" "$here/trace.c" $src -lm \
    -o "$out/$prog" 2> "$out/$prog.log" || { cat "$out/$prog.log"; exit 1; }
}

all () {   # waits for the jobs given; fails if one did
  for j in "$@"; do wait "$j" || exit 1; done
}

# the builds together, then the runs together (np processes each)
rm -f "$out"/trace.[0-9]* "$out"/one.[0-9]* "$out"/again.[0-9]*
gcc -O3 -march=native -Wall -Wextra -shared -fPIC \
  "$here/raster.c" -lm -o "$out/raster.so"
build traced -DHM_REMESH_TRACE & j1=$!
build plain & j2=$!
[ -z "$CHECK" ] || build checked -DHM_REMESH_TRACE -DHM_REMESH_CHECK & j3=$!
all $j1 $j2 $j3
MPI_FORK_NP=$np OUT=$out/trace "$out/traced" > "$out/traced.txt" & j1=$!
MPI_FORK_NP=$np "$out/plain" > "$out/plain.txt" & j2=$!
[ -z "$CHECK" ] || MPI_FORK_NP=1 OUT=$out/one "$out/checked" \
  > "$out/one.txt" & j3=$!
[ -z "$CHECK" ] || MPI_FORK_NP=$np OUT=$out/again "$out/checked" \
  > "$out/again.txt" & j4=$!
all $j1 $j2 $j3 $j4
cat "$out/traced.txt"
cmp "$out/traced.txt" "$out/plain.txt"
echo "traced and not traced: the same mesh and counts"
one=
if [ -n "$CHECK" ]; then
  cmp "$out/traced.txt" "$out/one.txt"
  cmp "$out/traced.txt" "$out/again.txt"
  rm -f "$out"/again.[0-9]*
  echo "1 process and $np: the same mesh and counts"
  one="--same $out/one"
fi
[ -n "$TRACE_ONLY" ] && exit 0
python3 "$here/remesh_video.py" "$out/trace" "$out/remesh.webm" \
  --counts "$out/traced.txt" $one ${JOBS:+--jobs $JOBS} \
  ${STILLS:+--stills $STILLS}
