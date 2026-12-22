#!/bin/sh
# One manifold_advect () step on the host, phase by phase (bench_advect.c):
# -O2, one thread, double, 2D and 3D, about 2^10 to 2^20 points. Run from
# libhmesh on an idle machine (and on mains power):
#   sh tests/bench_advect.sh            the levels below
#   L2="5 7" L3="1 2" sh tests/bench_advect.sh
# FLAGS: more flags (e.g. -DBAMR_SINGLE); DIMS: the dimensions (2 3).
cwrap=${CWRAP:-$(pwd)/../libc-pp/build/cwrap}
[ -x "$cwrap" ] || cwrap=cwrap
lib=$(pwd)
amr=$lib/../libb-amr
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
src="$lib/hmesh.c $lib/../libutils/bits.c $lib/../libutils/heap.c $lib/hmesh-clip.c $lib/hmesh-morton.c $lib/hmesh-tree.c $lib/hmesh-vof.c $lib/hmesh-implicit.c $amr/tree.c $amr/grid-scalar.c $amr/memindex.c $amr/voxel-memindex.c $amr/nano-vdb.c $amr/pool.c $amr/block-ghosts.c $amr/adapt.c"
for d in ${DIMS:-2 3}; do
  if [ $d = 2 ]; then levels=${L2:-5 7 9 11 13 15}; else levels=${L3:-1 2 3 4 5}; fi
  "$cwrap" -dimension=$d -D_GNU_SOURCE -std=gnu11 -I$lib -I$lib/.. -I$amr \
    -Wall -Wextra -Wno-unused-parameter -O2 -DHM_ADVECT_TIMES $FLAGS \
    tests/bench_advect.c $src -lm -o "$dir/b$d" 2> "$dir/log" ||
    { cat "$dir/log"; exit 1; }
  "$dir/b$d" $levels
done
