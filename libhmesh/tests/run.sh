#!/bin/sh
# libhmesh's tests, in 1, 2 and 3 dimensions, double and float, under
# AddressSanitizer and UBSan, failing on any warning; then once at -O2 for
# the times (QUICK=1 leaves that out). Run from libhmesh:
#   sh tests/run.sh
#   test_hmesh.c   the mesh alone
#   test_tree.c    the mesh in libb-amr's tree (hmesh-tree.h); with
#                  -DEULERIAN_LAGRANGIAN, edges shorter than the cells
#   test_clip.c    the mesh cut to a box (hm_clip ())
#   test_vof.c     volume fractions from the manifold (hm_vof ()), 2D, 3D
#   test_cubes.c   the pieces of an interface in a cube (hm_cube_table ()),
#                  every case, then random lattices, 2D, 3D
#   test_implicit.c  the interface f = 0 (hm_from_function ()), 2D, 3D
#   test_advect.c  the manifold moved and c updated (manifold_advect ());
#                  hm_vof_mark () and hm_vof_update ()
#   test_vof_step.c  a step moved and remeshed, c updated once after both:
#                  against hm_vof () on one process (double and float),
#                  then one process's on 2-4 (-D_MPI)
#   test_threads.c manifold_advect (), hm_smooth (), hm_project (),
#                  hm_vof () on OpenMP threads: the hash of every bit
#                  equal to a build without OpenMP (2 and 4 threads; 4
#                  only, without -DEULERIAN_LAGRANGIAN, with QUICK=1)
#   test_sort.c    the sort of Morton keys (hm_sort_keys ())
#   test_quality.c shape measures and their statistics (hm_quality ())
#   test_remesh.c  edge split and collapse, and their loops
#                  (hmesh-remesh.h): counts, Euler characteristic,
#                  orientation, content, fields, the link condition, a
#                  refusal leaving the mesh bit for bit
#   test_output.c  the mesh to a .hmesh file and back (hm_output (),
#                  hm_restart ()): the file read by the test, the
#                  restart simplex by simplex, the same bytes again, the
#                  other precision, corrupted files refused
#   test_part_output.c  the partitioned mesh to a .hmesh file and back
#                  (hm_output (), hm_restart () with a partition): the
#                  bytes of one process on any number, the restart's
#                  held set, a step after it, refusals; 1-4 processes
#   test_part_remesh.c  remeshing a partitioned mesh in rounds
#                  (hm_split_long () so far): the same as one process,
#                  bit for bit by positions; held sets, owners, cofaces by
#                  brute force; 1-4 processes; then built with -fopenmp,
#                  on 3 processes x 4 threads (and 2 x 2, 4 x 8 without
#                  QUICK=1): against one process by positions, and its
#                  whole output the same as the build without OpenMP on
#                  as many processes
#   test_part_implicit.c  the interface from a function on a distributed
#                  tree: one lattice, the same mesh on every process; then
#                  hm_tree_march (), each process its part, and
#                  hm_part_from_function (), its partition, and
#                  hm_vof_function (), its volume fractions, and
#                  hm_check_function (), the features too small; 1-4
#   test_onto.c    the points put back on f = 0 (hm_project_function ()),
#                  and the remeshing that does it (hm_remesh_function ()),
#                  2D, 3D, 1 to 4 processes, and with OpenMP
#   test_part.c    the partitioned mesh (hmesh-mpi.h): held sets, owners,
#                  cofaces against brute force; then steps
#                  (hm_part_advect ()) against one process's: positions
#                  bit for bit, connectivity, held sets again, c; 2D and
#                  3D on 1-4 processes (-D_MPI, libb-amr's tests/mpi-fork)
# FROM=part: only the partitioned tests (to resume a stopped run).
# CWRAP: the cwrap to build with (default ../libc-pp/build/cwrap, else cwrap
# on the PATH).
cwrap=${CWRAP:-$(pwd)/../libc-pp/build/cwrap}
[ -x "$cwrap" ] || cwrap=cwrap
lib=$(pwd)
amr=$lib/../libb-amr
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
src="$lib/hmesh.c $lib/../libutils/bits.c $lib/../libutils/heap.c"
csrc="$src $lib/hmesh-clip.c"
tsrc="$csrc $lib/hmesh-morton.c $lib/hmesh-tree.c $lib/hmesh-vof.c $lib/hmesh-implicit.c $amr/tree.c $amr/grid-scalar.c $amr/memindex.c $amr/voxel-memindex.c $amr/nano-vdb.c $amr/pool.c $amr/block-ghosts.c $amr/adapt.c"
warn="-Wall -Wextra -Wshadow -Wconversion -Wsign-conversion -Wno-float-conversion"
flags="-D_GNU_SOURCE -std=gnu11 -I$lib -I$lib/.."
san="-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all"
fails=0
msrc="$lib/hmesh-morton.c $src"

runenv=    # the environment of a run: MPI_FORK_NP=3

# name, dimension, threads, flags...: test_threads.c built without OpenMP
# and with it, its last line (the hash) the same on each number of threads
run_threads () {
  name=$1 d=$2 nts=$3
  shift 3
  ok=1 out= ref=
  for omp in "" "-fopenmp -foffload=disable"; do
    exe=$dir/t${omp:+omp}
    if ! "$cwrap" -dimension=$d $flags "$@" $omp tests/test_threads.c $thsrc -lm -o "$exe" 2> "$dir/log" ||
       grep -v 'mem_destroy\|^In file\|^ *[0-9]* |\|^ *|' "$dir/log" | grep -q 'warning\|error'; then
      ok=0; cat "$dir/log"
    fi
  done
  if [ $ok = 1 ]; then
    ref=$("$dir/t" 2>&1 | tail -1)
    echo "$ref" | grep -q '^passed' || ok=0
    for t in $nts; do
      out=$(OMP_NUM_THREADS=$t "$dir/tomp" 2>&1 | tail -1)
      [ "$out" = "$ref" ] || { ok=0; echo "     $t threads: $out"; }
    done
  fi
  if [ $ok = 1 ]; then
    echo "ok   $name, ${d}D: the same on $nts threads; $ref"
  else
    echo "FAIL $name, ${d}D: without OpenMP $ref"
    fails=$((fails + 1))
  fi
}
# name, dimension, NPxT pairs, flags...: test_part_remesh.c with -fopenmp
# on NP processes of T threads; against HM_REF, and its whole output that
# of the build without OpenMP on NP processes ($dir/pr-D-NP.txt, kept by
# the runs before)
run_part_threads () {
  name=$1 d=$2 pairs=$3
  shift 3
  ok=1 bad=
  if ! "$cwrap" -dimension=$d $flags "$@" -fopenmp -foffload=disable tests/test_part_remesh.c $psrc -lm -o "$dir/tpomp" 2> "$dir/log" ||
     grep -v 'mem_destroy\|^In file\|^ *[0-9]* |\|^ *|' "$dir/log" | grep -q 'warning\|error'; then
    ok=0; cat "$dir/log"
  fi
  for p in $pairs; do
    [ $ok = 1 ] || break
    np=${p%x*} t=${p#*x}
    if ! env MPI_FORK_NP=$np OMP_NUM_THREADS=$t HM_REF=$dir/remeshref-${d}D "$dir/tpomp" > "$dir/tpomp.txt" 2>&1; then
      ok=0; tail -12 "$dir/tpomp.txt"
    elif ! cmp -s "$dir/tpomp.txt" "$dir/pr-$d-$np.txt"; then
      ok=0; bad="$bad $p"; diff "$dir/pr-$d-$np.txt" "$dir/tpomp.txt" | head -6
    fi
  done
  if [ $ok = 1 ]; then
    echo "ok   $name, ${d}D: the same on$(echo " $pairs" | sed 's/ / /g') (processes x threads); $(tail -1 "$dir/tpomp.txt")"
  else
    echo "FAIL $name, ${d}D:$bad"
    fails=$((fails + 1))
  fi
}
run () {   # name, dimension, test, sources, flags...
  name=$1 d=$2 test=$3 sources=$4
  shift 4
  out=
  if "$cwrap" -dimension=$d $flags "$@" "$test" $sources -lm -o "$dir/t" 2> "$dir/log" &&
     ! grep -v 'mem_destroy\|^In file\|^ *[0-9]* |\|^ *|' "$dir/log" | grep -q 'warning\|error' &&
     out=$(env $runenv "$dir/t" 2>&1); then
    echo "ok   $name, ${d}D: $(echo "$out" | tail -1)"
    echo "$out" | sed '$d' | sed 's/^/     /'
  else
    echo "FAIL $name, ${d}D"; cat "$dir/log"; echo "$out" | tail -12
    fails=$((fails + 1))
  fi
}

for d in $([ "$FROM" = part ] || echo ${DIMS:-1 2 3}); do
  # the sort
  run "sort, sanitizers" $d tests/test_sort.c "$msrc" $warn $san
  if [ -z "$QUICK" ]; then
    export HM_SORT_BENCH=1
    run "sort, -O2, times" $d tests/test_sort.c "$msrc" $warn -O2
    unset HM_SORT_BENCH
  fi
  # the mesh alone, every warning of its own
  run "mesh, double, sanitizers" $d tests/test_hmesh.c "$src" $warn $san
  run "mesh, float, sanitizers" $d tests/test_hmesh.c "$src" $warn $san -DBAMR_SINGLE
  [ -n "$QUICK" ] || run "mesh, double, -O2" $d tests/test_hmesh.c "$src" $warn -O2
  run "quality, double, sanitizers" $d tests/test_quality.c "$src $lib/hmesh-quality.c" $warn $san
  run "quality, float, sanitizers" $d tests/test_quality.c "$src $lib/hmesh-quality.c" $warn $san -DBAMR_SINGLE
  run "quality, EULERIAN_LAGRANGIAN" $d tests/test_quality.c "$src $lib/hmesh-quality.c" $warn $san -DEULERIAN_LAGRANGIAN
  run "remesh, double, sanitizers" $d tests/test_remesh.c "$csrc $lib/hmesh-remesh.c" $warn $san
  run "remesh, float, sanitizers" $d tests/test_remesh.c "$csrc $lib/hmesh-remesh.c" $warn $san -DBAMR_SINGLE
  # with -DEULERIAN_LAGRANGIAN hmesh-remesh.c holds the rounds on a
  # partitioned mesh: the tree and hmesh-mpi.c linked, libb-amr's warnings
  run "remesh, EULERIAN_LAGRANGIAN" $d tests/test_remesh.c "$tsrc $amr/tree-mpi.c $lib/hmesh-mpi.c $lib/hmesh-remesh.c" -Wall -Wextra -Wno-unused-parameter -I$amr $san -DEULERIAN_LAGRANGIAN
  run "output, double, sanitizers" $d tests/test_output.c "$msrc $lib/hmesh-output.c" $warn $san
  run "output, float, sanitizers" $d tests/test_output.c "$msrc $lib/hmesh-output.c" $warn $san -DBAMR_SINGLE
  # with -DEULERIAN_LAGRANGIAN hmesh-output.c holds the partitioned
  # paths: the tree and hmesh-mpi.c linked, libb-amr's warnings
  run "output, EULERIAN_LAGRANGIAN" $d tests/test_output.c "$tsrc $amr/tree-mpi.c $lib/hmesh-mpi.c $lib/hmesh-output.c" -Wall -Wextra -Wno-unused-parameter -I$amr $san -DEULERIAN_LAGRANGIAN
  run "clip, double, sanitizers" $d tests/test_clip.c "$csrc" $warn $san
  run "clip, float, sanitizers" $d tests/test_clip.c "$csrc" $warn $san -DBAMR_SINGLE
  # in the tree: libb-amr's sources with its own warnings (-Wall -Wextra)
  run "tree, double, sanitizers" $d tests/test_tree.c "$tsrc" -Wall -Wextra -Wno-unused-parameter -I$amr $san
  run "tree, float, sanitizers" $d tests/test_tree.c "$tsrc" -Wall -Wextra -Wno-unused-parameter -I$amr $san -DBAMR_SINGLE
  [ -n "$QUICK" ] || run "tree, double, -O2" $d tests/test_tree.c "$tsrc" -Wall -Wextra -Wno-unused-parameter -I$amr -O2
  # edges shorter than the cells: the tree's checks, and the mesh alone
  # unchanged with no cell size given
  run "tree, EULERIAN_LAGRANGIAN, sanitizers" $d tests/test_tree.c "$tsrc" -Wall -Wextra -Wno-unused-parameter -I$amr $san -DEULERIAN_LAGRANGIAN
  run "mesh, EULERIAN_LAGRANGIAN, sanitizers" $d tests/test_hmesh.c "$src" $warn $san -DEULERIAN_LAGRANGIAN
  # volume fractions: a curve in 2D, a surface in 3D (m = D - 1)
  if [ "$d" != 1 ]; then
    run "cubes, double, sanitizers" $d tests/test_cubes.c "$src $lib/hmesh-cubes.c" $warn $san
    run "cubes, float, sanitizers" $d tests/test_cubes.c "$src $lib/hmesh-cubes.c" $warn $san -DBAMR_SINGLE
    run "vof, double, sanitizers" $d tests/test_vof.c "$tsrc" -Wall -Wextra -Wno-unused-parameter -I$amr $san
    run "vof, float, sanitizers" $d tests/test_vof.c "$tsrc" -Wall -Wextra -Wno-unused-parameter -I$amr $san -DBAMR_SINGLE
    run "implicit, double, sanitizers" $d tests/test_implicit.c "$tsrc" -Wall -Wextra -Wno-unused-parameter -I$amr $san
    run "implicit, float, EULERIAN_LAGRANGIAN" $d tests/test_implicit.c "$tsrc" -Wall -Wextra -Wno-unused-parameter -I$amr $san -DBAMR_SINGLE -DEULERIAN_LAGRANGIAN
    run "advect, double, sanitizers" $d tests/test_advect.c "$tsrc" -Wall -Wextra -Wno-unused-parameter -I$amr $san
    run "advect, float, sanitizers" $d tests/test_advect.c "$tsrc" -Wall -Wextra -Wno-unused-parameter -I$amr $san -DBAMR_SINGLE
    thsrc="$tsrc $lib/hmesh-remesh.c"
    if [ -n "$QUICK" ]; then
      run_threads "threads, sanitizers" $d 4 -Wall -Wextra -Wno-unused-parameter -I$amr $san
    else
      run_threads "threads, sanitizers" $d "2 4" -Wall -Wextra -Wno-unused-parameter -I$amr $san
      thsrc="$thsrc $amr/tree-mpi.c $lib/hmesh-mpi.c $lib/hmesh-output.c"
      run_threads "threads, EULERIAN_LAGRANGIAN" $d "2 4" -Wall -Wextra -Wno-unused-parameter -I$amr $san -DEULERIAN_LAGRANGIAN
    fi
  fi
done
# the partitioned mesh: on 1 to 4 processes forked by libb-amr's stand-in
psrc="$tsrc $lib/hmesh-march.c $lib/hmesh-quality.c $lib/hmesh-cubes.c $amr/tree-mpi.c $amr/tests/mpi-fork/mpi.c $lib/hmesh-mpi.c $lib/hmesh-output.c $lib/hmesh-remesh.c"
for d in 2 3; do
  case " ${DIMS:-1 2 3} " in *" $d "*) ;; *) continue ;; esac
  for np in 1 2 3 4; do
    runenv="MPI_FORK_NP=$np HM_REF=$dir/ref-${d}D"   # 1 process writes it
    run "partition, $np processes" $d tests/test_part.c "$psrc" -Wall -Wextra -Wno-unused-parameter -I$amr -I$amr/tests/mpi-fork -D_MPI -DEULERIAN_LAGRANGIAN $san
  done
  # 8 processes: leaves whose face neighbours' owners the corners miss
  # (each leaf's touching peers against the gathered boxes)
  if [ "$d" = 2 ]; then
    runenv="MPI_FORK_NP=8 HM_REF=$dir/ref-${d}D"
    run "partition, 8 processes" $d tests/test_part.c "$psrc" -Wall -Wextra -Wno-unused-parameter -I$amr -I$amr/tests/mpi-fork -D_MPI -DEULERIAN_LAGRANGIAN $san
  fi
  for np in 1 2 3 4; do
    runenv="MPI_FORK_NP=$np HM_REF=$dir/partref-${d}D"   # 1 process writes it
    run "interface on a distributed tree, $np processes" $d tests/test_part_implicit.c "$psrc" -Wall -Wextra -Wno-unused-parameter -I$amr -I$amr/tests/mpi-fork -D_MPI -DEULERIAN_LAGRANGIAN $san
  done
  for np in 1 2 3 4; do
    runenv="MPI_FORK_NP=$np HM_REF=$dir/ontoref-${d}D"   # 1 process writes it
    run "onto f = 0, $np processes" $d tests/test_onto.c "$psrc" -Wall -Wextra -Wno-unused-parameter -I$amr -I$amr/tests/mpi-fork -D_MPI -DEULERIAN_LAGRANGIAN $san
  done
  runenv="MPI_FORK_NP=2 OMP_NUM_THREADS=4 HM_REF=$dir/ontoref-${d}D"
  run "onto f = 0, 2 processes of 4 threads" $d tests/test_onto.c "$psrc" -Wall -Wextra -Wno-unused-parameter -I$amr -I$amr/tests/mpi-fork -D_MPI -DEULERIAN_LAGRANGIAN $san -fopenmp -foffload=disable
  for np in 1 2 3 4; do
    runenv="MPI_FORK_NP=$np HM_REF=$dir/stepref-${d}D"   # 1 process writes it
    run "one c update a step, $np processes" $d tests/test_vof_step.c "$psrc" -Wall -Wextra -Wno-unused-parameter -I$amr -I$amr/tests/mpi-fork -D_MPI -DEULERIAN_LAGRANGIAN $san
  done
  runenv="MPI_FORK_NP=1"
  run "one c update a step, float" $d tests/test_vof_step.c "$psrc" -Wall -Wextra -Wno-unused-parameter -I$amr -I$amr/tests/mpi-fork -D_MPI -DEULERIAN_LAGRANGIAN $san -DBAMR_SINGLE
  for np in 1 2 3 4; do
    runenv="MPI_FORK_NP=$np HM_OUT_REF=$dir/outref-${d}D"   # 1 process writes it
    run "partitioned output, $np processes" $d tests/test_part_output.c "$psrc" -Wall -Wextra -Wno-unused-parameter -I$amr -I$amr/tests/mpi-fork -D_MPI -DEULERIAN_LAGRANGIAN $san
  done
  for np in 1 2 3 4; do
    runenv="MPI_FORK_NP=$np HM_REF=$dir/remeshref-${d}D"   # 1 process writes it
    run "partitioned remesh, $np processes" $d tests/test_part_remesh.c "$psrc" -Wall -Wextra -Wno-unused-parameter -I$amr -I$amr/tests/mpi-fork -D_MPI -DEULERIAN_LAGRANGIAN -DHM_REMESH_CHECK $san
    echo "$out" > "$dir/pr-$d-$np.txt"
  done
  runenv=
  if [ -n "$QUICK" ]; then pairs="3x4"; else pairs="2x2 3x4 4x8"; fi
  run_part_threads "partitioned remesh, threads" $d "$pairs" -Wall -Wextra -Wno-unused-parameter -I$amr -I$amr/tests/mpi-fork -D_MPI -DEULERIAN_LAGRANGIAN -DHM_REMESH_CHECK $san
  runenv="MPI_FORK_NP=3 HM_REF=$dir/remeshref-${d}D"   # the refreshes deferred
  run "partitioned remesh, refreshes deferred, 3 processes" $d tests/test_part_remesh.c "$psrc" -Wall -Wextra -Wno-unused-parameter -I$amr -I$amr/tests/mpi-fork -D_MPI -DEULERIAN_LAGRANGIAN -DHM_REMESH_CHECK -DTEST_DEFERRED $san
  runenv=
done
[ "$fails" = 0 ] && echo "all passed"
exit "$fails"
