/*
.. The interface from a function on a distributed tree, in 2D and 3D
.. (doc/hmesh.tex, "The interface from a function, in parallel"):
..   G0  one lattice for every process: the tree fine in one corner only,
..       cut so that the last process holds no leaf of the finest level (and
..       the depth given to the tree deeper than any leaf). The mesh of
..       hm_tree_from_function () on each process against the one made
..       before the partition, on the whole tree: the same points, bit for
..       bit, the same simplices, the same ids. Then distributed: owned
..       once over the processes, the invariants
.. Build with cwrap -DEULERIAN_LAGRANGIAN -D_MPI (tests/mpi-fork), run on
.. 1, 2, 3 ... processes (MPI_FORK_NP).
*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <mpi.h>

#include "tree.h"
#include "tree-mpi.h"
#include "hmesh-tree.h"
#include "hmesh-mpi.h"

static int fails = 0;

#define CHECK(c, ...) do {                                        \
    if (!(c)) {                                                   \
      fprintf (stderr, "%s:%d: ", __FILE__, __LINE__);            \
      fprintf (stderr, __VA_ARGS__);                              \
      fputc ('\n', stderr);                                       \
      fails++;                                                    \
    }                                                             \
  } while (0)

#define D HM_DIMENSION

#define DEPTH  (D == 2 ? 5 : 3)        /* the finest leaves' level */

/* a ball about the middle: in the coarse leaves and the fine ones */
#if D == 2
static double shape (double x, double y)
{
  return sqrt ((x - 0.43)*(x - 0.43) + (y - 0.47)*(y - 0.47)) - 0.37;
}
#else
static double shape (double x, double y, double z)
{
  return sqrt ((x - 0.43)*(x - 0.43) + (y - 0.47)*(y - 0.47) +
               (z - 0.45)*(z - 0.45)) - 0.37;
}
#endif

/* the leaf at the origin divided, down to DEPTH */
static void refine_corner (void)
{
  for (int l = tree_get_depth (); l < DEPTH; l++) {
    const TreeCaches * tc = tree_caches ();
    for (int q = 0; q < tc->nleaves; q++) {
      Index p = tc->leaves[q].p;
      int off = p.i + p.j;
#if D == 3
      off += p.k;
#endif
      if (p.level == l && off == 0) {
        tree_refine (p);
        break;
      }
    }
  }
}

/* cut with half the weight on the leaves of level 1, last on the curve */
static int partition_coarse (void)
{
  const TreeCaches * tc = tree_caches ();
  double * w = malloc ((size_t) tc->nleaves * sizeof (double));
  int coarse = 0;
  for (int q = 0; q < tc->nleaves; q++)
    coarse += tc->leaves[q].p.level == 1;
  for (int q = 0; q < tc->nleaves; q++)
    w[q] = tc->leaves[q].p.level == 1 ?
      (double) (tc->nleaves - coarse) / coarse : 1.;
  int r = tree_mpi_partition (w);
  free (w);
  return r;
}

/* M against R, id by id: what differs */
static long differ (Hmesh * M, Hmesh * R)
{
  long bad = 0;
  for (int k = 0; k < D; k++) {
    if (hm_end (M, k) != hm_end (R, k) || hm_count (M, k) != hm_count (R, k))
      return -1;
    hm_foreach (R, k, s) {
      if (!hm_alive (M, k, s)) {
        bad++;
        continue;
      }
      for (int i = 0; k && i <= k; i++)
        bad += hm_vertex (M, k, s, i) != hm_vertex (R, k, s, i);
      for (int d = 0; !k && d < D; d++)
        bad += hm_x (M, d)[s] != hm_x (R, d)[s];
    }
  }
  return bad;
}

static void test_lattice (void)
{
  tree_replicated (DEPTH + 2, 4);
  int rank = tree_rank (), npe = tree_npe ();
  refine_corner ();
  Hmesh * R = hmesh_new (D - 1);
  long want = hm_tree_from_function (R, shape);
  CHECK (want > 0, "the interface on the whole tree: %ld", want);

  CHECK (partition_coarse () == 0, "the tree partitioned");
  int depth = tree_get_depth (), lo = depth, hi = depth;
  MPI_Allreduce (&depth, &lo, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce (&depth, &hi, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  CHECK (hi == DEPTH && (npe == 1 || lo < hi), "the depths held, %d to %d: "
         "nothing is tested", lo, hi);

  Hmesh * M = hmesh_new (D - 1);
  long added = hm_tree_from_function (M, shape);
  long bad = differ (M, R);
  CHECK (added == want && bad == 0, "rank %d, depth %d: %ld simplices, not "
         "%ld; %ld differences", rank, depth, added, want, bad);
  hmesh_free (R);

  /* distributed from there */
  HmPart * P = hm_part_new (M);
  CHECK (P && hm_part_distribute (P) == 0, "distributed");
  CHECK (hm_check (M) == 0, "the invariants");
  long own = 0, all = 0;
  hm_foreach (M, D - 1, s)
    own += hm_part_owner (P, D - 1, s) == rank;
  MPI_Allreduce (&own, &all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  CHECK (all == want, "%ld simplices owned, not %ld", all, want);
  if (rank == 0)
    printf ("one lattice: depths held %d to %d, %ld simplices on every "
            "process\n", lo, hi, want);
  hm_part_free (P);
  hmesh_free (M);
  tree_destroy ();
}

int main (void)
{
  test_lattice ();
  int rank, npe, all = 0;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  MPI_Comm_size (MPI_COMM_WORLD, &npe);
  MPI_Allreduce (&fails, &all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0)
    printf (all ? "%d failed\n" : "passed on %d processes, %dD\n",
            all ? all : npe, D);
  return all != 0;
}
