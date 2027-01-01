/*
.. Once a step: hm_vof_mark (), the mesh changed, hm_vof_update ()
.. (hmesh-vof.h), on a partitioned mesh, in 2D and 3D:
..   steps of a flow: the mark, hm_part_advect () without c (HM_NO_VOF),
..   hm_remesh (), the update. After every step c in every cell
..     one process       against hm_vof () from scratch
..     several           against one process's (HM_REF: a file), the
..                       remeshed mesh being the same bit for bit
..   the tree with level jumps away from the interface (each step's mesh
..   stays in the finest leaves) and a repartition halfway
..   hm_vof_update () refused, c kept, if the tree changed in between
.. Build with cwrap -DEULERIAN_LAGRANGIAN -D_MPI (tests/mpi-fork), run on
.. 1, 2, 3 ... processes (MPI_FORK_NP), one process first.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "tree.h"
#include "tree-mpi.h"
#include "block-ghosts.h"
#include "hmesh-tree.h"
#include "hmesh-vof.h"
#include "hmesh-mpi.h"
#include "hmesh-remesh.h"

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

#define DEPTH  (D == 2 ? 4 : 2)
#define STEPS  (D == 2 ? 40 : 8)

static const double tol_c = sizeof (Real) == sizeof (float) ? 3e-7 : 1e-12;

/* -------- the interface: a ball, its velocity: a shear and a swirl -------- */

#if D == 2
static double shape (double x, double y)
{
  return sqrt ((x - 0.5)*(x - 0.5) + (y - 0.47)*(y - 0.47)) - 0.17;
}
#else
static double shape (double x, double y, double z)
{
  return sqrt ((x - 0.5)*(x - 0.5) + (y - 0.47)*(y - 0.47) +
               (z - 0.52)*(z - 0.52)) - 0.15;
}
#endif

static void fill (face_vector uf)
{
#if D == 2
  foreach_face_x ()
    uf.x[] = (Real) (0.5 - 3.*(y - 0.5) + 0.3*sin (20.*y));
  foreach_face_y ()
    uf.y[] = (Real) (0.3 + 3.*(x - 0.5) + 0.3*cos (17.*x));
#else
  foreach_face_x ()
    uf.x[] = (Real) (0.5 - 3.*(y - 0.5) + 0.3*sin (20.*z));
  foreach_face_y ()
    uf.y[] = (Real) (0.3 + 3.*(x - 0.5) + 0.3*cos (17.*z));
  foreach_face_z ()
    uf.z[] = (Real) (0.4 + 0.3*sin (15.*x));
#endif
}

/* the middle of the domain at the finest level, the rest one above */
static void refine_middle (void)
{
  for (int l = tree_caches ()->leaves[0].p.level; l < DEPTH; l++) {
    const TreeCaches * tc = tree_caches ();
    Index * todo = malloc ((size_t) tc->nleaves * sizeof (Index));
    int n = 0;
    for (int q = 0; q < tc->nleaves; q++) {
      Index p = tc->leaves[q].p;
      double H = 1. / (double) (1L << p.level), far = 0.;
      int i[3] = { p.i, 0, 0 };
      i[1] = p.j;
#if D == 3
      i[2] = p.k;
#endif
      for (int d = 0; d < D; d++)
        far = fmax (far, fabs ((i[d] + 0.5) * H - 0.5) - 0.5 * H);
      if (p.level == l && (l < DEPTH - 1 || far < 0.3))
        todo[n++] = p;
    }
    for (int q = 0; q < n; q++)
      tree_refine (todo[q]);
    free (todo);
  }
}

/* c in every cell of every process, at its centre's place in the grid of
   the finest level (-1 elsewhere) */
static double * gather (scalar c, size_t * n)
{
  size_t side = (size_t) tree_get_block_m () << DEPTH;
  *n = 1;
  for (int d = 0; d < D; d++)
    *n *= side;
  double * a = malloc (*n * sizeof (double)), * b = malloc (*n *
                                                            sizeof (double));
  for (size_t i = 0; i < *n; i++)
    a[i] = -1.;
  double s = (double) side;
#if D == 2
  foreach ()
    a[(size_t) (y * s) * side + (size_t) (x * s)] = c[];
#else
  foreach ()
    a[((size_t) (z * s) * side + (size_t) (y * s)) * side +
      (size_t) (x * s)] = c[];
#endif
  MPI_Allreduce (a, b, (int) *n, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  free (a);
  return b;
}

static double differ (const double * a, const double * b, size_t n)
{
  double e = 0.;
  for (size_t i = 0; i < n; i++)
    e = fmax (e, fabs (a[i] - b[i]));
  return e;
}

int main (void)
{
  tree_replicated (DEPTH, 4);
  int rank = tree_rank (), npe = tree_npe ();
  refine_middle ();
  Hmesh * M = hmesh_new (D - 1);
  CHECK (hm_tree_from_function (M, shape) > 0, "the interface");
  scalar c = scalar_new (), c2 = scalar_new ();
  hm_vof (M, c);
  CHECK (tree_mpi_partition (NULL) == 0, "the tree partitioned");
  HmPart * P = hm_part_new (M);
  CHECK (P && hm_part_distribute (P) == 0, "distributed");
  face_vector uf;
  fill (uf);

  const char * ref = getenv ("HM_REF");
  FILE * f = ref ? fopen (ref, npe == 1 ? "wb" : "rb") : NULL;
  CHECK (!ref || f, "cannot open %s", ref);
  double h = 1. / (double) ((long) tree_get_block_m () << DEPTH);
  double L = 0.6 * h, worst = 0.;
  HmRemeshCounts r;
  long ops = 0;
  for (int t = 0; t < STEPS; t++) {
    if (t == STEPS / 2 && npe > 1) {
      const TreeCaches * tc = tree_caches ();
      double * w = malloc ((size_t) (tc->nowned + 1) * sizeof (double));
      for (int q = 0; q < tc->nowned; q++)
        w[q] = rank == 0 ? 20. : 1.;
      tree_mpi_repartition (w);
      free (w);
      CHECK (hm_part_tree_changed (P) == 0, "the repartition");
      fill (uf);
    }
    HmVofMark * K = hm_vof_mark (M);
    CHECK (K, "no mark");
    int s = hm_part_advect (P, uf, HM_NO_VOF, 0.4 * h / 2.4, uf, 0.);
    CHECK (s >= 0, "step %d: %d", t, s);
    long n = hm_remesh (M, L, 1, 0, &r);
    CHECK (n >= 0, "step %d: the remeshing", t);
    ops += r.split + r.collapse + r.flip + r.smooth + r.project;
    CHECK (hm_vof_update (M, K, c) == 0, "step %d: the update", t);

    size_t nc;
    double * a = gather (c, &nc), e = 0.;
    if (npe == 1) {
      hm_vof (M, c2);
      double * b = gather (c2, &nc);
      e = differ (a, b, nc);
      free (b);
      if (f)
        CHECK (fwrite (a, sizeof (double), nc, f) == nc, "written");
    }
    else if (f) {
      double * b = malloc (nc * sizeof (double));
      CHECK (fread (b, sizeof (double), nc, f) == nc, "read");
      e = differ (a, b, nc);
      free (b);
    }
    free (a);
    worst = fmax (worst, e);
    CHECK (e <= tol_c, "step %d: c off by %g", t, e);
  }
  if (f)
    fclose (f);

  /* the tree changed in between: refused, c as it was */
  HmVofMark * K = hm_vof_mark (M);
  double * w = malloc ((size_t) (tree_caches ()->nowned + 1) *
                       sizeof (double));
  for (int q = 0; q < tree_caches ()->nowned; q++)
    w[q] = rank == 0 ? 1. : 20.;
  if (npe > 1) {
    tree_mpi_repartition (w);
    CHECK (hm_part_tree_changed (P) == 0, "the repartition");
    size_t nc;
    double * a = gather (c, &nc);
    CHECK (hm_vof_update (M, K, c) == -1, "a changed tree: updated");
    double * b = gather (c, &nc);
    CHECK (differ (a, b, nc) == 0., "a changed tree: c written");
    free (a), free (b);
  }
  else
    hm_vof_mark_free (K);
  free (w);

  if (rank == 0)
    printf ("%d steps, moved and remeshed (%ld operations), one update each: "
            "c off by %.2g at most\n", STEPS, ops, worst);
  hm_part_free (P);
  hmesh_free (M);
  scalar_free (c), scalar_free (c2);
  tree_destroy ();
  int all = 0;
  MPI_Allreduce (&fails, &all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0)
    printf (all ? "%d failed\n" : "passed on %d processes, %dD\n",
            all ? all : npe, D);
  return all != 0;
}
