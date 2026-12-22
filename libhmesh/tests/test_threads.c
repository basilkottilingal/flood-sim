/*
.. The same bits on any number of threads (doc/remesh.tex, MPI and OpenMP,
.. H2): a sphere (3D) or a circle (2D) on a tree with a level jump, in a
.. vortex, moved by six steps of manifold_advect () (the second order
.. after the first), each followed by a smoothing pass (hm_smooth ()), the
.. projection onto the first mesh (hm_project ()) and the fractions made
.. again (hm_vof ()). After each step a hash of every bit that matters: the
.. points' coordinates (by id), c as manifold_advect () left it and the
.. fractions of hm_vof (), cell by cell (by leaf), and the returns. Then a
.. step of 10 dt, which must be refused (-1), nothing moved.
..
.. The test is the hash: the same line from a build without OpenMP and
.. from builds with -fopenmp run on 1, 2, 4 and 8 threads (tests/run.sh
.. compares them). The exact checks of each part are in their own tests;
.. here the mesh is also checked (hm_check (), without
.. -DEULERIAN_LAGRANGIAN, which fails on the long edges made on purpose:
.. the mesh is made before half the tree is refined).
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#include "tree.h"
#include "block-ghosts.h"
#include "hmesh-tree.h"
#include "hmesh-vof.h"
#include "hmesh-remesh.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#define D HM_DIMENSION

static int fails = 0;

/* -------- the hash: FNV-1a, 64 bits -------- */

static uint64_t hash = 0xcbf29ce484222325ull;

static void hash_bytes (const void * p, size_t n)
{
  const unsigned char * b = p;
  for (size_t i = 0; i < n; i++)
    hash = (hash ^ b[i]) * 0x100000001b3ull;
}

static void hash_mesh (const Hmesh * M)
{
  for (int k = 0; k <= M->dim; k++) {
    uint32_t n = hm_count (M, k);
    hash_bytes (&n, sizeof (n));
  }
  hm_foreach (M, 0, v)
    for (int d = 0; d < D; d++)
      hash_bytes (&hm_x (M, d)[v], sizeof (double));
}

/* every interior cell of every leaf, in leaf order */
static void hash_scalar (scalar s)
{
  const TreeCaches * tc = tree_caches ();
  BlockShape sh = tree_block_shape ();
  int m = tree_get_block_m ();
  for (int q = 0; q < tc->nleaves; q++) {
    const Real * b = block_data (tc->leaves[q].node->s, s);
    int x[3] = { 0, 0, 0 };
    for (x[2] = 0; x[2] < (D > 2 ? m : 1); x[2]++)
      for (x[1] = 0; x[1] < m; x[1]++)
        for (x[0] = 0; x[0] < m; x[0]++)
          hash_bytes (&b[block_at (sh, x)], sizeof (Real));
  }
}

/* -------- the velocity: a vortex, not linear -------- */

static double sq (double a)
{
  return a*a;
}

static void fill (face_vector uf)
{
#if D == 2
  foreach_face_x ()
    uf.x[] = (Real) (- sq (sin (M_PI*x)) * sin (2*M_PI*y));
  foreach_face_y ()
    uf.y[] = (Real) (sq (sin (M_PI*y)) * sin (2*M_PI*x));
#else
  foreach_face_x ()
    uf.x[] = (Real) (2 * sq (sin (M_PI*x)) * sin (2*M_PI*y) *
                     sin (2*M_PI*z));
  foreach_face_y ()
    uf.y[] = (Real) (- sin (2*M_PI*x) * sq (sin (M_PI*y)) *
                     sin (2*M_PI*z));
  foreach_face_z ()
    uf.z[] = (Real) (- sin (2*M_PI*x) * sin (2*M_PI*y) *
                     sq (sin (M_PI*z)));
#endif
}

#if D == 2
static double ball (double x, double y)
{
  return sqrt (sq (x - 0.5) + sq (y - 0.6)) - 0.2;
}
#else
static double ball (double x, double y, double z)
{
  return sqrt (sq (x - 0.45) + sq (y - 0.5) + sq (z - 0.55)) - 0.25;
}
#endif

/* the lower half in x (all of it, if all) refined to level to: level
   jumps across the ball */
static void refine_to (int to, int all)
{
  for (int pass = 0; pass < 4 * to; pass++) {
    const TreeCaches * tc = tree_caches ();
    int n = 0;
    Index * todo = malloc ((size_t) tc->nleaves * sizeof (Index));
    for (int q = 0; q < tc->nleaves; q++) {
      Index p = tc->leaves[q].p;
      if (p.level < to && (all || (p.i + 0.5)/(1 << p.level) < 0.5))
        todo[n++] = p;
    }
    for (int a = 0; a < n; a++)
      tree_refine (todo[a]);
    free (todo);
    if (!n)
      break;
  }
}

int main (void)
{
  /* the mesh made on the coarse tree, then half the tree refined: there
     its edges are longer than the cells, and every step counts some */
  tree (D == 2 ? 4 : 3, 4);
  if (D == 2)
    refine_to (3, 1);
  Hmesh * M = hmesh_new (D - 1);
  hm_tree_from_function (M, ball);
  refine_to (D == 2 ? 4 : 2, 0);
  face_vector uf;
  scalar c = scalar_new (), c2 = scalar_new ();
  fill (uf);
  hm_vof (M, c);
  HmRef * R = hm_ref_new (M);
  double h = tree_get_size () / (tree_get_block_m () << tree_get_depth ());
  double dt = 0.3 * h / (D == 2 ? 1 : 2);
  int threads = 1;
#ifdef _OPENMP
  threads = omp_get_max_threads ();
#endif
  printf ("%u points, %d leaves, %d thread%s\n", hm_count (M, 0),
          tree_get_nleaves (), threads, threads > 1 ? "s" : "");
  for (int s = 0; s < 6; s++) {
    int r = manifold_advect (M, uf, c, dt, uf, s ? dt : 0.);
    long sm = hm_smooth (M, 0.5, NULL), pr = hm_project (M, R, NULL);
    long left = hm_vof (M, c2);
    double e = 0;
    foreach (reduction (max:e))
      e = fmax (e, fabs (c[] - c2[]));
    hash_bytes (&r, sizeof (r));
    hash_bytes (&sm, sizeof (sm));
    hash_bytes (&pr, sizeof (pr));
    hash_bytes (&left, sizeof (left));
    hash_mesh (M);
    hash_scalar (c);
    hash_scalar (c2);
    int bad = r < 0;
#ifndef EULERIAN_LAGRANGIAN
    bad |= hm_check (M) != 0;        /* with it, long edges fail it */
#endif
    if (bad) {
      fprintf (stderr, "step %d: manifold_advect () %d, or hm_check () "
               "failed\n", s, r);
      fails++;
    }
    printf ("step %d: %d long edges, %ld smoothed, %ld projected, c off "
            "hm_vof () by %.2g, hash %016llx\n", s, r, sm, pr, e,
            (unsigned long long) hash);
  }
  /* a step too long: refused, nothing moved */
  int r = manifold_advect (M, uf, c, 10 * dt, uf, dt);
  hash_bytes (&r, sizeof (r));
  hash_mesh (M);
  if (r != -1) {
    fprintf (stderr, "a step of 10 dt: %d, not refused\n", r);
    fails++;
  }
  hm_ref_free (R);
  hmesh_free (M);
  scalar_free (c), scalar_free (c2);
  tree_destroy ();
  if (fails)
    printf ("%d failed\n", fails);
  else
    printf ("passed, %dD, hash %016llx\n", D, (unsigned long long) hash);
  return fails != 0;
}
