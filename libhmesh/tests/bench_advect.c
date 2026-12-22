/*
.. The cost of one manifold_advect () step on the host, phase by phase
.. (hm_advect_times, -DHM_ADVECT_TIMES): the baseline of the GPU plan
.. (doc/gpu-plan.md, M0). Built with cwrap and libb-amr, -O2, one thread.
..
.. A circle (2D) or a sphere (3D) of radius 0.15 in a vortex: the single
.. vortex of Rider and Kothe in 2D, LeVeque's deformation in 3D, sampled on
.. the faces. The tree is refined to level L near the interface only (a
.. band of two cells of each leaf, then 2:1 balance); the mesh has edges of
.. about half the finest cell, as hm_tree_from_function () makes them:
..   2D  a polygon of N = ceil (2 pi r / (h / 2)) points
..   3D  hm_from_function () on the sphere's box, lattice h / 2
.. Steps are second order (uf_prev = uf, dt_prev = dt: the velocity read
.. twice a point, at x and at the midpoint), dt = 0.3 h / max |u|. One
.. step to warm up (the point cache's first sort, the allocations), then
.. steps until 2 s or 20 steps (3 at least).
..
.. Usage: bench_advect L ... (default 3 4, a quick check). Prints one line
.. a level: the points, leaves, cut cells, peak memory, then each phase in
.. ns a point and the step in ms; then hm_tree_cell_size () alone, ns a
.. point (a part of the displacement phase: the CFL check walks the tree).
..
.. References: W. J. Rider, D. B. Kothe, Reconstructing volume tracking,
.. J. Comput. Phys. 141 (1998); R. J. LeVeque, High-resolution conservative
.. algorithms for advection in incompressible flow, SIAM J. Numer. Anal. 33
.. (1996).
*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <sys/resource.h>

#include "tree.h"
#include "block-ghosts.h"
#include "hmesh-tree.h"
#include "hmesh-vof.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#define D HM_DIMENSION

#ifndef HM_ADVECT_TIMES
#error "build with -DHM_ADVECT_TIMES"
#endif

static const double R = 0.15;
#if D == 2
static const double C[3] = { 0.5, 0.75, 0 }, UMAX = 1;
#else
static const double C[3] = { 0.35, 0.35, 0.35 }, UMAX = 2;
#endif

static double now (void)
{
  struct timespec ts;
  clock_gettime (CLOCK_MONOTONIC, &ts);
  return (double) ts.tv_sec + 1e-9 * (double) ts.tv_nsec;
}

/* -------- the velocity -------- */

static double sq (double a)
{
  return a*a;
}

#if D == 2
static double ux (double x, double y)
{
  return - sq (sin (M_PI*x)) * sin (2*M_PI*y);
}

static double uy (double x, double y)
{
  return sq (sin (M_PI*y)) * sin (2*M_PI*x);
}
#else
static double ux (double x, double y, double z)
{
  return 2 * sq (sin (M_PI*x)) * sin (2*M_PI*y) * sin (2*M_PI*z);
}

static double uy (double x, double y, double z)
{
  return - sin (2*M_PI*x) * sq (sin (M_PI*y)) * sin (2*M_PI*z);
}

static double uz (double x, double y, double z)
{
  return - sin (2*M_PI*x) * sin (2*M_PI*y) * sq (sin (M_PI*z));
}
#endif

static void fill (face_vector uf)
{
#if D == 2
  foreach_face_x ()
    uf.x[] = (Real) ux (x, y);
  foreach_face_y ()
    uf.y[] = (Real) uy (x, y);
#else
  foreach_face_x ()
    uf.x[] = (Real) ux (x, y, z);
  foreach_face_y ()
    uf.y[] = (Real) uy (x, y, z);
  foreach_face_z ()
    uf.z[] = (Real) uz (x, y, z);
#endif
}

/* -------- the tree: level L near the interface -------- */

/* does the leaf p's box, padded by pad, meet the sphere |x - C| = R? */
static int near (Index p, double pad)
{
  double H = tree_get_size () / (double) (1L << p.level);
  int ijk[3] = { p.i, 0, 0 };
#if D > 1
  ijk[1] = p.j;
#endif
#if D > 2
  ijk[2] = p.k;
#endif
  double dmin = 0, dmax = 0;
  for (int d = 0; d < D; d++) {
    double lo = tree_get_origin (d) + ijk[d] * H - pad, hi = lo + H + 2*pad;
    double c = C[d] < lo ? lo : C[d] > hi ? hi : C[d];
    dmin += sq (c - C[d]);
    dmax += sq (fmax (fabs (lo - C[d]), fabs (hi - C[d])));
  }
  return sqrt (dmin) <= R && sqrt (dmax) >= R;
}

static void refine_near (int L)
{
  for (;;) {
    const TreeCaches * tc = tree_caches ();
    int n = 0;
    Index * todo = malloc ((size_t) tc->nleaves * sizeof (Index));
    for (int q = 0; q < tc->nleaves; q++) {
      Index p = tc->leaves[q].p;
      double h = tree_get_size () / (double) (1L << p.level) /
        tree_get_block_m ();
      if (p.level < L && near (p, 2*h))
        todo[n++] = p;
    }
    for (int a = 0; a < n; a++)
      tree_refine (todo[a]);
    free (todo);
    if (!n)
      break;
  }
}

/* -------- the mesh -------- */

#if D == 3
static double sphere (double x, double y, double z)
{
  return sqrt (sq (x - C[0]) + sq (y - C[1]) + sq (z - C[2])) - R;
}
#endif

static void make_mesh (Hmesh * M, double h)
{
#if D == 2
  uint32_t n = (uint32_t) ceil (2*M_PI*R / (0.5*h)), v[2];
  for (uint32_t i = 0; i < n; i++) {
    double t = 2*M_PI*i / n, x[2] = { C[0] + R*cos (t), C[1] + R*sin (t) };
    hm_vertex_add (M, x);
  }
  for (uint32_t i = 0; i < n; i++) {
    v[0] = i, v[1] = (i + 1) % n;      /* anticlockwise: the phase inside */
    hm_add (M, 1, v);
  }
#else
  double pad = h, lo[3];
  for (int d = 0; d < 3; d++)
    lo[d] = C[d] - R - pad;
  double size = 2*(R + pad);
  hm_from_function (M, sphere, lo, size, (int) ceil (size / (0.5*h)));
#endif
}

/* -------- one level -------- */

static volatile double sink;          /* keeps a timed loop's result */

static void bench (int L)
{
  tree (L, 4);
  refine_near (L);
  double h = tree_get_size () / (tree_get_block_m () << L);
  face_vector uf;
  scalar c = scalar_new ();
  fill (uf);
  Hmesh * M = hmesh_new (D - 1);
  make_mesh (M, h);
  if (hm_tree_bind (M) < 0) {
    fprintf (stderr, "bench_advect: hm_tree_bind () failed\n");
    exit (1);
  }
  hm_vof (M, c);
  /* the phase's volume: a check of the mesh's orientation */
  double vol = 0;
  foreach (reduction (+:vol))
    vol += c[] * pow (Delta, D);
  double want = D == 2 ? M_PI*R*R : 4./3.*M_PI*R*R*R;
  if (fabs (vol - want) > 1e-2 * want) {    /* the orientation only */
    fprintf (stderr, "bench_advect: volume %g, not %g\n", vol, want);
    exit (1);
  }
  long cut = 0;
  foreach (reduction (+:cut))
    cut += c[] > 0 && c[] < 1;
  uint32_t n = hm_count (M, 0);
  double dt = 0.3 * h / UMAX;

  int r = manifold_advect (M, uf, c, dt, uf, dt);   /* warm up */
  for (int p = 0; p < HM_PHASES; p++)
    hm_advect_times[p] = 0;
  int steps = 0, refused = r < 0;
  double t0 = now (), t;
  do {
    refused += manifold_advect (M, uf, c, dt, uf, dt) < 0;
    steps++;
    t = now () - t0;
  } while (steps < 20 && (steps < 3 || t < 2));

  /* hm_tree_cell_size () alone, once a point */
  double tc0 = now (), hsum = 0;
  hm_foreach (M, 0, v) {
    double x[3] = { 0, 0, 0 };
    for (int d = 0; d < D; d++)
      x[d] = hm_x (M, d)[v];
    hsum += hm_tree_cell_size (M, x);
  }
  double tcs = now () - tc0;
  sink = hsum;

  struct rusage ru;
  getrusage (RUSAGE_SELF, &ru);
  printf ("%dD L %2d  points %8u  leaves %7d  cut %8ld  steps %2d  "
          "refused %d  %5.0f MB |", D, L, n, tree_get_nleaves (), cut,
          steps, refused, ru.ru_maxrss / 1024.);
  double total = 0;
  for (int p = 0; p < HM_PHASES; p++) {
    total += hm_advect_times[p];
    printf (" %7.1f", 1e9 * hm_advect_times[p] / steps / n);
  }
  printf (" | %8.2f ms | cell size %6.1f ns\n", 1e3 * total / steps,
          1e9 * tcs / n);
  fflush (stdout);
  hmesh_free (M);
  scalar_free (c);
  tree_destroy ();
}

int main (int argc, char ** argv)
{
  int threads = 1;
#ifdef _OPENMP
  threads = omp_get_max_threads ();
#endif
  printf ("threads %d\n", threads);
  printf ("ns a point a step:   cache  ghosts  leaves displace  candid"
          "    move     cut   write   edges\n");
  if (argc < 2) {
    bench (3);
    bench (4);
  }
  for (int a = 1; a < argc; a++)
    bench (atoi (argv[a]));
  return 0;
}
