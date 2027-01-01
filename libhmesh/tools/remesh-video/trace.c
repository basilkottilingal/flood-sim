/*
.. The case of the remeshing video: a sphere (from marching simplices, its
.. triangles uneven, the shortest edges collapsed) in a steady flow that
.. bends and stretches it, on a partitioned mesh. hm_remesh () first (IT0
.. iterations), then CYCLES times STEPS steps of hm_part_advect () and one
.. iteration; the tree repartitioned by the points in its leaves every
.. REPART cycles, as the surface leaves some processes' parts for others'.
..
.. Built with -DHM_REMESH_TRACE, each process appends to OUT.RANK a record
.. at every call of hm_remesh_trace () and after every step: what it owns.
.. No MPI call is made for it, so the rounds are those of any run. A
.. record, little-endian:
..
..   char   magic [4] "HMTR", stage [12]
..   int32  round, after, k, np, nt, ncand, nwin, held
..   np points      u64 gid, f64 x [3]            (the points owned)
..   np             u8 colour (255: none)
..   nt triangles   u64 gid [3]                   (the triangles owned)
..   ncand, nwin    u64 gid [k + 1]               (candidates, winners)
..
.. held: the triangles held, the ghosts with the owned. remesh_video.py
.. puts the processes' records together, checks them and draws them.
..
.. At the end rank 0 prints the counts and a hash of the mesh: the sum of
.. a hash of each triangle's corners' positions, the same for the same
.. mesh whatever the number of processes, traced or not.
..
.. Environment: OUT (default trace), L (target length, in cells, 0.66),
.. IT0 (2), CYCLES (28), STEPS (5), CFL (0.4), REPART (2; 0 never).
.. Build and run: run.sh.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>
#include "tree.h"
#include "tree-mpi.h"
#include "block-ghosts.h"
#include "hmesh.h"
#include "hmesh-tree.h"
#include "hmesh-implicit.h"
#include "hmesh-vof.h"
#include "hmesh-mpi.h"
#include "hmesh-remesh.h"
#include "hmesh-remesh-impl.h"
#include "hmesh-mpi-impl.h"          /* P->M */

#if CWRAP_DIMENSION != 3
# error "a surface: -dimension=3"
#endif

#define DEPTH 2                       /* 64 cells an axis */

static const double R0 = 0.2, C0[3] = { 0.46, 0.42, 0.42 };

static double shape (double x, double y, double z)
{
  return sqrt ((x - C0[0]) * (x - C0[0]) + (y - C0[1]) * (y - C0[1]) +
               (z - C0[2]) * (z - C0[2])) - R0;
}

/* LeVeque's deformation flow, of no divergence, 0 through the walls */
static void fill (face_vector uf)
{
  foreach_face_x ()
    uf.x[] = (Real) (2. * sin (M_PI * x) * sin (M_PI * x) *
                     sin (2. * M_PI * y) * sin (2. * M_PI * z));
  foreach_face_y ()
    uf.y[] = (Real) (- sin (2. * M_PI * x) * sin (M_PI * y) *
                     sin (M_PI * y) * sin (2. * M_PI * z));
  foreach_face_z ()
    uf.z[] = (Real) (- sin (2. * M_PI * x) * sin (2. * M_PI * y) *
                     sin (M_PI * z) * sin (M_PI * z));
}

static double number (const char * name, double otherwise)
{
  const char * s = getenv (name);
  return s ? atof (s) : otherwise;
}

/* -------- the records -------- */

#ifdef HM_REMESH_TRACE
static FILE * out = NULL;

static void put (const void * x, size_t size, size_t n)
{
  if (n && fwrite (x, size, n, out) != n) {
    perror ("trace");
    abort ();
  }
}

static void put_gids (HmPart * P, int k, uint32_t s)
{
  uint64_t g[3];
  for (int i = 0; i <= k; i++)
    g[i] = hm_part_gid (P, k ? hm_vertex (P->M, k, s, i) : s);
  put (g, sizeof (uint64_t), (size_t) k + 1);
}

void hm_remesh_trace (HmPart * P, const char * stage, int round, int after,
                      int k, const Ids * cand, const Ids * win)
{
  Hmesh * M = P->M;
  int me = tree_rank ();
  char name[16] = "HMTR";
  strncpy (name + 4, stage, 11);
  int32_t h[8] = { round, after, k, 0, 0, cand ? (int32_t) cand->n : 0,
                   win ? (int32_t) win->n : 0, (int32_t) hm_count (M, 2) };
  hm_foreach (M, 0, v)
    h[3] += hm_part_owner (P, 0, v) == me;
  hm_foreach (M, 2, t)
    h[4] += hm_part_owner (P, 2, t) == me;
  put (name, 1, 16), put (h, sizeof (int32_t), 8);
  hm_foreach (M, 0, v)
    if (hm_part_owner (P, 0, v) == me) {
      double x[3] = { M->x[0][v], M->x[1][v], M->x[2][v] };
      put_gids (P, 0, v), put (x, sizeof (double), 3);
    }
  hm_foreach (M, 0, v)
    if (hm_part_owner (P, 0, v) == me) {
      uint8_t c = M->colour ? M->colour[v] : HM_NO_COLOUR;
      put (&c, 1, 1);
    }
  hm_foreach (M, 2, t)
    if (hm_part_owner (P, 2, t) == me)
      put_gids (P, 2, t);
  for (int i = 0; i < h[5]; i++)
    put_gids (P, k, cand->v[i]);
  for (int i = 0; i < h[6]; i++)
    put_gids (P, k, win->v[i]);
}
#define SHOW(stage) hm_remesh_trace (P, stage, 0, 1, 0, NULL, NULL)
#else
#define SHOW(stage) ((void) 0)
#endif

/* -------- the mesh's hash -------- */

static uint64_t mix (uint64_t h)
{
  h ^= h >> 30, h *= 0xbf58476d1ce4e5b9ull;
  h ^= h >> 27, h *= 0x94d049bb133111ebull;
  return h ^ h >> 31;
}

static uint64_t mesh_hash (HmPart * P, Hmesh * M)
{
  unsigned long sum = 0, all = 0;
  hm_foreach (M, 2, t) {
    if (hm_part_owner (P, 2, t) != tree_rank ())
      continue;
    uint64_t c = 0;                   /* the corners in any order */
    for (int i = 0; i < 3; i++) {
      uint64_t h = 1;
      for (int d = 0; d < 3; d++) {
        uint64_t b;
        memcpy (&b, &M->x[d][hm_vertex (M, 2, t, i)], 8);
        h = mix (h ^ b);
      }
      c += h;
    }
    sum += mix (c);
  }
  MPI_Allreduce (&sum, &all, 1, MPI_UNSIGNED_LONG, MPI_SUM, MPI_COMM_WORLD);
  return all;
}

/* the leaves' weights: 1 and the points in each. With no partition yet,
   by place in tree_caches ()->leaves, every point; then by place in
   ->owned (tree_mpi_repartition ()), the points this process owns */
static double * weights (Hmesh * M, HmPart * P)
{
  const TreeCaches * tc = tree_caches ();
  int n = P ? tc->nowned : tc->nleaves, k = 0;
  int * place = malloc ((size_t) (tc->nleaves + 1) * sizeof (int));
  for (int q = 0; q < tc->nleaves; q++) {      /* both in Morton order */
    Index a = tc->leaves[q].p;
    place[q] = P ? -1 : q;
    if (P && k < n) {
      Index b = tc->owned[k].p;
      if (a.level == b.level && a.i == b.i && a.j == b.j && a.k == b.k)
        place[q] = k++;
    }
  }
  if (P && k != n)
    abort ();                         /* an owned leaf not among them */
  double * w = malloc ((size_t) (n + 1) * sizeof (double));
  for (int q = 0; q < n; q++)
    w[q] = 1.;
  hm_foreach (M, 0, v) {
    if (P && hm_part_owner (P, 0, v) != tree_rank ())
      continue;
    double x[3] = { M->x[0][v], M->x[1][v], M->x[2][v] };
    uint32_t q = hm_tree_locate (M, x);
    if (q == HM_NONE || place[q] < 0)
      abort ();                       /* an owned point in no owned leaf */
    w[place[q]] += 1.;
  }
  free (place);
  return w;
}

static int die (const char * what)
{
  fprintf (stderr, "rank %d: %s\n", tree_rank (), what);
  abort ();                           /* the others would wait for it */
}

int main (void)
{
  int it0 = (int) number ("IT0", 2), cycles = (int) number ("CYCLES", 28),
    steps = (int) number ("STEPS", 5), repart = (int) number ("REPART", 2);
  double cfl = number ("CFL", 0.4);
  tree_replicated (DEPTH, 4);
  for (int l = 0; l < DEPTH; l++) {   /* every leaf at DEPTH */
    const TreeCaches * tc = tree_caches ();
    int n = 0;
    Index * todo = malloc ((size_t) tc->nleaves * sizeof (Index));
    for (int q = 0; q < tc->nleaves; q++)
      if (tc->leaves[q].p.level < DEPTH)
        todo[n++] = tc->leaves[q].p;
    for (int i = 0; i < n; i++)
      tree_refine (todo[i]);
    free (todo);
  }
  double h = tree_get_size () / ((double) tree_get_block_m () *
                                 (double) (1L << DEPTH));
  double L = number ("L", 0.66) * h, dt = cfl * h / 2.;   /* |u| <= 2 */

  Hmesh * M = hmesh_new (2);
  if (hm_tree_from_function (M, shape) <= 0)
    die ("no interface");
  /* thinned, on each process alike: 6 times fewer triangles to start
     with, still uneven */
  if (hm_collapse_short (M, 0.45 * L, 4. * L / 3.) < 0)
    die ("the start mesh");
  scalar c = scalar_new ();
  hm_vof (M, c);
  double * w = weights (M, NULL);
  if (tree_mpi_partition (w))
    die ("partition failed");
  free (w);
  HmPart * P = hm_part_new (M);
  if (!P || hm_part_distribute (P))
    die ("distribution failed");
  face_vector uf;
  fill (uf);

#ifdef HM_REMESH_TRACE
  char name[512];
  const char * o = getenv ("OUT");
  snprintf (name, sizeof (name), "%s.%d", o ? o : "trace", tree_rank ());
  if (!(out = fopen (name, "wb")))
    die ("cannot write the trace");
#endif
  SHOW ("start");
  HmRemeshCounts a = { 0 }, r;
  long over = 0, stretched = 0;
  for (int cycle = 0; cycle <= cycles; cycle++) {
    for (int s = 0; cycle && s < steps; s++) {
      int n = hm_part_advect (P, uf, c, dt, uf, 0.);
      if (n < 0)
        die ("a step refused");
      stretched += n;
      SHOW ("advect");
    }
    if (cycle && repart && cycle % repart == 0) {
      w = weights (M, P);
      tree_mpi_repartition (w);
      free (w);
      if (hm_part_tree_changed (P))
        die ("the repartition went wrong");
      fill (uf);
      SHOW ("repartition");
    }
    long n = hm_remesh (M, L, cycle ? 1 : it0, 0, &r);
    if (n < 0)
      die ("the remeshing went wrong");
    over += n;
    a.split += r.split, a.collapse += r.collapse, a.flip += r.flip;
    a.smooth += r.smooth, a.project += r.project;
  }
  uint64_t hash = mesh_hash (P, M);
  if (tree_rank () == 0)
    printf ("L=%.17g dt=%.17g split=%ld collapse=%ld flip=%ld smooth=%ld "
            "project=%ld over=%ld stretched=%ld hash=%016llx\n", L, dt,
            a.split, a.collapse, a.flip, a.smooth, a.project, over, stretched,
            (unsigned long long) hash);
#ifdef HM_REMESH_TRACE
  if (fclose (out))
    die ("the trace was not written whole");
#endif
  hm_part_free (P);
  hmesh_free (M);
  scalar_free (c);
  return 0;
}
