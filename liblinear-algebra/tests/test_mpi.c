/* The multigrid of multigrid.h on a distributed tree (libb-amr's
 * tree-mpi.h), against the same solve on one process, bit for bit.
 *
 * Every process makes the whole tree (tree_replicated ()): adaptive, levels
 * jumping, or uniform. Before it is partitioned no plan is applied, and each
 * process solves as one process does: the reference, every leaf's cells
 * kept. Then the tree is partitioned (tree_mpi_partition ()) and the same
 * solve made again on it, distributed: each process compares its leaves'
 * cells with the reference, and the cycles and residuals with the
 * reference's. As red-black and Jacobi read only the other colour or the
 * old values, the order of the blocks changes nothing: the same bits.
 * Gauss-Seidel reads in place, a sibling's cells too (a family's blocks
 * share one array, libb-amr's block-loops.h, Layout): where a family is
 * split between processes, the sibling there is the copy of the last
 * exchange, not the cells as just swept. So its sweeps differ from one
 * process's, and are checked converging as well: the same cycles, the
 * residual at most 1.25 times one process's (measured 0.56 to 1.16).
 *
 * Random trees too: a family of a coarse leaf and a parent, both received,
 * where the parent's ghosts, not made, once replaced the leaf's (3D, 4 and 6
 * processes; fixed 2027-01).
 *
 * Cases: Helmholtz, alpha = 1 + x on the faces, lambda = -1, zero walls
 * (bc_odd); each smoother; minlevel 0 and 1; a uniform tree. Build with
 * -D_MPI, run on 1, 2, 3 ... processes (tests/run.sh, mpi-fork). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <mpi.h>
#include <cwrap/cache.h>
#include "tree-mpi.h"
#include "block-ghosts.h"
#include "multigrid.h"

@boundary bc_odd;

scalar a, b, e, lambda;
face_vector alpha;

static int checks, fails;
#define CHECK(c, ...) do {                                                 \
    checks++;                                                              \
    if (!(c)) {                                                            \
      fails++;                                                             \
      fprintf (stderr, "rank %d, line %d: ", tree_rank (), __LINE__);      \
      fprintf (stderr, __VA_ARGS__);                                       \
      fputc ('\n', stderr);                                                \
    }                                                                      \
  } while (0)

static double exact (double x, double y, double z)
{
  double v = sin (M_PI * x);
#if dimension > 1
  v *= sin (M_PI * y);
#endif
#if dimension > 2
  v *= sin (M_PI * z);
#endif
  (void) y, (void) z;
  return v;
}

/* the leaves coarser than 'to' within r of (c, c, c) refined, until none
   is left; or every leaf if r < 0 */
static void refine_near (int to, double r, double cc)
{
  for (int pass = 0; pass < 2 * to + 2; pass++) {
    cache (Index) todo;
    foreach_leaf () {
      double n = 1 << level, d = 0;
      double c [3] = { (i + 0.5) / n - cc, 0, 0 };
#if dimension > 1
      c [1] = (j + 0.5) / n - cc;
#endif
#if dimension > 2
      c [2] = (k + 0.5) / n - cc;
#endif
      for (int q = 0; q < dimension; q++)
        d += c [q] * c [q];
      if (level < to && (r < 0 || sqrt (d) < r))
        cache_push (todo, (Index) {IJKL});
    }
    if (!todo.n)
      break;
    foreach (p in todo)
      tree_refine (p);
  }
}

/* leaves coarser than 'to' refined at random, one in some, the same on
   every process for a seed */
static unsigned seed;             /* 0: refine_near () in one () */

static void refine_random (int to)
{
  for (int pass = 0; pass < to; pass++) {
    cache (Index) todo;
    foreach_leaf ()
      if (level < to) {
        seed = seed * 1103515245u + 12345u;
        if ((seed >> 16) % (dimension == 3 ? 9 : 4) == 0)
          cache_push (todo, (Index) {IJKL});
      }
    foreach (p in todo)           /* one refined for 2:1 already, not again */
      if (index_node (p)->flags & BAMR_NODE_LEAF)
        tree_refine (p);
  }
}

/* the reference: each leaf's interior cells of a, in the tree's order */
static long nref, mm;
static uint64_t * keys;
static Real * ref;

static void keep (void)
{
  const TreeCaches * tc = tree_caches ();
  BlockShape sh = tree_block_shape ();
  nref = tc->nleaves;
  mm = 1;
  for (int d = 0; d < dimension; d++)
    mm *= sh.m;
  keys = realloc (keys, (size_t) nref * sizeof (uint64_t));
  ref = realloc (ref, (size_t) (nref * mm) * sizeof (Real));
  for (long q = 0; q < nref; q++) {
    keys [q] = tree_morton_key (tc->leaves [q].p);
    const Real * v = block_data (tc->leaves [q].node->s, a);
    for (long c = 0; c < mm; c++) {
      int x [3] = { 0, 0, 0 };
      long r = c;
      for (int d = 0; d < dimension; d++)
        x [d] = (int) (r % sh.m), r /= sh.m;
      ref [q * mm + c] = v [block_at (sh, x)];
    }
  }
}

/* this process's leaves' cells that are not the reference's, bit for bit */
static long compare (void)
{
  const TreeCaches * tc = tree_caches ();
  BlockShape sh = tree_block_shape ();
  long bad = 0;
  for (int q = 0; q < tc->nowned; q++) {
    uint64_t k = tree_morton_key (tc->owned [q].p);
    long lo = 0, hi = nref;
    while (lo < hi) {
      long c = lo + (hi - lo) / 2;
      if (keys [c] < k)
        lo = c + 1;
      else
        hi = c;
    }
    if (lo == nref || keys [lo] != k) {
      bad += mm;
      continue;
    }
    const Real * v = block_data (tc->owned [q].node->s, a);
    for (long c = 0; c < mm; c++) {
      int x [3] = { 0, 0, 0 };
      long r = c;
      for (int d = 0; d < dimension; d++)
        x [d] = (int) (r % sh.m), r /= sh.m;
      bad += memcmp (&v [block_at (sh, x)], &ref [lo * mm + c],
                     sizeof (Real)) != 0;
    }
  }
  long all = 0;
  MPI_Allreduce (&bad, &all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  return all;
}

/* one case: the tree made whole (uniform at base, then refined to deep
   within r of (c, c, c), or at random if seed is set), solved,
   partitioned, solved again */
static void one (const char * name, int base, int deep, double r, double c,
                 MGParams p, int same)
{
  tree_replicated (deep + 1, 4);
  refine_near (base, -1, 0);
  if (seed)
    refine_random (deep);
  else
    refine_near (deep, r, c);
  foreach () {
    e[] = (Real) exact (x, y, z);
    lambda[] = -1;
    a[] = 0;
  }
  foreach_face ()
    alpha.x[] = (Real) (1 + x);
  mg_helmholtz_operator (e, alpha, lambda, b);
  int dmin = tree_get_depth_min (), depth = tree_get_depth ();
  long leaves = tree_get_nleaves ();
  MGStats s0 = mg_helmholtz (a, b, alpha, lambda, p);
  keep ();

  CHECK (tree_mpi_partition (NULL) == 0, "%s: partition", name);
  foreach ()
    a[] = 0;
  MGStats s1 = mg_helmholtz (a, b, alpha, lambda, p);
  long bad = compare ();
  CHECK (s1.i == s0.i && s1.resb == s0.resb
         && (same ? s1.resa == s0.resa
                   : s1.resa <= 1.25 * s0.resa),
         "%s: %d cycles, residual %.17g to %.17g; one process %d, %.17g to "
         "%.17g", name, s1.i, s1.resb, s1.resa, s0.i, s0.resb, s0.resa);
  CHECK (!same || bad == 0, "%s: %ld cells not one process's", name, bad);
  long owned = tree_caches ()->nowned, total = 0;
  MPI_Allreduce (&owned, &total, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  CHECK (total == leaves, "%s: %ld leaves owned, %ld in the tree", name,
         total, leaves);
  if (tree_rank () == 0)
  {
    if (same)
      printf ("  %s: levels %d to %d, %ld leaves, %d cycles, residual %.3g to "
              "%.3g: the same bits\n", name, dmin, depth, leaves, s1.i, s1.resb,
              s1.resa);
    else
      printf ("  %s: levels %d to %d, %ld leaves, %d cycles, residual %.3g to "
              "%.3g (one process %.3g)\n", name, dmin, depth, leaves, s1.i,
              s1.resb, s1.resa, s0.resa);
  }
  tree_mpi_end ();
  tree_destroy ();
}

int main (void)
{
  ghost_ops (a, boundary.all (bc_odd));
  ghost_ops (e, boundary.all (bc_odd));
  int deep = dimension == 3 ? 3 : dimension == 2 ? 4 : 6;
  MGParams rb = { .tolerance = 1e-30, .itermax = 4 };
  MGParams jac = { .smoother = MG_JACOBI, .tolerance = 1e-30, .itermax = 4 };
  MGParams gs = { .smoother = MG_GAUSS_SEIDEL, .tolerance = 1e-30,
                  .itermax = 4 };
  MGParams rb1 = { .tolerance = 1e-30, .itermax = 4, .minlevel = 1 };
  MGParams tol = { .tolerance = 1e-3 };
  one ("adaptive, red-black", 1, deep, 0.2, 0.25, rb, 1);
  one ("adaptive, Jacobi", 1, deep, 0.2, 0.25, jac, 1);
  one ("adaptive, Gauss-Seidel", 1, deep, 0.2, 0.25, gs, 0);
  one ("adaptive, red-black, minlevel 1", 1, deep, 0.2, 0.25, rb1, 1);
  one ("adaptive, to a tolerance", 1, deep, 0.2, 0.25, tol, 1);
  one ("uniform, red-black", 1, deep - 1, -1, 0, rb, 1);
  /* refined around the centre, where the cuts of the curve meet: a coarse
     leaf's neighbour of its level a parent of another process's children */
  one ("refined across the cuts", 2, deep, 0.3, 0.5, rb, 1);
  /* deeper around the centre: parents of parents across the cuts, the
     restriction of a level's grid reading another process's parents */
  one ("deeper across the cuts", 1, deep + 1, 0.1, 0.5, rb, 1);
  /* a deep corner on a finer uniform base: the processes far from it hold
     none of its levels, and must run them all the same */
  one ("a deep corner", dimension == 3 ? 2 : 3, deep + 1, 0.12, 0.06, rb, 1);
  for (unsigned k = 5; k <= 7; k++) {
    char name [32];
    snprintf (name, sizeof name, "random %u", k);
    seed = k * 7919u;
    one (name, 1, deep, 0, 0, rb, 1);
  }
  free (keys), free (ref);
  if (tree_rank () == 0)
    printf ("dimension %d, %d processes: %d checks, %d failed\n", dimension,
            tree_npe (), checks, fails);
  return fails != 0;
}
