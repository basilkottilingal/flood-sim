/* a hash of every cell of every block, ghosts included, after refining,
 * ghosts_update () with given operators, and one adapt_wavelet (); then a
 * second hash, of the leaves only (ghosts included), after a ghosts_update
 * () of the leaves and an adapt_wavelet () on one scalar of three: what
 * these keep exact (the parents are valid only where read, the scalars not
 * adapted on have no parent ghosts) */
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "adapt.h"
#include "block-ghosts.h"

scalar a, b, h;

static unsigned long long hash = 1469598103934665603ull;
static void add (const void * p, size_t n)
{
  const unsigned char * c = p;
  for (size_t k = 0; k < n; k++)
    hash = (hash ^ c [k]) * 1099511628211ull;
}

static void set_fields (void)
{
  BlockShape shape = tree_block_shape ();
  foreach_leaf () {
    Real * pa = block_data (sblocks, a), * pb = block_data (sblocks, b);
    Real * ph = block_data (sblocks, h);
    double n = (double) (shape.m << level);
    block_cells (shape, 0) {
      double x = (i * shape.m + ci - shape.ox + 0.5) / n, y = 0.3;
#if dimension > 1
      y = (j * shape.m + cj - shape.g + 0.5) / n;
#endif
      pa [c] = (Real) sin (6 * x + 2 * y);
      pb [c] = (Real) (x * y - 0.2);
      ph [c] = (Real) fmax (0, 0.1 - fabs (x - 0.4));
    }
  }
}

/* a block's region, (m + 2 g)^dimension cells, ghosts included, i
 * fastest, by block_at (): the same for any storage of the blocks (apart,
 * or a family's array) */
static void add_block (const Real * blk)
{
  BlockShape sh = tree_block_shape ();
  int x [3] = { 0, 0, 0 }, lo = -sh.g, hi = sh.m + sh.g;
  int lo1 = dimension > 1 ? lo : 0, hi1 = dimension > 1 ? hi : 1;
  int lo2 = dimension > 2 ? lo : 0, hi2 = dimension > 2 ? hi : 1;
  for (x [2] = lo2; x [2] < hi2; x [2]++)
    for (x [1] = lo1; x [1] < hi1; x [1]++)
      for (x [0] = lo; x [0] < hi; x [0]++)
        add (&blk [block_at (sh, x)], sizeof (Real));
}

static void hash_leaves (void)
{
  foreach_leaf () {
    add (&level, sizeof level);
    add_block (block_data (sblocks, a));
    add_block (block_data (sblocks, b));
    add_block (block_data (sblocks, h));
  }
}

static void hash_all (void)
{
  morton (TREE_ROOT_INDEX) {
    add (&level, sizeof level);
    add_block (block_data (sblocks, a));
    add_block (block_data (sblocks, b));
    add_block (block_data (sblocks, h));
  }
}

int main (void)
{
  tree (5, 4);
  for (int r = 0; r < 3; r++) {
    Index first = { 0 };
    int got = 0;
    foreach_leaf ()
      if (!got && level == r + 1)
        first = (Index) {IJKL}, got = 1;
    if (!got)
      foreach_leaf ()
        if (!got)
          first = (Index) {IJKL}, got = 1;
    tree_refine (first);
  }
  scalar_set_ops (h, (ScalarOps) { .prolongation = prolong_minmod });
  scalar_set_ops (b, (ScalarOps) { .prolongation = prolong_injection });
  ghost_ops (b, boundary.all (bc_odd));
  set_fields ();
  ghosts_update_levels (a, b, h);
  hash_all ();
  int s [3] = { a, b, h };
  double max [3] = { 1e-2, 1e-2, 1e-3 };
  AdaptStats st = adapt_wavelet (3, s, max, 1, 5);
  add (&st, sizeof st);
  hash_all ();
  printf ("%d %d %016llx\n", tree_get_nleaves (), tree_get_nblocks (), hash);
  /* the second: the leaves after ghosts_update () and an adaptation on h */
  hash = 1469598103934665603ull;
  set_fields ();
  ghosts_update (a, b, h);
  hash_leaves ();
  int one [1] = { h };
  double hmax [1] = { 2e-3 };
  st = adapt_wavelet (1, one, hmax, 1, 5);
  add (&st, sizeof st);
  hash_leaves ();
  printf ("%d %d %016llx\n", tree_get_nleaves (), tree_get_nblocks (), hash);
  tree_destroy ();
  return 0;
}
