#include <assert.h>
#include <stdio.h>

#include "tree.h"
#include "grid-scalar.h"
#include "morton-curve.h"
#include "pool.h"
#include "block-ghosts.h"

/* the precision this library is built with: see real.h */
const int BAMR_REAL_TAG = 1;

#define w        SCALAR_ARRAY_WIDTH
#define NGROUPS  ((NSCALAR_MAX + w - 1) / w)

static Pool * pool_table  = NULL;  /* a node's NGROUPS group pointers  */
static Pool * pool_group  = NULL;  /* w block pointers                 */
static Pool * pool_block  = NULL;  /* the root's array: a family's,
                                      child 0's place used             */
static Pool * pool_family = NULL;  /* a family's array: TREE_NCHILDREN
                                      blocks side by side, one ghost
                                      frame (block-loops.h, Layout)    */
static size_t block_reals = 0;     /* Reals in a family's array        */
static long child_offset [TREE_NCHILDREN];  /* child c's start in it   */

/*
.. used as the constructor for creating blocks for scalar 's'. It will be
.. hooked to the constructor that allocate 's' (libc-pp/srs/scalar.c)
..
.. Both hooks run only while a tree exists (grid_scalar_init () to
.. grid_scalar_destroy ()), so the operators are reset at both ends:
..   at new   an id freed while no tree existed kept its operators (no
..            free hook ran): the new scalar must not get another's
..   at free  the freed id leaves the dependency graph and its stale bit
..            goes (ghost_dependents_rebuild ()), so an update of a
..            scalar it read does not pull the freed one in
.. Within one tree's life the reset at new finds the defaults already: one
.. rebuild of the graph per scalar made, the price of the case above.
*/
static void grid_scalar_new (scalar s)
{
  scalar_ops_reset (s);
  grid_scalar_alloc_blocks (s);
}

/*
.. used as the destructor that frees blocks of scalar 's'. It will be
.. hooked to the destructor that deallocate 's' (libc-pp/srs/scalar.c).
.. See above for the reset.
*/
static void grid_scalar_free (scalar s)
{
  ghost_ops_freeing (s);
  grid_scalar_free_blocks (s);
  scalar_ops_reset (s);
}

/*
.. (a) attaches constructor/destructor hooks.
.. (b) create pool for blocks, scalar block arrays
*/
void grid_scalar_init (size_t blocksize)
{
  assert (!pool_block);
  block_reals = blocksize;
  BlockShape sh = tree_block_shape ();
  assert ((size_t) sh.cells == blocksize);
  for (int c = 0; c < TREE_NCHILDREN; c++)
    child_offset [c] = block_child_offset (sh, c);
  pool_table  = pool_new (NGROUPS * sizeof (void **));
  pool_group  = pool_new (w * sizeof (void *));
  pool_block  = pool_new (blocksize * sizeof (Real));
  pool_family = pool_new (blocksize * sizeof (Real));
  scalar_new_hook  = grid_scalar_new;
  scalar_free_hook = grid_scalar_free;
}

/*
.. (a) unhooks constructor/destructor
.. (b) free 3 pools
*/
void grid_scalar_destroy (void)
{
  if (scalar_new_hook == grid_scalar_new)
    scalar_new_hook = NULL;
  if (scalar_free_hook == grid_scalar_free)
    scalar_free_hook = NULL;
  pool_destroy (pool_family);
  pool_destroy (pool_block);
  pool_destroy (pool_group);
  pool_destroy (pool_table);
  pool_family = pool_block = pool_group = pool_table = NULL;
}

/* the group of scalar s in table t, made if missing */
static void ** group_of (void *** t, int s)
{
  if (!t [s/w])
    t [s/w] = pool_alloc (pool_group);
  return t [s/w];
}

void *** grid_scalar_table_new (void)
{
  return pool_alloc (pool_table);
}

/* the root has no siblings: a block of its own for scalar s */
static void root_block (void *** t, int s)
{
  void ** g = group_of (t, s);
  if (!g [s%w])
    g [s%w] = pool_alloc (pool_block);
}

void grid_scalar_root_blocks (void *** t)
{
  foreach_scalar (s)
    root_block (t, s);
}

void grid_scalar_root_free (void *** t)
{
  foreach_scalar (s)
    if (t [s/w] && t [s/w][s%w])
    {
      pool_free (pool_block, t [s/w][s%w]);
      t [s/w][s%w] = NULL;
    }
}

/*
.. The blocks of scalar s for a family of children, tables t [0..], as one
.. object of the family pool, the family's array: child c's block starts
.. child_offset [c] into it (child 0's at its start). uninit: the caller
.. writes every cell (prolongation), so no zeroing.
*/
static void family_block (void *** t [TREE_NCHILDREN], int s, int uninit)
{
  Real * base = uninit ? pool_alloc_uninit (pool_family)
                       : pool_alloc (pool_family);
  for (int c = 0; c < TREE_NCHILDREN; c++)
    group_of (t [c], s) [s%w] = base + child_offset [c];
}

void grid_scalar_family_new (void *** t [], int uninit)
{
  foreach_scalar (s)
    family_block (t, s, uninit);
}

static void family_block_free (void *** t [TREE_NCHILDREN], int s);

void grid_scalar_family_blocks (void *** t [], int on)
{
  foreach_scalar (s)
    if (!on)
      family_block_free (t, s);
    else if (!t [0][s/w] || !t [0][s/w][s%w])
      family_block (t, s, 1);
}

/* the family's block of scalar s, back to the pool, and its slots emptied */
static void family_block_free (void *** t [TREE_NCHILDREN], int s)
{
  if (!t [0][s/w] || !t [0][s/w][s%w])
    return;
  pool_free (pool_family, t [0][s/w][s%w]);   /* child 0's is the base */
  for (int c = 0; c < TREE_NCHILDREN; c++)
    t [c][s/w][s%w] = NULL;
}

void grid_scalar_family_free (void *** t [])
{
  /*
  .. Only scalars in use have blocks: the free hook takes a scalar's blocks
  .. back from every family (grid_scalar_free_blocks ()).
  */
  foreach_scalar (s)
    family_block_free (t, s);
  for (int c = 0; c < TREE_NCHILDREN; c++)
  {
    for (int g = 0; g < NGROUPS; g++)
      pool_free (pool_group, t [c][g]);
    pool_free (pool_table, t [c]);
  }
}

/*
.. Every family below p, given p's node, made (alloc) or freed: by the
.. children a node has (BAMR_NODE_HAS_CHILDREN). A pruned node has none:
.. its subtree is gone (tree_prune ()). A family whose every member is
.. inactive (BAMR_NODE_IS_INACTIVE) has no blocks: none made; its
.. descendants may have some.
*/
static void families_below (Index p, BAMRNode * n, scalar s, int alloc)
{
  if (!(n->flags & BAMR_NODE_HAS_CHILDREN))
    return;
  BAMRNode * child [TREE_NCHILDREN];
  void *** t [TREE_NCHILDREN];
  int active = 0;
  for (int c = 0; c < TREE_NCHILDREN; c++)
  {
    child [c] = index_node (index_child (p, c));
    t [c] = child [c]->s;
    active |= !(child [c]->flags & BAMR_NODE_IS_INACTIVE);
  }
  if (alloc && active)
    family_block (t, s, 0);
  else if (!alloc)
    family_block_free (t, s);
  for (int c = 0; c < TREE_NCHILDREN; c++)
    families_below (index_child (p, c), child [c], s, alloc);
}

void grid_scalar_alloc_blocks (scalar s)
{
  if (!pool_block)        /* no tree yet: tree () allocates them */
    return;
  BAMRNode * root = index_node (TREE_ROOT_INDEX);
  if (!(root->flags & BAMR_NODE_IS_INACTIVE))
    root_block (root->s, s);
  families_below (TREE_ROOT_INDEX, index_node (TREE_ROOT_INDEX), s, 1);
}

void grid_scalar_free_blocks (scalar s)
{
  /*
  .. A scalar may have no blocks: made before tree () and freed after
  .. tree_destroy ().
  .. Group tables are kept: fixme : may free sblocks [s/w] once empty.
  */
  if (!pool_block)
    return;
  void *** root = index_node (TREE_ROOT_INDEX)->s;
  if (root [s/w] && root [s/w][s%w]) {
    pool_free (pool_block, root [s/w][s%w]);
    root [s/w][s%w] = NULL;
  }
  families_below (TREE_ROOT_INDEX, index_node (TREE_ROOT_INDEX), s, 0);
}

/*
.. used for debugging. counts number of blocks attached. lazy and
.. not optimized. recommended for debugging runs only
*/
long grid_scalar_blocks_attached (void)
{
  long n = 0;
  if (!pool_block)
    return 0;
  foreach_node () {
    foreach_scalar (s)
      if (sblocks [s/w] && sblocks [s/w][s%w])
        n++;
  }
  return n;
}

/*
.. compare number of blocks, scalar table, scalar_arrays in use are the
.. same as their respective pools have released
*/
int grid_scalar_check (void)
{
  if (!pool_block)
    return 1;
  long attached = 0, slots = 0, groups = 0, tables = 0, missing = 0;
  long extra = 0;
  foreach_node () {
    tables++;
    /* a node keeps blocks if its family has an active member (the root,
     * if it is active) */
    Index p = {IJKL};
    int keeps = 0;
    if (!level)
      keeps = !(node->flags & BAMR_NODE_IS_INACTIVE);
    else
      for (int c = 0; c < TREE_NCHILDREN; c++)
        keeps |= !(index_node (index_child (index_parent (p), c))->flags
                   & BAMR_NODE_IS_INACTIVE);
    foreach_scalar (s)
      if (sblocks [s/w] && sblocks [s/w][s%w])
        attached++, extra += !keeps;
      else
        missing += keeps;
    for (int g = 0; g < NGROUPS; g++)
      if (sblocks [g])
      {
        groups++;
        for (int b = 0; b < w; b++)
          slots += sblocks [g][b] != NULL;
      }
  }

  int ok = 1;
  long out;
  #define MISMATCH(what, have, pool, more)                                \
    if ((out = (long) pool_used (pool) + (more)) != (have)) {             \
      fprintf (stderr, "grid_scalar_check: %ld %s attached, but %ld out " \
               "of their pool\n", (long) (have), what, out);             \
      ok = 0;                                                             \
    }
  /* the root's blocks are single, every other block one of a family */
  MISMATCH ("blocks of scalars in use", attached,
            pool_block, TREE_NCHILDREN * (long) pool_used (pool_family));
  MISMATCH ("tables", tables, pool_table, 0);
  MISMATCH ("groups", groups, pool_group, 0);
  #undef MISMATCH
  if (slots != attached)
  {
    fprintf (stderr, "grid_scalar_check: %ld blocks belong to scalars not "
             "in use\n", slots - attached);
    ok = 0;
  }
  if (missing)
  {
    fprintf (stderr, "grid_scalar_check: %ld blocks of scalars in use are "
             "missing\n", missing);
    ok = 0;
  }
  if (extra)
  {
    fprintf (stderr, "grid_scalar_check: %ld blocks in families wholly "
             "inactive\n", extra);
    ok = 0;
  }
  return ok;
}

void grid_scalar_trim (size_t keep)
{
  if (pool_block) {
    pool_trim (pool_block, keep);
    pool_trim (pool_family, keep / TREE_NCHILDREN);
  }
}
