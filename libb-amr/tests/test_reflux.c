/* The ghosts of a face vector whose coarse and fine values disagree at the
 * level jumps (as one just filled from a formula), after one update: a
 * coarse leaf's lower face beside a finer region is the mean of the fine
 * faces on it, and every copy of it, in any node's ghosts, that mean too.
 *   1. On the whole tree: each leaf's faces, and the ghosts copied from a
 *      leaf of its level, against the formula and the means of it; a
 *      second update changes no bit.
 *   2. With -D_MPI, the tree then distributed: the same bits, on any
 *      number of processes.
 * For ghosts_update () (the leaves), ghosts_update_levels () (every node)
 * and ghosts_update_level () (the grid at depth l: no jump between two
 * nodes of level l, whatever is below them), on two trees. Every cell not
 * given is poisoned first, each time with another value.
 * Not compared, for ghosts_update_level (): a node's ghosts in the part of
 * the ghost frame it shares with a sibling (past it, and out of the
 * family). On a distributed tree they may be stale, a cell scalar's too:
 * a parent received writes its own there, not made by that update
 * (unpack (), tree-mpi.c; PLANS.md). */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _MPI
# include <mpi.h>
#endif
#include "tree.h"
#include "tree-mpi.h"
#include "block-ghosts.h"

enum { LEAVES, LEVELS, LEVEL, KINDS };
static const char * const kinds [] = { "leaves", "every node", "level" };

static int checks, fails;
#define CHECK(c) do {                                                      \
    checks++;                                                              \
    if (!(c)) {                                                            \
      fails++;                                                             \
      fprintf (stderr, "rank %d: FAIL line %d: %s\n", tree_rank (),        \
               __LINE__, #c);                                              \
    }                                                                      \
  } while (0)

static int coords (Index p, int * P)
{
  P [0] = p.i, P [1] = P [2] = 0;
#if dimension > 1
  P [1] = p.j;
#endif
#if dimension > 2
  P [2] = p.k;
#endif
  return p.level;
}

static Index index_of (const int * P, int level)
{
  Index p = { 0 };
  p.i = P [0], p.level = level;
#if dimension > 1
  p.j = P [1];
#endif
#if dimension > 2
  p.k = P [2];
#endif
  return p;
}

/* the node at P of a level, NULL if none or outside the domain */
static BAMRNode * node_at (const int * P, int level)
{
  for (int d = 0; d < dimension; d++)
    if (P [d] < 0 || P [d] >= 1 << level)
      return NULL;
  return index_node (index_of (P, level));
}

/* the value given to face t, along axis a, of the node at P: of its level
 * too, so that the two sides of a jump disagree in 1D as well */
static double given (const int * P, int level, int a, const int * t)
{
  int m = tree_get_block_m ();
  double h = 1. / ((double) m * (1 << level)), x [3] = { 0, 0, 0 };
  for (int d = 0; d < dimension; d++)
    x [d] = (P [d] * (double) m + t [d] + (d == a ? 0 : 0.5)) * h;
  return sin (7 * x [0] + 11 * x [1] + 3 * x [2] + a) + 0.1 * level;
}

/* is the lower face of the node at P, along a, at a jump of the update's
 * grid: a leaf, and the node below a parent (L: coarser than the grid) */
static int at_jump (const int * P, int level, int a, int L)
{
  BAMRNode * n = node_at (P, level);
  int Q [3] = { P [0], P [1], P [2] };
  Q [a]--;
  BAMRNode * below = node_at (Q, level);
  return level < L && n && (n->flags & BAMR_NODE_LEAF) && below
         && tree_has_children (below);
}

/* what an update leaves at t (ghosts included) of the node at P, into v;
 * 0: a wall's, a prolonged or a restricted one, not told here */
static int expected (const int * P, int level, int a, const int * t, int L,
                     double * v)
{
  int m = tree_get_block_m (), Q [3] = { 0, 0, 0 }, y [3] = { 0, 0, 0 };
  for (int d = 0; d < dimension; d++) {
    int o = t [d] < 0 ? -1 : t [d] >= m;
    Q [d] = P [d] + o, y [d] = t [d] - o * m;
  }
  BAMRNode * n = node_at (Q, level);
  if (!n || (level < L && !(n->flags & BAMR_NODE_LEAF)))
    return 0;
  if (y [a] || !at_jump (Q, level, a, L)) {
    *v = given (Q, level, a, y);
    return 1;
  }
  /* the mean of the fine faces on it: lower faces at the same place */
  int nf = 1 << (dimension - 1);
  double sum = 0;
  for (int q = 0; q < nf; q++) {
    int C [3] = { 0, 0, 0 }, f [3] = { 0, 0, 0 }, bit = 0;
    for (int d = 0; d < dimension; d++) {
      int F = 2 * y [d] + (d == a ? 0 : (q >> bit++) & 1);
      C [d] = 2 * Q [d] + (F >= m), f [d] = F % m;
    }
    sum += given (C, level + 1, a, f);
  }
  *v = sum / nf;
  return 1;
}

/* every cell of a block's region, t: -g ... m + g - 1 */
#define REGION(t)                                                          \
  for (int t [3] = { -GHOSTS, 0, dimension > 2 ? -GHOSTS : 0 };            \
       t [2] < (dimension > 2 ? tree_get_block_m () + GHOSTS : 1); t [2]++) \
    for (t [1] = dimension > 1 ? -GHOSTS : 0;                              \
         t [1] < (dimension > 1 ? tree_get_block_m () + GHOSTS : 1);       \
         t [1]++)                                                          \
      for (t [0] = -GHOSTS; t [0] < tree_get_block_m () + GHOSTS; t [0]++)

/* is this node's block here (none in an inactive family) */
static int has_block (const BAMRNode * n, int s)
{
  void ** g = n->s ? n->s [s / SCALAR_ARRAY_WIDTH] : NULL;
  return g && g [s % SCALAR_ARRAY_WIDTH];
}

/* every cell poisoned, then the faces of this process's nodes given: 0 to
 * m - 1, and m where no node of the level is above */
static void fill (const int * uf, Real poison)
{
  const TreeCaches * tc = tree_caches ();
  BlockShape sh = tree_block_shape ();
  int m = sh.m;
  for (int q = 0; q < tc->nall; q++)
    for (int a = 0; a < dimension; a++)
      if (has_block (tc->all [q].node, uf [a])) {
        Real * b = block_data (tc->all [q].node->s, uf [a]);
        REGION (t)
          b [block_at (sh, t)] = poison;
      }
  for (int q = 0; q < tc->nall; q++) {
    if (tc->all [q].node->pid != tree_rank ()
        || !has_block (tc->all [q].node, uf [0]))
      continue;
    int P [3], level = coords (tc->all [q].p, P);
    for (int a = 0; a < dimension; a++) {
      Real * b = block_data (tc->all [q].node->s, uf [a]);
      int U [3] = { P [0], P [1], P [2] };
      U [a]++;
      int top = node_at (U, level) ? m - 1 : m;
      REGION (t) {
        int in = 1;
        for (int d = 0; d < dimension; d++)
          in &= t [d] >= 0 && t [d] <= (d == a ? top : m - 1);
        if (in)
          b [block_at (sh, t)] = (Real) given (P, level, a, t);
      }
    }
  }
}

static void update (const int * uf, int kind, int L)
{
  if (kind == LEVEL)
    for (int a = 0; a < dimension; a++)
      ghosts_update_level (uf [a], L);
  else
    ghosts_update_list (dimension, uf, kind == LEVELS);
}

/* is n, of a level, one whose ghosts the update makes */
static int made (const BAMRNode * n, int level, int kind, int L)
{
  int leaf = (n->flags & BAMR_NODE_LEAF) != 0;
  return kind == LEVELS || (kind == LEVEL ? level == L || (level < L && leaf)
                                          : leaf);
}

/* is t of the node at P a sibling's interior (block-loops.h, Layout): that
 * one's to compare, and stale here if it is another process's */
static int of_sibling (const int * P, int level, const int * t)
{
  int m = tree_get_block_m (), in = level > 0, out = 0;
  for (int d = 0; d < dimension; d++) {
    int f = t [d] + (P [d] & 1) * m;
    in &= f >= 0 && f < 2 * m, out |= t [d] < 0 || t [d] >= m;
  }
  return in && out;
}

/* is t in the frame past a sibling of the node at P: beyond the node
 * towards the sibling along an axis, out of the family along another */
static int of_shared_frame (const int * P, int level, const int * t)
{
  int m = tree_get_block_m (), in = 0, out = 0;
  for (int d = 0; d < dimension && level > 0; d++) {
    int f = t [d] + (P [d] & 1) * m;
    if (t [d] < 0 || t [d] >= m)
      in |= f >= 0 && f < 2 * m, out |= f < 0 || f >= 2 * m;
  }
  return in && out;
}

/* a hash of each node's region of scalar s that the update makes */
static uint64_t hash_block (Index p, const BAMRNode * n, int s, int kind)
{
  const Real * b = block_data (n->s, s);
  BlockShape sh = tree_block_shape ();
  uint64_t h = 1469598103934665603ull;
  int P [3], level = coords (p, P);
  REGION (t) {
    if (of_sibling (P, level, t)
        || (kind == LEVEL && of_shared_frame (P, level, t)))
      continue;
    const unsigned char * c = (const unsigned char *) &b [block_at (sh, t)];
    for (size_t k = 0; k < sizeof (Real); k++)
      h = (h ^ c [k]) * 1099511628211ull;
  }
  return h;
}

typedef struct { int level, P [3]; uint64_t h [dimension]; } Hash;

static int by_place (const void * a, const void * b)
{
  const Hash * x = a, * y = b;
  if (x->level != y->level)
    return x->level < y->level ? -1 : 1;
  for (int d = 0; d < 3; d++)
    if (x->P [d] != y->P [d])
      return x->P [d] < y->P [d] ? -1 : 1;
  return 0;
}

/* of this process's nodes the update makes, sorted; how many */
static int hashes (const int * uf, int kind, int L, Hash ** to)
{
  const TreeCaches * tc = tree_caches ();
  Hash * h = malloc ((size_t) tc->nall * sizeof (Hash));
  int n = 0;
  for (int q = 0; q < tc->nall; q++) {
    TreeItem it = tc->all [q];
    if (it.node->pid != tree_rank () || !made (it.node, it.p.level, kind, L))
      continue;
    h [n].level = coords (it.p, h [n].P);
    for (int a = 0; a < dimension; a++)
      h [n].h [a] = hash_block (it.p, it.node, uf [a], kind);
    n++;
  }
  qsort (h, (size_t) n, sizeof (Hash), by_place);
  *to = h;
  return n;
}

/* the components of a [0..na), each found in b, that are not the same */
static int differ (const Hash * a, int na, const Hash * b, int nb)
{
  int bad = 0;
  for (int q = 0; q < na; q++) {
    const Hash * f = bsearch (&a [q], b, (size_t) nb, sizeof (Hash), by_place);
    for (int c = 0; c < dimension; c++)
      bad += !f || f->h [c] != a [q].h [c];
  }
  return bad;
}

/* the leaves refined where near () says so, down to level 'to' */
static void refine (int which, int to)
{
  for (int l = tree_get_depth (); l < to; l++) {
    const TreeCaches * tc = tree_caches ();
    int n = 0;
    Index * todo = malloc ((size_t) tc->nleaves * sizeof (Index));
    for (int q = 0; q < tc->nleaves; q++) {
      int P [3], level = coords (tc->leaves [q].p, P);
      double h = 1. / (1 << level), far = 0;
      for (int d = 0; d < dimension; d++)
        far = fmax (far, fabs ((P [d] + 0.5) * h - (which ? 0.4 : 0))
                         - 0.5 * h);
      if (level == l && far < (which ? 0.15 : 1e-9))
        todo [n++] = tc->leaves [q].p;
    }
    for (int q = 0; q < n; q++)
      if (index_node (todo [q])->flags & BAMR_NODE_LEAF)
        tree_refine (todo [q]);
    free (todo);
  }
}

/* an update on the whole tree, against the formula; its hashes */
static int whole_tree (const int * uf, int kind, int L, Hash ** ref)
{
  const TreeCaches * tc = tree_caches ();
  BlockShape sh = tree_block_shape ();
  long wrong = 0, seen = 0, jumps = 0;
  int grid = kind == LEVEL ? L : BAMR_MAX_DEPTH;
  fill (uf, R (1e30));
  update (uf, kind, L);
  for (int q = 0; q < tc->nall; q++) {
    int P [3], level = coords (tc->all [q].p, P);
    if (!made (tc->all [q].node, level, kind, L)
        || (level < grid && !(tc->all [q].node->flags & BAMR_NODE_LEAF)))
      continue;
    for (int a = 0; a < dimension; a++) {
      const Real * b = block_data (tc->all [q].node->s, uf [a]);
      jumps += at_jump (P, level, a, grid);
      REGION (t) {
        double v;
        if (!expected (P, level, a, t, grid, &v))
          continue;
        seen++;
        wrong += !(fabs (b [block_at (sh, t)] - v) < 16 * REAL_EPSILON);
      }
    }
  }
  Hash * again;
  int n = hashes (uf, kind, L, ref);
  update (uf, kind, L);
  int n2 = hashes (uf, kind, L, &again);
  int changed = differ (*ref, n, again, n2);
  free (again);
  if (tree_rank () == 0)
    printf ("  %s%s: %ld lower faces of blocks at jumps, %ld of %ld values "
            "wrong, %d of %d blocks changed by a second update\n", kinds [kind],
            kind == LEVEL ? " (one coarser)" : "", jumps, wrong, seen,
            changed, n * dimension);
  CHECK (seen > 0 && wrong == 0);
  /* the grid at depth L may have none: all its leaves of one level */
  CHECK (jumps > 0 || (kind == LEVEL && tree_get_depth_min () >= L));
  CHECK (n == n2 && changed == 0);
  return n;
}

static void test (int which)
{
  int deep = dimension == 3 ? 3 : 5;
#ifdef _MPI
  tree_replicated (deep, 4);
#else
  tree (deep, 4);
#endif
  refine (which, deep);
  {
    face_vector F;
    int uf [dimension], n [KINDS];
    int c = 0;
    foreach_dimension ()
      uf [c++] = F.x;
    Hash * ref [KINDS];
    if (tree_rank () == 0)
      printf (" tree %d: %d leaves, levels %d to %d\n", which,
              tree_get_nleaves (), tree_get_depth_min (), tree_get_depth ());
    for (int kind = 0; kind < KINDS; kind++) {
      n [kind] = whole_tree (uf, kind, deep - 1, &ref [kind]);
      CHECK (n [kind] > 0);
    }
#ifdef _MPI
    CHECK (tree_mpi_partition (NULL) == 0);
    for (int kind = 0; kind < KINDS; kind++) {
      Hash * h;
      fill (uf, R (-1e30));
      update (uf, kind, deep - 1);
      int k = hashes (uf, kind, deep - 1, &h);
      int bad [2] = { differ (h, k, ref [kind], n [kind]), k }, all [2];
      free (h);
      MPI_Allreduce (bad, all, 2, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      if (tree_rank () == 0)
        printf ("  %s, distributed: %d of %d blocks not one process's\n",
                kinds [kind], all [0], all [1] * dimension);
      CHECK (all [0] == 0 && all [1] == n [kind]);
    }
    tree_mpi_end ();
#endif
    for (int kind = 0; kind < KINDS; kind++)
      free (ref [kind]);
  }
  tree_destroy ();
}

int main (void)
{
  test (0);
  test (1);
  int all = fails;
#ifdef _MPI
  MPI_Allreduce (&fails, &all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (tree_rank () == 0)
    printf ("dimension %d, %d processes: %d checks, %d failed\n", dimension,
            tree_npe (), checks, all);
  return all != 0;
}
