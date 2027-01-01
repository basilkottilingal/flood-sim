/*
.. The core of the ghosts (block-ghosts.h), dispatching to the operators
.. defined before it in the file that includes it, once in a program:
.. block-ghosts.c, or a program's own (see block-ghosts.h).
*/
#include <assert.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bamr-error.h"
#include "block-ghosts.h"
#ifdef _MPI
# include "tree-mpi.h"
#endif

/* ---------------------------------------------------------------------- */
/* the operations of each scalar                                          */
/* ---------------------------------------------------------------------- */

static ScalarOps scalar_ops [NSCALAR_MAX];    /* zero: the defaults */
unsigned long long ghost_dependents [NSCALAR_MAX][GHOSTS_DIRTY_WORDS];
int ghost_ops_abort = 1;

/* how many scalars the operator op of a kind depends on; -1: no such op */
static int ghost_op_uses (int kind, int op)
{
  if (!op)
    return 0;                 /* the default */
  switch (kind) {
  case GHOST_PROLONGATION: return @prolongation uses (op);
  case GHOST_RESTRICTION:  return @restriction uses (op);
  case GHOST_BOUNDARY:     return @boundary uses (op);
  }
  return -1;
}

/* the scalars that s's operators depend on, into d; how many */
/* the boundary condition of each face, and what it depends on: apart
.. from ScalarOps, which holds the other two */
static int boundary_ops [NSCALAR_MAX][GHOST_FACES];     /* 0: default */
static scalar boundary_uses [NSCALAR_MAX][GHOST_FACES][GHOST_USES_MAX];

static int ghost_uses_of (int s, int * d)
{
  const ScalarOps * o = &scalar_ops [s];
  int n = 0, c;

  if ((c = ghost_op_uses (GHOST_PROLONGATION, o->prolongation)) > 0)
    for (int k = 0; k < c; k++)
      d [n++] = o->prolongation_uses [k];
  if ((c = ghost_op_uses (GHOST_RESTRICTION, o->restriction)) > 0)
    for (int k = 0; k < c; k++)
      d [n++] = o->restriction_uses [k];
  for (int f = 0; f < GHOST_FACES; f++)
    if ((c = ghost_op_uses (GHOST_BOUNDARY, boundary_ops [s][f])) > 0)
      for (int k = 0; k < c; k++)
        d [n++] = boundary_uses [s][f][k];
  return n;
}

/* ghost_dependents again, from every scalar's operators, and through them:
.. over the scalars in use only, as an id not in use has none (reset when
.. made and when freed), and what one depends on is in use: a scalar others
.. depend on is not freed (ghost_ops_freeing ()) */
static void ghost_dependents_rebuild (void)
{
  int d [GHOST_DEPS_MAX];

  memset (ghost_dependents, 0, sizeof ghost_dependents);
  foreach_scalar (s)
    for (int k = 0, n = ghost_uses_of (s, d); k < n; k++)
      ghost_dependents [d [k]][s / 64] |= 1ull << (s % 64);
  for (int changed = 1; changed; ) {
    changed = 0;
    foreach_scalar (t)
      foreach_scalar (s)
        if ((ghost_dependents [t][s / 64] >> (s % 64)) & 1)
          for (int w = 0; w < GHOSTS_DIRTY_WORDS; w++)
            if (ghost_dependents [s][w] & ~ghost_dependents [t][w]) {
              ghost_dependents [t][w] |= ghost_dependents [s][w];
              changed = 1;
            }
  }
}

/* a scalar that depends on itself, or -1 */
static int ghost_dependents_cycle (void)
{
  foreach_scalar (s)
    if ((ghost_dependents [s][s / 64] >> (s % 64)) & 1)
      return s;
  return -1;
}

static int ghost_ops_fail (const char * format, ...)
{
  va_list ap;

  va_start (ap, format);
  vfprintf (stderr, format, ap);
  va_end (ap);
  if (ghost_ops_abort)
    abort ();
  return 1;
}

static const char * const ghost_kinds [] = { "prolongation", "restriction",
                                             "boundary" };

/* what a binding is, for messages: prolongation, boundary.left, ... */
static const char * ghost_what (int kind, int face)
{
  static const char * const bounds [GHOST_FACES] = {
    "boundary.left", "boundary.right",
  #if dimension > 1
    "boundary.bottom", "boundary.top",
  #endif
  #if dimension > 2
    "boundary.back", "boundary.front",
  #endif
  };
  if (kind != GHOST_BOUNDARY)
    return ghost_kinds [kind];
  return face >= 0 && face < GHOST_FACES ? bounds [face] : "boundary.all";
}

/* a scalar in a message: its name (scalar.h), or "#unnamed", which no
.. scalar can be named (# is in no C name), with its id */
#define SNAME(s) (*scalar_name (s) ? scalar_name (s) : "#unnamed")

/* the types an operator depends on, a letter each (cwrap's @prolongation
.. signature (id)), and its name; "" and "the default" for 0 */
static const char * ghost_op_signature (int kind, int op)
{
  if (!op)
    return "";
  switch (kind) {
  case GHOST_PROLONGATION: return @prolongation signature (op);
  case GHOST_RESTRICTION:  return @restriction signature (op);
  case GHOST_BOUNDARY:     return @boundary signature (op);
  }
  return NULL;
}

static const char * ghost_op_name (int kind, int op)
{
  const char * n = NULL;
  if (!op)
    return "the default";
  switch (kind) {
  case GHOST_PROLONGATION: n = @prolongation name (op); break;
  case GHOST_RESTRICTION:  n = @restriction name (op); break;
  case GHOST_BOUNDARY:     n = @boundary name (op); break;
  }
  return n ? n : "?";
}

/* a signature in words, (vector, scalar), into buf */
static const char * ghost_sig_text (const char * sig, char * buf, size_t size)
{
  size_t k = 0;
  k += (size_t) snprintf (buf + k, size - k, "(");
  for (const char * c = sig; *c && k < size; c++)
    k += (size_t) snprintf (buf + k, size - k, "%s%s", c == sig ? "" : ", ",
                            *c == 's' ? "scalar" : *c == 'x' ? "vertex_scalar"
                            : *c == 'v' ? "vector" : *c == 'f' ? "face_vector"
                            : *c == 't' ? "tensor" : "?");
  if (k < size)
    snprintf (buf + k, size - k, ")");
  return buf;
}

int ghost_ops_bind (scalar s, int kind, int face, int op, const scalar * uses,
                    int n, const char * sig)
{
  assert (s >= 0 && s < NSCALAR_MAX && kind >= 0 && kind <= GHOST_BOUNDARY);
  const char * want = ghost_op_signature (kind, op);
  if (sig && want && strcmp (want, sig) != 0) {
    char a [256], b [256];
    return ghost_ops_fail ("ghost_ops: scalar %s (%d): its %s %s depends on "
                           "%s, given %s\n", SNAME (s), (int) s,
                           ghost_what (kind, face), ghost_op_name (kind, op),
                           ghost_sig_text (want, a, sizeof a),
                           ghost_sig_text (sig, b, sizeof b));
  }
  return ghost_ops_set (s, kind, face, op, uses, n);
}

int ghost_ops_set (scalar s, int kind, int face, int op, const scalar * uses,
                   int n)
{
  assert (s >= 0 && s < NSCALAR_MAX && kind >= 0 && kind <= GHOST_BOUNDARY);
  if (kind == GHOST_BOUNDARY && face != GHOST_ALL_FACES
      && (face < 0 || face >= GHOST_FACES))
    return ghost_ops_fail ("ghost_ops: scalar %s (%d): no face %d in %d "
                           "dimension%s\n", SNAME (s), (int) s, face, dimension,
                           dimension == 1 ? "" : "s");
  int need = ghost_op_uses (kind, op);
  if (need < 0)
    return ghost_ops_fail ("ghost_ops: scalar %s (%d): no %s with the id %d\n",
                           SNAME (s), (int) s, ghost_kinds [kind], op);
  if (n != need)
    return ghost_ops_fail ("ghost_ops: scalar %s (%d): its %s %d depends on %d "
                           "scalar%s, not %d\n", SNAME (s), (int) s,
                           ghost_what (kind, face), op, need, need == 1 ? "" : "s",
                           n);
  if (n > GHOST_USES_MAX)
    return ghost_ops_fail ("ghost_ops: scalar %s (%d): %d scalars depended on, "
                           "%d at most (GHOST_USES_MAX)\n", SNAME (s), (int) s,
                           n, GHOST_USES_MAX);
  for (int k = 0; k < n; k++)
    if (uses [k] < 0 || uses [k] >= NSCALAR_MAX || !scalar_in_use (uses [k]))
      return ghost_ops_fail ("ghost_ops: scalar %s (%d): scalar %d, which its "
                             "%s depends on, is not in use\n", SNAME (s),
                             (int) s, (int) uses [k], ghost_what (kind, face));
  /* kept, to undo it all on a cycle */
  ScalarOps old = scalar_ops [s];
  int old_ops [GHOST_FACES];
  scalar old_uses [GHOST_FACES][GHOST_USES_MAX];
  memcpy (old_ops, boundary_ops [s], sizeof old_ops);
  memcpy (old_uses, boundary_uses [s], sizeof old_uses);
  if (kind == GHOST_BOUNDARY) {
    for (int f = 0; f < GHOST_FACES; f++)
      if (face == GHOST_ALL_FACES || face == f) {
        boundary_ops [s][f] = op;
        for (int k = 0; k < GHOST_USES_MAX; k++)
          boundary_uses [s][f][k] = k < n ? uses [k] : 0;
      }
  }
  else {
    int * id = kind == GHOST_PROLONGATION ? &scalar_ops [s].prolongation
                                          : &scalar_ops [s].restriction;
    scalar * to = kind == GHOST_PROLONGATION ? scalar_ops [s].prolongation_uses
                                             : scalar_ops [s].restriction_uses;
    *id = op;
    for (int k = 0; k < GHOST_USES_MAX; k++)
      to [k] = k < n ? uses [k] : 0;
  }
  ghost_dependents_rebuild ();
  int c = ghost_dependents_cycle ();
  if (c >= 0) {
    scalar_ops [s] = old;
    memcpy (boundary_ops [s], old_ops, sizeof old_ops);
    memcpy (boundary_uses [s], old_uses, sizeof old_uses);
    ghost_dependents_rebuild ();
    return ghost_ops_fail ("ghost_ops: scalar %s (%d): its operators would "
                           "depend on itself, through scalar %s (%d)\n",
                           SNAME (s), (int) s, SNAME (c), c);
  }
  ghosts_mark_dirty (s);      /* made by the old ones: made again */
  return 0;
}

void scalar_set_ops (scalar s, ScalarOps ops)
{
  assert (s >= 0 && s < NSCALAR_MAX);
  if (ghost_op_uses (GHOST_PROLONGATION, ops.prolongation) > 0
      || ghost_op_uses (GHOST_RESTRICTION, ops.restriction) > 0) {
    ghost_ops_fail ("scalar_set_ops: scalar %s (%d): an operator that depends "
                    "on scalars is bound with ghost_ops (), which names them\n",
                    SNAME (s), (int) s);
    return;
  }
  for (int k = 0; k < GHOST_USES_MAX; k++)
    ops.prolongation_uses [k] = ops.restriction_uses [k] = 0;
  scalar_ops [s] = ops;
  ghost_dependents_rebuild ();
  ghosts_mark_dirty (s);      /* made by the old ones: made again */
}

int scalar_restore_ops (scalar s, ScalarOps o)
{
  int np = ghost_op_uses (GHOST_PROLONGATION, o.prolongation);
  int nr = ghost_op_uses (GHOST_RESTRICTION, o.restriction);
  if (np < 0 || nr < 0)
    return ghost_ops_fail ("scalar_restore_ops: scalar %s (%d): no such "
                           "operator\n", SNAME (s), (int) s);
  return ghost_ops_set (s, GHOST_PROLONGATION, GHOST_ALL_FACES, o.prolongation,
                        o.prolongation_uses, np)
      || ghost_ops_set (s, GHOST_RESTRICTION, GHOST_ALL_FACES, o.restriction,
                        o.restriction_uses, nr);
}

/* s about to be freed: none may depend on it. One that does stops the run;
.. or, with ghost_ops_abort 0, gets the default operators back. */
void ghost_ops_freeing (scalar s)
{
  assert (s >= 0 && s < NSCALAR_MAX);
  int d [GHOST_DEPS_MAX];
  foreach_scalar (t) {
    if (t == s)
      continue;
    for (int k = 0, n = ghost_uses_of (t, d); k < n; k++)
      if (d [k] == s) {
        ghost_ops_fail ("scalar_free: scalar %s (%d): the operators of "
                        "scalar %s (%d) depend on it; bind theirs again "
                        "first (scalar_restore_ops ())\n", SNAME (s), (int) s,
                        SNAME (t), (int) t);
        scalar_ops_reset (t);
        break;
      }
  }
}

/* each scalar after those it depends on, the stale ones of those added */
static void ghost_order_visit (int s, char * state, const char * want,
                               int * out, int * n)
{
  int d [GHOST_DEPS_MAX];

  if (state [s])
    return;
  state [s] = 1;
  for (int k = 0, nd = ghost_uses_of (s, d); k < nd; k++)
    if (want [d [k]] || ghosts_is_dirty (d [k]))
      ghost_order_visit (d [k], state, want, out, n);
  out [(*n)++] = s;
}

int ghost_order (int n, const int * in, int * out)
{
  char state [NSCALAR_MAX] = {0}, want [NSCALAR_MAX] = {0};
  int m = 0;

  for (int q = 0; q < n; q++)
    if (in [q] >= 0 && in [q] < NSCALAR_MAX)
      want [in [q]] = 1;
  for (int q = 0; q < n; q++)
    if (in [q] >= 0 && in [q] < NSCALAR_MAX)
      ghost_order_visit (in [q], state, want, out, &m);
  return m;
}

int ghost_order_all (int * out)
{
  int in [NSCALAR_MAX], n = 0;

  foreach_scalar (t)
    in [n++] = t;
  return ghost_order (n, in, out);
}

ScalarOps scalar_get_ops (scalar s)
{
  assert (s >= 0 && s < NSCALAR_MAX);
  ScalarOps o = scalar_ops [s];
  int loc = scalar_location (s);
  int face = loc >= CWRAP_FACE_X && loc <= CWRAP_FACE_Z, vertex = loc == CWRAP_VERTEX;
  if (!o.prolongation)
    o.prolongation = face ? prolong_face : vertex ? prolong_vertex : prolong_linear;
  if (!o.restriction)
    o.restriction = face ? restriction_face : vertex ? restriction_vertex
                                                     : restriction_mean;
  return o;
}

int scalar_get_boundary (scalar s, int face)
{
  assert (s >= 0 && s < NSCALAR_MAX && face >= 0 && face < GHOST_FACES);
  return boundary_ops [s][face] ? boundary_ops [s][face] : bc_neumann;
}

unsigned long long ghosts_dirty [GHOSTS_DIRTY_WORDS];

/* a new or freed scalar: the default operations, and no stale ghosts */
void scalar_ops_reset (scalar s)
{
  assert (s >= 0 && s < NSCALAR_MAX);
  scalar_ops [s] = (ScalarOps) {0};
  memset (boundary_ops [s], 0, sizeof boundary_ops [s]);
  memset (boundary_uses [s], 0, sizeof boundary_uses [s]);
  ghost_dependents_rebuild ();
  ghosts_dirty [s / 64] &= ~(1ull << (s % 64));
}

/* ---------------------------------------------------------------------- */
/* refining and coarsening one node                                       */
/* ---------------------------------------------------------------------- */

void block_prolong (Index p, int s)
{
  BlockShape sh = tree_block_shape ();
  int m = sh.m;
  assert (index_is_allocated (p) && tree_has_children (index_node (p)));
  ScalarOps o = scalar_get_ops (s);
  if (o.prolongation == prolong_none)
    return;                   /* filled by another's: no child visited */
  Prolongation pr = {
    .coarse = block_data (index_node (p)->s, s),
    .shape = sh, .coarse_index = p, .s = s,
  };
  for (int c = 0; c < TREE_NCHILDREN; c++)
  {
    pr.fine_index = index_child (p, c);
    pr.fine = block_data (index_node (pr.fine_index)->s, s);
    pr.off [0] = (c & 1) * m, pr.lo [0] = 0, pr.hi [0] = m;
    pr.off [1] = pr.off [2] = pr.lo [1] = pr.lo [2] = 0;
    pr.hi [1] = pr.hi [2] = 1;
  #if dimension > 1
    pr.off [1] = ((c >> 1) & 1) * m, pr.hi [1] = m;
  #endif
  #if dimension > 2
    pr.off [2] = ((c >> 2) & 1) * m, pr.hi [2] = m;
  #endif
    @prolongation (o.prolongation, o.prolongation_uses) (&pr);
  }
  /*
  .. A face scalar along a: the children whose upper faces along a lie on
  .. the parent's (the upper half) take them too, at their face m, in the
  .. ghost layer: where no node of their level is above, those are theirs
  .. (block_ghosts () keeps them), the parent's face there, each fine face
  .. the coarse one it lies on.
  */
  int loc = scalar_location (s);
  if (loc == CWRAP_VERTEX && block_upper_walls (p))
  {
    /*
    .. A vertex scalar: the children on the parent's upper walls take the
    .. vertices they own there, at m along those axes, in their ghost
    .. layer, from the parent's, interpolated as prolong_vertex does.
    */
    int walls = block_upper_walls (p);
    const Real * coarse = block_data (index_node (p)->s, s);
    for (int c = 0; c < TREE_NCHILDREN; c++)
    {
      int cw = walls & c;                 /* the child's upper walls */
      if (!cw)
        continue;
      Real * fine = block_data (index_node (index_child (p, c))->s, s);
      int hi [3] = { 1, 1, 1 }, x [3] = { 0, 0, 0 };
      for (int d = 0; d < dimension; d++)
        hi [d] = m + 1;
      for (x [2] = 0; x [2] < hi [2]; x [2]++)
      for (x [1] = 0; x [1] < hi [1]; x [1]++)
      for (x [0] = 0; x [0] < hi [0]; x [0]++)
      {
        int at_m = 0;
        for (int d = 0; d < dimension; d++)
          at_m |= (x [d] == m) << d;
        if (!at_m || (at_m & ~cw))
          continue;
        /* the coarse vertices around: T, or T and T + 1 where between */
        int F [3] = { 0, 0, 0 };
        for (int d = 0; d < dimension; d++)
          F [d] = x [d] + ((c >> d) & 1) * m;
        RealSum v = 0;
        int n = 0;
        for (int q = 0; q < (1 << dimension); q++)
        {
          int X [3] = { 0, 0, 0 }, ok = 1;
          for (int d = 0; d < dimension; d++)
          {
            int up = (q >> d) & 1;
            if (up && !(F [d] & 1))
              ok = 0;                     /* at a coarse vertex: one only */
            X [d] = F [d] / 2 + up;
          }
          if (ok)
            v += coarse [block_at (sh, X)], n++;
        }
        fine [block_at (sh, x)] = (Real) (v / n);
      }
    }
  }
  if (loc >= CWRAP_FACE_X && loc <= CWRAP_FACE_Z)
  {
    int a = loc - CWRAP_FACE_X;
    const Real * coarse = block_data (index_node (p)->s, s);
    for (int c = 0; c < TREE_NCHILDREN; c++)
    {
      if (!((c >> a) & 1))
        continue;
      Real * fine = block_data (index_node (index_child (p, c))->s, s);
      int hi [3] = { 1, 1, 1 }, x [3] = { 0, 0, 0 };
      for (int d = 0; d < dimension; d++)
        hi [d] = d == a ? m + 1 : m;
      for (x [2] = a == 2 ? m : 0; x [2] < hi [2]; x [2]++)
      for (x [1] = a == 1 ? m : 0; x [1] < hi [1]; x [1]++)
      for (x [0] = a == 0 ? m : 0; x [0] < hi [0]; x [0]++)
      {
        int X [3] = { 0, 0, 0 };
        for (int d = 0; d < dimension; d++)
          X [d] = d == a ? m : (x [d] + ((c >> d) & 1) * m) / 2;
        fine [block_at (sh, x)] = coarse [block_at (sh, X)];
      }
    }
  }
}

/*
.. p's interior as its parent's prolongation makes it, into target, p's
.. block left as it is. For the call, target is p's block of s: an operator
.. writes there, through pr->fine or s[], while coarse (s) reads the parent
.. and other scalars p's own blocks. A prolongation only writes its fine
.. cells, never reads them (it fills uninitialised blocks in divide_leaf),
.. so the cells of p's block it would have read are none.
*/
void block_prolong_into (Index p, int s, Real * target)
{
  BlockShape sh = tree_block_shape ();
  int m = sh.m;
  assert (p.level > 0 && index_is_allocated (p) && target);
  Index C = p;
  C.level--;
  C.i >>= 1;
  #if dimension > 1
  C.j >>= 1;
  #endif
  #if dimension > 2
  C.k >>= 1;
  #endif
  ScalarOps o = scalar_get_ops (s);
  if (o.prolongation == prolong_none) {
    fprintf (stderr, "block_prolong_into: scalar %s (%d): its prolongation "
             "is prolong_none, so it has no wavelet of its own: adapt on the "
             "scalar whose operators fill it\n", SNAME (s), (int) s);
    abort ();
  }
  void ** slot = &index_node (p)->s [s / SCALAR_ARRAY_WIDTH][s % SCALAR_ARRAY_WIDTH];
  void * own = *slot;
  *slot = target;
  Prolongation pr = {
    .coarse = block_data (index_node (C)->s, s), .fine = target, .shape = sh,
    .coarse_index = C, .fine_index = p, .s = s,
  };
  pr.off [0] = (p.i & 1) * m, pr.lo [0] = 0, pr.hi [0] = m;
  pr.off [1] = pr.off [2] = pr.lo [1] = pr.lo [2] = 0;
  pr.hi [1] = pr.hi [2] = 1;
  #if dimension > 1
  pr.off [1] = (p.j & 1) * m, pr.hi [1] = m;
  #endif
  #if dimension > 2
  pr.off [2] = (p.k & 1) * m, pr.hi [2] = m;
  #endif
  @prolongation (o.prolongation, o.prolongation_uses) (&pr);
  *slot = own;
}

void block_restrict (Index p, int s)
{
  ScalarOps o = scalar_get_ops (s);
  if (o.restriction != restriction_none)
    @restriction (o.restriction, o.restriction_uses) (p, s);
}

/* ---------------------------------------------------------------------- */
/* the ghosts of one node                                                 */
/* ---------------------------------------------------------------------- */

/*
.. The regions around the block: one for each of the 3^dimension - 1
.. directions, its faces, edges and corners. Those that reach outside the
.. domain are left to the boundary conditions, which come last, one axis
.. after the other: a corner across a wall then mirrors the ghosts along the
.. wall, filled already. Each region inside comes from one node: the one of
.. the same level in that direction, rows copied; or, if there is none,
.. the leaf one level coarser covering it, prolonged.
*/
/*
.. The sources of a block's ghost regions, looked up once for all the
.. scalars of an update (the level index is read 3^dimension - 1 times a
.. block, not a block and scalar): for each direction the node of p's
.. level there, or the coarser leaf covering it, or none (the centre, or
.. outside the domain: the walls').
*/
enum { GHOST_NDIR = dimension == 1 ? 3 : dimension == 2 ? 9 : 27 };
typedef struct
{
  BAMRNode * node [GHOST_NDIR];
  signed char coarse [GHOST_NDIR];   /* -1 none, 0 same level, 1 coarser */
} GhostSources;

static void ghost_sources (Index p, GhostSources * g);
static void block_ghosts_cells (Index p, BAMRNode * self, int s,
                                const GhostSources * g);
static void block_walls (Index p, int s, Real * own);

/* the faces along a at m of block b, out to buffer (put 0) or back (put 1):
.. those its fill must leave, in the parts of the row (t, an offset along
.. each other axis: -1, 0, 1) that are p's (t = 0) or a sibling's (t
.. towards it, in the family's array: its -g ... -1 or m ... m + g - 1,
.. its sibling's rows at m), each kept where no node of that block's level
.. is above along a (g, p's sources: the direction +a, t). The faces kept */
static long face_rows (Index p, BlockShape sh, Real * b, int a,
                       const GhostSources * g, Real * buf, int put)
{
  int above = block_sibling_above (p);
  int below = p.level ? ~above & ((1 << dimension) - 1) : 0;
  long k = 0;
  int nt = 1;
  for (int d = 0; d < dimension; d++)
    nt *= 3;
  for (int t = 0; t < nt; t++)
  {
    int lo [3] = { 0, 0, 0 }, hi [3] = { 1, 1, 1 }, dir = 0, w = 1, ok = 1;
    for (int d = 0, u = t; d < dimension; d++, u /= 3, w *= 3)
    {
      int o = u % 3 - 1;
      if (d == a)
      {
        ok &= o == 0;
        lo [d] = sh.m, hi [d] = sh.m + 1, dir += 2 * w;   /* +1 along a */
        continue;
      }
      ok &= !o || (o < 0 ? (below >> d) & 1 : (above >> d) & 1);
      lo [d] = o < 0 ? -sh.g : o == 0 ? 0 : sh.m;
      hi [d] = o < 0 ? 0 : o == 0 ? sh.m : sh.m + sh.g;
      dir += (o + 1) * w;
    }
    if (!ok || !g->coarse [dir])
      continue;              /* not a sibling's; a node of its level above */
    k += block_region_copy (sh, lo, hi, b, buf + k, !put);
  }
  return k;
}

/* the vertices of a block at m along some axes, all of them upper walls
.. (walls, a mask): those it owns there; out to buf (put 0) or back (1).
.. With its siblings (below, above: the axes along which one is, in the
.. family's array) those its fill reaches too: the siblings' own at m on
.. the same walls, at -g ... -1 along an axis with one below, m ... m + g -
.. 1 along one above (m: the sibling's 0, its interior) */
static int vertex_walls_row (BlockShape sh, Real * b, int walls, int below,
                             int above, Real * buf, int put)
{
  int lo [3] = { 0, 0, 0 }, hi [3] = { 1, 1, 1 }, x [3] = { 0, 0, 0 }, k = 0;
  for (int d = 0; d < dimension; d++)
    lo [d] = (below >> d) & 1 ? -sh.g : 0,
    hi [d] = (above >> d) & 1 ? sh.m + sh.g : sh.m + 1;
  for (x [2] = lo [2]; x [2] < hi [2]; x [2]++)
  for (x [1] = lo [1]; x [1] < hi [1]; x [1]++)
  for (x [0] = lo [0]; x [0] < hi [0]; x [0]++)
  {
    int at_m = 0, beyond = 0;
    for (int d = 0; d < dimension; d++)
      at_m |= (x [d] == sh.m) << d,
      beyond |= (x [d] >= sh.m) << d;
    /* on a wall, at m; m and beyond elsewhere only towards a sibling */
    if (!(at_m & walls) || (beyond & ~walls & ~above))
      continue;
    long c = block_at (sh, x);
    if (put)
      b [c] = buf [k];
    else
      buf [k] = b [c];
    k++;
  }
  return k;
}

static Index index_step (Index p, int a, int dir)
{
  if (a == 0)
    p.i += dir;
#if dimension > 1
  else if (a == 1)
    p.j += dir;
#endif
#if dimension > 2
  else
    p.k += dir;
#endif
  return p;
}

/*
.. The ghosts of p for s, in two phases. Cell scalars have all of theirs in
.. the first. Faces and vertices have those of a cell scalar, but where
.. blocks meet:
..
.. A face scalar (a face_vector's component along a), first phase: its face
.. m, the upper one, kept as the block made it where no node of its level
.. is above (a wall, a coarser leaf: the fine side's faces); else that
.. node's face 0, copied as any ghost: at a finer region a parent's, the
.. mean of its children's (restriction_face). No second phase. Before any
.. restriction or ghost of an update, the reflux (block_reflux ()): a
.. leaf's face 0 where the node below is a parent (a finer region) is the
.. mean of the fine faces on it, its children's faces m. It is read by the
.. leaf's neighbours as a ghost, by its parent's restriction and by a finer
.. block's prolongation, so first; it reads only faces that fine leaves
.. made themselves, so in any order.
..
.. A vertex scalar, first phase: the vertices it owns on the upper walls
.. kept. Second phase: those on an upper wall at m along axes that are not
.. walls too, from their owner, the node of this level across those axes
.. (the walls' conditions made them here as a cell's).
..
.. The second phase reads only what the first has finished: ghosts_update
.. runs it once every node of the level has had the first, at once.
*/
static int block_ghosts_face (int s)
{
  int loc = scalar_location (s);
  return loc >= CWRAP_FACE_X && loc <= CWRAP_FACE_Z;
}

static void block_ghosts_first_from (Index p, BAMRNode * self, int s,
                                     const GhostSources * g)
{
  int loc = scalar_location (s);
  BlockShape sh = tree_block_shape ();
  Real * b = block_data (self->s, s);
  if (loc == CWRAP_VERTEX)
  {
    int walls = block_upper_walls (p);
    if (!walls)
    {
      block_ghosts_cells (p, self, s, g);
      return;
    }
    long n = 1;
    for (int d = 0; d < dimension; d++)
      n *= sh.m + 2 * sh.g;
    Real * buf = malloc ((size_t) n * sizeof (Real));
    if (!buf)
      BAMR_ABORT ("out of memory");
    int above = block_sibling_above (p);
    int below = p.level ? ~above & ((1 << dimension) - 1) : 0;
    vertex_walls_row (sh, b, walls, below, above, buf, 0);
    block_ghosts_cells (p, self, s, g);
    vertex_walls_row (sh, b, walls, below, above, buf, 1);
    free (buf);
    return;
  }
  if (loc < CWRAP_FACE_X || loc > CWRAP_FACE_Z)
  {
    block_ghosts_cells (p, self, s, g);
    return;
  }
  int a = loc - CWRAP_FACE_X, row = 1;
  assert (a < dimension);
  for (int d = 0; d < dimension; d++)
    row *= d == a ? 1 : sh.m + 2 * sh.g;
  Real saved [row];
  /* p's faces at m where no node of its level is above, and its
   * siblings' its fill reaches */
  face_rows (p, sh, b, a, g, saved, 0);
  block_ghosts_cells (p, self, s, g);
  face_rows (p, sh, b, a, g, saved, 1);
}

static void block_ghosts_second (Index p, int s)
{
  if (scalar_location (s) != CWRAP_VERTEX)
    return;
  BlockShape sh = tree_block_shape ();
  int m = sh.m;
  Real * b = block_data (index_node (p)->s, s);
  /* towards a sibling, its rows too (block-loops.h, Layout): the frame
   * there is p's ghosts as much as the sibling's, made the same by p
   * (the sibling may be another process's) */
  int walls = block_upper_walls (p), lo [3] = { 0, 0, 0 }, hi [3] = { 1, 1, 1 };
  int x [3] = { 0, 0, 0 };
  if (!walls)
    return;
  int above = block_sibling_above (p);
  int below = p.level ? ~above & ((1 << dimension) - 1) : 0;
  for (int d = 0; d < dimension; d++)
    lo [d] = (below >> d) & 1 ? -sh.g : 0,
    hi [d] = (above >> d) & 1 ? m + sh.g : m + 1;
  for (x [2] = lo [2]; x [2] < hi [2]; x [2]++)
  for (x [1] = lo [1]; x [1] < hi [1]; x [1]++)
  for (x [0] = lo [0]; x [0] < hi [0]; x [0]++)
  {
    int at_m = 0;
    for (int d = 0; d < dimension; d++)       /* m: p's, not a sibling's */
      at_m |= (x [d] == m && !((above >> d) & 1)) << d;
    int across = at_m & ~walls;
    if (!(at_m & walls) || !across)
      continue;
    Index q = p;
    int y [3] = { x [0], x [1], x [2] };
    for (int d = 0; d < dimension; d++)
      if ((across >> d) & 1)
        q = index_step (q, d, 1), y [d] = 0;
    if (index_is_allocated (q))
      b [block_at (sh, x)] = block_data (index_node (q)->s, s) [block_at (sh, y)];
  }
}

/* the reflux: the leaf p's face 0 of a face scalar, at a finer region */
static void block_reflux (Index p, int s)
{
  if (!block_ghosts_face (s))
    return;
  int a = scalar_location (s) - CWRAP_FACE_X;
  if (!(index_node (p)->flags & BAMR_NODE_LEAF)
      || !block_neighbour_at_level (p, a, -1))
    return;
  Index lo = index_step (p, a, -1);
  if (!tree_has_children (index_node (lo)))
    return;
  BlockShape sh = tree_block_shape ();
  int m = sh.m;
  Real * b = block_data (index_node (p)->s, s);
  /* each face of row 0: the mean of the fine faces on it, at m in lo's
   * upper children along a (restriction_face's, there) */
  int hi [3] = { 1, 1, 1 }, T [3] = { 0, 0, 0 };
  for (int d = 0; d < dimension; d++)
    hi [d] = d == a ? 1 : m;
  for (T [2] = 0; T [2] < hi [2]; T [2]++)
  for (T [1] = 0; T [1] < hi [1]; T [1]++)
  for (T [0] = 0; T [0] < hi [0]; T [0]++)
  {
    RealSum sum = 0;
    int n = 0;
    for (int q = 0; q < (1 << (dimension - 1)); q++)
    {
      int local [3] = { 0, 0, 0 }, child = 1 << a, bit = 0;
      for (int d = 0; d < dimension; d++)
      {
        if (d == a)
        {
          local [d] = m;
          continue;
        }
        int F = 2 * T [d] + ((q >> bit++) & 1), up = F >= m;
        child |= up << d;
        local [d] = F - up * m;
      }
      sum += block_data (index_node (index_child (lo, child))->s, s)
             [block_at (sh, local)];
      n++;
    }
    int X [3] = { T [0], T [1], T [2] };
    X [a] = 0;
    b [block_at (sh, X)] = (Real) (sum / n);
  }
}

static void block_ghosts_first (Index p, int s)
{
  assert (index_is_allocated (p));
  GhostSources g;
  ghost_sources (p, &g);
  block_ghosts_first_from (p, index_node (p), s, &g);
}

void block_ghosts (Index p, int s)
{
  block_reflux (p, s);
  block_ghosts_first (p, s);
  block_ghosts_second (p, s);
}

static void ghost_sources (Index p, GhostSources * g)
{
  int l = p.level, nb = 1 << l;
  int P [3] = { p.i, 0, 0 };
  #if dimension > 1
  P [1] = p.j;
  #endif
  #if dimension > 2
  P [2] = p.k;
  #endif
  for (int dir = 0; dir < GHOST_NDIR; dir++)
  {
    int q [3] = { 0, 0, 0 }, t = dir, centre = 1, outside = 0;
    for (int a = 0; a < dimension; a++)
    {
      int d = t % 3 - 1;
      t /= 3;
      centre &= d == 0;
      q [a] = P [a] + d;
      outside |= q [a] < 0 || q [a] >= nb;
    }
    g->node [dir] = NULL;
    g->coarse [dir] = -1;
    if (centre || outside)
      continue;
    Index b = { q [0],
  #if dimension > 1
                q [1],
  #endif
  #if dimension > 2
                q [2],
  #endif
                l };
    BAMRNode * n = index_node (b);               /* one lookup */
    if (n)
    {
      g->node [dir] = n, g->coarse [dir] = 0;
      continue;
    }
    /* one level coarser, 2:1 balance: the leaf covering b */
    assert (l > 0);
    Index C = b;
    C.level = l - 1;
    C.i >>= 1;
  #if dimension > 1
    C.j >>= 1;
  #endif
  #if dimension > 2
    C.k >>= 1;
  #endif
    n = index_node (C);
    assert (n);
    g->node [dir] = n, g->coarse [dir] = 1;
  }
}

static void block_ghosts_cells (Index p, BAMRNode * self, int s,
                                const GhostSources * g)
{
  BlockShape sh = tree_block_shape ();
  int m = sh.m, gl = sh.g;
  Real * own = block_data (self->s, s);
  ScalarOps o = scalar_get_ops (s);

  int P [3] = { p.i, 0, 0 };
  #if dimension > 1
  P [1] = p.j;
  #endif
  #if dimension > 2
  P [2] = p.k;
  #endif
  int prolonged = 0;                  /* a region from a coarser leaf */

  for (int dir = 0; dir < GHOST_NDIR; dir++)
  {
    if (g->coarse [dir] < 0)
      continue;
    int d [3] = { 0, 0, 0 };
    int lo [3] = { 0, 0, 0 }, hi [3] = { 1, 1, 1 }, t = dir, sibling = p.level > 0;
    for (int a = 0; a < dimension; a++)
    {
      d [a] = t % 3 - 1;
      t /= 3;
      lo [a] = d [a] < 0 ? -gl : d [a] == 0 ? 0 : m;
      hi [a] = d [a] < 0 ? 0 : d [a] == 0 ? m : m + gl;
      sibling &= ((P [a] + d [a]) >> 1) == (P [a] >> 1);
    }
    /* a sibling's: its interior, in the family's array (block-loops.h,
     * Layout), so nothing to copy */
    if (sibling)
      continue;

    if (!g->coarse [dir])
    {
      /* the same level: rows copied, cell x from cell x - d m of b; a
       * row of two (the faces along x, the corners: GHOSTS = 2) by two
       * assignments, not a call */
      const Real * src = block_data (g->node [dir]->s, s);
      int n0 = hi [0] - lo [0];
      size_t len = (size_t) n0 * sizeof (Real);
      int x [3] = { lo [0], 0, 0 }, y [3] = { lo [0] - d [0] * m, 0, 0 };
  #if dimension > 2
      for (x [2] = lo [2]; x [2] < hi [2]; x [2]++)
  #endif
  #if dimension > 1
      for (x [1] = lo [1]; x [1] < hi [1]; x [1]++)
  #endif
      {
  #if dimension > 1
        y [1] = x [1] - d [1] * m;
  #endif
  #if dimension > 2
        y [2] = x [2] - d [2] * m;
  #endif
        Real * to = own + block_at (sh, x);
        const Real * from = src + block_at (sh, y);
        if (n0 == 2)
          to [0] = from [0], to [1] = from [1];
        else
          memcpy (to, from, len);
      }
      continue;
    }

    /* one level coarser, 2:1 balance: the leaf covering b; nothing to do
     * for prolong_none (another's prolongation fills the region) */
    if (o.prolongation == prolong_none)
      continue;
    int Cq [3] = { 0, 0, 0 };
    for (int a = 0; a < dimension; a++)
      Cq [a] = (P [a] + d [a]) >> 1;
    Index C = { Cq [0],
  #if dimension > 1
                Cq [1],
  #endif
  #if dimension > 2
                Cq [2],
  #endif
                p.level - 1 };
    Prolongation pr = {
      .coarse = block_data (g->node [dir]->s, s), .fine = own, .shape = sh,
      .coarse_index = C, .fine_index = p, .s = s,
    };
    for (int a = 0; a < 3; a++)
    {
      pr.off [a] = (P [a] - 2 * Cq [a]) * m;   /* 0 beyond the dimension */
      pr.lo [a] = lo [a];
      pr.hi [a] = hi [a];
    }
    @prolongation (o.prolongation, o.prolongation_uses) (&pr);
    prolonged = 1;
  }

  block_walls (p, s, own);
  /* a scalar s's prolongation depends on, whose own does nothing: s's may
   * have written its ghosts at level jumps, after its walls were made from
   * them; made again (prolong_none, block-ghosts.h) */
  for (int k = 0, n = prolonged ? ghost_op_uses (GHOST_PROLONGATION, o.prolongation)
                                 : 0; k < n; k++)
    if (scalar_get_ops (o.prolongation_uses [k]).prolongation == prolong_none)
      block_walls (p, o.prolongation_uses [k],
                   block_data (self->s, o.prolongation_uses [k]));
}

/* the walls of block p, one axis after the other; own, its block of s,
.. looked up only if p has a wall (NULL: not given) */
static void block_walls (Index p, int s, Real * own)
{
  BlockShape sh = tree_block_shape ();
  int nb = 1 << p.level;
  int P [3] = { p.i, 0, 0 };
  #if dimension > 1
  P [1] = p.j;
  #endif
  #if dimension > 2
  P [2] = p.k;
  #endif
  for (int a = 0; a < dimension; a++)
    for (int side = 0; side < 2; side++)
      if (side ? P [a] == nb - 1 : P [a] == 0)
      {
        if (!own)
          own = block_data (index_node (p)->s, s);
        Boundary bc = { own, sh, a, side, p, s };
        int f = 2 * a + side;             /* the face: GHOST_LEFT, ... */
        @boundary (scalar_get_boundary (s, f), boundary_uses [s][f]) (&bc);
      }
}

/* ---------------------------------------------------------------------- */
/* every node, level by level                                             */
/* ---------------------------------------------------------------------- */

/*
.. s and what its operators read (ghost_uses_of ()), each once, into x:
.. the blocks an exchange of one of s's steps sends; how many
*/
static int exchange_list (int s, int * x)
{
  int d [GHOST_DEPS_MAX], n = 1;
  x [0] = s;
  int nd = ghost_uses_of (s, d);
  for (int k = 0; k < nd; k++)
  {
    int seen = 0;
    for (int q = 0; q < n && !seen; q++)
      seen = x [q] == d [k];
    if (!seen)
      x [n++] = d [k];
  }
  return n;
}

/*
.. The levels of the whole tree: this process's tree's, or with MPI and a
.. partition applied the plan's (a process holds part of the tree, and
.. every process must run the same levels: each may exchange)
*/
static void level_range (int * depth, int * depth_min)
{
  *depth = tree_caches ()->depth, *depth_min = tree_get_depth_min ();
  #ifdef _MPI
  const TreeMpiPlan * mp = tree_mpi_plan ();
  if (mp)
    *depth = mp->depth, *depth_min = mp->depth_min;
  #endif
}

/* an exchange of the parents' plan (every node), if one is applied;
.. without MPI nothing (the kinds, tree-mpi.h's, not even named).
.. parents: 1, or 2 where the parents' ghosts are not made (tree-mpi.h) */
#ifdef _MPI
static void level_exchange (int parents, int kind, int l, int n,
                            const int * x)
{
  if (tree_mpi_plan ())
    tree_mpi_exchange (parents, kind, l, n, x);
}
#else
  #define level_exchange(parents, kind, l, n, x)                        \
    ((void) (l), (void) (n), (void) (x))
#endif

/*
.. each parent, finest first: in Morton order a parent comes after its
.. children, so one pass over the tree's list from the leaves up. With
.. MPI, this process's parents, the children others own received first,
.. level by level (the parents' plan, TREE_MPI_RESTRICT)
*/
void tree_restrict (int s)
{
  ScalarOps o = scalar_get_ops (s);
  if (o.restriction == restriction_none)
    return;                   /* no parent visited */
  const TreeCaches * tc = tree_caches ();
  int depth, dmin, me = tree_rank (), x [GHOST_DEPS_MAX + 1];
  level_range (&depth, &dmin);
  int nx = exchange_list (s, x);
  /* the parents, finest level first: each after its children */
  for (int l = depth - 1; l >= 0; l--)
  {
    level_exchange (1, TREE_MPI_RESTRICT, l, nx, x);
    for (int q = tc->parent_first [l]; q < tc->parent_first [l + 1]; q++)
      if (tc->parents_by_level [q].node->pid == me)
        @restriction (o.restriction, o.restriction_uses)
          (tc->parents_by_level [q].p, s);
  }
}

/*
.. The reflux of the n scalars of s, on this process's leaves of the levels
.. l0 to l1 - 1, before the rest of an update (block_reflux ()). With MPI
.. the fine blocks others own received first (TREE_MPI_FACES), by the
.. leaves' plan or the parents'. What a leaf writes none of the others
.. reads, so the leaves at once.
*/
static void reflux_levels (int parents, int l0, int l1, int n, const int * s)
{
  const TreeCaches * tc = tree_caches ();
  int f [NSCALAR_MAX], nf = 0, me = tree_rank ();
  (void) parents;
  for (int q = 0; q < n; q++)
    if (block_ghosts_face (s [q]))
      f [nf++] = s [q];
  for (int l = l0; l < l1 && nf; l++)
  {
    #ifdef _MPI
    if (tree_mpi_plan ())
      tree_mpi_exchange (parents, TREE_MPI_FACES, l, nf, f);
    #endif
    BLOCK_PRAGMA (omp parallel for schedule (dynamic))
    for (int b = tc->leaf_first [l]; b < tc->leaf_first [l + 1]; b++)
      if (tc->leaves_by_level [b].node->pid == me)
        for (int q = 0; q < nf; q++)
          block_reflux (tc->leaves_by_level [b].p, f [q]);
  }
}

/*
.. The ghosts of the grid at depth l, foreach_level_or_leaf (l), for s
.. alone: what the levels of a multigrid cycle need, without the
.. restriction of the leaves that ghosts_update () does first, as on level
.. l s is a field of its own (a correction).
..   0. A face scalar's reflux, on the leaves coarser than l: a node of
..      level l has no finer one beside it in the grid, a leaf or not.
..   1. The parents of levels depth_min .. l - 1, finest first, restricted
..      from the grid: a coarse leaf of the grid reads its neighbours of its
..      own level, which may be parents. Below depth_min no leaf is coarser
..      than l, and nothing is restricted. Their values are overwritten.
..   2. The ghosts of the grid's leaves coarser than l, coarsest first, as
..      a finer one at a level jump prolongs from their first ghost layer;
..      then of its nodes of level l.
.. With MPI, this process's nodes, before each level of either step the
.. blocks it reads from others (the parents' plan: its restriction lists,
.. its ghost lists, which hold the sources of every node of a level, so of
.. the grid's); the levels the whole tree's.
.. Then s is marked stale: its leaves' ghosts are the grid's now, and a
.. foreach () reading them makes them again. What s's operators depend on
.. is not updated: s's alone.
*/
void ghosts_update_level (int s, int l)
{
  const TreeCaches * tc = tree_caches ();
  int L = block_level_clamp (l);
  if (L < 0)
    return;
  int depth, dmin, me = tree_rank (), x [GHOST_DEPS_MAX + 1];
  level_range (&depth, &dmin);
  (void) depth;
  int nx = exchange_list (s, x);
  reflux_levels (1, dmin, L, 1, &s);
  if (scalar_get_ops (s).restriction != restriction_none)
    for (int k = L - 1; k >= dmin; k--)
    {
      level_exchange (1, TREE_MPI_RESTRICT, k, nx, x);
      for (int q = tc->parent_first [k]; q < tc->parent_first [k + 1]; q++)
        if (tc->parents_by_level [q].node->pid == me)
          block_restrict (tc->parents_by_level [q].p, s);
    }
  for (int k = dmin < L ? dmin : L; k <= L; k++)
  {
    level_exchange (2, TREE_MPI_GHOSTS, k, nx, x);
    /* the leaves of level k < L, the nodes of level L */
    const TreeItem * it = k < L ? tc->leaves_by_level : tc->by_level;
    int q0 = k < L ? tc->leaf_first [k] : tc->level_first [L];
    int q1 = k < L ? tc->leaf_first [k + 1] : tc->level_first [L + 1];
    for (int q = q0; q < q1; q++)
      if (it [q].node->pid == me)
      {
        block_ghosts_first (it [q].p, s);
        block_ghosts_second (it [q].p, s);
      }
  }
  ghosts_mark_dirty (s);
}

/*
.. The nodes of level l from their parents (block_prolong ()): each parent
.. of level l - 1 with a child of this process's. With MPI the parents
.. others own received first: a node's parent is in the parents' plan's
.. ghost lists of its level (what the wavelet reads), with its ghosts. The
.. same exchange carries the level's other blocks, as they are: a copy
.. of another's node is not read before the next update makes it again.
*/
void tree_prolong_level (int s, int l)
{
  int L = block_level_clamp (l);
  if (L < 1)
    return;
  const TreeCaches * tc = tree_caches ();
  int me = tree_rank (), x [GHOST_DEPS_MAX + 1];
  level_exchange (1, TREE_MPI_GHOSTS, L, exchange_list (s, x), x);
  for (int q = tc->parent_first [L - 1]; q < tc->parent_first [L]; q++)
  {
    Index p = tc->parents_by_level [q].p;
    int mine = 0;
    for (int c = 0; c < TREE_NCHILDREN && !mine; c++)
      mine = index_node (index_child (p, c))->pid == me;
    if (mine)
      block_prolong (p, s);
  }
}

/*
.. The restriction by bands (README "Restriction", C). In an update of the
.. leaves (parents 0) a parent is read only by the leaves of its level
.. beside it, each copying the band of the parent's cells its ghost region
.. covers: g cells deep across the side they share, the full width along
.. it. The cells under a band are in the children that touch that leaf,
.. leaves by 2:1 balance, so a band reads no parent and needs no order.
.. Done for the cell scalars restricted by restriction_mean (the default);
.. any other restriction, and an update of the parents too, restricts the
.. whole parent.
..
.. parent_bands (p): the directions (a bit each, block_ghosts_cells ()'s
.. numbering) in which a leaf of p's level is beside p; -1 if that cannot
.. be told here (a pruned subtree around p on a distributed tree): the
.. whole parent then.
*/
static int parent_bands (Index p)
{
  int l = p.level, nb = 1 << l, mask = 0;
  int P [3] = { p.i, 0, 0 };
  #if dimension > 1
  P [1] = p.j;
  #endif
  #if dimension > 2
  P [2] = p.k;
  #endif
  for (int dir = 0; dir < GHOST_NDIR; dir++)
  {
    int q [3] = { 0, 0, 0 }, t = dir, centre = 1, outside = 0;
    for (int a = 0; a < dimension; a++)
    {
      int d = t % 3 - 1;
      t /= 3;
      centre &= d == 0;
      q [a] = P [a] + d;
      outside |= q [a] < 0 || q [a] >= nb;
    }
    if (centre || outside)
      continue;
    Index b = { q [0],
  #if dimension > 1
                q [1],
  #endif
  #if dimension > 2
                q [2],
  #endif
                l };
    BAMRNode * n = index_node (b);
    if (n)
    {
      if (n->flags & BAMR_NODE_LEAF)
        mask |= 1 << dir;                 /* a reader */
      else if (n->flags & BAMR_NODE_IS_PRUNED)
        return -1;                        /* its leaves not known here */
      continue;                           /* a parent: reads no ghost */
    }
    /* no node of p's level: the coarser leaf covering b, which reads p's
     * parent, not p; anything else is a pruned region */
    BAMRNode * c = index_node (index_parent (b));
    if (!c || !(c->flags & BAMR_NODE_LEAF))
      return -1;
  }
  return mask;
}

/* the bands of parent p (node) for s, the directions in mask: each cell
.. the mean of its 2^dimension children's cells, summed in the order of
.. restriction_mean's foreach_child (), so the same bits */
static void restrict_mean_bands (Index p, BAMRNode * node, int s, int mask)
{
  BlockShape sh = tree_block_shape ();
  int m = sh.m, g = sh.g, h = m / 2;
  Real * dst = block_data (node->s, s);
  const Real * child [TREE_NCHILDREN];
  for (int c = 0; c < TREE_NCHILDREN; c++)
    child [c] = block_data (index_node (index_child (p, c))->s, s);
  for (int dir = 0; dir < GHOST_NDIR; dir++)
  {
    if (!((mask >> dir) & 1))
      continue;
    int lo [3] = { 0, 0, 0 }, hi [3] = { 1, 1, 1 }, t = dir;
    for (int a = 0; a < dimension; a++)
    {
      int d = t % 3 - 1;
      t /= 3;
      lo [a] = d > 0 ? m - g : 0;
      hi [a] = d < 0 ? g : m;
    }
    int X [3];
    for (X [2] = lo [2]; X [2] < hi [2]; X [2]++)
    for (X [1] = lo [1]; X [1] < hi [1]; X [1]++)
    for (X [0] = lo [0]; X [0] < hi [0]; X [0]++)
    {
      int c = 0, f [3] = { 0, 0, 0 };
      for (int a = 0; a < dimension; a++)
      {
        int up = X [a] >= h;
        c |= up << a;
        f [a] = 2 * (X [a] - up * h);
      }
      const Real * src = child [c];
      RealSum sum = 0;
      int y [3];
  #if dimension > 2
      for (int dk = 0; dk <= 1; dk++)
  #else
      const int dk = 0;
  #endif
  #if dimension > 1
      for (int dj = 0; dj <= 1; dj++)
  #else
      const int dj = 0;
  #endif
      for (int di = 0; di <= 1; di++)
      {
        y [0] = f [0] + di, y [1] = f [1] + dj, y [2] = f [2] + dk;
        sum += src [block_at (sh, y)];
      }
      dst [block_at (sh, X)] = (Real) (sum / TREE_NCHILDREN);
    }
  }
}

/*
.. parents: 0 the leaves' ghosts, the parents restricted down to the
.. coarsest leaf's level (cell scalars by restriction_mean: by bands);
.. 1 every node's ghosts, every parent restricted whole; 2 (adapt_wavelet
.. ()'s, for the scalars it does not adapt on) every parent restricted
.. whole, the leaves' ghosts only: what refining and coarsening read
*/
void ghosts_update_list (int n, const int * given, int parents)
{
  if (n <= 0)
    return;
  /* each after those it depends on, the stale ones of those with them */
  int s [NSCALAR_MAX];
  n = ghost_order (n, given, s);
  /* the nodes by level, each in Morton order: the tree's list */
  const TreeCaches * tc = tree_caches ();
  const TreeItem * at = tc->by_level;
  const int * first = tc->level_first;
  ScalarOps * o = malloc ((size_t) n * sizeof (ScalarOps));
  if (!o)
    BAMR_ABORT ("out of memory");
  for (int q = 0; q < n; q++)
    o [q] = scalar_get_ops (s [q]);
  /*
  .. This process's nodes only (pid == tree_rank (): every node on one
  .. process). With MPI and a partition applied (tree-mpi.h), before each
  .. step the blocks it reads from others, by the plan; the levels those of
  .. the whole tree, the same everywhere
  */
  int depth = tc->depth, lowest = parents ? 0 : tree_get_depth_min ();
  int me = tree_rank ();
  #ifdef _MPI
  const TreeMpiPlan * mp = tree_mpi_plan ();
  if (mp)
    depth = mp->depth, lowest = parents ? 0 : mp->depth_min;
  #endif
  #define BLOCK_MINE(node) ((node)->pid == me)
  /* the rounds of a level's blocks: one, or with threads one a rank of
   * child (block_child_rank ()) */
  #ifdef _OPENMP
  #define ROUNDS TREE_NCHILDREN
  #define IN_ROUND(p, r) (block_child_rank (p) == (r))
  #else
  #define ROUNDS 1
  #define IN_ROUND(p, r) 1
  #endif

  /* 0. the reflux of the face scalars, before their faces are copied */
  reflux_levels (parents != 0, lowest, depth, n, s);

  /* 1. restriction, finest first; within a level, at once: the scalars
   * whose restriction does something (restriction_none: no parent visited),
   * over the parents only (the tree's list of them). Without the parents'
   * own ghosts, down to the coarsest leaf's level only: a parent is read
   * by a leaf of its level beside it, and below that level there is none
   * (on a uniform tree, no level at all) */
  int r [NSCALAR_MAX], nr = 0;
  for (int q = 0; q < n; q++)
    if (o [q].restriction != restriction_none)
      r [nr++] = q;
  const TreeItem * par = tc->parents_by_level;
  const int * pfirst = tc->parent_first;
  for (int l = depth - 1; l >= lowest && nr; l--)
  {
    #ifdef _MPI
    if (mp)
      tree_mpi_exchange (parents != 0, TREE_MPI_RESTRICT, l, n, s);
    #endif
    BLOCK_PRAGMA (omp parallel for schedule (dynamic))
    for (int b = pfirst [l]; b < pfirst [l + 1]; b++)
      if (BLOCK_MINE (par [b].node))
      {
        /* the bands read, if the update is of the leaves */
        int bands = parents ? -1 : parent_bands (par [b].p);
        for (int k = 0; k < nr; k++)
          if (bands >= 0 && o [r [k]].restriction == restriction_mean
              && scalar_location (s [r [k]]) == CWRAP_CENTRE)
          {
            if (bands)
              restrict_mean_bands (par [b].p, par [b].node, s [r [k]], bands);
          }
          else
            @restriction (o [r [k]].restriction, o [r [k]].restriction_uses)
              (par [b].p, s [r [k]]);
      }
  }

  /* 2. the ghosts, coarsest first; within a level, at once */
  for (int l = 0; l <= depth; l++)
  {
    #ifdef _MPI
    if (mp)
      tree_mpi_exchange (parents != 0, TREE_MPI_GHOSTS, l, n, s);
    #endif
    /* with threads, the children of one rank a round: siblings share
     * their family's array (block-loops.h, Layout), and a fill writes the
     * frame they share and keeps the faces and vertices it reaches of
     * theirs (save, fill, restore), so no two run at once */
    for (int r = 0; r < ROUNDS; r++)
    {
      BLOCK_PRAGMA (omp parallel for schedule (dynamic))
      for (int b = first [l]; b < first [l + 1]; b++)
        if ((parents == 1 || (at [b].node->flags & BAMR_NODE_LEAF))
            && BLOCK_MINE (at [b].node) && IN_ROUND (at [b].p, r))
        {
          GhostSources g;
          ghost_sources (at [b].p, &g);
          for (int q = 0; q < n; q++)
            block_ghosts_first_from (at [b].p, at [b].node, s [q], &g);
        }
    }
    /* vertices: their second phase, once the level's first is
     * done (it reads what the first leaves) */
    int vertices = 0;
    for (int q = 0; q < n; q++)
      vertices |= scalar_location (s [q]) == CWRAP_VERTEX;
    if (vertices)
    {
      for (int r = 0; r < ROUNDS; r++)
      {
        BLOCK_PRAGMA (omp parallel for schedule (dynamic))
        for (int b = first [l]; b < first [l + 1]; b++)
          if ((parents == 1 || (at [b].node->flags & BAMR_NODE_LEAF))
              && BLOCK_MINE (at [b].node) && IN_ROUND (at [b].p, r))
            for (int q = 0; q < n; q++)
              block_ghosts_second (at [b].p, s [q]);
      }
    }
  }
  for (int q = 0; q < n; q++)
    ghosts_dirty [s [q] / 64] &= ~(1ull << (s [q] % 64));
  free (o);
  #undef BLOCK_MINE
  #undef ROUNDS
  #undef IN_ROUND
}

void ghosts_update_dirty_located (int n, const int * s)
{
  int list [NSCALAR_MAX], k = 0;
  for (int q = 0; q < n && k < NSCALAR_MAX; q++)
    if (s [q] >= 0 && s [q] < NSCALAR_MAX && scalar_in_use (s [q])
        && ghosts_is_dirty (s [q]) && scalar_location (s [q]) != CWRAP_CENTRE)
      list [k++] = s [q];
  if (k)
    ghosts_update_dirty (k, list);
}

void ghosts_update_dirty (int n, const int * s)
{
  int list [NSCALAR_MAX], m = 0;
  if (n < 0) {
    foreach_scalar (t)
      if (ghosts_is_dirty (t))
        list [m++] = t;
  }
  else
    for (int q = 0; q < n; q++)
    {
      int t = s [q], seen = 0;
      if (t < 0 || t >= NSCALAR_MAX || !scalar_in_use (t) || !ghosts_is_dirty (t))
        continue;
      for (int r = 0; r < m && !seen; r++)
        seen = list [r] == t;
      if (!seen)
        list [m++] = t;
    }
  ghosts_update_list (m, list, 0);
}

void ghosts_update_scalars (int parents)
{
  int list [NSCALAR_MAX], n = 0;
  foreach_scalar (s)
    list [n++] = s;
  ghosts_update_list (n, list, parents);
}
