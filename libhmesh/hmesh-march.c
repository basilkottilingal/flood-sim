/*
.. The interface from a function, each process its part: see hmesh-march.h,
.. and the algorithm "March" in doc/hmesh.tex. Built with cwrap, as tree.h
.. is.
..
.. Everything about where a cube is, is in integers: node i of the lattice,
.. 0 ... n an axis, and eta = 1. A leaf of level l is then 2 m 2^(L - l)
.. cubes wide and its cells 2^(L - l + 1), L the finest level.
*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>

#include "tree.h"
#include "tree-mpi.h"
#include "hmesh-march.h"
#include "hmesh-cubes.h"
#include "hmesh-utils.h"
#include "hmesh-implicit-impl.h"
#include "hmesh-remesh-impl.h"

#if D > 1

#define BLOCK_MAX  16      /* cubes a side evaluated at once */
#define BLOCK_MIN  4       /* the smallest block tried for skipping */
#define NEAR_MAX   (1 << (2 * D))

typedef struct {
  int lo[D], w;            /* its lowest node, its side */
} Box;

typedef struct {
  Hmesh     * M;
  HmFunction  f;
  double      o[D], eta, lipschitz;
  int         n;
  HmCubeTable table;
  Map         map;         /* a lattice edge's key: its point + 1 */
  uint64_t  * key;         /* a point's key, by its id */
  uint32_t    cap;         /* room in key */
  double    * val;         /* f at a block's nodes */
  long        made;
  int         fail;
  int         centre[D], ncentres;     /* the last block centre tried */
  double      at_centre;               /* f there */
  long        missed;      /* hm_check_function (): count, do not march */
  double      at[3];       /* the first place */
  int         check;
  /* the leaf marched: if it is another process's, the own leaves about it */
  Box         near[NEAR_MAX];
  int         own, nnear, reach;
} March;

static double f_at (const March * C, const int * i)
{
  double x[D];
  for (int d = 0; d < D; d++)
    x[d] = C->o[d] + i[d] * C->eta;
  return eval (C->f, x);
}

/* f went from f0 to f1 over the distance l: refused if faster than the
   bound allows */
static void check_bound (March * C, double f0, double f1, double l)
{
  if (!(C->lipschitz > 0) || C->fail ||
      fabs (f1 - f0) <= C->lipschitz * l * (1 + 1e-6))
    return;
  fprintf (stderr, "hmesh: f changes by %g over a distance of %g, more than "
           "the bound given, %g, allows\n", fabs (f1 - f0), l, C->lipschitz);
  C->fail = 1;
}

/* the box at lo, w wide, is within reach of an own leaf */
static int in_band (const March * C, const int * lo, int w)
{
  if (C->own)
    return 1;
  for (int q = 0; q < C->nnear; q++) {
    const Box * b = &C->near[q];
    int in = 1;
    for (int d = 0; d < D; d++)
      in &= lo[d] - (b->lo[d] + b->w) <= C->reach &&
        b->lo[d] - (lo[d] + w) <= C->reach;
    if (in)
      return 1;
  }
  return 0;
}

/* the point on the edge from node i along d, f0 and f1 at its ends, of
   opposite signs: made once. HM_NONE if refused */
static uint32_t point_on (March * C, const int * i, int d, double f0,
                          double f1)
{
  uint64_t key = 0;
  for (int a = D - 1; a >= 0; a--)
    key = key * ((uint64_t) C->n + 1) + (uint64_t) i[a];
  key = key * D + (uint64_t) d;
  uint32_t * slot = map_find (&C->map, key, 1);
  if (*slot)
    return *slot - 1;
  check_bound (C, f0, f1, C->eta);
  if (C->fail)
    return HM_NONE;
  double a[D], b[D], x[D], t = f0 == 0 ? 0. : 1.;
  for (int e = 0; e < D; e++) {
    a[e] = C->o[e] + i[e] * C->eta;
    b[e] = C->o[e] + (i[e] + (e == d)) * C->eta;
    x[e] = a[e];
  }
  if (f0 != 0 && f1 != 0)
    t = root (C->f, a, b, f0, f1);
  t = fmin (fmax (t, HM_MARCH_TAU), 1. - HM_MARCH_TAU);
  x[d] = a[d] + t * (b[d] - a[d]);
  uint32_t v = hm_vertex_add (C->M, x);
  if (v == HM_NONE)
    return v;
  if (v >= C->cap) {
    C->cap = v >= 2 * C->cap ? v + 1024 : 2 * C->cap;
    C->key = grow (C->key, C->cap, sizeof (uint64_t));
  }
  C->key[v] = key;
  *slot = v + 1;
  return v;
}

/* the simplex of points v, its edges from the lower key to the higher
   (on every process, whatever it marched first) */
static int add (March * C, const uint32_t * v)
{
#if D == 3
  for (int j = 0; j < 3; j++) {
    uint32_t e[2] = { v[j], v[(j + 1) % 3] };
    if (C->key[e[0]] > C->key[e[1]]) {
      uint32_t t = e[0];
      e[0] = e[1], e[1] = t;
    }
    if (hm_add (C->M, 1, e) == HM_NONE)
      return -1;
  }
#endif
  return hm_add (C->M, D - 1, v) == HM_NONE ? -1 : 0;
}

/* the cubes of the block at lo, w wide, f at all its nodes first */
static void check_block (March * C, const int * lo, int w);

static void march_block (March * C, const int * lo, int w)
{
  int s = w + 1, nodes = D == 2 ? s * s : s * s * s;
  for (int c = 0; c < nodes; c++) {
    int i[D];
    for (int d = 0, r = c; d < D; d++, r /= s)
      i[d] = lo[d] + r % s;
    C->val[c] = f_at (C, i);
  }
  int step[3] = { 1, s, s * s }, cubes = D == 2 ? w * w : w * w * w;
  for (int c = 0; c < cubes && !C->fail; c++) {
    int i[D], at = 0, S = 0, node[1 << D];
    for (int d = 0, r = c; d < D; d++, r /= w) {
      i[d] = lo[d] + r % w;
      at += r % w * step[d];
    }
    for (int a = 0; a < 1 << D; a++) {
      node[a] = at;
      for (int d = 0; d < D; d++)
        node[a] += (a >> d & 1) * step[d];
      S |= (C->val[node[a]] <= 0) << a;
    }
    int np = C->table.n[S];
    if (!np || !in_band (C, i, 1))
      continue;
    for (int p = 0; p < np && !C->fail; p++) {
      uint32_t v[D];
      for (int j = 0; j < D && !C->fail; j++) {
        int e = C->table.piece[S][p][j];
        int a = C->table.corner[e], d = C->table.axis[e], k[D];
        for (int q = 0; q < D; q++)
          k[q] = i[q] + (a >> q & 1);
        v[j] = point_on (C, k, d, C->val[node[a]],
                         C->val[node[a] + step[d]]);
        C->fail |= v[j] == HM_NONE;
      }
      if (!C->fail && add (C, v))
        C->fail = 1;
      C->made += !C->fail;
    }
  }
}

/* the block at lo, w wide (a power of 2): left if no cube of it is in the
   band, or if f is too far from 0 at its centre; else its halves, down to
   blocks worth marching whole */
static void march_box (March * C, const int * lo, int w)
{
  if (C->fail || !in_band (C, lo, w))
    return;
  if (C->lipschitz > 0) {
    int mid[D];
    double v, l = 0;
    for (int d = 0; d < D; d++) {
      mid[d] = lo[d] + w / 2;
      double e = (mid[d] - C->centre[d]) * C->eta;
      l += e*e;
      C->centre[d] = mid[d];
    }
    v = f_at (C, mid);
    /* against the last centre: a bound too small is seen here even if
       every block is skipped */
    if (C->ncentres++)
      check_bound (C, C->at_centre, v, sqrt (l));
    C->at_centre = v;
    /* a little further, for f's round-off */
    double far = C->lipschitz * sqrt (D) / 2. * w * C->eta * (1 + 1e-9);
    if (C->fail || fabs (v) > far)
      return;
  }
  if (w <= (C->lipschitz > 0 ? BLOCK_MIN : BLOCK_MAX)) {
    (C->check ? check_block : march_block) (C, lo, w);
    return;
  }
  for (int c = 0; c < 1 << D; c++) {
    int half[D];
    for (int d = 0; d < D; d++)
      half[d] = lo[d] + (c >> d & 1) * (w / 2);
    march_box (C, half, w / 2);
  }
}

static Box leaf_box (Index p, int w0)
{
  Box b = { .w = w0 >> p.level };
  b.lo[0] = p.i * b.w;
  b.lo[1] = p.j * b.w;
#if D == 3
  b.lo[2] = p.k * b.w;
#endif
  return b;
}

static int is_own (Index p)
{
  return tree_npe () == 1 || tree_partition_owner (p) == tree_rank ();
}

/* the own leaves that touch the leaf of box b, into C->near. Under the 2:1
   balance a leaf that touches it holds one of the points at -1/4, 1/4, 3/4
   and 5/4 of its side, on each axis */
static void own_about (March * C, const Box * b)
{
  const TreeCaches * tc = tree_caches ();
  C->nnear = 0;
  for (int c = 0; c < NEAR_MAX; c++) {
    double x[D];
    int inside = 1;
    for (int d = 0; d < D; d++) {
      int i = b->lo[d] + ((c >> (2 * d) & 3) * 2 - 1) * (b->w / 4);
      inside &= i >= 0 && i < C->n;
      x[d] = C->o[d] + i * C->eta;
    }
    uint32_t q = inside ? hm_tree_locate (C->M, x) : HM_NONE;
    if (q == HM_NONE || !is_own (tc->leaves[q].p))
      continue;
    Box near = leaf_box (tc->leaves[q].p, C->n);
    int have = 0;
    for (int i = 0; i < C->nnear && !have; i++) {
      have = 1;
      for (int d = 0; d < D; d++)
        have &= C->near[i].lo[d] == near.lo[d];
    }
    if (!have)
      C->near[C->nnear++] = near;
  }
}

long hm_tree_march (Hmesh * M, HmFunction f, double lipschitz,
                    uint64_t ** key)
{
  March C = { .M = M, .f = f, .lipschitz = lipschitz };
  if (key)
    *key = NULL;
  C.n = hm_tree_lattice_side ();
  C.fail = M->dim != D - 1 || hm_count (M, 0) || hm_end (M, 0) ||
    !(lipschitz >= 0) || C.n < 1;
  if (D == 3 && C.n >= 1 << 20) {
    fprintf (stderr, "hmesh: a lattice of %d cubes a side, its edges' keys "
             "take more than 64 bits\n", C.n);
    C.fail = 1;
  }
  if (!C.fail) {
    for (int d = 0; d < D; d++)
      C.o[d] = tree_get_origin (d);
    C.eta = tree_get_size () / C.n;
    hm_cube_table (&C.table);
    size_t s = BLOCK_MAX + 1;
    C.val = grow (NULL, D == 2 ? s * s : s * s * s, sizeof (double));
    const TreeCaches * tc = tree_caches ();
    for (int q = 0; q < tc->nleaves; q++) {
      Index p = tc->leaves[q].p;
      Box b = leaf_box (p, C.n);
      C.own = is_own (p);
      if (!C.own) {
        own_about (&C, &b);
        /* h + eta, h the cells' side: the leaf's over m */
        C.reach = b.w / tree_get_block_m () + 1;
      }
      march_box (&C, b.lo, b.w);
    }
    free (C.val), free (C.map.key), free (C.map.id);
    /* bound after the points are in, as the cells about the band's outer
       points may not be held: nothing checks their edges */
    C.fail |= !C.fail && hm_tree_bind (M);
  }
  tree_reduce (&C.fail, TREE_INT, TREE_MAX);
  if (C.fail || !key)
    free (C.key);
  else
    *key = C.key ? C.key : grow (NULL, 1, sizeof (uint64_t));
  return C.fail ? -1 : C.made;
}

/* -------- onto f = 0 -------- */

#define ONTO_LINES 3

typedef struct {
  HmFunction f;
  double lo[D], hi[D], eta, tol;       /* tol: a length taken for none */
} Onto;

/* grad f at y into g, its components along the axes of faces 0; |g| */
static double slope (const Onto * C, const double * y, int faces, double * g)
{
  double h = 1e-3 * C->eta, sum = 0;
  for (int d = 0; d < D; d++) {
    g[d] = 0;
    if ((faces >> (2 * d)) & 3)
      continue;
    double a[D], b[D];
    for (int e = 0; e < D; e++)
      a[e] = b[e] = y[e];
    a[d] = fmin (y[d] + h, C->hi[d]), b[d] = fmax (y[d] - h, C->lo[d]);
    g[d] = (eval (C->f, a) - eval (C->f, b)) / (a[d] - b[d]);
    sum += g[d] * g[d];
  }
  return sqrt (sum);
}

/* the root of f on the segment from a (v0 there) to b (v1), of opposite
   signs, into y: as root () (hmesh-implicit-impl.h), but done when it is
   known within tol, l the segment's length */
static void root_within (const Onto * C, const double * a, const double * b,
                         double v0, double v1, double l, double * y)
{
  double t0 = 0, t1 = 1, t = 1;
  for (int it = 0, side = 0; it < 100 && (t1 - t0) * l > C->tol; it++) {
    t = (t0 * v1 - t1 * v0) / (v1 - v0);
    if (!(t > t0 && t < t1))
      t = 0.5 * (t0 + t1);
    for (int d = 0; d < D; d++)
      y[d] = a[d] + t * (b[d] - a[d]);
    double w = eval (C->f, y);
    if (w == 0)
      break;
    if ((w > 0) == (v1 > 0)) {
      t1 = t, v1 = w;
      if (side == -1)
        v0 *= 0.5;
      side = -1;
    }
    else {
      t0 = t, v0 = w;
      if (side == 1)
        v1 *= 0.5;
      side = 1;
    }
  }
  for (int d = 0; d < D; d++)
    y[d] = a[d] + t * (b[d] - a[d]);
}

/* the point of f = 0 for x (an HmTarget's of), into y; -1: none within
   reach */
static int onto (const void * ctx, const double * x, int faces, double * y)
{
  const Onto * C = ctx;
  double v = eval (C->f, x), reach = HM_ONTO_REACH * C->eta;
  for (int d = 0; d < D; d++)
    y[d] = x[d];
  for (int line = 0; line < ONTO_LINES; line++) {
    if (v == 0)
      return 0;
    double g[D], n = slope (C, y, faces, g), lim = HUGE_VAL;
    if (!(n > 0))
      return -1;
    if (fabs (v) <= C->tol * n)
      return 0;                        /* there already */
    /* down f's slope: as far as the reach, and short of the walls */
    for (int d = 0; d < D; d++) {
      g[d] *= (v > 0 ? -1 : 1) / n;
      if (g[d] == 0)
        continue;
      double gone = g[d] > 0 ? y[d] - x[d] : x[d] - y[d];
      double wall = g[d] > 0 ? C->hi[d] - y[d] : y[d] - C->lo[d];
      lim = fmin (lim, fmin (reach - gone, 0.99 * wall) / fabs (g[d]));
    }
    if (!(lim > 0))
      return -1;
    /* the first change of sign, by steps twice as long each time */
    double s0 = 0, v0 = v, best = 0, vbest = v;
    double s = 1.05 * fabs (v) / n;
    for (;;) {
      double z[D];
      s = fmin (s, lim);
      for (int d = 0; d < D; d++)
        z[d] = y[d] + s * g[d];
      double w = eval (C->f, z);
      if (w == 0 || (w > 0) != (v > 0)) {
        double a[D];
        for (int d = 0; d < D; d++)
          a[d] = y[d] + s0 * g[d];
        if (w == 0)
          for (int d = 0; d < D; d++)
            y[d] = z[d];
        else
          root_within (C, a, z, v0, w, s - s0, y);
        return 0;
      }
      if (fabs (w) < fabs (vbest))
        best = s, vbest = w;
      if (!(fabs (w) < fabs (v0)) || s >= lim)
        break;                         /* past a crease, or too far */
      s0 = s, v0 = w, s *= 2;
    }
    if (best == 0)
      return -1;
    for (int d = 0; d < D; d++)
      y[d] += best * g[d];
    v = vbest;
  }
  return -1;
}

/* f and the box, for onto (). Collective */
static Onto onto_new (const Hmesh * M, HmFunction f)
{
  Onto C = { .f = f, .eta = tree_get_size () / hm_tree_lattice_side () };
  double far = 0;
  for (int d = 0; d < D; d++) {
    C.lo[d] = M->origin[d], C.hi[d] = M->origin[d] + M->size;
    far = fmax (far, fmax (fabs (C.lo[d]), fabs (C.hi[d])));
  }
  C.tol = fmax (1e-12 * C.eta, 8 * DBL_EPSILON * far);
  return C;
}

long hm_project_function (Hmesh * M, HmFunction f,
                          const unsigned char * keep, long * off)
{
  if (!M->domain)
    return -1;
  Onto C = onto_new (M, f);
  return hm_project_to (M, (HmTarget) { onto, &C, 1 }, keep, off);
}

long hm_remesh_function (Hmesh * M, double L, int iterations, HmFunction f,
                         HmRemeshCounts * counts)
{
  if (!M->domain)
    return -1;
  Onto C = onto_new (M, f);
  return hm_remesh_to (M, L, iterations, (HmTarget) { onto, &C, 1 }, 0, 1,
                       counts);
}

/* -------- the check -------- */

#define MIDDLES  (D == 2 ? 9 : 27)     /* and corners: 3^D */
#define OPPOSED  (-0.01)               /* the cosine of two slopes */

/* x before y: by x, then y, z */
static int before (const double * x, const double * y)
{
  for (int d = 0; d < D; d++)
    if (x[d] != y[d])
      return x[d] < y[d];
  return 0;
}

/* f at the point i / 2 of the lattice */
static double f_half (const March * C, const int * i)
{
  double x[D];
  for (int d = 0; d < D; d++)
    x[d] = C->o[d] + 0.5 * i[d] * C->eta;
  return eval (C->f, x);
}

/* the cubes that touch cube i, which has all its corners in or all out,
   have theirs the same: no piece in any */
static int alone (const March * C, const int * i, int in)
{
  for (int c = 0; c < 1 << (2 * D); c++) {
    int k[D], inside = 1;
    for (int d = 0; d < D; d++) {
      k[d] = i[d] - 1 + (c >> (2 * d) & 3);
      inside &= k[d] >= 0 && k[d] <= C->n;
    }
    if (inside && (f_at (C, k) <= 0) != in)
      return 0;
  }
  return 1;
}

/* march_block ()'s counterpart: the cubes with no piece near where f has
   the other sign between the nodes */
static void check_block (March * C, const int * lo, int w)
{
  int s = w + 1, nodes = D == 2 ? s * s : s * s * s;
  for (int c = 0; c < nodes; c++) {
    int i[D];
    for (int d = 0, r = c; d < D; d++, r /= s)
      i[d] = lo[d] + r % s;
    C->val[c] = f_at (C, i);
  }
  int step[3] = { 1, s, s * s }, cubes = D == 2 ? w * w : w * w * w;
  double far = C->lipschitz * sqrt (D) / 2. * C->eta * (1 + 1e-9);
  for (int c = 0; c < cubes; c++) {
    int i[D], at = 0, n = 0;
    double least = HUGE_VAL;
    for (int d = 0, r = c; d < D; d++, r /= w) {
      i[d] = lo[d] + r % w;
      at += r % w * step[d];
    }
    for (int a = 0; a < 1 << D; a++) {
      int node = at;
      for (int d = 0; d < D; d++)
        node += (a >> d & 1) * step[d];
      n += C->val[node] <= 0;
      least = fmin (least, fabs (C->val[node]));
    }
    if ((n && n != 1 << D) || least > far)
      continue;
    int found = 0;
    double first[3] = { 0, 0, 0 };
    for (int a = 0; a < MIDDLES; a++) {
      int k[D], mid = 0;
      for (int d = 0, r = a; d < D; d++, r /= 3) {
        k[d] = 2 * i[d] + r % 3;
        mid |= r % 3 == 1;
      }
      if (!mid || (f_half (C, k) <= 0) == (n > 0))
        continue;
      double x[3] = { 0, 0, 0 };
      for (int d = 0; d < D; d++)
        x[d] = C->o[d] + 0.5 * k[d] * C->eta;
      if (!found++ || before (x, first))
        memcpy (first, x, sizeof (first));
    }
    if (found && alone (C, i, n > 0)) {
      if (!C->missed++ || before (first, C->at))
        memcpy (C->at, first, sizeof (first));
    }
  }
}

/* the simplices of this process's with opposed slopes at two points; the
   first place in at */
static long stitched (Hmesh * M, const Onto * C, double * at)
{
  const TreeCaches * tc = tree_caches ();
  uint32_t end = hm_end (M, 0);
  double (* g)[D] = grow (NULL, end, sizeof (*g));
  char * have = grow (NULL, end, 1);
  memset (have, 0, end);
  long n = 0;
  hm_foreach (M, D - 1, s) {
    double x[D][3] = { { 0 } };
    int low = 0, bad = 0;
    for (int j = 0; j < D; j++) {
      point_of (M, hm_vertex (M, D - 1, s, j), x[j]);
      if (before (x[j], x[low]))
        low = j;
    }
    uint32_t q = hm_tree_locate (M, x[low]);
    if (q == HM_NONE || !is_own (tc->leaves[q].p))
      continue;
    for (int j = 0; j < D; j++) {
      uint32_t v = hm_vertex (M, D - 1, s, j);
      if (have[v])
        continue;
      double l = slope (C, x[j], 0, g[v]);
      for (int d = 0; d < D && l > 0; d++)
        g[v][d] /= l;
      have[v] = 1;
    }
    for (int j = 0; j < D; j++) {
      const double * a = g[hm_vertex (M, D - 1, s, j)],
        * b = g[hm_vertex (M, D - 1, s, (j + 1) % D)];
      double c = 0;
      for (int d = 0; d < D; d++)
        c += a[d] * b[d];
      bad |= c < OPPOSED;
    }
    if (bad && (!n++ || before (x[low], at)))
      memcpy (at, x[low], 3 * sizeof (double));
  }
  free (g), free (have);
  return n;
}

/* a count over the processes, and the first of their first places; on a
   tree not partitioned each has counted everything */
static void over_all (long * n, double * at)
{
  int one = tree_npe () > 1 && !tree_get_partition (), mine = *n > 0;
  tree_reduce (n, TREE_LONG, one ? TREE_MAX : TREE_SUM);
  for (int d = 0; d < 3; d++) {
    double x = mine ? at[d] : HUGE_VAL, least = x;
    tree_reduce (&least, TREE_DOUBLE, TREE_MIN);
    mine &= x == least;
    at[d] = *n > 0 ? least : 0.;
  }
}

long hm_check_function (Hmesh * M, HmFunction f, double lipschitz,
                        HmFunctionReport * report)
{
  HmFunctionReport R = { 0, -1, { 0, 0, 0 }, { 0, 0, 0 } };
  March C = { .M = M, .f = f, .lipschitz = lipschitz, .check = 1, .own = 1 };
  C.n = hm_tree_lattice_side ();
  C.fail = M->dim != D - 1 || !M->domain || !(lipschitz >= 0);
  tree_reduce (&C.fail, TREE_INT, TREE_MAX);
  if (C.fail)
    return -1;
  for (int d = 0; d < D; d++)
    C.o[d] = tree_get_origin (d);
  C.eta = tree_get_size () / C.n;
  Onto O = onto_new (M, f);
  R.stitched = stitched (M, &O, R.at_stitched);
  over_all (&R.stitched, R.at_stitched);
  if (lipschitz > 0) {
    size_t s = BLOCK_MAX + 1;
    C.val = grow (NULL, D == 2 ? s * s : s * s * s, sizeof (double));
    const TreeCaches * tc = tree_caches ();
    for (int q = 0; q < tc->nleaves; q++)
      if (is_own (tc->leaves[q].p)) {
        Box b = leaf_box (tc->leaves[q].p, C.n);
        march_box (&C, b.lo, b.w);
      }
    free (C.val);
    tree_reduce (&C.fail, TREE_INT, TREE_MAX);
    if (C.fail)
      return -1;
    R.missed = C.missed;
    over_all (&R.missed, C.at);
    memcpy (R.at_missed, C.at, sizeof (R.at_missed));
  }
  if (report)
    *report = R;
  return R.stitched + (R.missed > 0 ? R.missed : 0);
}

#ifdef EULERIAN_LAGRANGIAN

#include "hmesh-mpi-impl.h"

/* the points' keys, their global ids so far, made global ids: each owner's
   number, sent to the peers that may hold the point. How many ghosts were
   given none, or two */
static long name_points (HmPart * P, double eta)
{
  Hmesh * M = P->M;
  uint64_t * g = hm_field (M, P->gid, 0);
  uint32_t end = hm_end (M, 0), no = P->nowned[0];
  const int * peer;
  int np = hm_part_peers (&peer);
  HmBuf * send = grab ((size_t) np + 1, sizeof (HmBuf));
  HmBuf * recv = grab ((size_t) np + 1, sizeof (HmBuf));
  for (uint32_t v = 0; v < no; v++) {
    uint64_t kg[2] = { g[v], (uint64_t) P->rank << HM_GID_SHIFT | v };
    double x[3], lo[3] = { 0, 0, 0 }, hi[3] = { 0, 0, 0 };
    point_of (M, v, x);
    /* a holder has a leaf within h + eta; a little more, for round-off */
    double r = (hm_tree_cell_size (M, x) + eta) * (1 + 1e-9);
    for (int d = 0; d < D; d++)
      lo[d] = x[d] - r, hi[d] = x[d] + r;
    uint64_t to = np ? hm_part_box_reach (P, np, peer, lo, hi) : 0;
    for (int i = 0; i < np; i++)
      if (to >> i & 1)
        hm_part_put (&send[i], kg, sizeof (kg));
    g[v] = kg[1];
  }
  P->counter = no;
  hm_part_exchange (np, peer, send, recv, 700);

  /* every ghost found by its key before any is renamed */
  uint64_t * name = grab (end, sizeof (uint64_t));
  uint32_t * times = grab (end, sizeof (uint32_t));
  for (int i = 0; i < np; i++) {
    while (recv[i].at < recv[i].n) {
      uint64_t kg[2];
      hm_part_get (&recv[i], kg, sizeof (kg));
      uint32_t v = hm_part_local (P, kg[0]);
      if (v != HM_NONE && v >= no)
        name[v] = kg[1], times[v]++;
    }
    free (send[i].p), free (recv[i].p);
  }
  long bad = 0;
  for (uint32_t v = no; v < end; v++) {
    bad += times[v] != 1;
    g[v] = name[v];
  }
  hm_part_hash_build (P);
  free (send), free (recv), free (name), free (times);
  return bad;
}

HmPart * hm_part_from_function (Hmesh * M, HmFunction f, double lipschitz)
{
  int cut = tree_npe () == 1 || tree_get_partition () != NULL;
  tree_reduce (&cut, TREE_INT, TREE_MIN);
  if (!cut) {
    if (tree_rank () == 0)
      fprintf (stderr, "hmesh: the tree is not partitioned\n");
    return NULL;
  }
  uint64_t * key;
  if (hm_tree_march (M, f, lipschitz, &key) < 0)
    return NULL;
  double eta = tree_get_size () / hm_tree_lattice_side ();
  HmPart * P = hm_part_new (M);
  long bad = P == NULL;
  if (hm_part_reduce_sum (bad)) {
    free (key);
    hm_part_free (P);
    return NULL;
  }
  /* the keys as global ids: the same on every process, and they follow
     their points through the compaction */
  if (hm_end (M, 0))
    memcpy (hm_field (M, P->gid, 0), key, hm_end (M, 0) * sizeof (uint64_t));
  free (key);
  bad += hm_part_distribute (P) != 0;
  bad += name_points (P, eta);
  if (bad)
    fprintf (stderr, "hmesh: rank %d: the partition failed, or a point has "
             "no global id, %ld in all\n", P->rank, bad);
  if (hm_part_reduce_sum (bad)) {
    hm_part_free (P);
    return NULL;
  }
  return P;
}

#endif
#endif
