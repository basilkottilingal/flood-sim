/*
.. Remeshing, one thread: hm_split (), hm_collapse () and their loops. See
.. hmesh-remesh.h, and doc/remesh.tex.
..
.. Each operation tests everything first, then changes the mesh: read the
.. fields of what goes (a freed id may come back at once), remove from the
.. top down, add through hm_add () (faces found or made), write the fields
.. of every simplex made (a reused id holds stale bytes).
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "hmesh-remesh.h"

#define D HM_DIMENSION

static void * grow (void * p, size_t n, size_t e)
{
  void * q = realloc (p, (n ? n : 1) * e);
  if (!q) {
    fprintf (stderr, "hmesh-remesh: out of memory\n");
    abort ();
  }
  return q;
}

/* an id hm_add () or hm_find () must give: the tests made sure of it */
static uint32_t must (uint32_t s)
{
  if (s == HM_NONE) {
    fprintf (stderr, "hmesh-remesh: a simplex the tests allowed was "
             "refused\n");
    abort ();
  }
  return s;
}

/* -------- small lists of ids -------- */

typedef struct {
  uint32_t * v;
  uint32_t   n, cap;
} Ids;

static void ids_push (Ids * L, uint32_t x)
{
  if (L->n == L->cap) {
    L->cap = L->cap ? 2 * L->cap : 16;
    L->v = grow (L->v, L->cap, sizeof (uint32_t));
  }
  L->v[L->n++] = x;
}

static int ids_has (const Ids * L, uint32_t x)
{
  for (uint32_t i = 0; i < L->n; i++)
    if (L->v[i] == x)
      return 1;
  return 0;
}

static void ids_push_new (Ids * L, uint32_t x)
{
  if (!ids_has (L, x))
    ids_push (L, x);
}

/* -------- the mesh about a simplex -------- */

static void point_of (const Hmesh * M, uint32_t v, double * x)
{
  for (int d = 0; d < 3; d++)
    x[d] = d < D ? M->x[d][v] : 0.;
}

/* the edges at point v, and their other ends */
static void edges_at (const Hmesh * M, uint32_t v, Ids * E, Ids * N)
{
  E->n = 0;
  if (N)
    N->n = 0;
  uint32_t h0 = hm_use (M, 0, v);
  if (h0 == HM_NONE)
    return;
  uint32_t h = h0;
  do {
    uint32_t s = hm_half_simplex (1, h);
    ids_push (E, s);
    if (N)                          /* the half's vertex: the other end */
      ids_push (N, hm_vertex (M, 1, s, hm_half_index (1, h)));
    h = hm_half_twin (M, 1, h);
  } while (h != h0);
}

/* the triangles on edge e */
static void triangles_on (const Hmesh * M, uint32_t e, Ids * T)
{
  T->n = 0;
  if (M->dim < 2)
    return;
  uint32_t h0 = hm_use (M, 1, e);
  if (h0 == HM_NONE)
    return;
  uint32_t h = h0;
  do {
    ids_push (T, hm_half_simplex (2, h));
    h = hm_half_twin (M, 2, h);
  } while (h != h0);
}

/* the triangles at point v (each once) */
static void triangles_at (const Hmesh * M, uint32_t v, Ids * T)
{
  Ids E = { NULL, 0, 0 }, Te = { NULL, 0, 0 };
  T->n = 0;
  edges_at (M, v, &E, NULL);
  for (uint32_t i = 0; i < E.n; i++) {
    triangles_on (M, E.v[i], &Te);
    for (uint32_t j = 0; j < Te.n; j++)
      ids_push_new (T, Te.v[j]);
  }
  free (E.v), free (Te.v);
}

/* every edge at v has two triangles (m = 2), or v has two edges (m = 1) */
static int inside_point (const Hmesh * M, uint32_t v)
{
  Ids E = { NULL, 0, 0 }, T = { NULL, 0, 0 };
  edges_at (M, v, &E, NULL);
  int ok = M->dim == 1 ? E.n == 2 : E.n >= 3;
  for (uint32_t i = 0; ok && M->dim == 2 && i < E.n; i++) {
    triangles_on (M, E.v[i], &T);
    ok = T.n == 2;
  }
  free (E.v), free (T.v);
  return ok;
}

/* -------- geometry -------- */

static void normal (const double * p0, const double * p1, const double * p2,
                    double * n)
{
  double u[3], w[3];
  for (int d = 0; d < 3; d++)
    u[d] = p1[d] - p0[d], w[d] = p2[d] - p0[d];
  n[0] = u[1]*w[2] - u[2]*w[1];
  n[1] = u[2]*w[0] - u[0]*w[2];
  n[2] = u[0]*w[1] - u[1]*w[0];
}

static double dot3 (const double * u, const double * w)
{
  return u[0]*w[0] + u[1]*w[1] + u[2]*w[2];
}

/* the triangle turns: from the normal nb to na, an angle above
   HM_REMESH_TURN, or flat after (a flat triangle before is let be) */
static int turns (const double * nb, const double * na)
{
  double bb = 0, aa = 0, ab = 0;
  for (int d = 0; d < 3; d++)
    bb += nb[d]*nb[d], aa += na[d]*na[d], ab += nb[d]*na[d];
  if (bb == 0)
    return 0;
  return !(aa > 0) || ab < HM_REMESH_TURN * sqrt (aa * bb);
}

static double dist (const double * a, const double * b)
{
  double l = 0;
  for (int d = 0; d < 3; d++)
    l += (b[d] - a[d])*(b[d] - a[d]);
  return sqrt (l);
}

/* the parameter of x on the segment a b, projected and clamped */
static double param (const double * a, const double * b, const double * x)
{
  double ab = 0, ax = 0;
  for (int d = 0; d < 3; d++)
    ab += (b[d] - a[d])*(b[d] - a[d]), ax += (x[d] - a[d])*(b[d] - a[d]);
  if (!(ab > 0))
    return 0.5;
  double t = ax / ab;
  return t < 0 ? 0 : t > 1 ? 1 : t;
}

static int fits (const Hmesh * M, const double * a, const double * b)
{
#ifdef EULERIAN_LAGRANGIAN
  double pa[D], pb[D];
  for (int d = 0; d < D; d++)
    pa[d] = a[d], pb[d] = b[d];
  return hm_edge_fits (M, pa, pb);
#else
  (void) M, (void) a, (void) b;
  return 1;
#endif
}

/* -------- fields -------- */

/* the bytes of every field of level k, a simplex */
static size_t field_bytes (const Hmesh * M, int k)
{
  size_t n = 0;
  for (int f = 0; f < M->nfield; f++)
    if (M->field[f].level == k)
      n += (size_t) M->field[f].ncomp * M->field[f].esize;
  return n;
}

static void fields_get (const Hmesh * M, int k, uint32_t s,
                        unsigned char * b)
{
  for (int f = 0; f < M->nfield; f++)
    if (M->field[f].level == k)
      for (int c = 0; c < M->field[f].ncomp; c++) {
        size_t e = M->field[f].esize;
        memcpy (b, (char *) M->field[f].data[c] + (size_t) s * e, e);
        b += e;
      }
}

/* b NULL: zeros */
static void fields_put (Hmesh * M, int k, uint32_t s,
                        const unsigned char * b)
{
  for (int f = 0; f < M->nfield; f++)
    if (M->field[f].level == k)
      for (int c = 0; c < M->field[f].ncomp; c++) {
        size_t e = M->field[f].esize;
        char * q = (char *) M->field[f].data[c] + (size_t) s * e;
        if (b) {
          memcpy (q, b, e);
          b += e;
        }
        else
          memset (q, 0, e);
      }
}

/* the point fields at the parameter t between a and b, into buf: HmReal
   interpolated, the rest from the nearer end */
static void point_fields_between (const Hmesh * M, uint32_t a, uint32_t b,
                                  double t, unsigned char * buf)
{
  for (int f = 0; f < M->nfield; f++)
    if (M->field[f].level == 0)
      for (int c = 0; c < M->field[f].ncomp; c++) {
        size_t e = M->field[f].esize;
        const char * p = M->field[f].data[c];
        if (M->field[f].real && e == sizeof (HmReal)) {
          HmReal va, vb, v;
          memcpy (&va, p + (size_t) a * e, e);
          memcpy (&vb, p + (size_t) b * e, e);
          v = (HmReal) ((1 - t) * (double) va + t * (double) vb);
          memcpy (buf, &v, e);
        }
        else
          memcpy (buf, p + (size_t) (t < 0.5 ? a : b) * e, e);
        buf += e;
      }
}

/* -------- split -------- */

uint32_t hm_split (Hmesh * M, uint32_t e, const double * x)
{
  if (M->dim < 1 || M->dim > 2 || !hm_alive (M, 1, e))
    return HM_NONE;
  uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
  double xa[3], xb[3], xp[3];
  point_of (M, a, xa), point_of (M, b, xb);
  for (int d = 0; d < 3; d++)
    xp[d] = d < D ? (x ? x[d] : 0.5 * (xa[d] + xb[d])) : 0.;
  double pd[D];
  for (int d = 0; d < D; d++)
    pd[d] = xp[d];
  if (!hm_inside (M, pd))
    return HM_NONE;

  /* the triangles on e, each as its tuple: the tests first */
  Ids T = { NULL, 0, 0 };
  triangles_on (M, e, &T);
  uint32_t (* tri)[3] = grow (NULL, T.n, sizeof (*tri));
  int ok = fits (M, xa, xp) && fits (M, xp, xb);
  for (uint32_t i = 0; i < T.n && ok; i++) {
    double q[3][3], nb[3], n1[3], n2[3], xc[3] = { 0, 0, 0 };
    for (int j = 0; j < 3; j++) {
      tri[i][j] = hm_vertex (M, 2, T.v[i], j);
      point_of (M, tri[i][j], q[j]);
      if (tri[i][j] != a && tri[i][j] != b)
        memcpy (xc, q[j], sizeof (xc));
    }
    normal (q[0], q[1], q[2], nb);
    double c1[3][3], c2[3][3];             /* b -> p, a -> p */
    for (int j = 0; j < 3; j++)
      for (int d = 0; d < 3; d++) {
        c1[j][d] = tri[i][j] == b ? xp[d] : q[j][d];
        c2[j][d] = tri[i][j] == a ? xp[d] : q[j][d];
      }
    normal (c1[0], c1[1], c1[2], n1);
    normal (c2[0], c2[1], c2[2], n2);
    ok = !turns (nb, n1) && !turns (nb, n2) && fits (M, xp, xc);
  }
  if (!ok) {
    free (T.v), free (tri);
    return HM_NONE;
  }

  /* the fields of what goes */
  size_t b0 = field_bytes (M, 0), b1 = field_bytes (M, 1),
    b2 = field_bytes (M, 2);
  unsigned char * fp = grow (NULL, b0, 1), * fe = grow (NULL, b1, 1);
  unsigned char * ft = grow (NULL, (size_t) T.n * b2 + 1, 1);
  point_fields_between (M, a, b, param (xa, xb, xp), fp);
  fields_get (M, 1, e, fe);
  for (uint32_t i = 0; i < T.n; i++)
    fields_get (M, 2, T.v[i], ft + (size_t) i * b2);

  /* remove, then add */
  uint32_t p = hm_vertex_add (M, pd);
  if (p == HM_NONE) {
    free (T.v), free (tri), free (fp), free (fe), free (ft);
    return HM_NONE;
  }
  fields_put (M, 0, p, fp);
  for (uint32_t i = 0; i < T.n; i++)
    hm_remove (M, 2, T.v[i]);
  hm_remove (M, 1, e);
  uint32_t ap[2] = { a, p }, pb[2] = { p, b };
  if (T.n == 0) {                      /* a curve, or an edge alone */
    uint32_t e1 = must (hm_add (M, 1, ap)), e2 = must (hm_add (M, 1, pb));
    fields_put (M, 1, e1, fe), fields_put (M, 1, e2, fe);
  }
  else {
    Ids made = { NULL, 0, 0 };          /* the edges at p already written */
    for (uint32_t i = 0; i < T.n; i++) {
      uint32_t t1[3], t2[3];
      for (int j = 0; j < 3; j++) {
        t1[j] = tri[i][j] == b ? p : tri[i][j];
        t2[j] = tri[i][j] == a ? p : tri[i][j];
      }
      uint32_t s1 = must (hm_add (M, 2, t1)), s2 = must (hm_add (M, 2, t2));
      fields_put (M, 2, s1, ft + (size_t) i * b2);
      fields_put (M, 2, s2, ft + (size_t) i * b2);
      /* the new edges at p: the halves of e copy e, (p, c) zeros */
      for (int j = 0; j < 3; j++) {
        uint32_t c = tri[i][j];
        if (c == a || c == b)
          continue;
        uint32_t pc[2] = { p, c };
        uint32_t s = must (hm_find (M, 1, pc));
        if (!ids_has (&made, s))
          fields_put (M, 1, s, NULL), ids_push (&made, s);
      }
    }
    uint32_t s = must (hm_find (M, 1, ap));
    if (!ids_has (&made, s))
      fields_put (M, 1, s, fe), ids_push (&made, s);
    s = must (hm_find (M, 1, pb));
    if (!ids_has (&made, s))
      fields_put (M, 1, s, fe), ids_push (&made, s);
    free (made.v);
  }
  free (T.v), free (tri), free (fp), free (fe), free (ft);
  return p;
}

/* -------- collapse -------- */

/* the third point of triangle t, neither a nor b */
static uint32_t third (const Hmesh * M, uint32_t t, uint32_t a, uint32_t b)
{
  for (int j = 0; j < 3; j++) {
    uint32_t v = hm_vertex (M, 2, t, j);
    if (v != a && v != b)
      return v;
  }
  return HM_NONE;
}

/* the tests of a collapse of e = (a, b) to x, before anything changes */
static int collapse_allowed (const Hmesh * M, uint32_t e, uint32_t a,
                             uint32_t b, const double * xx, double lmax)
{
  int ok = 1;
  Ids Ea = { NULL, 0, 0 }, Na = { NULL, 0, 0 }, Eb = { NULL, 0, 0 },
    Nb = { NULL, 0, 0 }, T = { NULL, 0, 0 }, Ta = { NULL, 0, 0 },
    Tb = { NULL, 0, 0 };
  edges_at (M, a, &Ea, &Na);
  edges_at (M, b, &Eb, &Nb);
  if (!inside_point (M, a) || !inside_point (M, b))
    ok = 0;
  uint32_t opp[2] = { HM_NONE, HM_NONE };
  if (ok && M->dim == 2) {
    triangles_on (M, e, &T);
    ok = T.n == 2;
    if (ok) {
      opp[0] = third (M, T.v[0], a, b), opp[1] = third (M, T.v[1], a, b);
      ok = opp[0] != opp[1];
    }
    /* the link condition: the common neighbours are c and d */
    uint32_t common = 0;
    for (uint32_t i = 0; ok && i < Na.n; i++)
      if (Na.v[i] != b && ids_has (&Nb, Na.v[i])) {
        common++;
        ok = Na.v[i] == opp[0] || Na.v[i] == opp[1];
      }
    ok = ok && common == 2;
    /* c and d keep three edges, a three */
    Ids Ec = { NULL, 0, 0 };
    for (int i = 0; ok && i < 2; i++) {
      edges_at (M, opp[i], &Ec, NULL);
      ok = Ec.n >= 4;
    }
    free (Ec.v);
    ok = ok && Ea.n + Eb.n >= 4 + 3;
    /* no triangle turns */
    if (ok) {
      triangles_at (M, a, &Ta), triangles_at (M, b, &Tb);
      for (int s = 0; s < 2 && ok; s++) {
        Ids * L = s ? &Tb : &Ta;
        for (uint32_t i = 0; i < L->n && ok; i++) {
          uint32_t t = L->v[i];
          if (ids_has (&T, t))
            continue;
          double q[3][3], r[3][3], nb[3], na[3];
          for (int j = 0; j < 3; j++) {
            uint32_t v = hm_vertex (M, 2, t, j);
            point_of (M, v, q[j]);
            memcpy (r[j], v == a || v == b ? xx : q[j], sizeof (r[j]));
          }
          normal (q[0], q[1], q[2], nb);
          normal (r[0], r[1], r[2], na);
          ok = !turns (nb, na);
        }
      }
    }
  }
  if (ok && M->dim == 1) {
    uint32_t u = Nb.v[0] == a ? Nb.v[1] : Nb.v[0];
    uint32_t w = Na.v[0] == b ? Na.v[1] : Na.v[0];
    ok = u != w && u != a && !ids_has (&Na, u);
  }
  /* the edges at a after: to every neighbour of a or b */
  for (int s = 0; s < 2 && ok; s++) {
    Ids * N = s ? &Nb : &Na;
    for (uint32_t i = 0; i < N->n && ok; i++) {
      uint32_t u = N->v[i];
      if (u == a || u == b)
        continue;
      double xu[3];
      point_of (M, u, xu);
      ok = (lmax <= 0 || dist (xx, xu) <= lmax) && fits (M, xx, xu);
    }
  }
  free (Ea.v), free (Na.v), free (Eb.v), free (Nb.v), free (T.v),
    free (Ta.v), free (Tb.v);
  return ok;
}

uint32_t hm_collapse (Hmesh * M, uint32_t e, const double * x, double lmax)
{
  if (M->dim < 1 || M->dim > 2 || !hm_alive (M, 1, e))
    return HM_NONE;
  uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
  double xa[3], xb[3], xx[3];
  point_of (M, a, xa), point_of (M, b, xb);
  for (int d = 0; d < 3; d++)
    xx[d] = d < D ? (x ? x[d] : 0.5 * (xa[d] + xb[d])) : 0.;
  double pd[D];
  for (int d = 0; d < D; d++)
    pd[d] = xx[d];
  if (!hm_inside (M, pd) || !collapse_allowed (M, e, a, b, xx, lmax))
    return HM_NONE;

  /* what is made again on a: the triangles at b not on e, the edges at b
     but e, with their fields */
  Ids Tb = { NULL, 0, 0 }, Te = { NULL, 0, 0 }, Eb = { NULL, 0, 0 },
    Nb = { NULL, 0, 0 };
  if (M->dim == 2)
    triangles_at (M, b, &Tb), triangles_on (M, e, &Te);
  edges_at (M, b, &Eb, &Nb);
  size_t b0 = field_bytes (M, 0), b1 = field_bytes (M, 1),
    b2 = field_bytes (M, 2);
  uint32_t (* tri)[3] = grow (NULL, Tb.n, sizeof (*tri));
  uint32_t (* edg)[2] = grow (NULL, Eb.n, sizeof (*edg));
  unsigned char * ft = grow (NULL, (size_t) Tb.n * b2 + 1, 1);
  unsigned char * fe = grow (NULL, (size_t) Eb.n * b1 + 1, 1);
  unsigned char * fp = grow (NULL, b0, 1);
  uint32_t nt = 0, ne = 0;
  for (uint32_t i = 0; i < Tb.n; i++) {
    if (ids_has (&Te, Tb.v[i]))
      continue;
    for (int j = 0; j < 3; j++) {
      uint32_t v = hm_vertex (M, 2, Tb.v[i], j);
      tri[nt][j] = v == b ? a : v;
    }
    fields_get (M, 2, Tb.v[i], ft + (size_t) nt++ * b2);
  }
  for (uint32_t i = 0; i < Eb.n; i++) {
    if (Eb.v[i] == e)
      continue;
    for (int j = 0; j < 2; j++) {
      uint32_t v = hm_vertex (M, 1, Eb.v[i], j);
      edg[ne][j] = v == b ? a : v;
    }
    /* (a, u) there already (u = c, d): it keeps its own fields */
    fields_get (M, 1, Eb.v[i], fe + (size_t) ne++ * b1);
  }
  point_fields_between (M, a, b, param (xa, xb, xx), fp);

  /* remove from the top: the triangles at b, the edges at b, b */
  for (uint32_t i = 0; i < Tb.n; i++)
    hm_remove (M, 2, Tb.v[i]);
  for (uint32_t i = 0; i < Eb.n; i++)
    hm_remove (M, 1, Eb.v[i]);
  hm_remove (M, 0, b);
  int moved = hm_vertex_move (M, a, pd);
  if (moved) {                        /* tested before: not expected */
    fprintf (stderr, "hmesh-remesh: a collapse's point refused its move\n");
    abort ();
  }
  fields_put (M, 0, a, fp);

  /* add again on a: the edges first (their fields), then the triangles */
  for (uint32_t i = 0; i < ne; i++) {
    uint32_t s = hm_find (M, 1, edg[i]);
    if (s != HM_NONE)
      continue;                        /* (a, c), (a, d): their own */
    s = must (hm_add (M, 1, edg[i]));
    fields_put (M, 1, s, fe + (size_t) i * b1);
  }
  for (uint32_t i = 0; i < nt; i++) {
    uint32_t s = must (hm_add (M, 2, tri[i]));
    fields_put (M, 2, s, ft + (size_t) i * b2);
  }
  free (Tb.v), free (Te.v), free (Eb.v), free (Nb.v);
  free (tri), free (edg), free (ft), free (fe), free (fp);
  return a;
}

/* -------- the loops -------- */

/* a binary heap of (key, edge), the smallest key on top, ties by id */
typedef struct {
  double   * key;
  uint32_t * id;
  uint32_t   n, cap;
} Heap;

static int before (const Heap * H, uint32_t i, uint32_t j)
{
  return H->key[i] < H->key[j] ||
    (H->key[i] == H->key[j] && H->id[i] < H->id[j]);
}

static void heap_swap (Heap * H, uint32_t i, uint32_t j)
{
  double k = H->key[i];
  uint32_t s = H->id[i];
  H->key[i] = H->key[j], H->id[i] = H->id[j];
  H->key[j] = k, H->id[j] = s;
}

static void heap_push (Heap * H, double key, uint32_t id)
{
  if (H->n == H->cap) {
    H->cap = H->cap ? 2 * H->cap : 1024;
    H->key = grow (H->key, H->cap, sizeof (double));
    H->id = grow (H->id, H->cap, sizeof (uint32_t));
  }
  uint32_t i = H->n++;
  H->key[i] = key, H->id[i] = id;
  while (i > 0 && before (H, i, (i - 1) / 2)) {
    heap_swap (H, i, (i - 1) / 2);
    i = (i - 1) / 2;
  }
}

static void heap_pop (Heap * H, double * key, uint32_t * id)
{
  *key = H->key[0], *id = H->id[0];
  H->n--;
  if (!H->n)
    return;
  H->key[0] = H->key[H->n], H->id[0] = H->id[H->n];
  uint32_t i = 0;
  for (;;) {
    uint32_t l = 2 * i + 1, r = l + 1, s = i;
    if (l < H->n && before (H, l, s))
      s = l;
    if (r < H->n && before (H, r, s))
      s = r;
    if (s == i)
      break;
    heap_swap (H, i, s);
    i = s;
  }
}

static double edge_length (const Hmesh * M, uint32_t e)
{
  double a[3], b[3];
  point_of (M, hm_vertex (M, 1, e, 0), a);
  point_of (M, hm_vertex (M, 1, e, 1), b);
  return dist (a, b);
}

/* the edges at v that qualify, onto the heap (key sign: s) */
static void push_edges_at (const Hmesh * M, Heap * H, uint32_t v, double s,
                           double bound)
{
  Ids E = { NULL, 0, 0 };
  edges_at (M, v, &E, NULL);
  for (uint32_t i = 0; i < E.n; i++) {
    double l = edge_length (M, E.v[i]);
    if (s * l < s * bound)
      heap_push (H, s * l, E.v[i]);
  }
  free (E.v);
}

/* splits (s = -1: the longest first, l > lmax) or collapses (s = 1: the
   shortest first, l < lmin). A refused edge is marked with its length,
   by its id (ids are reused: a new edge there has another length, or is
   tested again): not tried again */
static long loop (Hmesh * M, int split, double bound, double lmax,
                  int volume)
{
  if (M->dim < 1 || M->dim > 2 || !(bound > 0))
    return 0;
  double s = split ? -1 : 1;
  Heap H = { NULL, NULL, 0, 0 };
  hm_foreach (M, 1, e) {
    double l = edge_length (M, e);
    if (s * l < s * bound)
      heap_push (&H, s * l, e);
  }
  double * refused = NULL;              /* by edge id, NaN: not refused */
  uint32_t rcap = 0;
  long made = 0;
  while (H.n) {
    double key;
    uint32_t e;
    heap_pop (&H, &key, &e);
    if (!hm_alive (M, 1, e))
      continue;
    double l = edge_length (M, e);
    if (s * l != key) {                  /* changed since: again, if it
                                            still qualifies */
      if (s * l < s * bound)
        heap_push (&H, s * l, e);
      continue;
    }
    if (e < rcap && refused[e] == l)
      continue;
    uint32_t v;
    if (split)
      v = hm_split (M, e, NULL);
    else if (volume) {                 /* at the point that keeps it */
      double x[3];
      v = hm_collapse_point (M, e, x) ? HM_NONE : hm_collapse (M, e, x,
                                                               lmax);
    }
    else
      v = hm_collapse (M, e, NULL, lmax);
    if (v == HM_NONE) {
      if (e >= rcap) {
        uint32_t cap = hm_end (M, 1) > e + 1 ? hm_end (M, 1) : e + 1;
        refused = grow (refused, cap, sizeof (double));
        for (uint32_t i = rcap; i < cap; i++)
          refused[i] = NAN;
        rcap = cap;
      }
      refused[e] = l;
      continue;
    }
    made++;
    push_edges_at (M, &H, v, s, bound);
  }
  free (H.key), free (H.id), free (refused);
  return made;
}

long hm_split_long (Hmesh * M, double lmax)
{
  return loop (M, 1, lmax, 0, 0);
}

long hm_collapse_short (Hmesh * M, double lmin, double lmax)
{
  return loop (M, 0, lmin, lmax, 0);
}

/* -------- flip -------- */

/* where a point of a surface is: 0 inside, 1 on its boundary (an edge at
   it with one triangle), 2 at a junction (one with three or more) */
static int point_kind (const Hmesh * M, uint32_t v)
{
  Ids E = { NULL, 0, 0 }, T = { NULL, 0, 0 };
  edges_at (M, v, &E, NULL);
  int kind = 0;
  for (uint32_t i = 0; i < E.n && kind < 2; i++) {
    triangles_on (M, E.v[i], &T);
    if (T.n >= 3)
      kind = 2;
    else if (T.n <= 1)
      kind = 1;
  }
  free (E.v), free (T.v);
  return kind;
}

static uint32_t valence (const Hmesh * M, uint32_t v)
{
  Ids E = { NULL, 0, 0 };
  edges_at (M, v, &E, NULL);
  uint32_t n = E.n;
  free (E.v);
  return n;
}

/* triangle t's vertices as (p, q, r), p -> q being the edge {a, b} in t's
   direction; 0 if t has no such edge */
static int oriented (const Hmesh * M, uint32_t t, uint32_t a, uint32_t b,
                     uint32_t * r)
{
  uint32_t v[3];
  for (int j = 0; j < 3; j++)
    v[j] = hm_vertex (M, 2, t, j);
  for (int i = 0; i < 3; i++) {
    uint32_t p = v[i], q = v[(i + 1) % 3];
    if ((p == a && q == b) || (p == b && q == a)) {
      r[0] = p, r[1] = q, r[2] = v[(i + 2) % 3];
      return 1;
    }
  }
  return 0;
}

static double norm3 (const double * n)
{
  return sqrt (n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
}

/* every point's valence and kind (point_kind ()), by one pass over the
   edges: what a sweep of flips reads, kept up to date by it */
static void valences_kinds (const Hmesh * M, uint32_t * val,
                            unsigned char * kind)
{
  uint32_t end = hm_end (M, 0);
  memset (val, 0, (size_t) end * sizeof (uint32_t));
  memset (kind, 0, end);
  hm_foreach (M, 1, e) {
    uint32_t n = 0, h0 = M->dim >= 2 ? hm_use (M, 1, e) : HM_NONE;
    if (h0 != HM_NONE) {
      uint32_t h = h0;
      do {
        n++;
        h = hm_half_twin (M, 2, h);
      } while (h != h0);
    }
    unsigned char k = n >= 3 ? 2 : n <= 1 ? 1 : 0;
    for (int i = 0; i < 2; i++) {
      uint32_t v = hm_vertex (M, 1, e, i);
      val[v]++;
      kind[v] = k > kind[v] ? k : kind[v];
    }
  }
}

/* hm_flip (), the valences and kinds read from val and kind if given */
static uint32_t flip_core (Hmesh * M, uint32_t e, const uint32_t * val,
                           const unsigned char * kind)
{
  if (M->dim != 2 || !hm_alive (M, 1, e))
    return HM_NONE;
  Ids T = { NULL, 0, 0 };
  triangles_on (M, e, &T);
  uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
  uint32_t t1[3], t2[3];
  int ok = T.n == 2 && oriented (M, T.v[0], a, b, t1) &&
    oriented (M, T.v[1], a, b, t2);
  /* (p, q, c) and (q, p, d): coherent, c and d different and not joined */
  ok = ok && t2[0] == t1[1] && t2[1] == t1[0] && t1[2] != t2[2];
  uint32_t p = ok ? t1[0] : 0, q = ok ? t1[1] : 0, c = ok ? t1[2] : 0,
    d = ok ? t2[2] : 0;
  uint32_t cd[2] = { c, d };
  ok = ok && hm_find (M, 1, cd) == HM_NONE;
  /* p and q lose an edge: three left inside, two on a boundary */
  for (int s = 0; s < 2 && ok; s++) {
    uint32_t v = s ? q : p;
    uint32_t nv = val ? val[v] : valence (M, v);
    int kv = kind ? kind[v] : point_kind (M, v);
    ok = nv - 1 >= (kv ? 2u : 3u);
  }
  if (ok) {
    double xp[3], xq[3], xc[3], xd[3], n1[3], n2[3], m1[3], m2[3], ns[3];
    point_of (M, p, xp), point_of (M, q, xq);
    point_of (M, c, xc), point_of (M, d, xd);
    normal (xp, xq, xc, n1), normal (xq, xp, xd, n2);
    double l1 = norm3 (n1), l2 = norm3 (n2);
    /* nearly flat: the quad's two normals within HM_FLIP_PLANAR */
    ok = l1 > 0 && l2 > 0 && n1[0]*n2[0] + n1[1]*n2[1] + n1[2]*n2[2] >=
      HM_FLIP_PLANAR * l1 * l2;
    if (ok) {
      for (int k = 0; k < 3; k++)
        ns[k] = n1[k] / l1 + n2[k] / l2;
      normal (xp, xd, xc, m1), normal (xq, xc, xd, m2);
      ok = !turns (ns, m1) && !turns (ns, m2) && fits (M, xc, xd);
    }
  }
  if (!ok) {
    free (T.v);
    return HM_NONE;
  }
  size_t b1 = field_bytes (M, 1), b2 = field_bytes (M, 2);
  unsigned char * fe = grow (NULL, b1, 1), * f1 = grow (NULL, b2, 1),
    * f2 = grow (NULL, b2, 1);
  uint32_t s1 = T.v[0], s2 = T.v[1];
  fields_get (M, 1, e, fe);
  fields_get (M, 2, s1, f1), fields_get (M, 2, s2, f2);
  hm_remove (M, 2, s1), hm_remove (M, 2, s2), hm_remove (M, 1, e);
  uint32_t n1v[3] = { p, d, c }, n2v[3] = { q, c, d };
  s1 = must (hm_add (M, 2, n1v)), s2 = must (hm_add (M, 2, n2v));
  fields_put (M, 2, s1, f1), fields_put (M, 2, s2, f2);
  uint32_t f = must (hm_find (M, 1, cd));
  fields_put (M, 1, f, fe);
  free (T.v), free (fe), free (f1), free (f2);
  return f;
}

uint32_t hm_flip (Hmesh * M, uint32_t e)
{
  return flip_core (M, e, NULL, NULL);
}

static uint32_t flip_keep_volume (Hmesh * M, uint32_t e,
                                  const uint32_t * val,
                                  const unsigned char * kind);

static long flip_sweeps (Hmesh * M, int sweeps, int volume)
{
  if (M->dim != 2)
    return 0;
  long made = 0;
  Ids T = { NULL, 0, 0 };
  /* the valences and kinds once a sweep, then kept up to date: a flip
     moves an edge from p and q to c and d; the kinds do not change (an
     inside edge goes, an inside edge comes) */
  uint32_t end0 = hm_end (M, 0);
  uint32_t * val = grow (NULL, end0, sizeof (uint32_t));
  unsigned char * kind = grow (NULL, end0, 1);
  for (int sweep = 0; sweep < sweeps; sweep++) {
    long n = 0;
    uint32_t end = hm_end (M, 1);
    valences_kinds (M, val, kind);
    for (uint32_t e = 0; e < end; e++) {
      if (!hm_alive (M, 1, e))
        continue;
      triangles_on (M, e, &T);
      if (T.n != 2)
        continue;
      uint32_t v[4] = { hm_vertex (M, 1, e, 0), hm_vertex (M, 1, e, 1),
                        third (M, T.v[0], hm_vertex (M, 1, e, 0),
                               hm_vertex (M, 1, e, 1)),
                        third (M, T.v[1], hm_vertex (M, 1, e, 0),
                               hm_vertex (M, 1, e, 1)) };
      long before = 0, after = 0;
      int skip = 0;
      for (int i = 0; i < 4 && !skip; i++) {
        skip = kind[v[i]] == 2;
        long target = kind[v[i]] ? 4 : 6, nv = (long) val[v[i]];
        long change = i < 2 ? -1 : 1;
        before += (nv - target) * (nv - target);
        after += (nv + change - target) * (nv + change - target);
      }
      if (!skip && after < before &&
          (volume ? flip_keep_volume (M, e, val, kind) :
           flip_core (M, e, val, kind)) != HM_NONE) {
        val[v[0]]--, val[v[1]]--, val[v[2]]++, val[v[3]]++;
        n++;
      }
    }
    made += n;
    if (!n)
      break;
  }
  free (T.v), free (val), free (kind);
  return made;
}

long hm_flip_valence (Hmesh * M, int sweeps)
{
  return flip_sweeps (M, sweeps, 0);
}

/* -------- the volume -------- */

/* a surface in 3D or a curve in 2D: what encloses a volume (an area) */
static int encloses (const Hmesh * M)
{
  return M->dim == D - 1 && (M->dim == 1 || M->dim == 2);
}

int hm_volume_gradient (const Hmesh * M, uint32_t v, double * g)
{
  for (int d = 0; d < 3; d++)
    g[d] = 0;
  if (!encloses (M) || !hm_alive (M, 0, v))
    return -1;
  double x[3];
  point_of (M, v, x);
  if (M->dim == 2) {
    if (point_kind (M, v))
      return -1;                       /* its star not closed */
    Ids T = { NULL, 0, 0 };
    triangles_at (M, v, &T);
    for (uint32_t i = 0; i < T.n; i++) {
      uint32_t t[3];
      for (int j = 0; j < 3; j++)
        t[j] = hm_vertex (M, 2, T.v[i], j);
      int k = t[0] == v ? 0 : t[1] == v ? 1 : 2;
      double a[3], b[3], n[3], o[3] = { 0, 0, 0 };
      point_of (M, t[(k + 1) % 3], a), point_of (M, t[(k + 2) % 3], b);
      for (int d = 0; d < 3; d++)
        a[d] -= x[d], b[d] -= x[d];
      normal (o, a, b, n);              /* (a - x) x (b - x) */
      for (int d = 0; d < 3; d++)
        g[d] += n[d] / 6;
    }
    free (T.v);
    return 0;
  }
  /* a curve: the edge in (p, v) and the edge out (v, n) */
  Ids E = { NULL, 0, 0 };
  edges_at (M, v, &E, NULL);
  uint32_t p = HM_NONE, n = HM_NONE;
  for (uint32_t i = 0; i < E.n; i++) {
    if (hm_vertex (M, 1, E.v[i], 1) == v)
      p = hm_vertex (M, 1, E.v[i], 0);
    else
      n = hm_vertex (M, 1, E.v[i], 1);
  }
  int ok = E.n == 2 && p != HM_NONE && n != HM_NONE;
  free (E.v);
  if (!ok)
    return -1;
  double xp[3], xn[3];
  point_of (M, p, xp), point_of (M, n, xn);
  g[0] = 0.5 * (xn[1] - xp[1]), g[1] = 0.5 * (xp[0] - xn[0]);
  return 0;
}

/* v moved along its gradient so that the volume changes by -dv: exact,
   the volume being linear in one point. -1 (nothing moved) if v has no
   gradient, a triangle at v would turn, or the move is refused */
static int give_back (Hmesh * M, uint32_t v, double dv)
{
  double g[3], x[3], y[3];
  if (hm_volume_gradient (M, v, g))
    return -1;
  double gg = dot3 (g, g);
  if (!(gg > 0))
    return -1;
  point_of (M, v, x);
  for (int d = 0; d < 3; d++)
    y[d] = x[d] - dv / gg * g[d];
  if (M->dim == 2) {
    Ids T = { NULL, 0, 0 };
    triangles_at (M, v, &T);
    int ok = 1;
    for (uint32_t i = 0; i < T.n && ok; i++) {
      double q[3][3], r[3][3], nb[3], na[3];
      for (int j = 0; j < 3; j++) {
        uint32_t u = hm_vertex (M, 2, T.v[i], j);
        point_of (M, u, q[j]);
        memcpy (r[j], u == v ? y : q[j], sizeof (r[j]));
      }
      normal (q[0], q[1], q[2], nb), normal (r[0], r[1], r[2], na);
      ok = !turns (nb, na);
    }
    free (T.v);
    if (!ok)
      return -1;
  }
  double pd[D];
  for (int d = 0; d < D; d++)
    pd[d] = y[d];
  return hm_vertex_move (M, v, pd) ? -1 : 0;
}

int hm_collapse_point (const Hmesh * M, uint32_t e, double * x)
{
  if (!encloses (M) || !hm_alive (M, 1, e))
    return -1;
  uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
  double xa[3], xb[3], mid[3], N[3] = { 0, 0, 0 }, dv0 = 0;
  point_of (M, a, xa), point_of (M, b, xb);
  for (int d = 0; d < 3; d++)
    mid[d] = 0.5 * (xa[d] + xb[d]);
  /* the change of the volume, linear in the point y (from mid): dv0 at
     y = 0, its gradient N; every position taken from mid */
  if (M->dim == 2) {
    if (point_kind (M, a) || point_kind (M, b))
      return -1;
    Ids Ta = { NULL, 0, 0 }, Tb = { NULL, 0, 0 }, Te = { NULL, 0, 0 },
      U = { NULL, 0, 0 };
    triangles_at (M, a, &Ta), triangles_at (M, b, &Tb);
    triangles_on (M, e, &Te);
    for (uint32_t i = 0; i < Ta.n; i++)
      ids_push_new (&U, Ta.v[i]);
    for (uint32_t i = 0; i < Tb.n; i++)
      ids_push_new (&U, Tb.v[i]);
    for (uint32_t i = 0; i < U.n; i++) {
      uint32_t t[3];
      double q[3][3], n[3];
      for (int j = 0; j < 3; j++) {
        t[j] = hm_vertex (M, 2, U.v[i], j);
        point_of (M, t[j], q[j]);
        for (int d = 0; d < 3; d++)
          q[j][d] -= mid[d];
      }
      double o0[3] = { 0, 0, 0 };
      normal (o0, q[1], q[2], n);         /* det [q0, q1, q2] = q0 . n */
      dv0 -= dot3 (q[0], n) / 6;
      if (ids_has (&Te, U.v[i]))
        continue;                      /* gone with e */
      int k = t[0] == a || t[0] == b ? 0 : t[1] == a || t[1] == b ? 1 : 2;
      double o[3] = { 0, 0, 0 };
      normal (o, q[(k + 1) % 3], q[(k + 2) % 3], n);
      for (int d = 0; d < 3; d++)
        N[d] += n[d] / 6;              /* the new triangle (y, u, w) */
    }
    free (Ta.v), free (Tb.v), free (Te.v), free (U.v);
  }
  else {
    /* the edges at a and b: (i, j) adds (x_i y_j - x_j y_i) / 2 */
    Ids E = { NULL, 0, 0 }, U = { NULL, 0, 0 };
    edges_at (M, a, &E, NULL);
    for (uint32_t i = 0; i < E.n; i++)
      ids_push_new (&U, E.v[i]);
    edges_at (M, b, &E, NULL);
    for (uint32_t i = 0; i < E.n; i++)
      ids_push_new (&U, E.v[i]);
    if (U.n != 3) {
      free (E.v), free (U.v);
      return -1;
    }
    for (uint32_t i = 0; i < U.n; i++) {
      uint32_t s0 = hm_vertex (M, 1, U.v[i], 0),
        s1 = hm_vertex (M, 1, U.v[i], 1);
      double p0[3], p1[3];
      point_of (M, s0, p0), point_of (M, s1, p1);
      for (int d = 0; d < 3; d++)
        p0[d] -= mid[d], p1[d] -= mid[d];
      dv0 -= 0.5 * (p0[0] * p1[1] - p1[0] * p0[1]);
      if (U.v[i] == e)
        continue;
      if (s0 == a || s0 == b)          /* (y, j): (y_x p1_y - p1_x y_y) / 2 */
        N[0] += 0.5 * p1[1], N[1] -= 0.5 * p1[0];
      else                             /* (i, y) */
        N[0] -= 0.5 * p0[1], N[1] += 0.5 * p0[0];
    }
    free (E.v), free (U.v);
  }
  double nn = dot3 (N, N);
  if (!(nn > 0))
    return -1;
  for (int d = 0; d < 3; d++)
    x[d] = mid[d] - dv0 / nn * N[d];
  return 0;
}

/* a flip whose volume change (the tetrahedron p q c d) is given back by
   c, else d; undone if neither can (the same triangles and fields, the
   ids perhaps exchanged) */
static uint32_t flip_keep_volume (Hmesh * M, uint32_t e,
                                  const uint32_t * val,
                                  const unsigned char * kind)
{
  if (!encloses (M) || M->dim != 2)
    return flip_core (M, e, val, kind);
  Ids T = { NULL, 0, 0 };
  triangles_on (M, e, &T);
  uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1), t1[3],
    t2[3];
  int ok = T.n == 2 && oriented (M, T.v[0], a, b, t1) &&
    oriented (M, T.v[1], a, b, t2);
  size_t b1 = field_bytes (M, 1), b2 = field_bytes (M, 2);
  unsigned char * fe = grow (NULL, b1, 1), * f1 = grow (NULL, b2, 1),
    * f2 = grow (NULL, b2, 1);
  if (ok) {
    fields_get (M, 1, e, fe);
    fields_get (M, 2, T.v[0], f1), fields_get (M, 2, T.v[1], f2);
  }
  free (T.v);
  uint32_t g = ok ? flip_core (M, e, val, kind) : HM_NONE;
  if (g == HM_NONE) {
    free (fe), free (f1), free (f2);
    return HM_NONE;
  }
  /* the change: the new triangles less the old, from p */
  uint32_t p = t1[0], q = t1[1], c = t1[2], d = t2[2];
  double xp[3], xq[3], xc[3], xd[3];
  point_of (M, p, xp), point_of (M, q, xq);
  point_of (M, c, xc), point_of (M, d, xd);
  double tri[4][3][3];
  const double * old0[2][3] = { { xp, xq, xc }, { xq, xp, xd } };
  const double * new0[2][3] = { { xp, xd, xc }, { xq, xc, xd } };
  double dv = 0;
  for (int s2 = 0; s2 < 2; s2++)
    for (int k = 0; k < 2; k++) {
      double n[3];
      for (int j = 0; j < 3; j++)
        for (int dd = 0; dd < 3; dd++)
          tri[2 * s2 + k][j][dd] = (s2 ? new0 : old0)[k][j][dd] - xp[dd];
      double o0[3] = { 0, 0, 0 };
      normal (o0, tri[2 * s2 + k][1], tri[2 * s2 + k][2], n);
      dv += (s2 ? 1 : -1) * dot3 (tri[2 * s2 + k][0], n) / 6;
    }
  if (dv == 0 || give_back (M, c, dv) == 0 || give_back (M, d, dv) == 0) {
    free (fe), free (f1), free (f2);
    return g;
  }
  /* undone: flipped back, the old fields put back */
  must (hm_flip (M, g));
  uint32_t v1[3] = { p, q, c }, v2[3] = { q, p, d }, ve[2] = { p, q };
  fields_put (M, 2, must (hm_find (M, 2, v1)), f1);
  fields_put (M, 2, must (hm_find (M, 2, v2)), f2);
  fields_put (M, 1, must (hm_find (M, 1, ve)), fe);
  free (fe), free (f1), free (f2);
  return HM_NONE;
}

/* -------- smoothing -------- */

long hm_smooth (Hmesh * M, double lambda, const unsigned char * keep)
{
  if (M->dim < 1 || M->dim > 2)
    return 0;
  uint32_t end = hm_end (M, 0);
  double (* to)[3] = grow (NULL, end, sizeof (*to));
  unsigned char * go = calloc (end ? end : 1, 1);
  if (!go) {
    fprintf (stderr, "hmesh-remesh: out of memory\n");
    abort ();
  }
  Ids T = { NULL, 0, 0 }, E = { NULL, 0, 0 }, N = { NULL, 0, 0 };
  hm_foreach (M, 0, v) {
    if (keep && keep[v])
      continue;
    double x[3], g[3] = { 0, 0, 0 }, dx[3];
    point_of (M, v, x);
    if (M->dim == 1) {
      edges_at (M, v, &E, &N);
      if (E.n != 2)
        continue;
      double u[3], w[3], t[3], l = 0, s = 0;
      point_of (M, N.v[0], u), point_of (M, N.v[1], w);
      for (int d = 0; d < 3; d++)
        t[d] = w[d] - u[d], l += t[d]*t[d], g[d] = 0.5 * (u[d] + w[d]);
      if (!(l > 0))
        continue;
      for (int d = 0; d < 3; d++)
        s += (g[d] - x[d]) * t[d];
      for (int d = 0; d < 3; d++)
        dx[d] = s / l * t[d];
    }
    else {
      if (point_kind (M, v))
        continue;
      triangles_at (M, v, &T);
      double ns[3] = { 0, 0, 0 }, area = 0;
      for (uint32_t i = 0; i < T.n; i++) {
        double q[3][3], n[3];
        for (int j = 0; j < 3; j++)
          point_of (M, hm_vertex (M, 2, T.v[i], j), q[j]);
        normal (q[0], q[1], q[2], n);
        double a = 0.5 * norm3 (n);
        for (int d = 0; d < 3; d++) {
          ns[d] += n[d];
          g[d] += a * (q[0][d] + q[1][d] + q[2][d]) / 3;
        }
        area += a;
      }
      double ln = norm3 (ns);
      if (!(area > 0) || !(ln > 0))
        continue;
      double s = 0;
      for (int d = 0; d < 3; d++)
        g[d] /= area, ns[d] /= ln, dx[d] = g[d] - x[d], s += dx[d] * ns[d];
      for (int d = 0; d < 3; d++)
        dx[d] -= s * ns[d];
    }
    for (int d = 0; d < 3; d++)
      to[v][d] = x[d] + lambda * dx[d];
    /* no triangle at v turns, the others where they are */
    int ok = 1;
    for (uint32_t i = 0; M->dim == 2 && i < T.n && ok; i++) {
      double q[3][3], r[3][3], nb[3], na[3];
      for (int j = 0; j < 3; j++) {
        uint32_t u = hm_vertex (M, 2, T.v[i], j);
        point_of (M, u, q[j]);
        memcpy (r[j], u == v ? to[v] : q[j], sizeof (r[j]));
      }
      normal (q[0], q[1], q[2], nb), normal (r[0], r[1], r[2], na);
      ok = !turns (nb, na);
    }
    go[v] = (unsigned char) ok;
  }
  /* in the order of the ids: a move the box or the cells refuse is not
     made. What encloses a volume: each move taken again in the plane of
     the volume's gradient at that moment (the neighbours moved before
     it), so that it changes the volume by nothing, exactly */
  long moved = 0;
  hm_foreach (M, 0, v)
    if (go[v]) {
      double g[3], x[3];
      if (encloses (M) && !hm_volume_gradient (M, v, g)) {
        point_of (M, v, x);
        double dx[3], gg = dot3 (g, g);
        for (int d = 0; d < 3; d++)
          dx[d] = to[v][d] - x[d];
        double s = gg > 0 ? dot3 (dx, g) / gg : 0;
        for (int d = 0; d < 3; d++)
          to[v][d] = x[d] + dx[d] - s * g[d];
        if (M->dim == 2) {               /* the turns again, as it is now */
          Ids Tv = { NULL, 0, 0 };
          triangles_at (M, v, &Tv);
          int ok = 1;
          for (uint32_t i = 0; i < Tv.n && ok; i++) {
            double q[3][3], r[3][3], nb[3], na[3];
            for (int j = 0; j < 3; j++) {
              uint32_t u = hm_vertex (M, 2, Tv.v[i], j);
              point_of (M, u, q[j]);
              memcpy (r[j], u == v ? to[v] : q[j], sizeof (r[j]));
            }
            normal (q[0], q[1], q[2], nb), normal (r[0], r[1], r[2], na);
            ok = !turns (nb, na);
          }
          free (Tv.v);
          if (!ok)
            continue;
        }
      }
      double pd[D];
      for (int d = 0; d < D; d++)
        pd[d] = to[v][d];
      moved += hm_vertex_move (M, v, pd) == 0;
    }
  free (to), free (go), free (T.v), free (E.v), free (N.v);
  return moved;
}

/* -------- projection: a reference surface and its closest points -------- */

struct HmRef {
  int        m;                   /* 1 segments, 2 triangles */
  uint32_t   n;                   /* elements */
  double   * p;                   /* their points, (m + 1) * 3 each */
  double     h, lo[3];            /* the cells' side, their origin */
  long       cmin[3], cmax[3];    /* the cells the elements meet */
  uint32_t   npair;
  uint64_t * key;                 /* (cell, element), by cell */
  uint32_t * elem;
  double   * box;                 /* each element's box: 3 min, 3 max */
  /* each cell's run in key and elem: open addressing, key 0 empty (no
     cell has key 0: every index is offset by REF_HALF) */
  uint32_t   hcap;
  uint64_t * hkey;
  uint32_t * hfirst, * hlast;
};

#define REF_BITS 21               /* bits a cell index an axis */
#define REF_HALF (1L << (REF_BITS - 1))

static uint64_t ref_key (const long * c)
{
  uint64_t k = 0;
  for (int d = 0; d < 3; d++)
    k = k << REF_BITS | (uint64_t) ((c[d] + REF_HALF) &
                                    ((1L << REF_BITS) - 1));
  return k;
}

static long ref_cell (const HmRef * R, double x, int d)
{
  long c = (long) floor ((x - R->lo[d]) / R->h);
  return c < -REF_HALF + 1 ? -REF_HALF + 1 :
    c > REF_HALF - 2 ? REF_HALF - 2 : c;
}

static int cmp_pair (const void * a, const void * b)
{
  const uint64_t * x = a, * y = b;
  return x[0] < y[0] ? -1 : x[0] > y[0] ? 1 : x[1] < y[1] ? -1 : x[1] > y[1];
}

HmRef * hm_ref_new (const Hmesh * S)
{
  if (S->dim < 1 || S->dim > 2)
    return NULL;
  HmRef * R = calloc (1, sizeof (HmRef));
  if (!R) {
    fprintf (stderr, "hmesh-remesh: out of memory\n");
    abort ();
  }
  int m = R->m = S->dim, a = m + 1;
  R->n = hm_count (S, m);
  R->p = grow (NULL, (size_t) R->n * (size_t) a * 3, sizeof (double));
  uint32_t i = 0;
  double ext = 0, lo[3] = { HUGE_VAL, HUGE_VAL, HUGE_VAL };
  hm_foreach (S, m, s) {
    double * q = R->p + (size_t) i++ * (size_t) a * 3;
    for (int j = 0; j < a; j++)
      point_of (S, hm_vertex (S, m, s, j), q + 3 * j);
    for (int d = 0; d < 3; d++) {
      double mn = q[d], mx = q[d];
      for (int j = 1; j < a; j++)
        mn = fmin (mn, q[3 * j + d]), mx = fmax (mx, q[3 * j + d]);
      ext = fmax (ext, mx - mn);
      lo[d] = fmin (lo[d], mn);
    }
  }
  R->h = ext > 0 ? ext : 1;
  for (int d = 0; d < 3; d++)
    R->lo[d] = R->n ? lo[d] : 0;
  /* each element in every cell its box meets: at most 2 an axis */
  size_t cap = (size_t) R->n * 8 + 8;
  uint64_t (* pair)[2] = grow (NULL, cap, sizeof (*pair));
  uint32_t np = 0;
  for (int d = 0; d < 3; d++)
    R->cmin[d] = REF_HALF, R->cmax[d] = -REF_HALF;
  R->box = grow (NULL, (size_t) R->n * 6, sizeof (double));
  for (uint32_t e = 0; e < R->n; e++) {
    const double * q = R->p + (size_t) e * (size_t) a * 3;
    long c0[3], c1[3];
    for (int d = 0; d < 3; d++) {
      double mn = q[d], mx = q[d];
      for (int j = 1; j < a; j++)
        mn = fmin (mn, q[3 * j + d]), mx = fmax (mx, q[3 * j + d]);
      R->box[6 * (size_t) e + (size_t) d] = mn;
      R->box[6 * (size_t) e + 3 + (size_t) d] = mx;
      c0[d] = ref_cell (R, mn, d), c1[d] = ref_cell (R, mx, d);
      R->cmin[d] = c0[d] < R->cmin[d] ? c0[d] : R->cmin[d];
      R->cmax[d] = c1[d] > R->cmax[d] ? c1[d] : R->cmax[d];
    }
    long c[3];
    for (c[0] = c0[0]; c[0] <= c1[0]; c[0]++)
      for (c[1] = c0[1]; c[1] <= c1[1]; c[1]++)
        for (c[2] = c0[2]; c[2] <= c1[2]; c[2]++) {
          if (np == cap)
            cap *= 2, pair = grow (pair, cap, sizeof (*pair));
          pair[np][0] = ref_key (c), pair[np++][1] = e;
        }
  }
  qsort (pair, np, sizeof (*pair), cmp_pair);
  R->npair = np;
  R->key = grow (NULL, np, sizeof (uint64_t));
  R->elem = grow (NULL, np, sizeof (uint32_t));
  for (uint32_t k = 0; k < np; k++)
    R->key[k] = pair[k][0], R->elem[k] = (uint32_t) pair[k][1];
  free (pair);
  /* the runs of equal keys into the table */
  uint32_t runs = 0;
  for (uint32_t k = 0; k < np; k++)
    runs += k == 0 || R->key[k] != R->key[k - 1];
  R->hcap = 4;
  while (R->hcap < 2 * runs)
    R->hcap *= 2;
  R->hkey = calloc (R->hcap, sizeof (uint64_t));
  R->hfirst = grow (NULL, R->hcap, sizeof (uint32_t));
  R->hlast = grow (NULL, R->hcap, sizeof (uint32_t));
  if (!R->hkey) {
    fprintf (stderr, "hmesh-remesh: out of memory\n");
    abort ();
  }
  for (uint32_t k = 0; k < np; ) {
    uint32_t l = k;
    while (l < np && R->key[l] == R->key[k])
      l++;
    uint32_t h = (uint32_t) ((R->key[k] * 0x9E3779B97F4A7C15ull) >> 32) &
      (R->hcap - 1);
    while (R->hkey[h])
      h = (h + 1) & (R->hcap - 1);
    R->hkey[h] = R->key[k], R->hfirst[h] = k, R->hlast[h] = l;
    k = l;
  }
  return R;
}

void hm_ref_free (HmRef * R)
{
  if (!R)
    return;
  free (R->p), free (R->key), free (R->elem), free (R->box);
  free (R->hkey), free (R->hfirst), free (R->hlast);
  free (R);
}

static void closest_on_segment (const double * p, const double * a,
                                const double * b, double * q)
{
  double ab = 0, ap = 0;
  for (int d = 0; d < 3; d++)
    ab += (b[d] - a[d])*(b[d] - a[d]), ap += (p[d] - a[d])*(b[d] - a[d]);
  double t = ab > 0 ? ap / ab : 0;
  t = t < 0 ? 0 : t > 1 ? 1 : t;
  for (int d = 0; d < 3; d++)
    q[d] = a[d] + t * (b[d] - a[d]);
}

/* the closest point of triangle a b c to p, by its Voronoi regions
   (Ericson, Real-Time Collision Detection, 5.1.5); a flat triangle by its
   three sides */
static void closest_on_triangle (const double * p, const double * a,
                                 const double * b, const double * c,
                                 double * q)
{
  double ab[3], ac[3], ap[3], bp[3], cp[3];
  for (int d = 0; d < 3; d++)
    ab[d] = b[d] - a[d], ac[d] = c[d] - a[d], ap[d] = p[d] - a[d],
      bp[d] = p[d] - b[d], cp[d] = p[d] - c[d];
  double d1 = dot3 (ab, ap), d2 = dot3 (ac, ap);
  double d3 = dot3 (ab, bp), d4 = dot3 (ac, bp);
  double d5 = dot3 (ab, cp), d6 = dot3 (ac, cp);
  double va = d3*d6 - d5*d4, vb = d5*d2 - d1*d6, vc = d1*d4 - d3*d2;
  if (!(va + vb + vc > 0)) {            /* flat: the nearest of the sides */
    double q1[3], q2[3], q3[3];
    closest_on_segment (p, a, b, q1), closest_on_segment (p, b, c, q2);
    closest_on_segment (p, c, a, q3);
    double e1 = dist (p, q1), e2 = dist (p, q2), e3 = dist (p, q3);
    const double * r = e1 <= e2 && e1 <= e3 ? q1 : e2 <= e3 ? q2 : q3;
    memcpy (q, r, 3 * sizeof (double));
    return;
  }
  if (d1 <= 0 && d2 <= 0) {
    memcpy (q, a, 3 * sizeof (double));
    return;
  }
  if (d3 >= 0 && d4 <= d3) {
    memcpy (q, b, 3 * sizeof (double));
    return;
  }
  if (vc <= 0 && d1 >= 0 && d3 <= 0) {
    double v = d1 / (d1 - d3);
    for (int d = 0; d < 3; d++)
      q[d] = a[d] + v * ab[d];
    return;
  }
  if (d6 >= 0 && d5 <= d6) {
    memcpy (q, c, 3 * sizeof (double));
    return;
  }
  if (vb <= 0 && d2 >= 0 && d6 <= 0) {
    double w = d2 / (d2 - d6);
    for (int d = 0; d < 3; d++)
      q[d] = a[d] + w * ac[d];
    return;
  }
  if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) {
    double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
    for (int d = 0; d < 3; d++)
      q[d] = b[d] + w * (c[d] - b[d]);
    return;
  }
  double den = 1 / (va + vb + vc), v = vb * den, w = vc * den;
  for (int d = 0; d < 3; d++)
    q[d] = a[d] + v * ab[d] + w * ac[d];
}

/* the elements of cell c: [*first, *last) in key and elem (empty if
   none) */
static void ref_range (const HmRef * R, const long * c, uint32_t * first,
                       uint32_t * last)
{
  uint64_t k = ref_key (c);
  uint32_t h = (uint32_t) ((k * 0x9E3779B97F4A7C15ull) >> 32) &
    (R->hcap - 1);
  while (R->hkey[h] && R->hkey[h] != k)
    h = (h + 1) & (R->hcap - 1);
  *first = R->hkey[h] ? R->hfirst[h] : 0;
  *last = R->hkey[h] ? R->hlast[h] : 0;
}

int hm_ref_closest (const HmRef * R, const double * x, double * q)
{
  if (!R || !R->n)
    return -1;
  double p[3];
  for (int d = 0; d < 3; d++)
    p[d] = d < D ? x[d] : 0.;
  long c[3];
  for (int d = 0; d < 3; d++)
    c[d] = ref_cell (R, p[d], d);
  double best2 = HUGE_VAL, bq[3] = { 0, 0, 0 };
  /* the shell that covers every cell of the reference */
  long rmax = 0;
  for (int d = 0; d < D; d++) {
    long a = labs (c[d] - R->cmin[d]), b = labs (c[d] - R->cmax[d]);
    rmax = a > rmax ? a : b > rmax ? b : rmax;
  }
  /* p's cell, then shells of cells about it, until the nearest found is
     nearer than the outside of the cells seen (every element not seen
     lies there), or they cover the reference. An element whose box is
     no nearer than the best is passed over */
  for (long r = 0; ; r++) {
    long k[3], ry = D >= 2 ? r : 0, rz = D == 3 ? r : 0;
    for (k[0] = c[0] - r; k[0] <= c[0] + r; k[0]++)
      for (k[1] = c[1] - ry; k[1] <= c[1] + ry; k[1]++)
        for (k[2] = c[2] - rz; k[2] <= c[2] + rz; k[2]++) {
          if (labs (k[0] - c[0]) < r && labs (k[1] - c[1]) < ry + (D < 2) &&
              labs (k[2] - c[2]) < rz + (D < 3))
            continue;                  /* inside: seen already */
          uint32_t f, l;
          ref_range (R, k, &f, &l);
          for (uint32_t i = f; i < l; i++) {
            const double * b = R->box + 6 * (size_t) R->elem[i];
            double bd = 0;
            for (int d = 0; d < 3; d++) {
              double o = p[d] < b[d] ? b[d] - p[d] :
                p[d] > b[3 + d] ? p[d] - b[3 + d] : 0;
              bd += o * o;
            }
            if (bd >= best2)
              continue;
            const double * e = R->p + (size_t) R->elem[i] *
              (size_t) (R->m + 1) * 3;
            double t[3];
            if (R->m == 1)
              closest_on_segment (p, e, e + 3, t);
            else
              closest_on_triangle (p, e, e + 3, e + 6, t);
            double dd = 0;
            for (int d = 0; d < 3; d++)
              dd += (t[d] - p[d]) * (t[d] - p[d]);
            if (dd < best2)
              best2 = dd, memcpy (bq, t, sizeof (bq));
          }
        }
    double out = HUGE_VAL;             /* from p to outside the cells seen */
    for (int d = 0; d < D; d++) {
      double lo = R->lo[d] + (double) (c[d] - r) * R->h;
      double hi = R->lo[d] + (double) (c[d] + r + 1) * R->h;
      out = fmin (out, fmin (p[d] - lo, hi - p[d]));
    }
    if ((out > 0 && best2 <= out * out) || r >= rmax)
      break;
  }
  for (int d = 0; d < D; d++)
    q[d] = bq[d];
  return 0;
}

long hm_project (Hmesh * M, const HmRef * R, const unsigned char * keep)
{
  if (!R || !R->n)
    return 0;
  long moved = 0;
  hm_foreach (M, 0, v) {
    if ((keep && keep[v]) || hm_domain_faces (M, 0, v))
      continue;                        /* kept, or on the box's faces */
    double x[D], q[D];
    for (int d = 0; d < D; d++)
      x[d] = M->x[d][v];
    hm_ref_closest (R, x, q);
    int same = 1;
    for (int d = 0; d < D; d++)
      same &= q[d] == x[d];
    if (!same && hm_vertex_move (M, v, q) == 0)
      moved++;
  }
  return moved;
}

/* the projection that keeps the volume: each point that has a gradient
   projected, its exact change recorded; each change shared out equally
   to the point and its neighbours that have a gradient; each gives back
   its shares along its gradient. The volume given back that a refusal
   left, into *unbalanced */
static long project_keep_volume (Hmesh * M, const HmRef * R, double * unb)
{
  if (!R || !R->n || !encloses (M))
    return 0;
  uint32_t end = hm_end (M, 0);
  double * dv = calloc (end ? end : 1, sizeof (double));
  double * share = calloc (end ? end : 1, sizeof (double));
  if (!dv || !share) {
    fprintf (stderr, "hmesh-remesh: out of memory\n");
    abort ();
  }
  long moved = 0;
  hm_foreach (M, 0, v) {
    double g[3], x[3], xd[D], q[D];
    if (hm_domain_faces (M, 0, v) || hm_volume_gradient (M, v, g))
      continue;
    point_of (M, v, x);
    for (int d = 0; d < D; d++)
      xd[d] = x[d];
    hm_ref_closest (R, xd, q);
    double dx[3] = { 0, 0, 0 };
    for (int d = 0; d < D; d++)
      dx[d] = q[d] - x[d];
    if ((dx[0] != 0 || dx[1] != 0 || dx[2] != 0) &&
        hm_vertex_move (M, v, q) == 0) {
      dv[v] = dot3 (g, dx);            /* exact: linear in one point */
      moved++;
    }
  }
  /* the shares: to v and its neighbours with a gradient */
  Ids E = { NULL, 0, 0 }, N = { NULL, 0, 0 };
  hm_foreach (M, 0, v) {
    if (dv[v] == 0)
      continue;
    edges_at (M, v, &E, &N);
    double g[3];
    uint32_t k = 1;
    for (uint32_t i = 0; i < N.n; i++)
      k += !hm_domain_faces (M, 0, N.v[i]) &&
        !hm_volume_gradient (M, N.v[i], g);
    share[v] += dv[v] / k;
    for (uint32_t i = 0; i < N.n; i++)
      if (!hm_domain_faces (M, 0, N.v[i]) &&
          !hm_volume_gradient (M, N.v[i], g))
        share[N.v[i]] += dv[v] / k;
  }
  free (E.v), free (N.v);
  hm_foreach (M, 0, v)
    if (share[v] != 0 && give_back (M, v, share[v]))
      *unb += share[v];
  free (dv), free (share);
  return moved;
}

/* -------- the loop -------- */

long hm_remesh (Hmesh * M, double L, int iterations, int volume,
                HmRemeshCounts * c)
{
  HmRemeshCounts z = { 0, 0, 0, 0, 0, 0 };
  if (!c)
    c = &z;
  *c = z;
  if (M->dim < 1 || M->dim > 2 || !(L > 0))
    return -1;
  double lmax = 4 * L / 3, lmin = 4 * L / 5;
  HmRef * R = hm_ref_new (M);
  for (int it = 0; it < iterations; it++) {
    c->split += hm_split_long (M, lmax);
    c->collapse += loop (M, 0, lmin, lmax, volume && encloses (M));
    c->flip += flip_sweeps (M, 10, volume && encloses (M));
    c->smooth += hm_smooth (M, 0.5, NULL);
    c->project += volume && encloses (M) ?
      project_keep_volume (M, R, &c->unbalanced) : hm_project (M, R, NULL);
  }
  /* smoothing and projection may have stretched an edge: the bound
     again */
  c->split += hm_split_long (M, lmax);
  hm_ref_free (R);
  long over = 0;
  hm_foreach (M, 1, e)
    over += edge_length (M, e) > lmax;
  return over;
}
