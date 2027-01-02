/*
.. Remeshing, one thread: hm_split (), hm_collapse () and their loops. See
.. hmesh-remesh.h, and doc/remesh.tex.
..
.. Each operation tests everything first, then changes the mesh: read the
.. fields of what goes (a freed id may come back at once), remove from the
.. top down, add through hm_add () (faces found or made), write the fields
.. of every simplex made (a reused id holds stale bytes).
*/

#ifndef _GNU_SOURCE
#define _GNU_SOURCE                /* qsort_r () */
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "hmesh-remesh-impl.h"
#include "libutils/heap.h"
#include "hmesh-utils.h"
#ifdef EULERIAN_LAGRANGIAN               /* a partitioned mesh: rounds */
  #include "tree.h"
  #include "tree-mpi.h"
  #include "hmesh-mpi-impl.h"
  /* each round shown to the program (hmesh-remesh-impl.h), or nothing */
  #ifdef HM_REMESH_TRACE
    #define HM_TRACE(...) hm_remesh_trace (__VA_ARGS__)
  #else
    #define HM_TRACE(...) ((void) 0)
  #endif
#endif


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

/* -------- the mesh about a simplex -------- */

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

/* a list of k-simplices in a canonical order: by their points'
   positions, each sorted, compared in turn. Sums over a point's triangles
   then do not depend on the order of the twin cycles (ids, history), so
   the processes of a partition, each with its own history, get the same
   bits */
typedef struct {                  /* qsort_r ()'s context: no global */
  const Hmesh * M;
  int           k;
} Canon;

static void canon_points (const Canon * C, uint32_t s, double (* q)[3])
{
  for (int i = 0; i <= C->k; i++) {
    double x[3];
    point_of (C->M, hm_vertex (C->M, C->k, s, i), x);
    int j = i;
    while (j > 0 && (q[j - 1][0] > x[0] || (q[j - 1][0] == x[0] &&
           (q[j - 1][1] > x[1] || (q[j - 1][1] == x[1] &&
            q[j - 1][2] > x[2]))))) {
      memcpy (q[j], q[j - 1], sizeof (q[j]));
      j--;
    }
    memcpy (q[j], x, sizeof (q[j]));
  }
}

static int canon_cmp (const void * a, const void * b, void * ctx)
{
  const Canon * C = ctx;
  double qa[4][3], qb[4][3];
  canon_points (C, *(const uint32_t *) a, qa);
  canon_points (C, *(const uint32_t *) b, qb);
  for (int i = 0; i <= C->k; i++)
    for (int d = 0; d < 3; d++)
      if (qa[i][d] != qb[i][d])
        return qa[i][d] < qb[i][d] ? -1 : 1;
  return 0;
}

/* glibc's qsort () is its qsort_r (): the same order, ties included */
static void canonical (const Hmesh * M, int k, Ids * T)
{
  if (T->n < 2)
    return;
  Canon C = { M, k };
  qsort_r (T->v, T->n, sizeof (uint32_t), canon_cmp, &C);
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

/* the split of e at the point p, the tests passed (or a peer's split
   replayed on the triangles on e held here): p's fields between a and b,
   the triangles on e (or e alone) replaced by two each, the halves of e
   copying e, the edges (p, c) zeros */
static void split_apply (Hmesh * M, uint32_t e, uint32_t p)
{
  uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
  double xa[3], xb[3], xp[3];
  point_of (M, a, xa), point_of (M, b, xb), point_of (M, p, xp);
  Ids T = { NULL, 0, 0 };
  triangles_on (M, e, &T);
  uint32_t (* tri)[3] = grow (NULL, T.n + 1, sizeof (*tri));
  for (uint32_t i = 0; i < T.n; i++)
    for (int j = 0; j < 3; j++)
      tri[i][j] = hm_vertex (M, 2, T.v[i], j);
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
}

/* the split tested, then made. cells: the new edges must fit their cells
   (hm_split ()); not in the loops, whose splits are what brings long edges
   back within their cells: a median may be longer than its cell until the
   next splits (doc/remesh.tex, "The cell check") */
static uint32_t split_core (Hmesh * M, uint32_t e, const double * x,
                            int cells)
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
  int ok = !cells || (fits (M, xa, xp) && fits (M, xp, xb));
  for (uint32_t i = 0; i < T.n && ok; i++) {
    double q[3][3], nb[3], n1[3], n2[3], xc[3] = { 0, 0, 0 };
    for (int j = 0; j < 3; j++) {
      tri[i][j] = hm_vertex (M, 2, T.v[i], j);
      point_of (M, tri[i][j], q[j]);
      if (tri[i][j] != a && tri[i][j] != b)
        memcpy (xc, q[j], sizeof (xc));
    }
    normal3 (q[0], q[1], q[2], nb);
    double c1[3][3], c2[3][3];             /* b -> p, a -> p */
    for (int j = 0; j < 3; j++)
      for (int d = 0; d < 3; d++) {
        c1[j][d] = tri[i][j] == b ? xp[d] : q[j][d];
        c2[j][d] = tri[i][j] == a ? xp[d] : q[j][d];
      }
    normal3 (c1[0], c1[1], c1[2], n1);
    normal3 (c2[0], c2[1], c2[2], n2);
    ok = !turns (nb, n1) && !turns (nb, n2) &&
      (!cells || fits (M, xp, xc));
  }
  if (!ok) {
    free (T.v), free (tri);
    return HM_NONE;
  }

  free (T.v), free (tri);
  uint32_t p = hm_vertex_add (M, pd);
  if (p == HM_NONE)
    return HM_NONE;
#ifdef EULERIAN_LAGRANGIAN
  /* hm_add () tests every edge of a triangle, those already there too:
     another long edge of it, split later, must not refuse it */
  int check = M->no_edge_check;
  M->no_edge_check = 1;
#endif
  split_apply (M, e, p);
#ifdef EULERIAN_LAGRANGIAN
  M->no_edge_check = check;
#endif
  return p;
}

/* one process's split: on a partitioned mesh only through the rounds of
   hm_split_long (), which tell every owner */
uint32_t hm_split (Hmesh * M, uint32_t e, const double * x)
{
#ifdef EULERIAN_LAGRANGIAN
  if (M->part)
    return HM_NONE;
#endif
  return split_core (M, e, x, 1);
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

/* a point of the boundary (an edge at it with one triangle, or a curve's
   end), and the faces of the box it is on: HM_WALL_IN inside, HM_WALL_NO at
   a junction, or where a boundary edge at it lies on no face */
enum { HM_WALL_NO = -1, HM_WALL_IN = 0 };

static int wall_faces (const Hmesh * M, uint32_t v)
{
  if (inside_point (M, v))
    return HM_WALL_IN;
  int faces = hm_domain_faces (M, 0, v);
  if (!faces)
    return HM_WALL_NO;
  Ids E = { NULL, 0, 0 }, T = { NULL, 0, 0 };
  edges_at (M, v, &E, NULL);
  if (M->dim == 1 && E.n != 1)
    faces = HM_WALL_NO;
  for (uint32_t i = 0; faces > 0 && M->dim == 2 && i < E.n; i++) {
    triangles_on (M, E.v[i], &T);
    if (T.n != 2 && (T.n != 1 || !hm_domain_faces (M, 1, E.v[i])))
      faces = HM_WALL_NO;
  }
  free (E.v), free (T.v);
  return faces;
}

/* where a collapse of e = (a, b) may go (doc/hmesh.tex, "At the walls"):
   CO_INSIDE a and b inside, CO_ONTO one of them on the box's faces, CO_ALONG
   both, e a boundary edge; CO_REFUSED. x0: the midpoint, or the point of
   the walls it goes to; *faces those it is to stay on */
typedef enum { CO_REFUSED, CO_INSIDE, CO_ONTO, CO_ALONG } Collapse;

static Collapse collapse_kind (const Hmesh * M, uint32_t e, uint32_t a,
                               uint32_t b, double * x0, int * faces)
{
  double xa[3], xb[3];
  point_of (M, a, xa), point_of (M, b, xb);
  for (int d = 0; d < 3; d++)
    x0[d] = 0.5 * (xa[d] + xb[d]);
  *faces = 0;
  int fa = wall_faces (M, a), fb = wall_faces (M, b);
  if (fa == HM_WALL_NO || fb == HM_WALL_NO)
    return CO_REFUSED;
  if (!fa && !fb)
    return CO_INSIDE;
  *faces = fa | fb;
  if (fa != fb) {
    if (*faces != fa && *faces != fb)
      return CO_REFUSED;               /* it would leave a face */
    memcpy (x0, *faces == fa ? xa : xb, sizeof (xa));
  }
  if (!fa || !fb)
    return CO_ONTO;
  if (M->dim == 1)
    return CO_REFUSED;                 /* the curve would vanish */
  Ids T = { NULL, 0, 0 };
  triangles_on (M, e, &T);
  int along = T.n == 1;
  free (T.v);
  return along ? CO_ALONG : CO_REFUSED;
}

/* x0 alone: with neither end on a face, the midpoint, whatever they are */
static void collapse_to (const Hmesh * M, uint32_t e, double * x0)
{
  uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
  int faces;
  if (hm_domain_faces (M, 0, a) || hm_domain_faces (M, 0, b)) {
    collapse_kind (M, e, a, b, x0, &faces);
    return;
  }
  double xa[3], xb[3];
  point_of (M, a, xa), point_of (M, b, xb);
  for (int d = 0; d < 3; d++)
    x0[d] = 0.5 * (xa[d] + xb[d]);
}

/* x on the box's faces, exactly */
static int on_faces (const Hmesh * M, const double * x, int faces)
{
  for (int d = 0; d < D; d++)
    if (((faces >> (2 * d)) & 1 && x[d] != M->origin[d]) ||
        ((faces >> (2 * d + 1)) & 1 && x[d] != M->origin[d] + M->size))
      return 0;
  return 1;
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
  double x0[3];
  int faces;
  Collapse kind = collapse_kind (M, e, a, b, x0, &faces);
  uint32_t nt = kind == CO_ALONG ? 1 : 2;   /* the triangles on e */
  ok = kind != CO_REFUSED && on_faces (M, xx, faces);
  uint32_t opp[2] = { HM_NONE, HM_NONE };
  if (ok && M->dim == 2) {
    triangles_on (M, e, &T);
    ok = T.n == nt;
    for (uint32_t i = 0; ok && i < nt; i++)
      opp[i] = third (M, T.v[i], a, b);
    ok = ok && opp[0] != opp[1];
    /* the link condition: the common neighbours are c and d (c alone for
       a boundary edge) */
    uint32_t common = 0;
    for (uint32_t i = 0; ok && i < Na.n; i++)
      if (Na.v[i] != b && ids_has (&Nb, Na.v[i])) {
        common++;
        ok = Na.v[i] == opp[0] || Na.v[i] == opp[1];
      }
    ok = ok && common == nt;
    /* c and d keep three edges, a three; at a wall a two, and c and d two
       on the boundary */
    Ids Ec = { NULL, 0, 0 };
    for (uint32_t i = 0; ok && i < nt; i++) {
      edges_at (M, opp[i], &Ec, NULL);
      ok = Ec.n >= (kind == CO_INSIDE || inside_point (M, opp[i]) ? 4 : 3);
    }
    free (Ec.v);
    ok = ok && Ea.n + Eb.n >= 2 + nt + (kind == CO_INSIDE ? 3 : 2);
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
          normal3 (q[0], q[1], q[2], nb);
          normal3 (r[0], r[1], r[2], na);
          ok = !turns (nb, na);
        }
      }
    }
  }
  if (ok && M->dim == 1) {
    /* at a curve's end there is no u, or no w */
    uint32_t u = Nb.n < 2 ? HM_NONE : Nb.v[0] == a ? Nb.v[1] : Nb.v[0];
    uint32_t w = Na.n < 2 ? HM_NONE : Na.v[0] == b ? Na.v[1] : Na.v[0];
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
      ok = (lmax <= 0 || dist3 (xx, xu) <= lmax) && fits (M, xx, xu);
    }
  }
  free (Ea.v), free (Na.v), free (Eb.v), free (Nb.v), free (T.v),
    free (Ta.v), free (Tb.v);
  return ok;
}

/* the collapse of b onto a as a map of simplices, b -> a: the tops at b
   on a removed, every other top and edge at b made again on a with its
   fields ((a, u) there already keeps its own), b removed, a moved to x
   with the point fields fp. It acts on each simplex alone, so it can be
   replayed on the part of the stars a process holds (doc/remesh.tex,
   "replay"): replay set, the move and the new edges are not checked
   against the cells, and an edge (a, u) made here for one of the nkeep
   points keep[] takes the fields keepf of the decider's (a, u). The
   simplices that could not be made: 0 */
static int collapse_map (Hmesh * M, uint32_t a, uint32_t b, const double * x,
                         const unsigned char * fp, const uint32_t * keep,
                         uint32_t nkeep, const unsigned char * keepf,
                         int replay)
{
  int bad = 0;
  Ids Tb = { NULL, 0, 0 }, Eb = { NULL, 0, 0 }, Nb = { NULL, 0, 0 };
  if (M->dim == 2)
    triangles_at (M, b, &Tb);
  edges_at (M, b, &Eb, &Nb);
  size_t b1 = field_bytes (M, 1), b2 = field_bytes (M, 2);
  uint32_t (* tri)[3] = grow (NULL, Tb.n, sizeof (*tri));
  uint32_t (* edg)[2] = grow (NULL, Eb.n, sizeof (*edg));
  unsigned char * ft = grow (NULL, (size_t) Tb.n * b2 + 1, 1);
  unsigned char * fe = grow (NULL, (size_t) Eb.n * b1 + 1, 1);
  uint32_t nt = 0, ne = 0;
  for (uint32_t i = 0; i < Tb.n; i++) {
    uint32_t t = Tb.v[i];
    int on = 0;
    for (int j = 0; j < 3; j++)
      on |= hm_vertex (M, 2, t, j) == a;
    if (on)
      continue;                        /* on e: removed */
    for (int j = 0; j < 3; j++) {
      uint32_t v = hm_vertex (M, 2, t, j);
      tri[nt][j] = v == b ? a : v;
    }
    fields_get (M, 2, t, ft + (size_t) nt++ * b2);
  }
  for (uint32_t i = 0; i < Eb.n; i++) {
    uint32_t v0 = hm_vertex (M, 1, Eb.v[i], 0),
      v1 = hm_vertex (M, 1, Eb.v[i], 1);
    if (v0 == a || v1 == a)
      continue;                        /* e */
    edg[ne][0] = v0 == b ? a : v0, edg[ne][1] = v1 == b ? a : v1;
    fields_get (M, 1, Eb.v[i], fe + (size_t) ne++ * b1);
  }

  /* remove from the top: the triangles at b, the edges at b, b */
  for (uint32_t i = 0; i < Tb.n; i++)
    hm_remove (M, 2, Tb.v[i]);
  for (uint32_t i = 0; i < Eb.n; i++)
    hm_remove (M, 1, Eb.v[i]);
  hm_remove (M, 0, b);
#ifdef EULERIAN_LAGRANGIAN
  int check = M->no_edge_check;
#endif
  if (replay) {                       /* the decider checked it */
    for (int d = 0; d < D; d++)
      M->x[d][a] = x[d];
    hm_touch (M);
#ifdef EULERIAN_LAGRANGIAN
    M->no_edge_check = 1;
#endif
  }
  else if (hm_vertex_move (M, a, x)) {   /* tested before: not expected */
    fprintf (stderr, "hmesh-remesh: a collapse's point refused its move\n");
    abort ();
  }
  fields_put (M, 0, a, fp);
  M->colour[a] = HM_NO_COLOUR;        /* merged: coloured again, as a new
                                         point (hm_smooth_project ()) */

  /* add again on a: the edges first (their fields), then the triangles */
  for (uint32_t i = 0; i < ne; i++) {
    uint32_t s = hm_find (M, 1, edg[i]);
    if (s != HM_NONE)
      continue;                        /* (a, c), (a, d): their own */
    s = hm_add (M, 1, edg[i]);
    if (s == HM_NONE) {
      if (!replay)
        must (s);
      bad++;
      continue;
    }
    const unsigned char * f = fe + (size_t) i * b1;
    uint32_t u = edg[i][0] == a ? edg[i][1] : edg[i][0];
    for (uint32_t j = 0; j < nkeep; j++)
      if (keep[j] == u)
        f = keepf + (size_t) j * b1;   /* (a, u) not here: the decider's */
    fields_put (M, 1, s, f);
  }
  for (uint32_t i = 0; i < nt; i++) {
    uint32_t s = hm_add (M, 2, tri[i]);
    if (s == HM_NONE) {
      if (!replay)
        must (s);
      bad++;
      continue;
    }
    fields_put (M, 2, s, ft + (size_t) i * b2);
  }
#ifdef EULERIAN_LAGRANGIAN
  M->no_edge_check = check;
#endif
  free (Tb.v), free (Eb.v), free (Nb.v);
  free (tri), free (edg), free (ft), free (fe);
  return bad;
}

static uint32_t collapse_core (Hmesh * M, uint32_t e, const double * x,
                               double lmax)
{
  if (M->dim < 1 || M->dim > 2 || !hm_alive (M, 1, e))
    return HM_NONE;
  uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
  double xa[3], xb[3], xx[3];
  point_of (M, a, xa), point_of (M, b, xb);
  if (!x)
    collapse_to (M, e, xx);
  for (int d = 0; d < 3; d++)
    xx[d] = d >= D ? 0. : x ? x[d] : xx[d];
  double pd[D];
  for (int d = 0; d < D; d++)
    pd[d] = xx[d];
  if (!hm_inside (M, pd) || !collapse_allowed (M, e, a, b, xx, lmax))
    return HM_NONE;
  unsigned char * fp = grow (NULL, field_bytes (M, 0), 1);
  point_fields_between (M, a, b, param (xa, xb, xx), fp);
  collapse_map (M, a, b, pd, fp, NULL, 0, NULL, 0);
  free (fp);
  return a;
}

/* one process's collapse: on a partitioned mesh only through the rounds
   of hm_collapse_short (), which tell every owner */
uint32_t hm_collapse (Hmesh * M, uint32_t e, const double * x, double lmax)
{
#ifdef EULERIAN_LAGRANGIAN
  if (M->part)
    return HM_NONE;
#endif
  return collapse_core (M, e, x, lmax);
}

/* -------- the loops -------- */

/* the heap (libutils/heap.h: the smallest key first, ties by id): a push
   refused for want of memory stops the program, as grow () does */
static void push (Heap * H, double key, uint32_t e)
{
  if (heap_push (H, key, e)) {
    fprintf (stderr, "hmesh-remesh: out of memory\n");
    abort ();
  }
}

static double edge_length (const Hmesh * M, uint32_t e)
{
  double a[3], b[3];
  point_of (M, hm_vertex (M, 1, e, 0), a);
  point_of (M, hm_vertex (M, 1, e, 1), b);
  return dist3 (a, b);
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
      push (H, s * l, E.v[i]);
  }
  free (E.v);
}

/* splits (s = -1: the longest first, l > lmax) or collapses (s = 1: the
   shortest first, l < lmin). The heap is lazy: nothing leaves it but by a
   pop, and a popped edge that is dead, or whose length is not its key, is
   dropped (an edge changes length only when a split or collapse made or
   moved one of its points, and push_edges_at () pushed it then with its
   new length). A refused edge is marked with its length, by its id (ids
   are reused: a new edge there has another length, or is tested again):
   not tried again */
static long loop (Hmesh * M, int split, double bound, double lmax,
                  int volume)
{
  if (M->dim < 1 || M->dim > 2 || !(bound > 0))
    return 0;
  double s = split ? -1 : 1;
  Heap H = HEAP_EMPTY;
  hm_foreach (M, 1, e) {
    double l = edge_length (M, e);
    if (s * l < s * bound)
      push (&H, s * l, e);
  }
  double * refused = NULL;              /* by edge id, NaN: not refused */
  uint32_t rcap = 0;
  long made = 0;
  double key;
  uint32_t e;
  while (heap_pop (&H, &key, &e) == 0) {
    if (!hm_alive (M, 1, e))
      continue;
    double l = edge_length (M, e);
    if (s * l != key)                   /* changed since: pushed again then */
      continue;
    if (e < rcap && refused[e] == l)
      continue;
    uint32_t v;
    if (split)
      v = split_core (M, e, NULL, 0);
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
  heap_free (&H);
  free (refused);
  return made;
}

#ifdef EULERIAN_LAGRANGIAN
static long part_split_long (HmPart * P, double lmax);
#endif

long hm_split_long (Hmesh * M, double lmax)
{
#ifdef EULERIAN_LAGRANGIAN
  if (M->part)
    return part_split_long (M->part, lmax);
#endif
  return loop (M, 1, lmax, 0, 0);
}

#ifdef EULERIAN_LAGRANGIAN
static long part_collapse_short (HmPart * P, double lmin, double lmax,
                                 int volume);
#endif

long hm_collapse_short (Hmesh * M, double lmin, double lmax)
{
#ifdef EULERIAN_LAGRANGIAN
  if (M->part)
    return part_collapse_short (M->part, lmin, lmax, 0);
#endif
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
    normal3 (xp, xq, xc, n1), normal3 (xq, xp, xd, n2);
    double l1 = norm3 (n1), l2 = norm3 (n2);
    /* nearly flat: the quad's two normals within HM_FLIP_PLANAR */
    ok = l1 > 0 && l2 > 0 && n1[0]*n2[0] + n1[1]*n2[1] + n1[2]*n2[2] >=
      HM_FLIP_PLANAR * l1 * l2;
    if (ok) {
      for (int k = 0; k < 3; k++)
        ns[k] = n1[k] / l1 + n2[k] / l2;
      normal3 (xp, xd, xc, m1), normal3 (xq, xc, xd, m2);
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
#ifdef EULERIAN_LAGRANGIAN
  if (M->part)
    return HM_NONE;                       /* not yet on a partitioned mesh */
#endif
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

#ifdef EULERIAN_LAGRANGIAN
static long part_flip_valence (HmPart * P, int sweeps, int owe,
                               double * unb);
#endif

long hm_flip_valence (Hmesh * M, int sweeps)
{
#ifdef EULERIAN_LAGRANGIAN
  if (M->part)
    return part_flip_valence (M->part, sweeps, -1, NULL);
#endif
  return flip_sweeps (M, sweeps, 0);
}

/* -------- the volume -------- */

/* a surface in 3D or a curve in 2D: what encloses a volume (an area) */
static int encloses (const Hmesh * M)
{
  return M->dim == D - 1 && (M->dim == 1 || M->dim == 2);
}

/* g_v of a surface's point from its triangles T, in the canonical order
   (the sum's order: the bits do not depend on the ids) */
static void star_gradient (const Hmesh * M, uint32_t v, const Ids * T,
                           double * g)
{
  double x[3];
  point_of (M, v, x);
  for (int d = 0; d < 3; d++)
    g[d] = 0;
  for (uint32_t i = 0; i < T->n; i++) {
    uint32_t t[3];
    for (int j = 0; j < 3; j++)
      t[j] = hm_vertex (M, 2, T->v[i], j);
    int k = t[0] == v ? 0 : t[1] == v ? 1 : 2;
    double a[3], b[3], n[3], o[3] = { 0, 0, 0 };
    point_of (M, t[(k + 1) % 3], a), point_of (M, t[(k + 2) % 3], b);
    for (int d = 0; d < 3; d++)
      a[d] -= x[d], b[d] -= x[d];
    normal3 (o, a, b, n);              /* (a - x) x (b - x) */
    for (int d = 0; d < 3; d++)
      g[d] += n[d] / 6;
  }
}

int hm_volume_gradient (const Hmesh * M, uint32_t v, double * g)
{
  for (int d = 0; d < 3; d++)
    g[d] = 0;
  if (!encloses (M) || !hm_alive (M, 0, v))
    return -1;
  if (M->dim == 2) {
    if (point_kind (M, v))
      return -1;                       /* its star not closed */
    Ids T = { NULL, 0, 0 };
    triangles_at (M, v, &T);
    canonical (M, 2, &T);
    star_gradient (M, v, &T, g);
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

/* where v goes to change the volume by -dv along its gradient, into y:
   -1 if v has no gradient or a triangle at v would turn */
static int give_back_target (const Hmesh * M, uint32_t v, double dv,
                             double * y)
{
  double g[3], x[3];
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
      normal3 (q[0], q[1], q[2], nb), normal3 (r[0], r[1], r[2], na);
      ok = !turns (nb, na);
    }
    free (T.v);
    if (!ok)
      return -1;
  }
  return 0;
}

/* v moved along its gradient so that the volume changes by -dv: exact,
   the volume being linear in one point. -1 (nothing moved) if v has no
   gradient, a triangle at v would turn, or the move is refused */
static int give_back (Hmesh * M, uint32_t v, double dv)
{
  double y[3];
  if (give_back_target (M, v, dv, y))
    return -1;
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
  double mid[3], N[3] = { 0, 0, 0 }, dv0 = 0;
  int faces;
  /* at a wall mid is on it: what closes the surface there adds nothing */
  Collapse kind = collapse_kind (M, e, a, b, mid, &faces);
  if (kind == CO_REFUSED)
    return -1;
  /* the change of the volume, linear in the point y (from mid): dv0 at
     y = 0, its gradient N; every position taken from mid */
  if (M->dim == 2) {
    Ids Ta = { NULL, 0, 0 }, Tb = { NULL, 0, 0 }, Te = { NULL, 0, 0 },
      U = { NULL, 0, 0 };
    triangles_at (M, a, &Ta), triangles_at (M, b, &Tb);
    triangles_on (M, e, &Te);
    for (uint32_t i = 0; i < Ta.n; i++)
      ids_push_new (&U, Ta.v[i]);
    for (uint32_t i = 0; i < Tb.n; i++)
      ids_push_new (&U, Tb.v[i]);
    canonical (M, 2, &U);              /* the sums' order: not the ids' */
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
      normal3 (o0, q[1], q[2], n);         /* det [q0, q1, q2] = q0 . n */
      dv0 -= dot3 (q[0], n) / 6;
      if (ids_has (&Te, U.v[i]))
        continue;                      /* gone with e */
      int k = t[0] == a || t[0] == b ? 0 : t[1] == a || t[1] == b ? 1 : 2;
      double o[3] = { 0, 0, 0 };
      normal3 (o, q[(k + 1) % 3], q[(k + 2) % 3], n);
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
    if (U.n != (kind == CO_ONTO ? 2 : 3)) {
      free (E.v), free (U.v);
      return -1;
    }
    canonical (M, 1, &U);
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
  for (int d = 0; d < D; d++)          /* it slides along its walls */
    if ((faces >> (2 * d)) & 3)
      N[d] = 0;
  double nn = dot3 (N, N);
  if (faces) {
    double xa[3], xb[3];
    point_of (M, a, xa), point_of (M, b, xb);
    if (dv0 == 0)
      nn = 1;                          /* mid as it is */
    else if (!(fabs (dv0) <= 0.5 * dist3 (xa, xb) * sqrt (nn)))
      return -1;                       /* too far */
  }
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
      normal3 (o0, tri[2 * s2 + k][1], tri[2 * s2 + k][2], n);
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

/* v's target, a Jacobi step from the positions as they are: to, and 1 if
   it may move (no triangle at it turns); T, E, N scratch */
static int smooth_target (const Hmesh * M, uint32_t v, double lambda,
                          double * to, Ids * T, Ids * E, Ids * N)
{
  double x[3], g[3] = { 0, 0, 0 }, dx[3];
  point_of (M, v, x);
  T->n = 0;
  if (M->dim == 1) {
    edges_at (M, v, E, N);
    if (E->n != 2)
      return 0;
    double u[3], w[3], t[3], l = 0, s = 0;
    point_of (M, N->v[0], u), point_of (M, N->v[1], w);
    for (int d = 0; d < 3; d++)
      t[d] = w[d] - u[d], l += t[d]*t[d], g[d] = 0.5 * (u[d] + w[d]);
    if (!(l > 0))
      return 0;
    for (int d = 0; d < 3; d++)
      s += (g[d] - x[d]) * t[d];
    for (int d = 0; d < 3; d++)
      dx[d] = s / l * t[d];
  }
  else {
    if (point_kind (M, v))
      return 0;
    triangles_at (M, v, T);
    canonical (M, 2, T);
    double ns[3] = { 0, 0, 0 }, area = 0;
    for (uint32_t i = 0; i < T->n; i++) {
      double q[3][3], n[3];
      for (int j = 0; j < 3; j++)
        point_of (M, hm_vertex (M, 2, T->v[i], j), q[j]);
      normal3 (q[0], q[1], q[2], n);
      double a = 0.5 * norm3 (n);
      for (int d = 0; d < 3; d++) {
        ns[d] += n[d];
        g[d] += a * (q[0][d] + q[1][d] + q[2][d]) / 3;
      }
      area += a;
    }
    double ln = norm3 (ns);
    if (!(area > 0) || !(ln > 0))
      return 0;
    double s = 0;
    for (int d = 0; d < 3; d++)
      g[d] /= area, ns[d] /= ln, dx[d] = g[d] - x[d], s += dx[d] * ns[d];
    for (int d = 0; d < 3; d++)
      dx[d] -= s * ns[d];
  }
  for (int d = 0; d < 3; d++)
    to[d] = x[d] + lambda * dx[d];
  /* no triangle at v turns, the others where they are */
  int ok = 1;
  for (uint32_t i = 0; M->dim == 2 && i < T->n && ok; i++) {
    double q[3][3], r[3][3], nb[3], na[3];
    for (int j = 0; j < 3; j++) {
      uint32_t u = hm_vertex (M, 2, T->v[i], j);
      point_of (M, u, q[j]);
      memcpy (r[j], u == v ? to : q[j], sizeof (r[j]));
    }
    normal3 (q[0], q[1], q[2], nb), normal3 (r[0], r[1], r[2], na);
    ok = !turns (nb, na);
  }
  return ok;
}

/* the stars of the targets, kept for the moves (S3): v's triangles in
   the canonical order of the targets' time, all.v[first[v] ...
   first[v] + count[v] - 1]; a call changes no topology and frees no id
   before its refresh, so they stay v's star */
typedef struct {
  uint32_t * first, * count;
  Ids all;
} Stars;

static Stars stars_new (uint32_t end)
{
  Stars S = { calloc (end ? end : 1, sizeof (uint32_t)),
              calloc (end ? end : 1, sizeof (uint32_t)), { NULL, 0, 0 } };
  if (!S.first || !S.count) {
    fprintf (stderr, "hmesh-remesh: out of memory\n");
    abort ();
  }
  return S;
}

static void stars_free (Stars * S)
{
  free (S->first), free (S->count), free (S->all.v);
}

/*
.. Every smoothing target from the old points (Jacobi), on threads: the
.. ids cut into one range a thread, each with its own lists; the stars
.. joined in the order of the ranges, which is the order of the ids, as on
.. one thread: the same bits on any number. Only the points owned (o0[v]
.. == me; o0 NULL: all) and not kept. smooth_target () reads the mesh
.. only.
*/
static void smooth_targets (const Hmesh * M, double lambda,
                            const unsigned char * keep, const int32_t * o0,
                            int me, double (* to)[3], unsigned char * go,
                            Stars * S)
{
  uint32_t end = hm_end (M, 0);
  Ids * all = grab ((size_t) hm_threads (), sizeof (Ids));
  int team = 1;
  HM_PRAGMA (omp parallel)
  {
    int t = hm_thread (), nt = hm_team ();
    if (t == 0)
      team = nt;
    uint32_t a = (uint32_t) ((uint64_t) end * (uint64_t) t / (uint64_t) nt),
      b = (uint32_t) ((uint64_t) end * (uint64_t) (t + 1) / (uint64_t) nt);
    Ids T = { NULL, 0, 0 }, E = { NULL, 0, 0 }, N = { NULL, 0, 0 };
    for (uint32_t v = a; v < b; v++) {
      if (!hm_alive (M, 0, v) || (o0 && o0[v] != me) || (keep && keep[v]))
        continue;
      go[v] = (unsigned char) smooth_target (M, v, lambda, to[v], &T, &E,
                                             &N);
      if (go[v]) {                     /* the star, into this range's */
        S->first[v] = all[t].n, S->count[v] = T.n;
        for (uint32_t i = 0; i < T.n; i++)
          ids_push (&all[t], T.v[i]);
      }
    }
    free (T.v), free (E.v), free (N.v);
  }
  for (int t = 0; t < team; t++) {
    uint32_t a = (uint32_t) ((uint64_t) end * (uint64_t) t / (uint64_t) team),
      b = (uint32_t) ((uint64_t) end * (uint64_t) (t + 1) / (uint64_t) team);
    uint32_t at = S->all.n;
    for (uint32_t v = a; v < b; v++)
      if (go[v])
        S->first[v] += at;
    for (uint32_t i = 0; i < all[t].n; i++)
      ids_push (&S->all, all[t].v[i]);
    free (all[t].v);
  }
  free (all);
}

/* the target taken again just before the move, on the mesh as it is
   then: what encloses a volume, in the plane of the volume's gradient
   at that moment (its neighbours moved before it), so the move changes
   the volume by nothing, exactly; 0, or -1 if a triangle would then
   turn */
static int smooth_adjust (Hmesh * M, uint32_t v, double * to,
                          const void * stars)
{
  double g[3], x[3];
  const Stars * S = stars;
  Ids Tv = { NULL, 0, 0 };              /* the star: kept, or gathered */
  int own = 0;
  if (!encloses (M) || !hm_alive (M, 0, v))
    return 0;
  if (M->dim == 2) {
    if (S && S->count[v]) {
      Tv.v = S->all.v + S->first[v], Tv.n = S->count[v];
    }
    else {
      if (point_kind (M, v))
        return 0;
      triangles_at (M, v, &Tv);
      canonical (M, 2, &Tv);
      own = 1;
    }
    star_gradient (M, v, &Tv, g);
  }
  else if (hm_volume_gradient (M, v, g))
    return 0;
  point_of (M, v, x);
  double dx[3], gg = dot3 (g, g);
  for (int d = 0; d < 3; d++)
    dx[d] = to[d] - x[d];
  double s = gg > 0 ? dot3 (dx, g) / gg : 0;
  for (int d = 0; d < 3; d++)
    to[d] = x[d] + dx[d] - s * g[d];
  if (M->dim != 2)
    return 0;
  int ok = 1;                           /* the turns again, as it is now */
  for (uint32_t i = 0; i < Tv.n && ok; i++) {
    double q[3][3], r[3][3], nb[3], na[3];
    for (int j = 0; j < 3; j++) {
      uint32_t u = hm_vertex (M, 2, Tv.v[i], j);
      point_of (M, u, q[j]);
      memcpy (r[j], u == v ? to : q[j], sizeof (r[j]));
    }
    normal3 (q[0], q[1], q[2], nb), normal3 (r[0], r[1], r[2], na);
    ok = !turns (nb, na);
  }
  if (own)
    free (Tv.v);
  return ok ? 0 : -1;
}

#ifdef EULERIAN_LAGRANGIAN
static long part_smooth (HmPart * P, double lambda,
                         const unsigned char * keep);
static long part_project (HmPart * P, HmTarget T,
                          const unsigned char * keep, long * off);
static long part_smooth_project (HmPart * P, double lambda, HmTarget T,
                                 const unsigned char * keep,
                                 long * projected);
#endif

long hm_smooth (Hmesh * M, double lambda, const unsigned char * keep)
{
#ifdef EULERIAN_LAGRANGIAN
  if (M->part)
    return part_smooth (M->part, lambda, keep);
#endif
  if (M->dim < 1 || M->dim > 2)
    return 0;
  uint32_t end = hm_end (M, 0);
  double (* to)[3] = grow (NULL, end, sizeof (*to));
  unsigned char * go = calloc (end ? end : 1, 1);
  if (!go) {
    fprintf (stderr, "hmesh-remesh: out of memory\n");
    abort ();
  }
  Ids E = { NULL, 0, 0 }, N = { NULL, 0, 0 };
  Stars S = stars_new (end);
  smooth_targets (M, lambda, keep, NULL, 0, to, go, &S);
  /* in the order of the ids: a move the box or the cells refuse is not
     made. The adjustment only where a neighbour moved since the targets
     (stirred): else the star is the one of the target, which is in the
     plane of g_v already and passed the turns */
  unsigned char * stirred = calloc (end ? end : 1, 1);
  long moved = 0;
  hm_foreach (M, 0, v) {
    if (!go[v])
      continue;
    int dirty = 0;
    edges_at (M, v, &E, &N);
    for (uint32_t j = 0; j < N.n && !dirty; j++)
      dirty = stirred[N.v[j]];
    if (!dirty || !smooth_adjust (M, v, to[v], &S)) {
      double pd[D];
      for (int d = 0; d < D; d++)
        pd[d] = to[v][d];
      if (hm_vertex_move (M, v, pd) == 0)
        moved++, stirred[v] = 1;
    }
  }
  free (to), free (go), free (E.v), free (N.v), free (stirred);
  stars_free (&S);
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
    double e1 = dist3 (p, q1), e2 = dist3 (p, q2), e3 = dist3 (p, q3);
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
            if (bd > best2)           /* a tie is looked at: below */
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
            /* the nearest; of two as near, the one of the smaller
               position, so that the order the elements are seen in
               (the bins, the reference's own) does not matter */
            int closer = dd < best2;
            if (dd == best2)
              for (int d = 0; d < 3; d++)
                if (t[d] != bq[d]) {
                  closer = t[d] < bq[d];
                  break;
                }
            if (closer)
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

/* the closest point of a reference (an HmTarget's of) */
static int ref_target (const void * ctx, const double * x, int faces,
                       double * to)
{
  (void) faces;
  return hm_ref_closest (ctx, x, to);
}

static HmTarget onto_ref (const HmRef * R)
{
  return (HmTarget) { ref_target, R, 0 };
}

long hm_smooth_project (Hmesh * M, double lambda, const HmRef * R,
                        const unsigned char * keep, long * projected)
{
#ifdef EULERIAN_LAGRANGIAN
  if (M->part)
    return part_smooth_project (M->part, lambda, onto_ref (R), keep,
                                projected);
#endif
  long s = hm_smooth (M, lambda, keep), p = hm_project (M, R, keep);
  if (projected)
    *projected = p;
  return s;
}

/* the targets, on threads (a point's target depends on its own position
   only): to[v], and go[v] where it is not where v is, for the points
   owned (o0[v] == me; o0 NULL: all), not kept, on the box's faces only
   if T.walls. The points to move and those with no target, in all */
static long project_targets (const Hmesh * M, HmTarget T,
                             const unsigned char * keep, const int32_t * o0,
                             int me, double (* to)[3], unsigned char * go)
{
  uint32_t end = hm_end (M, 0);
  long want = 0;
  HM_PRAGMA (omp parallel for schedule (dynamic, 256) reduction (+:want))
  for (uint32_t v = 0; v < end; v++) {
    if (!hm_alive (M, 0, v) || (o0 && o0[v] != me) || (keep && keep[v]))
      continue;
    int faces = hm_domain_faces (M, 0, v);
    if (faces && !T.walls)
      continue;
    double x[D], q[D];
    for (int d = 0; d < D; d++)
      x[d] = M->x[d][v];
    if (T.of (T.ctx, x, faces, q)) {
      want++;
      continue;
    }
    int same = 1;
    for (int d = 0; d < 3; d++) {
      to[v][d] = d < D ? q[d] : 0.;
      same &= d >= D || q[d] == x[d];
    }
    go[v] = (unsigned char) !same;
    want += !same;
  }
  return want;
}

long hm_project_to (Hmesh * M, HmTarget T, const unsigned char * keep,
                    long * off)
{
#ifdef EULERIAN_LAGRANGIAN
  if (M->part)
    return part_project (M->part, T, keep, off);
#endif
  /* the targets on threads, then the moves in the order of the ids: a
     move changes no other point's target */
  uint32_t end = hm_end (M, 0);
  double (* to)[3] = grow (NULL, end, sizeof (*to));
  unsigned char * go = grab (end, 1);
  long want = project_targets (M, T, keep, NULL, 0, to, go);
  long moved = 0;
  hm_foreach (M, 0, v) {
    double q[D];
    for (int d = 0; d < D; d++)
      q[d] = to[v][d];
    if (go[v] && hm_vertex_move (M, v, q) == 0)
      moved++;
  }
  free (to), free (go);
  if (off)
    *off = want - moved;
  return moved;
}

long hm_project (Hmesh * M, const HmRef * R, const unsigned char * keep)
{
#ifndef EULERIAN_LAGRANGIAN
  if (!R || !R->n)
    return 0;
#else
  if (!M->part && (!R || !R->n))
    return 0;                          /* partitioned: collective still */
#endif
  return hm_project_to (M, onto_ref (R), keep, NULL);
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

#ifdef EULERIAN_LAGRANGIAN
static long part_remesh (HmPart * P, double L, int iterations, HmTarget T,
                         int volume, int last, HmRemeshCounts * c);
#endif

long hm_remesh_to (Hmesh * M, double L, int iterations, HmTarget T,
                   int volume, int last, HmRemeshCounts * c)
{
#ifdef EULERIAN_LAGRANGIAN
  if (M->part)
    return part_remesh (M->part, L, iterations, T, volume, last, c);
#endif
  HmRemeshCounts z;
  memset (&z, 0, sizeof z);
  if (!c)
    c = &z;
  *c = z;
  if (M->dim < 1 || M->dim > 2 || !(L > 0))
    return -1;
  double lmax = 4 * L / 3, lmin = HM_REMESH_LMIN * L;
  for (int it = 0; it < iterations; it++) {
    c->split += hm_split_long (M, lmax);
    c->collapse += loop (M, 0, lmin, lmax, volume && encloses (M));
    c->flip += flip_sweeps (M, 10, volume && encloses (M));
    c->smooth += hm_smooth (M, 0.5, NULL);
    c->project += volume && encloses (M) ?
      project_keep_volume (M, T.ctx, &c->unbalanced) :
      hm_project_to (M, T, NULL, NULL);
  }
  /* smoothing and projection may have stretched an edge: the bound
     again */
  c->split += hm_split_long (M, lmax);
  if (last)
    c->project += hm_project_to (M, T, NULL, &c->off);
  c->mine.split = c->split, c->mine.collapse = c->collapse;
  c->mine.flip = c->flip, c->mine.smooth = c->smooth;
  c->mine.project = c->project;
  long over = 0;
  hm_foreach (M, 1, e)
    over += edge_length (M, e) > lmax;
  return over;
}

long hm_remesh (Hmesh * M, double L, int iterations, int volume,
                HmRemeshCounts * c)
{
  HmRef * R = L > 0 ? hm_ref_new (M) : NULL;
  long over = hm_remesh_to (M, L, iterations, onto_ref (R), volume, 0, c);
  hm_ref_free (R);
  return over;
}

/* -------- a partitioned mesh: rounds -------- */

/*
.. On a partitioned mesh (hm_part_new () set M->part) the loops run in
.. rounds, the same on any number of processes and on one (doc/hmesh.tex,
.. "Remeshing in rounds"; doc/collapse-batch.tex). A round:
..   1. the candidates: each process the edges it owns (the min rule), too
..      long, not refused before
..   A. each announces its candidates near the cut to the owners of the
..      points of their regions (peers): global ids
..   2. a candidate wins if no candidate whose region shares a top simplex
..      with its own has a smaller key: the regions of the winners are
..      disjoint, so they commute (proposition "rounds")
..   3. each process makes its winners (split_core ()), the new point
..      named by its counter
..   B. each sends what it removed (global ids) and what it made (entries
..      with their faces) to the owners of the region's points and of the
..      new point, who make the same change
..   4. owners again (S3); until no process has a candidate
.. then one refresh: the owners recount n_f and send each simplex to the
.. peers that must hold it, the rest is dropped (S5, S6).
..
.. The key of an edge: its length class (two a factor of two), then a
.. hash of its points' positions, then the positions: positions are exact
.. copies on every process and new points' global ids carry the deciding
.. rank, so the key must not depend on ids. An exact tie (two edges on the
.. same two positions) makes both wait.
*/

#ifdef EULERIAN_LAGRANGIAN

typedef struct {
  uint64_t key;
  double   x[6];            /* the points, the lower first */
} EdgeKey;

static uint64_t mix64 (uint64_t z)
{
  z += 0x9e3779b97f4a7c15ull;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
  return z ^ (z >> 31);
}

/* longer first (sign 1, splits) or shorter first (-1, collapses) */
static void edge_key (const Hmesh * M, uint32_t e, double lref, int sign,
                      EdgeKey * K)
{
  double a[3], b[3];
  point_of (M, hm_vertex (M, 1, e, 0), a);
  point_of (M, hm_vertex (M, 1, e, 1), b);
  int swap = 0;
  for (int d = 0; d < 3 && !swap; d++) {
    if (a[d] != b[d]) {
      swap = b[d] < a[d];
      break;
    }
  }
  for (int d = 0; d < 3; d++) {
    K->x[d] = swap ? b[d] : a[d];
    K->x[3 + d] = swap ? a[d] : b[d];
  }
  double c = floor (2. * log2 (dist3 (a, b) / lref));
  long cls = isfinite (c) ? (long) c : 0;
  cls = cls < -2047 ? -2047 : cls > 2047 ? 2047 : cls;
  uint64_t level = (uint64_t) (2048 - sign * cls);   /* smaller first */
  uint64_t h = 0;
  for (int i = 0; i < 6; i++) {
    uint64_t bits;
    memcpy (&bits, &K->x[i], 8);
    h = mix64 (h ^ bits);
  }
  K->key = level << 52 | h >> 12;
}

static int key_cmp (const EdgeKey * u, const EdgeKey * w)
{
  if (u->key != w->key)
    return u->key < w->key ? -1 : 1;
  for (int i = 0; i < 6; i++)
    if (u->x[i] != w->x[i])
      return u->x[i] < w->x[i] ? -1 : 1;
  return 0;
}

/* the top simplices of an edge's region: the triangles on it, or the edge */
static void region_tops (const Hmesh * M, uint32_t e, Ids * T)
{
  T->n = 0;
  if (M->dim == 2)
    triangles_on (M, e, T);
  else
    ids_push (T, e);
}

/* a top simplex's global ids, sorted: what a round removed here */
typedef struct {
  uint64_t g[3];
} Tuple;

static Tuple tuple_of (const uint64_t * g, int k)
{
  Tuple t = { { 0, 0, 0 } };
  for (int i = 0; i <= k; i++) {
    int j = i;
    while (j > 0 && t.g[j - 1] > g[i]) {
      t.g[j] = t.g[j - 1];
      j--;
    }
    t.g[j] = g[i];
  }
  return t;
}

static int tuple_cmp (const void * a, const void * b)
{
  const uint64_t * u = ((const Tuple *) a)->g, * w = ((const Tuple *) b)->g;
  for (int i = 0; i < 3; i++)
    if (u[i] != w[i])
      return u[i] < w[i] ? -1 : 1;
  return 0;
}

typedef struct {
  Tuple  * t;
  uint32_t n, cap;
} Tuples;

/* top simplex t's global ids, sorted, onto L */
static void tuples_push (Tuples * L, const HmPart * P, int k, uint32_t t)
{
  uint64_t g[3];
  for (int j = 0; j <= k; j++)
    g[j] = ((const uint64_t *) hm_field (P->M, P->gid, 0))
      [hm_vertex (P->M, k, t, j)];
  if (L->n == L->cap) {
    L->cap = L->cap ? 2 * L->cap : 64;
    L->t = grow (L->t, L->cap, sizeof (Tuple));
  }
  L->t[L->n++] = tuple_of (g, k);
}

static uint64_t * gid_of (const HmPart * P)
{
  return hm_field (P->M, P->gid, 0);
}

static int32_t * owner_of (const HmPart * P, int k)
{
  return hm_field (P->M, P->owner[k], 0);
}

/* the local k-simplex of these global ids, or HM_NONE */
static uint32_t local_simplex (const HmPart * P, int k, const uint64_t * g)
{
  uint32_t v[HM_LEVELS];
  for (int j = 0; j <= k; j++)
    if ((v[j] = hm_part_local (P, g[j])) == HM_NONE)
      return HM_NONE;
  return k ? hm_find (P->M, k, v) : v[0];
}

/* a simplex's global ids into b, with its level */
static void put_ids (const HmPart * P, HmBuf * b, int k, uint32_t s)
{
  hm_part_put (b, &k, sizeof (int));
  for (int j = 0; j <= k; j++)
    hm_part_put (b, &gid_of (P)[hm_vertex (P->M, k, s, j)],
                 sizeof (uint64_t));
}

/* the slots of the ranks in list (not me), each once, into mark */
static int to_peers (const int * peer, int np, int me, const int * rank,
                     int n, unsigned char * mark)
{
  int bad = 0;
  for (int i = 0; i < n; i++) {
    if (rank[i] == me)
      continue;
    int slot = peer_slot (peer, np, rank[i]);
    if (slot < 0)
      bad = 1;                       /* not a peer's: a bug */
    else
      mark[slot] = 1;
  }
  return bad;
}

/* the point of global id g here, alive, HM_NONE if not held */
static uint32_t local_point (const HmPart * P, uint64_t g)
{
  uint32_t v = hm_part_local (P, g);
  return v != HM_NONE && hm_alive (P->M, 0, v) && gid_of (P)[v] == g ?
    v : HM_NONE;
}

/* B: what each process removed (global ids, tops first) and made
   (entries with their faces), exchanged with the peers; then applied:
   the removals (the stale triangles still on a removed edge first), then
   the new simplices. A top removed here and by another (in mine, the
   tops this process removed this round) is two winners overlapping: 1,
   as for any other fault. A record -2 and a global id: a point the
   change touched, into touched (if not NULL) when held after the
   entries. The buffers' contents are freed */
static int apply_changes (HmPart * P, int np, const int * peer,
                          HmBuf * rem, HmBuf * ent, Tuples * mine,
                          Ids * touched)
{
  Hmesh * M = P->M;
  int m = M->dim, bad = 0;
  uint64_t * tg = NULL;
  uint32_t ntg = 0, tgcap = 0;
  HmBuf * rrem = calloc ((size_t) np + 1, sizeof (HmBuf));
  HmBuf * rent = calloc ((size_t) np + 1, sizeof (HmBuf));
  if (mine->n)
    qsort (mine->t, mine->n, sizeof (Tuple), tuple_cmp);
  hm_part_exchange (np, peer, rem, rrem, 710);
  hm_part_exchange (np, peer, ent, rent, 720);
  for (int q = 0; q < np; q++) {
    HmBuf * b = &rrem[q];
    while (b->at < b->n) {
      int k;
      uint64_t g[HM_LEVELS];
      hm_part_get (b, &k, sizeof (int));
      if (k == -2) {
        if (ntg == tgcap)
          tgcap = 2 * tgcap + 16, tg = grow (tg, tgcap, sizeof (uint64_t));
        hm_part_get (b, &tg[ntg++], sizeof (uint64_t));
        continue;
      }
      if (k == -1) {
        /* a point's star reset (a collapse's moved point): the tops at it
           here dropped, and the edges left without one; the entries bring
           back its star as it is. A process that becomes the point's
           owner by the move may hold an old copy of its star (stale
           ghosts at it, from changes it was not told of) */
        hm_part_get (b, g, sizeof (uint64_t));
        uint32_t s = hm_part_local (P, g[0]);
        if (s == HM_NONE)
          continue;
        Ids C = { NULL, 0, 0 };
        if (m == 2) {
          triangles_at (M, s, &C);
          for (uint32_t c = 0; c < C.n; c++)
            hm_remove (M, 2, C.v[c]);
        }
        edges_at (M, s, &C, NULL);    /* a curve's tops; or left bare */
        for (uint32_t c = 0; c < C.n; c++)
          if (m == 1 || hm_use (M, 1, C.v[c]) == HM_NONE)
            hm_remove (M, 1, C.v[c]);
        free (C.v);
        continue;
      }
      if (k < 0 || k > m) {
        bad = 1;
        break;
      }
      hm_part_get (b, g, (size_t) (k + 1) * sizeof (uint64_t));
      if (k == m) {                   /* removed here too: two winners
                                         overlapped, a bug */
        Tuple t = tuple_of (g, k);
        if (mine->n && bsearch (&t, mine->t, mine->n, sizeof (Tuple),
                                tuple_cmp))
          bad = 1;
      }
      uint32_t s = local_simplex (P, k, g);
      if (s != HM_NONE && k == 0 && m == 2) {
        /* a point removed (a collapse): the triangles and edges still at
           it here are stale ghosts, as below */
        Ids C = { NULL, 0, 0 }, E = { NULL, 0, 0 };
        triangles_at (M, s, &C);
        for (uint32_t c = 0; c < C.n; c++)
          hm_remove (M, 2, C.v[c]);
        edges_at (M, s, &E, NULL);
        for (uint32_t c = 0; c < E.n; c++)
          hm_remove (M, 1, E.v[c]);
        free (C.v), free (E.v);
      }
      else if (s != HM_NONE && k == 0 && m == 1) {
        Ids E = { NULL, 0, 0 };
        edges_at (M, s, &E, NULL);
        for (uint32_t c = 0; c < E.n; c++)
          hm_remove (M, 1, E.v[c]);
        free (E.v);
      }
      if (s != HM_NONE && k > 0 && k < m) {
        /* triangles still on it here are stale ghosts: changed by an
           earlier round whose update went to the owners only (this
           process owns none of their points, so never decides on them);
           the refresh after the rounds would drop them */
        Ids C = { NULL, 0, 0 };
        triangles_on (M, s, &C);
        for (uint32_t c = 0; c < C.n; c++)
          hm_remove (M, m, C.v[c]);
        free (C.v);
      }
      if (s != HM_NONE && hm_remove (M, k, s))
        bad = 1;                      /* a coface left: a bug */
    }
  }
  bad |= hm_part_insert (P, np, rent) != 0;
  for (uint32_t i = 0; touched && i < ntg; i++) {
    uint32_t v = local_point (P, tg[i]);
    if (v != HM_NONE)
      ids_push (touched, v);
  }
  free (tg);
  for (int q = 0; q < np; q++)
    free (rem[q].p), free (ent[q].p), free (rrem[q].p), free (rent[q].p);
  free (rrem), free (rent);
  return bad;
}

/* -------- moves of points in rounds: smoothing, projection -------- */

/* a point's key: a hash of its position, then the position */
typedef struct {
  uint64_t key;
  double   x[3];
} PointKey;

static void point_key (const Hmesh * M, uint32_t v, PointKey * K)
{
  point_of (M, v, K->x);
  uint64_t h = 0;
  for (int d = 0; d < 3; d++) {
    uint64_t bits;
    memcpy (&bits, &K->x[d], 8);
    h = mix64 (h ^ bits);
  }
  K->key = h;
}

static int point_key_cmp (const PointKey * u, const PointKey * w)
{
  if (u->key != w->key)
    return u->key < w->key ? -1 : 1;
  for (int d = 0; d < 3; d++)
    if (u->x[d] != w->x[d])
      return u->x[d] < w->x[d] ? -1 : 1;
  return 0;
}

/* the owned points with go[v] moved to to[v], in rounds of points no two
   of which are neighbours, the one of smaller key first among
   neighbours: each move taken again just before it by adjust (may be
   NULL; ctx passed on to it; 0: move; called only where a neighbour
   moved since the targets were taken, so a target must be what adjust
   gives on the star it was taken from), then made through hm_vertex_move (); its new position
   to the peers whose leaves touch its old leaf (as S2: its new owner, and
   the owners of its neighbours, who move next to it); then owners (S3)
   and, if refresh, a refresh. With ncolour > 0 (part_colour ()), round c
   moves the points of colour c, ncolour rounds: no candidates sent, no
   keys, no sums; a point whose position came takes the round's colour
   (its new owner needs it). The moves over every process, or -1 (a
   bug). On OpenMP threads: the winners (the candidates' keys first,
   each written once), their old leaves (the memo filled before, a leaf
   once), and the moves, as no two winners are neighbours and each reads
   only its star; the messages packed after, in the winners' order: the
   same bytes on any number of threads */
#define HM_NO_ROUND 0xffffu
typedef int (* Adjust) (Hmesh * M, uint32_t v, double * to,
                        const void * ctx);

static long part_moves (HmPart * P, double (* to)[3], unsigned char * go,
                        Adjust adjust, const void * ctx,
                        uint8_t * colour, int ncolour, int refresh)
{
  Hmesh * M = P->M;
  int me = tree_rank (), bad = 0;
  const int * peer;
  int np = hm_part_peers (&peer);
  uint32_t end0 = hm_end (M, 0);
  unsigned char * mark = grow (NULL, (size_t) np + 1, 1);
  unsigned char * cand = grow (NULL, end0, 1);
  PointKey * K = grow (NULL, end0, sizeof (PointKey));
  uint64_t * memo = hm_part_leaf_memo ();   /* each leaf's peers, once */
  unsigned char * stirred = grow (NULL, end0, 1);  /* moved, here or by a
                                                     peer, in this call */
  unsigned char * dirty = grow (NULL, end0, 1);    /* a winner with a
                                                     neighbour stirred */
  unsigned char * pick = grow (NULL, end0, 1);     /* by place in own, win:
                                                     a winner, a move made */
  uint32_t * lq = grow (NULL, end0, sizeof (uint32_t));  /* by place in win:
                                                           its old leaf */
  memset (stirred, 0, end0);
  int replay = ncolour > 0;           /* not colour != NULL: it is NULL on a
                                         process that never held a point */
  uint16_t * round_of = replay ? NULL : grow (NULL, end0,
                                              sizeof (uint16_t));
  if (!replay)
    for (uint32_t v = 0; v < end0; v++)
      round_of[v] = HM_NO_ROUND;
  Ids E = { NULL, 0, 0 }, N = { NULL, 0, 0 };
  const int32_t * o0 = owner_of (P, 0);        /* fixed through the rounds:
                                                  who moves each point */
  long moved = 0;
  Ids own = { NULL, 0, 0 }, heard = { NULL, 0, 0 };
  memset (cand, 0, end0);
  hm_foreach (M, 0, v)                /* the candidates, once: a round
                                         takes its winners out */
    if (go[v] && o0[v] == me)
      ids_push (&own, v);
  for (int round = 0;; round++) {
    if (replay && round >= ncolour)
      break;
    Ids win = { NULL, 0, 0 };
    HmBuf * send = calloc ((size_t) np + 1, sizeof (HmBuf));
    HmBuf * recv = calloc ((size_t) np + 1, sizeof (HmBuf));
    if (replay) {                     /* the winners: this round's colour */
      HM_PRAGMA (omp parallel reduction (|:bad))
      {
      Ids Ew = { NULL, 0, 0 }, Nw = { NULL, 0, 0 };
      HM_PRAGMA (omp for schedule (dynamic, 256))
      for (uint32_t i = 0; i < own.n; i++) {
        uint32_t v = own.v[i];
        pick[i] = 0;
        if (colour[v] == HM_NO_COLOUR)
          bad = 1;                    /* a point to move with no colour */
        else if (colour[v] == round) {
#ifdef HM_REMESH_CHECK
          /* the held sets one pass stale: the owner holds v's star */
          edges_at (M, v, &Ew, &Nw);
          int whole = Ew.n == hm_part_cofaces (P, 0, v);
          for (uint32_t j = 0; j < Ew.n && whole && M->dim == 2; j++) {
            uint32_t h = hm_use (M, 1, Ew.v[j]), t = 0;
            if (h != HM_NONE) {
              uint32_t g = h;
              do
                t++, g = hm_half_twin (M, 2, g);
              while (g != h);
            }
            whole = t == hm_part_cofaces (P, 1, Ew.v[j]);
          }
          if (go[v] && !whole) {
            fprintf (stderr, "hmesh-remesh: a replayed point's star not "
                     "held by its owner\n");
            abort ();
          }
#endif
          pick[i] = 1;
          dirty[v] = 0;
          edges_at (M, v, &Ew, &Nw);
          for (uint32_t j = 0; j < Nw.n && !dirty[v]; j++)
            dirty[v] = stirred[Nw.v[j]];
        }
      }
      free (Ew.v), free (Nw.v);
      }
      for (uint32_t i = 0; i < own.n; i++)   /* in the order of own */
        if (pick[i])
          ids_push (&win, own.v[i]);
      goto moves;
    }
    for (uint32_t i = 0; i < own.n; i++)
      cand[own.v[i]] = 1;

    /* A: the candidates to the owners of their neighbours */
    for (uint32_t i = 0; i < own.n; i++) {
      uint32_t v = own.v[i];
      edges_at (M, v, &E, &N);
      memset (mark, 0, (size_t) np + 1);
      for (uint32_t j = 0; j < N.n; j++) {
        int r = o0[N.v[j]];
        bad |= to_peers (peer, np, me, &r, 1, mark);
      }
      for (int q = 0; q < np; q++)
        if (mark[q])
          hm_part_put (&send[q], &gid_of (P)[v], sizeof (uint64_t));
    }
    hm_part_exchange (np, peer, send, recv, 730);
    for (int q = 0; q < np; q++) {
      while (recv[q].at < recv[q].n) {
        uint64_t g;
        hm_part_get (&recv[q], &g, sizeof (g));
        uint32_t u = hm_part_local (P, g);
        if (u != HM_NONE && !cand[u])
          cand[u] = 1, ids_push (&heard, u);
      }
      free (send[q].p), free (recv[q].p);
      memset (&send[q], 0, sizeof (HmBuf)), memset (&recv[q], 0,
                                                     sizeof (HmBuf));
    }

    /* the winners: below every candidate neighbour (the candidates'
       keys first, each written once, then only read) */
    HM_PRAGMA (omp parallel for schedule (static))
    for (uint32_t i = 0; i < own.n; i++)
      point_key (M, own.v[i], &K[own.v[i]]);
    HM_PRAGMA (omp parallel for schedule (static))
    for (uint32_t i = 0; i < heard.n; i++)
      point_key (M, heard.v[i], &K[heard.v[i]]);
    HM_PRAGMA (omp parallel)
    {
    Ids Ew = { NULL, 0, 0 }, Nw = { NULL, 0, 0 };
    HM_PRAGMA (omp for schedule (dynamic, 256))
    for (uint32_t i = 0; i < own.n; i++) {
      uint32_t v = own.v[i];
      edges_at (M, v, &Ew, &Nw);
      int wins = 1;
      for (uint32_t j = 0; j < Nw.n && wins; j++) {
        uint32_t u = Nw.v[j];
        if (cand[u])
          wins = point_key_cmp (&K[v], &K[u]) < 0;
      }
      pick[i] = (unsigned char) wins;
      if (wins) {
        round_of[v] = (uint16_t) round;
        /* no neighbour of a winner moves in its round: the flag holds
           at its move */
        dirty[v] = 0;
        for (uint32_t j = 0; j < Nw.n && !dirty[v]; j++)
          dirty[v] = stirred[Nw.v[j]];
      }
    }
    free (Ew.v), free (Nw.v);
    }
    for (uint32_t i = 0; i < own.n; i++)     /* in the order of own */
      if (pick[i])
        ids_push (&win, own.v[i]);

    /* the moves; their new positions out. Each winner's old leaf, and
       the peers whose leaves touch it: its new owner, and the owners of
       its neighbours (a neighbour is less than a stretched edge away, so
       its leaf touches this one: lemma "span"); the leaves not known yet
       into the memo first, each once */
  moves:
    if (win.n) {
      double x[3];                    /* the leaf table made, then read */
      point_of (M, win.v[0], x);
      hm_tree_locate (M, x);
    }
    HM_PRAGMA (omp parallel for schedule (static))
    for (uint32_t i = 0; i < win.n; i++) {
      double x[3];
      point_of (M, win.v[i], x);
      lq[i] = hm_tree_locate (M, x);
    }
    Ids need = { NULL, 0, 0 };
    for (uint32_t i = 0; i < win.n; i++) {
      if (lq[i] == HM_NONE)
        bad = 1;                      /* an owned point in no leaf here */
      else if (memo[lq[i]] == UINT64_MAX)
        memo[lq[i]] = 0, ids_push (&need, lq[i]);
    }
    HM_PRAGMA (omp parallel for schedule (dynamic, 16))
    for (uint32_t j = 0; j < need.n; j++)
      memo[need.v[j]] = hm_part_leaf_reach (P, np, peer, need.v[j], NULL);
    free (need.v);
    /* on threads: no two winners are neighbours, so each reads its star,
       which none of them moves */
    HM_PRAGMA (omp parallel for schedule (dynamic, 64))
    for (uint32_t i = 0; i < win.n; i++) {
      uint32_t v = win.v[i];
      go[v] = 0;
      pick[i] = 0;
      if (adjust && dirty[v] && adjust (M, v, to[v], ctx))
        continue;
      double pd[D];
      for (int d = 0; d < D; d++)
        pd[d] = to[v][d];
      if (hm_vertex_move (M, v, pd))
        continue;                     /* the box or the cells refused */
      pick[i] = 1;
    }
    for (uint32_t i = 0; i < win.n; i++) {   /* in the order of win */
      if (!pick[i])
        continue;
      uint32_t v = win.v[i];
      moved++;
      stirred[v] = 1;
      uint64_t reach = lq[i] == HM_NONE ? 0 : memo[lq[i]];
      double pd[D];
      for (int d = 0; d < D; d++)
        pd[d] = M->x[d][v];
      for (int q = 0; q < np; q++)
        if (reach >> q & 1) {
          hm_part_put (&send[q], &gid_of (P)[v], sizeof (uint64_t));
          hm_part_put (&send[q], pd, D * sizeof (double));
        }
    }
    hm_part_exchange (np, peer, send, recv, 740);
    for (int q = 0; q < np; q++) {
      while (recv[q].at < recv[q].n) {
        uint64_t g;
        double y[D];
        hm_part_get (&recv[q], &g, sizeof (g));
        hm_part_get (&recv[q], y, D * sizeof (double));
        uint32_t u = hm_part_local (P, g);
        if (u != HM_NONE) {
          for (int d = 0; d < D; d++)
            M->x[d][u] = y[d];
          stirred[u] = 1;
          if (replay)
            colour[u] = (uint8_t) round;      /* its new owner learns its
                                                 colour */
        }
      }
      free (send[q].p), free (recv[q].p);
    }
    free (send), free (recv);
    hm_touch (M);
    HM_TRACE (P, adjust ? "smooth" : "project", round, 1, 0, NULL, &win);
    if (replay) {
      free (win.v);
      continue;
    }
    long left = hm_part_reduce_sum ((long) own.n);
    /* the marks off; the winners out of the candidates */
    for (uint32_t i = 0; i < own.n; i++)
      cand[own.v[i]] = 0;
    for (uint32_t i = 0; i < heard.n; i++)
      cand[heard.v[i]] = 0;
    heard.n = 0;
    uint32_t kept = 0;
    for (uint32_t i = 0; i < own.n; i++)
      if (round_of[own.v[i]] == HM_NO_ROUND)
        own.v[kept++] = own.v[i];
    own.n = kept;
    free (win.v);
    if (!left)
      break;
    if (round >= (int) HM_NO_ROUND - 1)
      bad = 1;                        /* more rounds than it counts */
  }
  free (own.v), free (heard.v), free (round_of);
  hm_part_set_owners (P);
  if (refresh) {
    bad |= hm_part_refresh (P) != 0;
    HM_TRACE (P, "refresh", 0, 1, 0, NULL, NULL);
  }
  free (mark), free (cand), free (K), free (E.v), free (N.v), free (memo);
  free (stirred), free (dirty), free (pick), free (lq);
  if (hm_part_reduce_sum (bad)) {
    if (bad)
      fprintf (stderr, "hmesh-remesh: rank %d: the moves went wrong\n", me);
    return -1;
  }
  P->mine += moved;
  return hm_part_reduce_sum (moved);
}

/* the colouring of the point graph, M->colour, repaired (doc/remesh.tex,
   "keeping the colouring"; all of it the first time, every point
   uncoloured): a point with a neighbour of its colour and a smaller key
   (a hash of its position) drops it, the drops sent to the owners of
   its neighbours (message 760); then, in rounds of Jones and Plassmann,
   an uncoloured owned point whose key is below every uncoloured
   neighbour's takes the least colour its neighbours do not hold, sent
   to the owners of its neighbours (750). The same colours on any number
   of processes. The colours' number over every process, or -1 (a bug);
   *recoloured (if not NULL) the points coloured, over every process */
static int part_colour (HmPart * P, long * recoloured)
{
  Hmesh * M = P->M;
  uint8_t * colour = M->colour;
  int me = tree_rank (), bad = 0, top = -1;
  const int * peer;
  int np = hm_part_peers (&peer);
  uint32_t end = hm_end (M, 0);
  unsigned char * mark = grow (NULL, (size_t) np + 1, 1);
  PointKey * K = grow (NULL, end, sizeof (PointKey));
  const int32_t * o0 = owner_of (P, 0);
  Ids E = { NULL, 0, 0 }, N = { NULL, 0, 0 }, own = { NULL, 0, 0 },
    win = { NULL, 0, 0 }, drop = { NULL, 0, 0 };
  unsigned char * used = NULL;
  size_t nused = 0;
  hm_foreach (M, 0, v)
    point_key (M, v, &K[v]);

  /* the drops: decided on the colours as they are, then made */
  hm_foreach (M, 0, v) {
    if (o0[v] != me)
      continue;
    if (colour[v] != HM_NO_COLOUR) {
      edges_at (M, v, &E, &N);
      for (uint32_t j = 0; j < N.n; j++)
        if (colour[N.v[j]] == colour[v] &&
            point_key_cmp (&K[N.v[j]], &K[v]) < 0) {
          ids_push (&drop, v);
          break;
        }
    }
  }
  HmBuf * send = calloc ((size_t) np + 1, sizeof (HmBuf));
  HmBuf * recv = calloc ((size_t) np + 1, sizeof (HmBuf));
  for (uint32_t i = 0; i < drop.n; i++) {
    uint32_t v = drop.v[i];
    colour[v] = HM_NO_COLOUR;
    edges_at (M, v, &E, &N);
    memset (mark, 0, (size_t) np + 1);
    for (uint32_t j = 0; j < N.n; j++) {
      int r = o0[N.v[j]];
      bad |= to_peers (peer, np, me, &r, 1, mark);
    }
    for (int q = 0; q < np; q++)
      if (mark[q])
        hm_part_put (&send[q], &gid_of (P)[v], sizeof (uint64_t));
  }
  hm_part_exchange (np, peer, send, recv, 760);
  for (int q = 0; q < np; q++) {
    while (recv[q].at < recv[q].n) {
      uint64_t g;
      hm_part_get (&recv[q], &g, sizeof (g));
      uint32_t u = hm_part_local (P, g);
      if (u != HM_NONE)
        colour[u] = HM_NO_COLOUR;
    }
    free (send[q].p), free (recv[q].p);
  }
  free (send), free (recv);
  hm_foreach (M, 0, v)
    if (o0[v] == me && colour[v] == HM_NO_COLOUR)
      ids_push (&own, v);
  long count = hm_part_reduce_sum ((long) own.n), before = -1;
  P->colour_rounds = 0;
  HM_TRACE (P, "colour", 0, 0, 0, &own, NULL);

  /* the uncoloured, in rounds */
  for (long left = count; left;) {
    win.n = 0;
    P->colour_rounds++;
    for (uint32_t i = 0; i < own.n; i++) {
      uint32_t v = own.v[i];
      edges_at (M, v, &E, &N);
      int wins = 1;
      for (uint32_t j = 0; j < N.n && wins; j++)
        if (colour[N.v[j]] == HM_NO_COLOUR)
          wins = point_key_cmp (&K[v], &K[N.v[j]]) < 0;
      if (wins)
        ids_push (&win, v);
    }
    send = calloc ((size_t) np + 1, sizeof (HmBuf));
    recv = calloc ((size_t) np + 1, sizeof (HmBuf));
    for (uint32_t i = 0; i < win.n; i++) {  /* no two are neighbours */
      uint32_t v = win.v[i];
      edges_at (M, v, &E, &N);
      if (N.n + 1 > nused)
        nused = N.n + 1, used = grow (used, nused, 1);
      memset (used, 0, N.n + 1);
      memset (mark, 0, (size_t) np + 1);
      for (uint32_t j = 0; j < N.n; j++) {
        uint32_t u = N.v[j];
        if (colour[u] <= N.n)
          used[colour[u]] = 1;
        int r = o0[u];
        bad |= to_peers (peer, np, me, &r, 1, mark);
      }
      uint32_t c = 0;
      while (used[c])
        c++;
      if (c >= HM_NO_COLOUR)
        bad = 1, c = HM_NO_COLOUR - 1;      /* more colours than a byte */
      colour[v] = (uint8_t) c;
      for (int q = 0; q < np; q++)
        if (mark[q]) {
          hm_part_put (&send[q], &gid_of (P)[v], sizeof (uint64_t));
          hm_part_put (&send[q], &colour[v], 1);
        }
    }
    hm_part_exchange (np, peer, send, recv, 750);
    for (int q = 0; q < np; q++) {
      while (recv[q].at < recv[q].n) {
        uint64_t g;
        uint8_t c;
        hm_part_get (&recv[q], &g, sizeof (g));
        hm_part_get (&recv[q], &c, 1);
        uint32_t u = hm_part_local (P, g);
        if (u != HM_NONE)
          colour[u] = c;
      }
      free (send[q].p), free (recv[q].p);
    }
    free (send), free (recv);
    HM_TRACE (P, "colour", P->colour_rounds - 1, 1, 0, &own, &win);
    uint32_t kept = 0;
    for (uint32_t i = 0; i < own.n; i++)
      if (colour[own.v[i]] == HM_NO_COLOUR)
        own.v[kept++] = own.v[i];
    own.n = kept;
    left = hm_part_reduce_sum ((long) own.n + (bad ? 1L << 40 : 0));
    if (left >= 1L << 40 || left == before)
      bad = 1;                        /* a bug, or a colour lost (the
                                         least key left always wins):
                                         every process stops */
    if (bad)
      break;
    before = left;
  }
  hm_foreach (M, 0, v)
    if (o0[v] == me && colour[v] != HM_NO_COLOUR && colour[v] > top)
      top = colour[v];
#ifdef HM_REMESH_CHECK
  hm_foreach (M, 0, v)                /* proper: no neighbour shares it */
    if (o0[v] == me && !bad) {
      edges_at (M, v, &E, &N);
      for (uint32_t j = 0; j < N.n; j++)
        if (colour[v] == HM_NO_COLOUR || colour[N.v[j]] == colour[v]) {
          fprintf (stderr, "hmesh-remesh: a point and its neighbour share "
                   "a colour (%u)\n", colour[v]);
          abort ();
        }
    }
#endif
  free (mark), free (K), free (E.v), free (N.v), free (own.v), free (win.v);
  free (drop.v), free (used);
  long n = hm_part_reduce_max (top) + 1;
  if (recoloured)
    *recoloured = count;
  if (hm_part_reduce_sum (bad))
    return -1;
  return (int) n;
}

/* the smoothing pass; with colour (part_colour ()), its moves by colour
   and no refresh at the end (hm_smooth_project ()) */
static long part_smooth_moves (HmPart * P, double lambda,
                               const unsigned char * keep, uint8_t * colour,
                               int ncolour)
{
  Hmesh * M = P->M;
  if (M->dim < 1 || M->dim > 2)
    return 0;
  hm_part_set_owners (P);
  uint32_t end = hm_end (M, 0);
  double (* to)[3] = grow (NULL, end, sizeof (*to));
  unsigned char * go = calloc (end ? end : 1, 1);
  const int32_t * o0 = owner_of (P, 0);
  Stars S = stars_new (end);
  smooth_targets (M, lambda, keep, o0, tree_rank (), to, go, &S);
  long moved = part_moves (P, to, go, smooth_adjust, &S, colour, ncolour,
                           !ncolour);
  free (to), free (go);
  stars_free (&S);
  return moved;
}

static long part_smooth (HmPart * P, double lambda,
                         const unsigned char * keep)
{
  return part_smooth_moves (P, lambda, keep, NULL, 0);
}

/* the projection; with colour, the smoothing's rounds replayed, on the
   held sets the smoothing left (no refresh after it: hm_smooth_project
   ()) */
static long part_project_moves (HmPart * P, HmTarget T,
                                const unsigned char * keep,
                                uint8_t * colour, int ncolour, long * off)
{
  Hmesh * M = P->M;
  if (!ncolour)
    hm_part_set_owners (P);
  uint32_t end = hm_end (M, 0);
  double (* to)[3] = grow (NULL, end, sizeof (*to));
  unsigned char * go = calloc (end ? end : 1, 1);
  long want = project_targets (M, T, keep, owner_of (P, 0), tree_rank (),
                               to, go);
  long moved = part_moves (P, to, go, NULL, NULL, colour, ncolour, 1);
  if (off)
    *off = hm_part_reduce_sum (want) - (moved < 0 ? 0 : moved);
  free (to), free (go);
  return moved;
}

static long part_project (HmPart * P, HmTarget T,
                          const unsigned char * keep, long * off)
{
  return part_project_moves (P, T, keep, NULL, 0, off);
}

/* smoothing then projection with one colouring (part_colour ()) and no
   refresh between: both move colour by colour. Safe while a
   smoothed point stays in the grown boxes of its triangles, as held at
   the last refresh: a move below eta / 2, lambda <= 3/4 (a surface) or
   1/2 (a curve); else the two calls */
static long part_smooth_project (HmPart * P, double lambda, HmTarget T,
                                 const unsigned char * keep,
                                 long * projected)
{
  Hmesh * M = P->M;
  long s, p, m0 = P->mine;
  if (M->dim < 1 || M->dim > 2 ||
      !(lambda <= (M->dim == 2 ? 0.75 : 0.5))) {
    s = part_smooth (P, lambda, keep);
    P->mine_smooth = P->mine - m0;
    p = s < 0 ? 0 : part_project (P, T, keep, NULL);
  }
  else {
    hm_part_set_owners (P);
    int ncolour = part_colour (P, &P->recoloured);
    P->ncolour = ncolour;
    s = ncolour < 0 ? -1 :
      part_smooth_moves (P, lambda, keep, M->colour, ncolour);
    P->mine_smooth = P->mine - m0;
    p = s < 0 ? -1 : part_project_moves (P, T, keep, M->colour, ncolour, NULL);
  }
  if (projected)
    *projected = p;
  return s < 0 || p < 0 ? -1 : s;
}

/* -------- the volume kept on a partitioned mesh (hm_remesh ()) -------- */

/* the volume a flip or a projection changed, owed back by points: shares
   (a point's global id, the source's key, the amount), each to the point's
   owner; the owner sums its shares in the order of their keys (the same
   on any number of processes), into the field owe; then each owner moves
   its points along their gradients in rounds (part_give_back ()) */
typedef struct {
  uint64_t gid;
  double   key[6];                    /* the source's position(s) */
  double   amount;
} Share;

typedef struct {
  Share * s;
  int   * rank;                       /* the point's owner */
  uint32_t n, cap;
} Shares;

static void shares_push (Shares * S, int rank, uint64_t gid,
                         const double * key, double amount)
{
  if (S->n == S->cap) {
    S->cap = 2 * S->cap + 64;
    S->s = grow (S->s, S->cap, sizeof (Share));
    S->rank = grow (S->rank, S->cap, sizeof (int));
  }
  Share * h = &S->s[S->n];
  h->gid = gid;
  memcpy (h->key, key, sizeof (h->key));
  h->amount = amount;
  S->rank[S->n++] = rank;
}

static int share_cmp (const void * a, const void * b)
{
  const Share * x = a, * y = b;
  if (x->gid != y->gid)
    return x->gid < y->gid ? -1 : 1;
  for (int i = 0; i < 6; i++)
    if (x->key[i] != y->key[i])
      return x->key[i] < y->key[i] ? -1 : 1;
  return x->amount < y->amount ? -1 : x->amount > y->amount;
}

/* each share to its point's owner (message 770); each owner sums a
   point's shares in the order of their keys and adds the sum to owe.
   1 if a point is not held by its owner (a bug) */
static int shares_settle (HmPart * P, Shares * S, int owe)
{
  Hmesh * M = P->M;
  int me = tree_rank (), bad = 0;
  const int * peer;
  int np = hm_part_peers (&peer);
  HmBuf * send = calloc ((size_t) np + 1, sizeof (HmBuf));
  HmBuf * recv = calloc ((size_t) np + 1, sizeof (HmBuf));
  Shares L = { NULL, NULL, 0, 0 };
  for (uint32_t i = 0; i < S->n; i++) {
    if (S->rank[i] == me) {
      shares_push (&L, me, S->s[i].gid, S->s[i].key, S->s[i].amount);
      continue;
    }
    int q = peer_slot (peer, np, S->rank[i]);
    if (q < 0)
      bad = 1;
    else
      hm_part_put (&send[q], &S->s[i], sizeof (Share));
  }
  hm_part_exchange (np, peer, send, recv, 770);
  for (int q = 0; q < np; q++) {
    while (recv[q].at < recv[q].n) {
      Share h;
      hm_part_get (&recv[q], &h, sizeof (h));
      shares_push (&L, me, h.gid, h.key, h.amount);
    }
    free (send[q].p), free (recv[q].p);
  }
  free (send), free (recv);
  if (L.n)
    qsort (L.s, L.n, sizeof (Share), share_cmp);
  double * ow = hm_field (M, owe, 0);
  for (uint32_t i = 0; i < L.n;) {
    uint32_t j = i;
    double acc = 0;
    while (j < L.n && L.s[j].gid == L.s[i].gid)
      acc += L.s[j++].amount;
    uint32_t u = local_point (P, L.s[i].gid);
    if (u == HM_NONE)
      bad = 1;
    else
      ow[u] += acc;
    i = j;
  }
  free (L.s), free (L.rank);
  S->n = 0;
  return bad;
}

/* the volume a flip of e changes (the new triangles less the old), its
   quad as (p, q, c, d) into v; -1 if e has not two coherent triangles */
static int flip_volume (const Hmesh * M, uint32_t e, double * dv,
                        uint32_t * v)
{
  Ids T = { NULL, 0, 0 };
  triangles_on (M, e, &T);
  uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1), t1[3],
    t2[3];
  int ok = T.n == 2 && oriented (M, T.v[0], a, b, t1) &&
    oriented (M, T.v[1], a, b, t2);
  free (T.v);
  if (!ok)
    return -1;
  v[0] = t1[0], v[1] = t1[1], v[2] = t1[2], v[3] = t2[2];
  double xp[3], xq[3], xc[3], xd[3];
  point_of (M, v[0], xp), point_of (M, v[1], xq);
  point_of (M, v[2], xc), point_of (M, v[3], xd);
  const double * old0[2][3] = { { xp, xq, xc }, { xq, xp, xd } };
  const double * new0[2][3] = { { xp, xd, xc }, { xq, xc, xd } };
  *dv = 0;
  for (int s2 = 0; s2 < 2; s2++)
    for (int k = 0; k < 2; k++) {
      double t[3][3], n[3], o0[3] = { 0, 0, 0 };
      for (int j = 0; j < 3; j++)
        for (int d = 0; d < 3; d++)
          t[j][d] = (s2 ? new0 : old0)[k][j][d] - xp[d];
      normal3 (o0, t[1], t[2], n);
      *dv += (s2 ? 1 : -1) * dot3 (t[0], n) / 6;
    }
  return 0;
}

/* a flip's change shared among its quad's points inside the surface
   (kind 0, not on the box's faces), keyed by the new edge's points;
   *unb the change if none is */
static void flip_shares (HmPart * P, uint32_t e, const unsigned char * kind,
                         Shares * S, double * unb)
{
  Hmesh * M = P->M;
  double dv;
  uint32_t v[4];
  if (flip_volume (M, e, &dv, v) || dv == 0)
    return;
  double key[6], xc[3], xd[3], pos[4][3];
  point_of (M, v[2], xc), point_of (M, v[3], xd);
  for (int j = 0; j < 4; j++) {      /* owners by position: the points
                                         do not move in a flip */
    double x[3];
    point_of (M, v[j], x);
    for (int d = 0; d < 3; d++)
      pos[j][d] = x[d];
  }
  int lo = memcmp (xc, xd, sizeof (xc)) <= 0;   /* any fixed order */
  memcpy (key, lo ? xc : xd, sizeof (xc));
  memcpy (key + 3, lo ? xd : xc, sizeof (xc));
  int k = 0;
  for (int j = 0; j < 4; j++)
    k += kind[v[j]] == 0 && !hm_domain_faces (M, 0, v[j]);
  if (!k) {
    *unb += dv;
    return;
  }
  for (int j = 0; j < 4; j++)
    if (kind[v[j]] == 0 && !hm_domain_faces (M, 0, v[j]))
      shares_push (S, hm_part_point_owner (P, pos[j]), gid_of (P)[v[j]],
                   key, dv / k);
}

/* the change of the volume a projected point's move makes, g . delta at
   the move (its neighbours as moved before it) */
typedef struct {
  double * dv;
} ProjVolume;

static int project_adjust (Hmesh * M, uint32_t v, double * to,
                           const void * ctx)
{
  const ProjVolume * C = ctx;
  double g[3], x[3];
  if (hm_volume_gradient (M, v, g))
    return 1;
  point_of (M, v, x);
  double dx[3];
  for (int d = 0; d < 3; d++)
    dx[d] = to[d] - x[d];
  C->dv[v] = dot3 (g, dx);
  return 0;
}

/* the projection keeping the volume: each owned point with a gradient
   moved to the reference in rounds, its exact change shared out to it
   and its neighbours off the box's faces (as one process's
   project_keep_volume ()), settled into owe; then a refresh. The moves
   over every process; *bad 1 on a fault */
static long part_project_volume (HmPart * P, const HmRef * R, int owe,
                                 int * bad)
{
  Hmesh * M = P->M;
  hm_part_set_owners (P);
  uint32_t end = hm_end (M, 0);
  double (* to)[3] = grow (NULL, end, sizeof (*to));
  double (* x0)[3] = grow (NULL, end, sizeof (*x0));
  double * dv = calloc (end ? end : 1, sizeof (double));
  unsigned char * go = calloc (end ? end : 1, 1);
  const int32_t * o0 = owner_of (P, 0);
  int me = tree_rank ();
  if (R && R->n)
    hm_foreach (M, 0, v) {
      double g[3];
      if (o0[v] != me || hm_domain_faces (M, 0, v) ||
          hm_volume_gradient (M, v, g))
        continue;
      double x[D], q[D];
      for (int d = 0; d < D; d++)
        x[d] = M->x[d][v];
      hm_ref_closest (R, x, q);
      int same = 1;
      double dx[3] = { 0, 0, 0 };
      for (int d = 0; d < 3; d++) {
        to[v][d] = d < D ? q[d] : 0.;
        x0[v][d] = d < D ? x[d] : 0.;
        if (d < D)
          dx[d] = q[d] - x[d], same &= q[d] == x[d];
      }
      go[v] = (unsigned char) !same;
      dv[v] = dot3 (g, dx);           /* as at the move, unless a
                                         neighbour moved first */
    }
  ProjVolume C = { dv };
  unsigned char * want = grow (NULL, end ? end : 1, 1);
  memcpy (want, go, end);             /* part_moves () clears go */
  long moved = part_moves (P, to, go, project_adjust, &C, NULL, 0, 0);
  if (moved < 0)
    *bad = 1;
  /* the shares of the points that moved (owners as after the moves) */
  Shares S = { NULL, NULL, 0, 0 };
  Ids E = { NULL, 0, 0 }, N = { NULL, 0, 0 };
  const int32_t * o1 = owner_of (P, 0);
  for (uint32_t v = 0; v < end && moved >= 0; v++) {
    if (!want[v] || !hm_alive (M, 0, v))
      continue;
    double x[3];
    point_of (M, v, x);
    if (!memcmp (x, x0[v], sizeof (x)) || dv[v] == 0)
      continue;                       /* refused: no change */
    edges_at (M, v, &E, &N);
    int k = 1;
    for (uint32_t i = 0; i < N.n; i++)
      k += !hm_domain_faces (M, 0, N.v[i]);
    double key[6] = { x0[v][0], x0[v][1], x0[v][2], 0, 0, 0 };
    shares_push (&S, o1[v], gid_of (P)[v], key, dv[v] / k);
    for (uint32_t i = 0; i < N.n; i++)
      if (!hm_domain_faces (M, 0, N.v[i]))
        shares_push (&S, o1[N.v[i]], gid_of (P)[N.v[i]], key, dv[v] / k);
  }
  free (E.v), free (N.v);
  *bad |= shares_settle (P, &S, owe);
  free (S.s), free (S.rank);
  *bad |= hm_part_refresh (P) != 0;
  free (to), free (x0), free (dv), free (go), free (want);
  return moved;
}

/* a give-back's target at the move (give_back_target ()): 1 refuses */
static int give_back_adjust (Hmesh * M, uint32_t v, double * to,
                             const void * ctx)
{
  const double * ow = ctx;
  return give_back_target (M, v, ow[v], to) != 0;
}

/* each owned point owing volume moved along its gradient to give it
   back, in rounds (exact: the volume is linear in one point, and a
   round's points share no triangle); what a refusal leaves into *unb
   (this process's); owe then zero everywhere, and a refresh. 1 on a
   fault */
static int part_give_back (HmPart * P, int owe, double * unb)
{
  Hmesh * M = P->M;
  int bad = 0, me = tree_rank ();
  hm_part_set_owners (P);
  uint32_t end = hm_end (M, 0);
  double (* to)[3] = grow (NULL, end, sizeof (*to));
  double (* x0)[3] = grow (NULL, end, sizeof (*x0));
  unsigned char * go = calloc (end ? end : 1, 1);
  const int32_t * o0 = owner_of (P, 0);
  double * ow = hm_field (M, owe, 0);
  long any = 0;
  hm_foreach (M, 0, v) {
    if (o0[v] != me || ow[v] == 0)
      continue;
    point_of (M, v, x0[v]);
    if (give_back_target (M, v, ow[v], to[v])) {
      *unb += ow[v];                  /* no gradient, or a turn */
      continue;
    }
    go[v] = 1, any++;
  }
  if (hm_part_reduce_sum (any)) {
    unsigned char * want = grow (NULL, end ? end : 1, 1);
    memcpy (want, go, end);           /* part_moves () clears go */
    long moved = part_moves (P, to, go, give_back_adjust, ow, NULL, 0, 0);
    bad |= moved < 0;
    for (uint32_t v = 0; v < end; v++) {
      if (!want[v] || !hm_alive (M, 0, v))
        continue;
      double x[3];
      point_of (M, v, x);
      if (!memcmp (x, x0[v], sizeof (x)))
        *unb += ow[v];                /* refused at the move */
    }
    free (want);
  }
  ow = hm_field (M, owe, 0);
  hm_foreach (M, 0, v)
    ow[v] = 0;
  bad |= hm_part_refresh (P) != 0;
  free (to), free (x0), free (go);
  return bad;
}

/* -------- collapses of short edges, in rounds -------- */

/* the top simplices at v: its triangles, or (a curve) its edges */
static void tops_at (const Hmesh * M, uint32_t v, Ids * T)
{
  if (M->dim == 2)
    triangles_at (M, v, T);
  else
    edges_at (M, v, T, NULL);
}

/* V(e): the points of the tops at e's ends, each once */
static void region_points (const Hmesh * M, uint32_t e, Ids * V, Ids * T)
{
  int m = M->dim;
  V->n = 0;
  for (int i = 0; i < 2; i++) {
    tops_at (M, hm_vertex (M, 1, e, i), T);
    for (uint32_t t = 0; t < T->n; t++)
      for (int j = 0; j <= m; j++)
        ids_push_new (V, hm_vertex (M, m, T->v[t], j));
  }
  for (int i = 0; i < 2; i++)
    ids_push_new (V, hm_vertex (M, 1, e, i));
}

/* the box of top t grown by half the largest cell at its points, as the
   held set's rule (hmesh-mpi.c), and that cell (hcell, if not NULL); -1
   if a point is in no leaf here */
static int top_box_h (Hmesh * M, uint32_t t, double * lo, double * hi,
                      double * hcell)
{
  int m = M->dim;
  double hmax = 0.;
  for (int d = 0; d < D; d++)
    lo[d] = HUGE_VAL, hi[d] = -HUGE_VAL;
  for (int i = 0; i <= m; i++) {
    double x[3];
    point_of (M, hm_vertex (M, m, t, i), x);
    double h = hm_tree_cell_size (M, x);
    if (h <= 0.)
      return -1;
    hmax = fmax (hmax, h);
    for (int d = 0; d < D; d++)
      lo[d] = fmin (lo[d], x[d]), hi[d] = fmax (hi[d], x[d]);
  }
  for (int d = 0; d < D; d++)
    lo[d] -= 0.5 * hmax, hi[d] += 0.5 * hmax;
  if (hcell)
    *hcell = hmax;
  return 0;
}

static int top_box (Hmesh * M, uint32_t t, double * lo, double * hi)
{
  return top_box_h (M, t, lo, hi, NULL);
}

/* a collapse's record, made after it: the global ids of the survivor a
   and of b, a's position and point fields, then (a surface) the opposite
   points c, d, each with the fields of the edge (a, u) */
static void put_collapse (const HmPart * P, HmBuf * b, uint32_t a,
                          uint64_t ga, uint64_t gb, const uint32_t * u,
                          const uint64_t * gu, uint32_t nu)
{
  Hmesh * M = P->M;
  size_t b0 = field_bytes (M, 0), b1 = field_bytes (M, 1);
  unsigned char * f = grow (NULL, (b0 > b1 ? b0 : b1) + 1, 1);
  hm_part_put (b, &ga, sizeof (uint64_t));
  hm_part_put (b, &gb, sizeof (uint64_t));
  for (int d = 0; d < D; d++)
    hm_part_put (b, &M->x[d][a], sizeof (double));
  fields_get (M, 0, a, f);
  hm_part_put (b, f, b0);
  hm_part_put (b, &nu, sizeof (uint32_t));
  for (uint32_t j = 0; j < nu; j++) {
    uint32_t v[2] = { a, u[j] };
    uint32_t s = hm_find (M, 1, v);
    hm_part_put (b, &gu[j], sizeof (uint64_t));
    if (s != HM_NONE)
      fields_get (M, 1, s, f);
    else
      memset (f, 0, b1);              /* not expected */
    hm_part_put (b, f, b1);
  }
  free (f);
}

static int u32_cmp (const void * x, const void * y)
{
  uint32_t a = *(const uint32_t *) x, b = *(const uint32_t *) y;
  return a < b ? -1 : a > b;
}

static int u64_cmp (const void * x, const void * y)
{
  uint64_t a = *(const uint64_t *) x, b = *(const uint64_t *) y;
  return a < b ? -1 : a > b;
}

/* a record replayed on what is held here: b's tops, edges and b made
   again on a (added, with its global id, if only b is held), or a alone
   moved; nothing if neither is held. *at: a here after it, or HM_NONE.
   A point of the record in a region of a winner here (busy, global ids
   sorted): 1, two winners overlapping */
static int replay_collapse (HmPart * P, HmBuf * b, const uint64_t * busy,
                            uint32_t nbusy, uint32_t * at)
{
  Hmesh * M = P->M;
  size_t b0 = field_bytes (M, 0), b1 = field_bytes (M, 1);
  uint64_t ga, gb, gu[2];
  double x[3] = { 0, 0, 0 };
  uint32_t nu, u[2];
  unsigned char * fp = grow (NULL, b0 + 1, 1);
  unsigned char * fu = grow (NULL, 2 * b1 + 1, 1);
  hm_part_get (b, &ga, sizeof (uint64_t));
  hm_part_get (b, &gb, sizeof (uint64_t));
  for (int d = 0; d < D; d++)
    hm_part_get (b, &x[d], sizeof (double));
  hm_part_get (b, fp, b0);
  hm_part_get (b, &nu, sizeof (uint32_t));
  int bad = nu > 2;
  for (uint32_t j = 0; j < nu && j < 2; j++) {
    hm_part_get (b, &gu[j], sizeof (uint64_t));
    hm_part_get (b, fu + j * b1, b1);
    u[j] = local_point (P, gu[j]);
  }
  *at = HM_NONE;
  uint32_t a = local_point (P, ga), v = local_point (P, gb);
  if ((nbusy && bsearch (&ga, busy, nbusy, sizeof (uint64_t), u64_cmp)) ||
      (nbusy && bsearch (&gb, busy, nbusy, sizeof (uint64_t), u64_cmp)))
    bad = 1;
  else if (v == HM_NONE) {
    if (a != HM_NONE) {               /* a alone: moved */
      for (int d = 0; d < D; d++)
        M->x[d][a] = x[d];
      fields_put (M, 0, a, fp);
      M->colour[a] = HM_NO_COLOUR;
      hm_touch (M);
      *at = a;
    }
  }
  else {
    if (a == HM_NONE)
      a = hm_part_point_add (P, ga, x);
    if (a == HM_NONE)
      bad = 1;
    else {
      bad |= collapse_map (M, a, v, x, fp, u, nu < 2 ? nu : 2, fu, 1) != 0;
      *at = a;
    }
  }
  free (fp), free (fu);
  return bad;
}

/* -------- the held sets, as the refresh makes them -------- */

/* the peers (bits by slot) whose held set A_q has the top t: q owns a
   point of t, or t's grown box meets one of q's leaves (as the refresh;
   no box here: the owners only) */
static uint64_t top_holders_h (HmPart * P, int np, const int * peer,
                               uint32_t t, double * hcell)
{
  Hmesh * M = P->M;
  int m = M->dim;
  const int32_t * o0 = owner_of (P, 0);
  uint64_t mask = 0;
  if (hcell)
    *hcell = 0.;                      /* unknown: the boxes tested */
  if (!np)
    return 0;
  for (int j = 0; j <= m; j++) {
    int s = peer_slot (peer, np, o0[hm_vertex (M, m, t, j)]);
    if (s >= 0)
      mask |= (uint64_t) 1 << s;
  }
  double lo[3], hi[3];
  if (top_box_h (M, t, lo, hi, hcell) == 0)
    mask |= hm_part_box_reach (P, np, peer, lo, hi);   /* every peer */
  return mask;
}

static uint64_t top_holders (HmPart * P, int np, const int * peer,
                             uint32_t t)
{
  return top_holders_h (P, np, peer, t, NULL);
}

/* t in A here */
static int top_held_here (HmPart * P, uint32_t t)
{
  Hmesh * M = P->M;
  const int32_t * o0 = owner_of (P, 0);
  for (int j = 0; j <= M->dim; j++)
    if (o0[hm_vertex (M, M->dim, t, j)] == P->rank)
      return 1;
  double lo[3], hi[3];
  return top_box (M, t, lo, hi) == 0 && hm_part_box_meets (P, lo, hi);
}

/* the owners again at the points of top t, its edges and t (the min
   rule) */
static void own_top (HmPart * P, uint32_t t)
{
  Hmesh * M = P->M;
  int m = M->dim;
  int32_t * o0 = owner_of (P, 0), * o1 = owner_of (P, 1),
    * om = owner_of (P, m);
  uint32_t v[3];
  int32_t r = INT32_MAX;
  for (int j = 0; j <= m; j++) {
    double x[3];
    v[j] = hm_vertex (M, m, t, j);
    point_of (M, v[j], x);
    o0[v[j]] = hm_part_point_owner (P, x);
    r = o0[v[j]] < r ? o0[v[j]] : r;
  }
  if (m == 2)
    for (int i = 0; i < 3; i++)
      for (int j = i + 1; j < 3; j++) {
        uint32_t w[2] = { v[i], v[j] };
        uint32_t e = hm_find (M, 1, w);
        if (e != HM_NONE)
          o1[e] = o0[v[i]] < o0[v[j]] ? o0[v[i]] : o0[v[j]];
      }
  om[t] = r;
}

/* the owners again at the tops at the points pts */
static void own_at (HmPart * P, const Ids * pts, Ids * T)
{
  for (uint32_t i = 0; i < pts->n; i++)
    if (hm_alive (P->M, 0, pts->v[i])) {
      tops_at (P->M, pts->v[i], T);
      for (uint32_t t = 0; t < T->n; t++)
        own_top (P, T->v[t]);
    }
}

/* the tops at the points pts not in A here dropped, then their edges and
   points left bare and not owned here */
static void drop_at (HmPart * P, const Ids * pts, Ids * T)
{
  Hmesh * M = P->M;
  int m = M->dim, me = P->rank;
  Ids F = { NULL, 0, 0 };
  for (uint32_t i = 0; i < pts->n; i++) {
    if (!hm_alive (M, 0, pts->v[i]))
      continue;
    tops_at (M, pts->v[i], T);
    for (uint32_t t = 0; t < T->n; t++) {
      uint32_t s = T->v[t];
      if (!hm_alive (M, m, s) || top_held_here (P, s))
        continue;
      for (int j = 0; j <= m; j++)
        ids_push (&F, hm_vertex (M, m, s, j));
      hm_remove (M, m, s);
    }
  }
  const int32_t * o0 = owner_of (P, 0), * o1 = owner_of (P, 1);
  if (m == 2)
    for (uint32_t i = 0; i < F.n; i += 3)
      for (int j = 0; j < 3; j++)
        for (int k = j + 1; k < 3; k++) {
          uint32_t w[2] = { F.v[i + j], F.v[i + k] };
          uint32_t e = hm_find (M, 1, w);
          if (e != HM_NONE && o1[e] != me && hm_use (M, 1, e) == HM_NONE)
            hm_remove (M, 1, e);
        }
  for (uint32_t i = 0; i < F.n; i++) {
    uint32_t v = F.v[i];
    if (hm_alive (M, 0, v) && o0[v] != me && hm_use (M, 0, v) == HM_NONE)
      hm_remove (M, 0, v);
  }
  free (F.v);
}

/* the peers that may decide a collapse whose region holds v: each owns an
   end u of its edge, v a point of a top at the other end w, so
   |v - u| < |v - w| + |e| < HM_EDGE_FACTOR h (v) + lmin (edges shorter
   than their cells): the peers whose leaves the box of that radius around
   v meets (doc/remesh.tex, "the tags"). The box lies in v's leaf and the
   leaves touching it (2r < 4h, a leaf at least 16 cells and its
   neighbours at least half as wide), so a leaf no peer's leaf touches
   gives none, with no box test: most points. memo for
   hm_part_leaf_reach (), the call's */
static int near_peers (HmPart * P, int np, const int * peer, uint32_t v,
                       double lmin, unsigned char * mark, uint64_t * memo)
{
  double x[3], lo[3], hi[3];
  memset (mark, 0, (size_t) np + 1);
  point_of (P->M, v, x);
  uint32_t lq = hm_tree_locate (P->M, x);
  if (lq == HM_NONE)
    return -1;                        /* a held point in no leaf here */
  double h = tree_get_size () / ((double) tree_get_block_m () *
                 (double) (1L << tree_caches ()->leaves[lq].p.level));
  double r = HM_EDGE_FACTOR * h + lmin;
  for (int d = 0; d < 3; d++)
    lo[d] = d < D ? x[d] - r : 0., hi[d] = d < D ? x[d] + r : 0.;
  if (!hm_part_leaf_reach (P, np, peer, lq, memo)) {
#ifdef HM_REMESH_CHECK
    if (hm_part_box_reach (P, np, peer, lo, hi)) {
      fprintf (stderr, "hmesh-remesh: a point inside reaches a peer\n");
      abort ();
    }
#endif
    return 0;                         /* inside: no peer's leaf near */
  }
  /* every peer from one set of corners: the box is 2r < 4h wide (lmin <
     h, HM_EDGE_FACTOR 1), the leaves it meets at least 8h (lemma
     "band"), so its corners hold them (doc/remesh.tex, "Corner probes") */
  uint64_t to = hm_part_box_reach (P, np, peer, lo, hi);
  for (int q = 0; q < np; q++)
    mark[q] = (unsigned char) (to >> q & 1);
  return 0;
}

/* the sections a..., each a count (n, 4 bytes) and its bytes, then the
   entries, into one message; the sections freed */
static void put_sections (HmBuf * out, int ns, HmBuf * sec,
                          const uint32_t * n, HmBuf * ent)
{
  for (int i = 0; i < ns; i++) {
    hm_part_put (out, &n[i], sizeof (uint32_t));
    if (sec[i].n)
      hm_part_put (out, sec[i].p, sec[i].n);
    free (sec[i].p);
    memset (&sec[i], 0, sizeof (HmBuf));
  }
  if (ent->n)
    hm_part_put (out, ent->p, ent->n);
  free (ent->p);
  memset (ent, 0, sizeof (HmBuf));
}

/* what is left of b (entries) into rest */
static void rest_of (HmBuf * b, HmBuf * rest)
{
  if (b->at < b->n)
    hm_part_put (rest, b->p + b->at, b->n - b->at);
}

/* the global ids of top t's points, b read as a, sorted: a preimage's key */
static void mapped_key (const HmPart * P, uint32_t t, uint64_t ga,
                        uint64_t gb, uint64_t * k)
{
  Hmesh * M = P->M;
  int m = M->dim;
  for (int j = 0; j < 3; j++)
    k[j] = 0;
  for (int j = 0; j <= m; j++) {
    k[j] = gid_of (P)[hm_vertex (M, m, t, j)];
    if (k[j] == gb)
      k[j] = ga;
  }
  qsort (k, (size_t) m + 1, sizeof (uint64_t), u64_cmp);
}

#ifdef HM_REMESH_CHECK
/* a test of the propositions of doc/remesh.tex, "the replay", for the
   tests, after a round: (H1) every top held and not owned is held by its
   owner with the same positions; (H2) every top held is in A here; (H3)
   every top owned is held by every peer whose A has it. The faults */
static int check_held_sets (HmPart * P, int np, const int * peer)
{
  Hmesh * M = P->M;
  int m = M->dim, me = P->rank, bad[3] = { 0, 0, 0 };
  const int32_t * om = owner_of (P, m);
  HmBuf * send = calloc ((size_t) np + 1, sizeof (HmBuf));
  HmBuf * recv = calloc ((size_t) np + 1, sizeof (HmBuf));
  hm_foreach (M, m, t) {
    uint64_t mask = 0;
    unsigned char kind;
    if (om[t] != me) {
      bad[1] += !top_held_here (P, t);
      int slot = peer_slot (peer, np, om[t]);
      if (slot < 0) {
        bad[0]++;
        continue;
      }
      mask = (uint64_t) 1 << slot, kind = 0;
    }
    else
      mask = top_holders (P, np, peer, t), kind = 1;
    for (int q = 0; q < np; q++)
      if (mask >> q & 1) {
        hm_part_put (&send[q], &kind, 1);
        for (int j = 0; j <= m; j++) {
          uint32_t v = hm_vertex (M, m, t, j);
          hm_part_put (&send[q], &gid_of (P)[v], sizeof (uint64_t));
          for (int d = 0; d < D; d++)
            hm_part_put (&send[q], &M->x[d][v], sizeof (double));
        }
      }
  }
  hm_part_exchange (np, peer, send, recv, 810);
  for (int q = 0; q < np; q++) {
    while (recv[q].at < recv[q].n) {
      unsigned char kind;
      uint32_t v[3];
      int ok = 1;
      hm_part_get (&recv[q], &kind, 1);
      for (int j = 0; j <= m; j++) {
        uint64_t g;
        double x[3];
        hm_part_get (&recv[q], &g, sizeof (g));
        for (int d = 0; d < D; d++)
          hm_part_get (&recv[q], &x[d], sizeof (double));
        v[j] = local_point (P, g);
        if (v[j] == HM_NONE)
          ok = 0;
        else
          for (int d = 0; d < D; d++)
            ok &= M->x[d][v[j]] == x[d];
      }
      if (!ok || hm_find (M, m, v) == HM_NONE)
        bad[kind ? 2 : 0]++;
    }
    free (send[q].p), free (recv[q].p);
  }
  free (send), free (recv);
  if (bad[0] || bad[1] || bad[2])
    fprintf (stderr, "hmesh-remesh: rank %d: held tops: %d not current "
             "(H1), %d not in A (H2), %d of A missing at a peer (H3)\n",
             me, bad[0], bad[1], bad[2]);
  return bad[0] + bad[1] + bad[2];
}
#endif

/* v's tops all in A of the owner of u, a point in one of its leaves:
   |u - v| <= h (v) / 2 puts u in every top at v's box grown by half its
   largest cell (0.49: a margin for the rounding of the boxes); the cell
   unknown here: no */
static int near_enough (Hmesh * M, uint32_t u, uint32_t v)
{
  double xu[3], xv[3];
  point_of (M, u, xu), point_of (M, v, xv);
  double h = hm_tree_cell_size (M, xv);
  return h > 0. && dist3 (xu, xv) <= 0.49 * h;
}

/* pushes: the stars a decider lacks, from their points' owners; the
   masks (by point, by top: the peers sent to) kept from call to call's
   round, cleared through the lists of what was set */
typedef struct {
  uint64_t * pmask, * tmask;
  uint32_t pcap, tcap;
  Ids pv, pt;
  HmBuf * sec, * ent;                 /* by peer: gids of the points, the
                                         tops' entries */
  uint32_t * nsec;
} Pushes;

static void pushes_begin (HmPart * P, int np, Pushes * S)
{
  Hmesh * M = P->M;
  uint32_t end0 = hm_end (M, 0), endm = hm_end (M, M->dim);
  if (end0 + 1 > S->pcap) {
    S->pmask = grow (S->pmask, end0 + 1, sizeof (uint64_t));
    memset (S->pmask + S->pcap, 0, (end0 + 1 - S->pcap) * sizeof (uint64_t));
    S->pcap = end0 + 1;
  }
  if (endm + 1 > S->tcap) {
    S->tmask = grow (S->tmask, endm + 1, sizeof (uint64_t));
    memset (S->tmask + S->tcap, 0, (endm + 1 - S->tcap) * sizeof (uint64_t));
    S->tcap = endm + 1;
  }
  S->pv.n = S->pt.n = 0;
  S->sec = calloc ((size_t) np + 1, sizeof (HmBuf));
  S->ent = calloc ((size_t) np + 1, sizeof (HmBuf));
  S->nsec = calloc ((size_t) np + 1, sizeof (uint32_t));
}

/* St (v), v owned here, to the peer of slot slot: its gid, and the
   entries of the tops at v not in that peer's A (once each) */
static void push_star (HmPart * P, int np, const int * peer, Pushes * S,
                       int slot, uint32_t v, Ids * T)
{
  Hmesh * M = P->M;
  uint64_t bit = (uint64_t) 1 << slot;
  if (S->pmask[v] & bit)
    return;
  if (!S->pmask[v])
    ids_push (&S->pv, v);
  S->pmask[v] |= bit;
  hm_part_put (&S->sec[slot], &gid_of (P)[v], sizeof (uint64_t));
  S->nsec[slot]++;
  tops_at (M, v, T);
  for (uint32_t t = 0; t < T->n; t++) {
    uint32_t s = T->v[t];
    if (S->tmask[s] & bit)
      continue;
    if (!S->tmask[s])
      ids_push (&S->pt, s);
    S->tmask[s] |= bit;
    if (!(top_holders (P, np, peer, s) & bit))
      hm_part_put_closure (P, &S->ent[slot], M->dim, s);
  }
}

/* the pushes exchanged (tags tag, tag + 1), inserted; the points whose
   stars came, into pushed, their tops' owners set. Nonzero: a bug */
static int pushes_end (HmPart * P, int np, const int * peer, Pushes * S,
                       int tag, Ids * pushed, Ids * T)
{
  int bad = 0;
  for (uint32_t i = 0; i < S->pv.n; i++)
    S->pmask[S->pv.v[i]] = 0;
  for (uint32_t i = 0; i < S->pt.n; i++)
    S->tmask[S->pt.v[i]] = 0;
  HmBuf * send = calloc ((size_t) np + 1, sizeof (HmBuf));
  HmBuf * recv = calloc ((size_t) np + 1, sizeof (HmBuf));
  for (int q = 0; q < np; q++)
    if (S->nsec[q] || S->ent[q].n)
      put_sections (&send[q], 1, &S->sec[q], &S->nsec[q], &S->ent[q]);
  hm_part_exchange (np, peer, send, recv, tag);
  uint64_t * pg = NULL;
  uint32_t npg = 0;
  HmBuf * rest = calloc ((size_t) np + 1, sizeof (HmBuf));
  for (int q = 0; q < np; q++) {
    if (recv[q].n) {
      uint32_t k;
      hm_part_get (&recv[q], &k, sizeof (uint32_t));
      pg = grow (pg, npg + k + 1, sizeof (uint64_t));
      hm_part_get (&recv[q], pg + npg, k * sizeof (uint64_t));
      npg += k;
      rest_of (&recv[q], &rest[q]);
    }
    free (send[q].p), free (recv[q].p);
  }
  bad |= hm_part_insert (P, np, rest) != 0;
  for (int q = 0; q < np; q++)
    free (rest[q].p);
  free (rest);
  pushed->n = 0;
  for (uint32_t i = 0; i < npg; i++) {
    uint32_t v = local_point (P, pg[i]);
    if (v == HM_NONE)
      bad = 1;                        /* its star came: a bug */
    else
      ids_push (pushed, v);
  }
  free (pg), free (send), free (recv);
  free (S->sec), free (S->ent), free (S->nsec);
  S->sec = S->ent = NULL, S->nsec = NULL;
  own_at (P, pushed, T);
  return bad;
}

static void pushes_free (Pushes * S)
{
  free (S->pmask), free (S->tmask), free (S->pv.v), free (S->pt.v);
}

/* the short edges held, kept from round to round: dead or long ones out,
   the edges of the tops at the changed points in */
static void short_update (Hmesh * M, double lmin, Ids * S,
                          unsigned char ** in, uint32_t * cap,
                          const Ids * changed, Ids * T)
{
  int m = M->dim;
  uint32_t end1 = hm_end (M, 1);
  if (end1 + 1 > *cap) {
    *in = grow (*in, end1 + 1, 1);
    memset (*in + *cap, 0, end1 + 1 - *cap);
    *cap = end1 + 1;
  }
  uint32_t n = 0;
  for (uint32_t i = 0; i < S->n; i++) {
    uint32_t e = S->v[i];
    if (hm_alive (M, 1, e) && edge_length (M, e) < lmin)
      S->v[n++] = e;
    else
      (*in)[e] = 0;
  }
  S->n = n;
  for (uint32_t i = 0; changed && i < changed->n; i++) {
    if (!hm_alive (M, 0, changed->v[i]))
      continue;
    tops_at (M, changed->v[i], T);
    for (uint32_t t = 0; t < T->n; t++)
      for (int j = 0; j <= m; j++)
        for (int k = j + 1; k <= m; k++) {
          uint32_t w[2] = { hm_vertex (M, m, T->v[t], j),
                            hm_vertex (M, m, T->v[t], k) };
          uint32_t e = m == 1 ? T->v[t] : hm_find (M, 1, w);
          if (e != HM_NONE && !(*in)[e] && edge_length (M, e) < lmin)
            (*in)[e] = 1, ids_push (S, e);
        }
  }
  /* in id order, which is the mesh's order in memory (owned first, along
     the curve): the candidates' stars are visited as they are stored */
  if (S->n)
    qsort (S->v, S->n, sizeof (uint32_t), u32_cmp);
}

/*
.. A round of collapses (doc/remesh.tex, "collapses without a fetch"):
.. every process holds the tops of its held set A_r (it owns a point of
.. them, or their grown box meets its leaves), current. The short edges
.. held are listed once and kept (short_update ()): a collapse changes
.. lengths and owners only at its moved point.
..   1. pushes: for each short edge f decided by another process q, at a
..      point v owned here that q's tests read (an end, an opposite
..      point), the tops at v not in A_q, to q (tag 770): every decider
..      then holds the stars of a, b, c, d whole;
..   2. the candidates: the short edges owned here, the one-process tests;
..      keys (the length class, then a hash), tags on V(e) = N[a] u N[b];
..   3. the tags to the peers that may decide a collapse whose region
..      holds the point (near_peers (), tag 790);
..   4. the winners collapse here; a record (put_collapse ()) to every
..      peer whose A has a top at a or b, the closures of the tops at a
..      after to the peers whose A they enter without a preimage there;
..      the pushed tops dropped (drop_at ());
..   5. the records replayed, the closures put in (tag 800); owners again
..      and the tops left out of A dropped at the changed points.
.. Until no process has a candidate; a refused collapse is not tried
.. again by the call. Then the refresh. The collapses over every process,
.. or -1 (a bug). -DHM_REMESH_CHECK (the tests): each round checks the
.. held sets against A at the owners (check_held_sets ())
*/
enum { ST_UNKNOWN, ST_FAILED, ST_PASSED };

/* volume: each collapse at hm_collapse_point (), the point that keeps
   the enclosed volume (refused where there is none), as one process's
   hm_remesh () */
static long part_collapse_short (HmPart * P, double lmin, double lmax,
                                 int volume)
{
  Hmesh * M = P->M;
  int m = M->dim, me = tree_rank (), bad = 0;
  if (m < 1 || m > 2 || !(lmin > 0))
    return 0;
  const int * peer;
  int np = hm_part_peers (&peer);
  if (hm_part_reduce_sum (np > 64)) {
    if (np > 64)
      fprintf (stderr, "hmesh-remesh: more than 64 peers\n");
    return -1;
  }
  unsigned char * mark = grow (NULL, (size_t) np + 1, 1);
  uint64_t * memo = np ? hm_part_leaf_memo () : NULL;   /* leaves' peers */
  double * refused = NULL;            /* by edge id: its length */
  uint32_t rcap = 0;
  Ids T = { NULL, 0, 0 }, V = { NULL, 0, 0 }, S = { NULL, 0, 0 },
    changed = { NULL, 0, 0 };
  unsigned char * inS = NULL;
  uint32_t scap = 0;
  Pushes PS = { 0 };
  EdgeKey * K = NULL;                 /* by edge id: its key, */
  unsigned char * st = NULL;          /* its tests' result, kept */
  uint32_t kcap = 0;
  long made = 0;
  hm_part_set_owners (P);
  hm_foreach (M, 1, e)
    if (edge_length (M, e) < lmin)
      ids_push (&S, e);
  {
    uint32_t end1 = hm_end (M, 1);
    inS = calloc (end1 + 1, 1), scap = end1 + 1;
    for (uint32_t i = 0; i < S.n; i++)
      inS[S.v[i]] = 1;
  }
  for (int round = 0; ; round++) {
    const int32_t * o0 = owner_of (P, 0), * o1 = owner_of (P, 1);

    /* 1. the pushes */
    pushes_begin (P, np, &PS);
    for (uint32_t i = 0; i < S.n; i++) {
      uint32_t f = S.v[i];
      if (!hm_alive (M, 1, f) || o1[f] == me)
        continue;
      uint32_t pts[4], n = 0;
      pts[n++] = hm_vertex (M, 1, f, 0), pts[n++] = hm_vertex (M, 1, f, 1);
      if (m == 2) {
        triangles_on (M, f, &T);
        for (uint32_t t = 0; t < T.n && n < 4; t++)
          pts[n++] = third (M, T.v[t], pts[0], pts[1]);
      }
      /* the decider's end: its tops at v are in A_q when v is within half
         a cell of it (doc/remesh.tex, "the push condition") */
      uint32_t u = o0[pts[0]] == o1[f] ? pts[0] : pts[1];
      for (uint32_t j = 0; j < n; j++) {
        uint32_t v = pts[j];
        if (o0[v] != me || near_enough (M, u, v))
          continue;
        int slot = peer_slot (peer, np, o1[f]);
        if (slot < 0)
          bad = 1;                    /* not a peer's: a bug */
        else
          push_star (P, np, peer, &PS, slot, v, &T);
      }
    }
    Ids pushed = { NULL, 0, 0 };      /* the points pushed here */
    bad |= pushes_end (P, np, peer, &PS, 770, &pushed, &T);
    uint32_t end0;
    HmBuf * send, * recv, * ent;
    o0 = owner_of (P, 0), o1 = owner_of (P, 1);

    /* 2. the candidates: the one-process tests on the whole stars */
    uint32_t end1 = hm_end (M, 1);
    end0 = hm_end (M, 0);
    if (end1 + 1 > kcap) {
      K = grow (K, end1 + 1, sizeof (EdgeKey));
      st = grow (st, end1 + 1, 1);
      memset (st + kcap, 0, end1 + 1 - kcap);
      kcap = end1 + 1;
    }
    EdgeKey * tag = grow (NULL, end0 + 1, sizeof (EdgeKey));
    unsigned char * tagged = calloc (end0 + 1, 1);
    Ids own = { NULL, 0, 0 }, tv = { NULL, 0, 0 };
    for (uint32_t i = 0; i < S.n; i++) {
      uint32_t e = S.v[i];
      if (!hm_alive (M, 1, e) || o1[e] != me)
        continue;
      double l = edge_length (M, e);
      if (!(l < lmin) || (e < rcap && refused[e] == l))
        continue;
      /* the result of the tests kept while nothing they read changed */
      if (st[e] == ST_FAILED)
        continue;
      if (st[e] != ST_PASSED) {
        uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
        double xx[3], pd[D];
        collapse_to (M, e, xx);
        int nopoint = volume && hm_collapse_point (M, e, xx);
        for (int d = 0; d < D; d++)
          pd[d] = xx[d];
        /* a star pushed here: not kept (its changes are not seen here) */
        int keep = 1;
        uint32_t uo = o0[a] == me ? a : b;
        uint32_t rv[4], nr = 0;
        rv[nr++] = a, rv[nr++] = b;
        if (m == 2) {
          triangles_on (M, e, &T);
          for (uint32_t t = 0; t < T.n && nr < 4; t++)
            rv[nr++] = third (M, T.v[t], a, b);
        }
        for (uint32_t j = 0; j < nr && keep; j++)
          keep = o0[rv[j]] == me || near_enough (M, uo, rv[j]);
        if (nopoint || !hm_inside (M, pd) ||
            !collapse_allowed (M, e, a, b, xx, lmax)) {
          st[e] = keep ? ST_FAILED : ST_UNKNOWN;
          continue;
        }
        edge_key (M, e, lmin, -1, &K[e]);
        st[e] = keep ? ST_PASSED : ST_UNKNOWN;
      }
      ids_push (&own, e);
      region_points (M, e, &V, &T);
      for (uint32_t j = 0; j < V.n; j++) {
        uint32_t v = V.v[j];
        if (!tagged[v])
          ids_push (&tv, v);
        if (!tagged[v] || key_cmp (&K[e], &tag[v]) < 0)
          tag[v] = K[e], tagged[v] = 1;
      }
    }

    /* 3. the tags with the peers that may decide at each point */
    send = calloc ((size_t) np + 1, sizeof (HmBuf));
    recv = calloc ((size_t) np + 1, sizeof (HmBuf));
    for (uint32_t i = 0; i < tv.n && np; i++) {
      uint32_t v = tv.v[i];
      if (near_peers (P, np, peer, v, lmin, mark, memo)) {
        bad = 1;
        continue;
      }
      for (int q = 0; q < np; q++)
        if (mark[q]) {
          hm_part_put (&send[q], &gid_of (P)[v], sizeof (uint64_t));
          hm_part_put (&send[q], &tag[v], sizeof (EdgeKey));
        }
    }
    hm_part_exchange (np, peer, send, recv, 790);
    for (int q = 0; q < np; q++) {
      while (recv[q].at < recv[q].n) {
        uint64_t g;
        EdgeKey k;
        hm_part_get (&recv[q], &g, sizeof (g));
        hm_part_get (&recv[q], &k, sizeof (k));
        uint32_t u = hm_part_local (P, g);
        if (u != HM_NONE && u < end0 &&
            (!tagged[u] || key_cmp (&k, &tag[u]) < 0))
          tag[u] = k, tagged[u] = 1;
      }
      free (send[q].p), free (recv[q].p);
    }
    free (send), free (recv), free (tv.v);

    /* 4. the winners: made here, told */
    Ids win = { NULL, 0, 0 };
    for (uint32_t i = 0; i < own.n; i++) {
      uint32_t e = own.v[i];
      region_points (M, e, &V, &T);
      int wins = 1;
      for (uint32_t j = 0; j < V.n && wins; j++)
        wins = key_cmp (&tag[V.v[j]], &K[e]) == 0;
      if (wins)
        ids_push (&win, e);
    }
    HM_TRACE (P, "collapse", round, 0, 1, &own, &win);
    uint64_t * busy = NULL;           /* their regions' global ids */
    uint32_t nbusy = 0;
    for (uint32_t i = 0; i < win.n; i++) {
      region_points (M, win.v[i], &V, &T);
      busy = grow (busy, nbusy + V.n + 1, sizeof (uint64_t));
      for (uint32_t j = 0; j < V.n; j++)
        busy[nbusy++] = gid_of (P)[V.v[j]];
    }
    if (nbusy)
      qsort (busy, nbusy, sizeof (uint64_t), u64_cmp);
    HmBuf * rec = calloc ((size_t) np + 1, sizeof (HmBuf));
    HmBuf * cg = calloc ((size_t) np + 1, sizeof (HmBuf));
    ent = calloc ((size_t) np + 1, sizeof (HmBuf));
    uint32_t * nrec = calloc ((size_t) np + 1, sizeof (uint32_t));
    uint32_t * ncg = calloc ((size_t) np + 1, sizeof (uint32_t));
    changed.n = 0;
    uint64_t (* pk)[3] = NULL;        /* the preimages: keys and holders */
    uint64_t * pm = NULL;
    for (uint32_t i = 0; i < win.n; i++) {
      uint32_t e = win.v[i];
      uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
      double l = edge_length (M, e);
      uint64_t ga = gid_of (P)[a], gb = gid_of (P)[b];
      /* the tops at a and b: their holders (the receivers), their keys */
      uint64_t recv_mask = 0;
      uint32_t npk = 0;
      for (int j = 0; j < 2; j++) {
        tops_at (M, j ? b : a, &T);
        pk = grow (pk, npk + T.n + 1, sizeof (*pk));
        pm = grow (pm, npk + T.n + 1, sizeof (uint64_t));
        for (uint32_t t = 0; t < T.n; t++) {
          pm[npk] = top_holders (P, np, peer, T.v[t]);
          recv_mask |= pm[npk];
          mapped_key (P, T.v[t], ga, gb, pk[npk]);
          npk++;
        }
      }
      uint32_t u[2], nu = 0;
      uint64_t gu[2];
      if (m == 2) {
        triangles_on (M, e, &T);
        for (uint32_t t = 0; t < T.n && nu < 2; t++) {
          u[nu] = third (M, T.v[t], a, b);
          gu[nu] = gid_of (P)[u[nu]];
          nu++;
        }
      }
      double xv[3];                   /* the volume's point: its stars, the
                                         region's, are as tested */
      int vbad = volume && hm_collapse_point (M, e, xv);
      uint32_t s = vbad ? HM_NONE :
        collapse_core (M, e, volume ? xv : NULL, lmax);
      if (s == HM_NONE) {             /* refused: not tried again */
        if (e >= rcap) {
          uint32_t cap = hm_end (M, 1) > e + 1 ? hm_end (M, 1) : e + 1;
          refused = grow (refused, cap, sizeof (double));
          for (uint32_t r = rcap; r < cap; r++)
            refused[r] = NAN;
          rcap = cap;
        }
        refused[e] = l;
        continue;
      }
      /* the point's fields are made between a's and b's, the nearer end's
         for those not real: the partition's global id among them, which
         must stay a's */
      gid_of (P)[a] = ga;
      made++;
      ids_push (&changed, a);
      Ids one = { &a, 1, 1 };
      own_at (P, &one, &T);
      HmBuf out = { NULL, 0, 0, 0 };
      put_collapse (P, &out, a, ga, gb, u, gu, nu);
      for (int q = 0; q < np; q++)
        if (recv_mask >> q & 1)
          hm_part_put (&rec[q], out.p, out.n), nrec[q]++;
      free (out.p);
      /* the tops at a after, to the peers whose A they enter with no
         preimage there */
      uint64_t named = 0;
      tops_at (M, a, &T);
      for (uint32_t t = 0; t < T.n; t++) {
        uint64_t k[3], pre = 0;
        mapped_key (P, T.v[t], ga, gb, k);
        for (uint32_t j = 0; j < npk; j++)
          if (!memcmp (k, pk[j], sizeof (k)))
            pre |= pm[j];
        uint64_t to = top_holders (P, np, peer, T.v[t]) & ~pre;
        for (int q = 0; q < np; q++)
          if (to >> q & 1) {
            if (!(named >> q & 1)) {
              hm_part_put (&cg[q], &ga, sizeof (uint64_t));
              ncg[q]++;
              named |= (uint64_t) 1 << q;
            }
            hm_part_put_closure (P, &ent[q], m, T.v[t]);
          }
      }
    }
    free (pk), free (pm);
    /* the pushed tops not in A here, and those the collapses moved out */
    drop_at (P, &pushed, &T);
    drop_at (P, &changed, &T);
    free (pushed.v);

    /* 5. the records and closures: replayed, put in */
    send = calloc ((size_t) np + 1, sizeof (HmBuf));
    recv = calloc ((size_t) np + 1, sizeof (HmBuf));
    for (int q = 0; q < np; q++)
      if (nrec[q] || ncg[q] || ent[q].n) {
        HmBuf two[2] = { rec[q], cg[q] };
        uint32_t n2[2] = { nrec[q], ncg[q] };
        put_sections (&send[q], 2, two, n2, &ent[q]);
      }
      else
        free (rec[q].p), free (cg[q].p), free (ent[q].p);
    hm_part_exchange (np, peer, send, recv, 800);
    {
      HmBuf * rest = calloc ((size_t) np + 1, sizeof (HmBuf));
      uint64_t * cgid = NULL;
      uint32_t ncgid = 0;
      for (int q = 0; q < np; q++) {
        if (recv[q].n) {
          uint32_t n;
          hm_part_get (&recv[q], &n, sizeof (uint32_t));
          for (uint32_t r = 0; r < n; r++) {
            uint32_t at;
            bad |= replay_collapse (P, &recv[q], busy, nbusy, &at);
            if (at != HM_NONE)
              ids_push (&changed, at);
          }
          hm_part_get (&recv[q], &n, sizeof (uint32_t));
          cgid = grow (cgid, ncgid + n + 1, sizeof (uint64_t));
          hm_part_get (&recv[q], cgid + ncgid, n * sizeof (uint64_t));
          ncgid += n;
          rest_of (&recv[q], &rest[q]);
        }
        free (send[q].p), free (recv[q].p);
      }
      bad |= hm_part_insert (P, np, rest) != 0;
      for (int q = 0; q < np; q++)
        free (rest[q].p);
      free (rest);
      for (uint32_t i = 0; i < ncgid; i++) {
        uint32_t v = local_point (P, cgid[i]);
        if (v == HM_NONE)
          bad = 1;
        else
          ids_push (&changed, v);
      }
      free (cgid);
    }
    free (send), free (recv), free (rec), free (cg), free (ent), free (nrec),
      free (ncg), free (busy);
    own_at (P, &changed, &T);
    drop_at (P, &changed, &T);
    HM_TRACE (P, "collapse", round, 1, 1, NULL, NULL);
#ifdef HM_REMESH_CHECK
    bad |= check_held_sets (P, np, peer) != 0;
#endif
    /* the tests' results forgotten where they may change: every edge of a
       top at a changed point or a neighbour of one (an end or an opposite
       point of the edge is within one edge of a moved or removed point) */
    {
      Ids N = { NULL, 0, 0 }, E = { NULL, 0, 0 };
      for (uint32_t i = 0; i < changed.n; i++) {
        uint32_t v = changed.v[i];
        if (!hm_alive (M, 0, v))
          continue;
        edges_at (M, v, &E, &N);
        ids_push (&N, v);
        for (uint32_t j = 0; j < N.n; j++) {
          tops_at (M, N.v[j], &T);
          for (uint32_t t = 0; t < T.n; t++)
            for (int x = 0; x <= m; x++)
              for (int y = x + 1; y <= m; y++) {
                uint32_t w[2] = { hm_vertex (M, m, T.v[t], x),
                                  hm_vertex (M, m, T.v[t], y) };
                uint32_t g = m == 1 ? T.v[t] : hm_find (M, 1, w);
                if (g != HM_NONE && g < kcap)
                  st[g] = ST_UNKNOWN;
              }
        }
      }
      free (N.v), free (E.v);
    }
    short_update (M, lmin, &S, &inS, &scap, &changed, &T);
    long left = hm_part_reduce_sum ((long) own.n);
    free (own.v), free (win.v), free (tag), free (tagged);
    if (!left)
      break;
  }
  hm_part_set_owners (P);
  bad |= (P->deferred ? hm_part_compact (P) : hm_part_refresh (P)) != 0;
  HM_TRACE (P, "refresh", 0, 1, 0, NULL, NULL);
  free (mark), free (memo), free (refused), free (T.v), free (V.v),
    free (S.v), free (changed.v), free (inS), pushes_free (&PS),
    free (K), free (st);
  if (hm_part_reduce_sum (bad)) {
    if (bad)
      fprintf (stderr, "hmesh-remesh: rank %d: the collapses went wrong\n",
               me);
    return -1;
  }
  P->mine += made;
  return hm_part_reduce_sum (made);
}

/* -------- flips toward even valences, in rounds -------- */

/* after flips or splits: the owners of the points pts from the from-th
   (those from records: every point a record brings is one; the others'
   owners known, no point moves), then of the tops at pts from the
   tfrom-th and their edges by the min rule (flips: 0, a new edge joins
   known points; splits: from, every new top is at a new point) */
static void own_changed (HmPart * P, const Ids * pts, uint32_t from,
                         uint32_t tfrom, Ids * T)
{
  Hmesh * M = P->M;
  int m = M->dim;
  int32_t * o0 = owner_of (P, 0), * o1 = owner_of (P, 1),
    * om = owner_of (P, m);
  for (uint32_t i = from; i < pts->n; i++)
    if (hm_alive (M, 0, pts->v[i])) {
      double x[3];
      point_of (M, pts->v[i], x);
      o0[pts->v[i]] = hm_part_point_owner (P, x);
    }
  for (uint32_t i = tfrom; i < pts->n; i++) {
    if (!hm_alive (M, 0, pts->v[i]))
      continue;
    tops_at (M, pts->v[i], T);
    for (uint32_t t = 0; t < T->n; t++) {
      uint32_t s = T->v[t];
      int32_t r[3];
      for (int j = 0; j <= m; j++)
        r[j] = o0[hm_vertex (M, m, s, j)];
      if (m == 2)
        for (int j = 0; j < 3; j++) {
          int32_t a = r[(j + 1) % 3], b = r[(j + 2) % 3];
          o1[hm_half_facet (M, 2, hm_half (2, s, j))] = a < b ? a : b;
        }
      int32_t q = r[0] < r[1] ? r[0] : r[1];
      om[s] = m == 2 && r[2] < q ? r[2] : q;
    }
  }
}

/*
.. A round of flips (doc/remesh.tex, "flips with four stars"): each
.. process the inside edges it owns whose flip lowers the sum of
.. (valence - target)^2 of the quad's four points p, q, c, d. The decider
.. holds the four stars whole: its end's (it owns it), those within half
.. a cell of its end (in its A), the others pushed by their owners at the
.. round's start (tag 760, dropped after the round). So the valences,
.. kinds and the test that c and d are not joined are its own, exact.
.. Two flips conflict if their quads share a point; the winners by tags
.. on the points, each point's tag sent to the owners of the edges of its
.. star (every decider whose quad holds it: tag 750). A flip's removals,
.. the touched points and the new triangles go to the peers whose A holds
.. an old or a new triangle (tags 710, 720): every held copy stays current
.. and the held sets stay A. Each candidate's test is kept, by edge id,
.. until a point of its quad changes. A refused flip is not tried again by
.. this call. At most 4 sweeps rounds; then the refresh. The flips over
.. every process, or -1 (a bug)
*/
/* owe >= 0 (hm_remesh () keeping the volume): each flip's change shared
   among its quad's points (flip_shares ()), settled into the field owe
   at the end; *unb what no point can take */
static long part_flip_valence (HmPart * P, int sweeps, int owe,
                               double * unb)
{
  Hmesh * M = P->M;
  int m = M->dim, me = tree_rank (), bad = 0;
  if (m != 2 || sweeps < 1)
    return 0;
  const int * peer;
  int np = hm_part_peers (&peer);
  if (hm_part_reduce_sum (np > 64)) {
    if (np > 64)
      fprintf (stderr, "hmesh-remesh: more than 64 peers\n");
    return -1;
  }
  hm_part_set_owners (P);
#ifdef HM_REMESH_CHECK
  bad |= check_held_sets (P, np, peer) != 0;
#endif
  uint32_t * val = NULL, vcap = 0;
  unsigned char * kind = NULL, * tagged = NULL;
  EdgeKey * tag = NULL;
  EdgeKey * K = NULL;                 /* by edge id: its key, */
  unsigned char * st = NULL;          /* its test's result, kept, */
  uint32_t (* quad)[4] = NULL;        /* its quad (or its ends) */
  uint32_t kcap = 0;
  uint64_t * refused = NULL;          /* by edge id: its key, or 0 */
  uint32_t rcap = 0;
  Pushes PS = { 0 };
  Ids T = { NULL, 0, 0 }, changed = { NULL, 0, 0 },
    pushed = { NULL, 0, 0 };
  Shares VS = { NULL, NULL, 0, 0 };
  double vunb = 0;
  long made = 0;
  for (int round = 0; round < 4 * sweeps; round++) {
    const int32_t * o0 = owner_of (P, 0), * o1 = owner_of (P, 1);

    /* 1. the pushes: St (v), v owned here, to the decider of an edge
       whose quad holds v, unless v is within half a cell of its end */
    pushes_begin (P, np, &PS);
    hm_foreach (M, 1, f) {
      if (o1[f] == me)
        continue;
      uint32_t a = hm_vertex (M, 1, f, 0), b = hm_vertex (M, 1, f, 1);
      uint32_t pts[4] = { a, b, 0, 0 }, n = 2;
      triangles_on (M, f, &T);
      for (uint32_t t = 0; t < T.n && n < 4; t++)
        pts[n++] = third (M, T.v[t], a, b);
      uint32_t u = o0[a] == o1[f] ? a : b;
      for (uint32_t j = 0; j < n; j++) {
        uint32_t v = pts[j];
        if (o0[v] != me || near_enough (M, u, v))
          continue;
        int slot = peer_slot (peer, np, o1[f]);
        if (slot < 0)
          bad = 1;                    /* not a peer's: a bug */
        else
          push_star (P, np, peer, &PS, slot, v, &T);
      }
    }
    bad |= pushes_end (P, np, peer, &PS, 760, &pushed, &T);
    o0 = owner_of (P, 0), o1 = owner_of (P, 1);

    /* 2. the valences and kinds of the held mesh: exact at the points
       whose stars are held whole, every point of a candidate's quad */
    uint32_t end0 = hm_end (M, 0), end1 = hm_end (M, 1);
    if (end0 + 1 > vcap) {
      vcap = end0 + 1;
      val = grow (val, vcap, sizeof (uint32_t));
      kind = grow (kind, vcap, 1);
      tag = grow (tag, vcap, sizeof (EdgeKey));
      tagged = grow (tagged, vcap, 1);
    }
    valences_kinds (M, val, kind);
    memset (tagged, 0, end0 + 1);
    if (end1 + 1 > kcap) {
      K = grow (K, end1 + 1, sizeof (EdgeKey));
      quad = grow (quad, end1 + 1, sizeof (*quad));
      st = grow (st, end1 + 1, 1);
      memset (st + kcap, 0, end1 + 1 - kcap);
      kcap = end1 + 1;
    }

    /* 3. the candidates, their keys at their quads' points; a test's
       result kept while every point of the quad is in A here */
    Ids own = { NULL, 0, 0 }, tv = { NULL, 0, 0 };
    hm_foreach (M, 1, e) {
      if (o1[e] != me)
        continue;
      uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
      if (st[e] != ST_UNKNOWN && (quad[e][0] != a || quad[e][1] != b))
        st[e] = ST_UNKNOWN;           /* the id used again */
      if (st[e] == ST_FAILED)
        continue;
      if (st[e] == ST_UNKNOWN) {
        triangles_on (M, e, &T);
        int ok = T.n == 2, keep = 1;
        uint32_t v[4] = { a, b, ok ? third (M, T.v[0], a, b) : 0,
                          ok ? third (M, T.v[1], a, b) : 0 };
        uint32_t u = o0[a] == me ? a : b;
        for (int i = 2; i < 4 && ok; i++)
          keep &= o0[v[i]] == me || near_enough (M, u, v[i]);
        keep &= o0[a] == me || near_enough (M, u, a);
        keep &= o0[b] == me || near_enough (M, u, b);
        long before = 0, after = 0;
        for (int i = 0; i < 4 && ok; i++) {
          if (kind[v[i]] == 2) {
            ok = 0;
            break;
          }
          long target = kind[v[i]] ? 4 : 6, nv = (long) val[v[i]];
          long change = i < 2 ? -1 : 1;
          before += (nv - target) * (nv - target);
          after += (nv + change - target) * (nv + change - target);
        }
        quad[e][0] = a, quad[e][1] = b;
        if (!ok || !(after < before)) {
          st[e] = keep ? ST_FAILED : ST_UNKNOWN;
          continue;
        }
        memcpy (quad[e], v, sizeof (v));
        edge_key (M, e, 1., 1, &K[e]);
        K[e].key &= ((uint64_t) 1 << 52) - 1;   /* the hash alone */
        st[e] = keep ? ST_PASSED : ST_UNKNOWN;
      }
      if (e < rcap && refused[e] == (K[e].key | 1))
        continue;
      ids_push (&own, e);
      for (int i = 0; i < 4; i++) {
        uint32_t v = quad[e][i];
        if (!tagged[v])
          ids_push (&tv, v);
        if (!tagged[v] || key_cmp (&K[e], &tag[v]) < 0)
          tag[v] = K[e], tagged[v] = 1;
      }
    }

    /* 4. the tags, each to the owners of the edges of its point's star
       (held whole here): every decider whose quad may hold the point */
    HmBuf * send = calloc ((size_t) np + 1, sizeof (HmBuf));
    HmBuf * recv = calloc ((size_t) np + 1, sizeof (HmBuf));
    for (uint32_t i = 0; i < tv.n && np; i++) {
      uint32_t v = tv.v[i];
      uint64_t mask = 0;
      triangles_at (M, v, &T);
      for (uint32_t t = 0; t < T.n; t++)
        for (int j = 0; j < 3; j++) {
          uint32_t f = hm_half_facet (M, 2, hm_half (2, T.v[t], j));
          if (o1[f] == me)
            continue;
          int slot = peer_slot (peer, np, o1[f]);
          if (slot < 0)
            bad = 1;
          else
            mask |= (uint64_t) 1 << slot;
        }
      for (int q = 0; q < np; q++)
        if (mask >> q & 1) {
          hm_part_put (&send[q], &gid_of (P)[v], sizeof (uint64_t));
          hm_part_put (&send[q], &tag[v], sizeof (EdgeKey));
        }
    }
    hm_part_exchange (np, peer, send, recv, 750);
    for (int q = 0; q < np; q++) {
      while (recv[q].at < recv[q].n) {
        uint64_t g;
        EdgeKey k;
        hm_part_get (&recv[q], &g, sizeof (g));
        hm_part_get (&recv[q], &k, sizeof (k));
        uint32_t u = hm_part_local (P, g);
        if (u != HM_NONE && (!tagged[u] || key_cmp (&k, &tag[u]) < 0))
          tag[u] = k, tagged[u] = 1;
      }
      free (send[q].p), free (recv[q].p);
    }
    free (send), free (recv);

    /* 5. the winners: each holds its four points' tags; its removals, its
       points and its new triangles to the peers whose A holds an old or
       a new triangle */
    HmBuf * rem = calloc ((size_t) np + 1, sizeof (HmBuf));
    HmBuf * ent = calloc ((size_t) np + 1, sizeof (HmBuf));
    Tuples mine = { NULL, 0, 0 };
#ifdef HM_REMESH_TRACE
    {                                 /* the winners, before any changes */
      Ids win = { NULL, 0, 0 };
      for (uint32_t i = 0; i < own.n; i++) {
        uint32_t e = own.v[i], n = 0;
        for (int j = 0; j < 4; j++)
          n += key_cmp (&tag[quad[e][j]], &K[e]) == 0;
        if (n == 4)
          ids_push (&win, e);
      }
      HM_TRACE (P, "flip", round, 0, 1, &own, &win);
      free (win.v);
    }
#endif
    for (uint32_t i = 0; i < own.n; i++) {
      uint32_t e = own.v[i], * v = quad[e];
      int wins = 1;
      for (int j = 0; j < 4 && wins; j++)
        wins = key_cmp (&tag[v[j]], &K[e]) == 0;
      if (!wins)
        continue;
      triangles_on (M, e, &T);
      uint64_t to = 0;
      HmBuf out = { NULL, 0, 0, 0 };
      uint32_t ntops = mine.n;
      for (uint32_t t = 0; t < T.n; t++) {
        to |= top_holders (P, np, peer, T.v[t]);
        put_ids (P, &out, 2, T.v[t]);
        tuples_push (&mine, P, 2, T.v[t]);
      }
      put_ids (P, &out, 1, e);
      for (int j = 0; j < 4; j++) {
        int k = -2;
        hm_part_put (&out, &k, sizeof (int));
        hm_part_put (&out, &gid_of (P)[v[j]], sizeof (uint64_t));
      }
      EdgeKey ke = K[e];
      uint32_t pts[4];
      memcpy (pts, v, sizeof (pts));
      uint32_t nvs = VS.n;
      double vunb0 = vunb;
      if (owe >= 0)                   /* before: it reads e's triangles */
        flip_shares (P, e, kind, &VS, &vunb);
      uint32_t f = flip_core (M, e, val, kind);
      if (f == HM_NONE) {             /* refused: not tried again */
        VS.n = nvs, vunb = vunb0;
        mine.n = ntops;
        free (out.p);
        if (e >= rcap) {
          uint32_t cap = hm_end (M, 1) > e + 1 ? hm_end (M, 1) : e + 1;
          refused = grow (refused, cap, sizeof (uint64_t));
          memset (refused + rcap, 0, (cap - rcap) * sizeof (uint64_t));
          rcap = cap;
        }
        refused[e] = ke.key | 1;
        continue;
      }
      made++;                         /* val as it was: the round's flips
                                         share no point */
      for (int j = 0; j < 4; j++)
        ids_push (&changed, pts[j]);
      triangles_on (M, f, &T);
      uint64_t tn[2] = { 0, 0 };
      for (uint32_t t = 0; t < T.n && t < 2; t++)
        tn[t] = top_holders (P, np, peer, T.v[t]), to |= tn[t];
      for (int q = 0; q < np; q++) {
        if (to >> q & 1)
          hm_part_put (&rem[q], out.p, out.n);
        for (uint32_t t = 0; t < T.n && t < 2; t++)
          if (tn[t] >> q & 1)
            hm_part_put_closure (P, &ent[q], 2, T.v[t]);
      }
      free (out.p);
    }
    uint32_t nmine = changed.n;
    if (np)
      drop_at (P, &pushed, &T);
    bad |= apply_changes (P, np, peer, rem, ent, &mine, &changed);
    free (rem), free (ent), free (mine.t);
    own_changed (P, &changed, nmine, 0, &T);
    if (np)                           /* else every top is owned here */
      drop_at (P, &changed, &T);
    HM_TRACE (P, "flip", round, 1, 1, NULL, NULL);

    /* the kept results forgotten at the changed points: every edge of a
       triangle at one (the edges whose quads hold it) */
    for (uint32_t i = 0; i < changed.n; i++) {
      if (!hm_alive (M, 0, changed.v[i]))
        continue;
      triangles_at (M, changed.v[i], &T);
      for (uint32_t t = 0; t < T.n; t++)
        for (int j = 0; j < 3; j++) {
          uint32_t f = hm_half_facet (M, 2, hm_half (2, T.v[t], j));
          if (f < kcap)
            st[f] = ST_UNKNOWN;
        }
    }
    changed.n = 0;
#ifdef HM_REMESH_CHECK
    bad |= check_held_sets (P, np, peer) != 0;
#endif

    long left = hm_part_reduce_sum ((long) own.n);
    free (own.v), free (tv.v);
    if (!left)
      break;
  }
  if (owe >= 0) {
    bad |= shares_settle (P, &VS, owe);
    *unb += vunb;
  }
  free (VS.s), free (VS.rank);
  hm_part_set_owners (P);
  bad |= (P->deferred ? hm_part_compact (P) : hm_part_refresh (P)) != 0;
  HM_TRACE (P, "refresh", 0, 1, 0, NULL, NULL);
  free (val), free (kind), free (tag), free (tagged), free (K), free (st),
    free (quad), free (refused), free (T.v), free (changed.v),
    free (pushed.v);
  pushes_free (&PS);
  if (hm_part_reduce_sum (bad)) {
    if (bad)
      fprintf (stderr, "hmesh-remesh: rank %d: the flips went wrong\n", me);
    return -1;
  }
  P->mine += made;
  return hm_part_reduce_sum (made);
}

/* -------- splits of long edges, in rounds -------- */

/* a peer's split of the edge of global ids ga, gb at its midpoint, the
   new point of global id gp, on the triangles on it held here (each one
   is split alone): the new point, or HM_NONE if the edge is not held */
static uint32_t replay_split (HmPart * P, uint64_t ga, uint64_t gb,
                              uint64_t gp)
{
  Hmesh * M = P->M;
  uint32_t ab[2] = { local_point (P, ga), local_point (P, gb) };
  if (ab[0] == HM_NONE || ab[1] == HM_NONE)
    return HM_NONE;
  uint32_t e = hm_find (M, 1, ab);
  if (e == HM_NONE)
    return HM_NONE;
  /* the point as split_core () makes it: the same bits */
  uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
  double xa[3], xb[3], pd[D];
  point_of (M, a, xa), point_of (M, b, xb);
  for (int d = 0; d < D; d++)
    pd[d] = 0.5 * (xa[d] + xb[d]);
  uint32_t p = hm_part_point_add (P, gp, pd);
  if (p == HM_NONE)
    return HM_NONE;
  int check = M->no_edge_check;
  M->no_edge_check = 1;               /* the decider checked the edges */
  split_apply (M, e, p);              /* p's fields between a's and b's:
                                         its global id among them */
  M->no_edge_check = check;
  gid_of (P)[p] = gp;
  return p;
}

/* the long edges held, kept from round to round: those at the points in
   changed added */
static void long_update (Hmesh * M, double lmax, Ids * L,
                         unsigned char ** in, uint32_t * cap,
                         const Ids * changed, Ids * E)
{
  uint32_t end1 = hm_end (M, 1);
  if (end1 + 1 > *cap) {
    *in = grow (*in, end1 + 1, 1);
    memset (*in + *cap, 0, end1 + 1 - *cap);
    *cap = end1 + 1;
  }
  uint32_t k = 0;
  for (uint32_t i = 0; i < L->n; i++) {   /* the dead and the short out */
    uint32_t e = L->v[i];
    if (hm_alive (M, 1, e) && edge_length (M, e) > lmax)
      L->v[k++] = e;
    else
      (*in)[e] = 0;
  }
  L->n = k;
  for (uint32_t i = 0; i < changed->n; i++) {
    uint32_t v = changed->v[i];
    if (!hm_alive (M, 0, v))
      continue;
    edges_at (M, v, E, NULL);
    for (uint32_t j = 0; j < E->n; j++) {
      uint32_t e = E->v[j];
      if (!(*in)[e] && edge_length (M, e) > lmax)
        (*in)[e] = 1, ids_push (L, e);
    }
  }
  if (L->n)
    qsort (L->v, L->n, sizeof (uint32_t), u32_cmp);
}

/*
.. A round of splits: each process the edges it owns longer than lmax
.. (from its list of long edges, kept); announced to the owners of the
.. points of their triangles (tag 700); a split wins if no competitor (an
.. edge of its triangles) has a smaller key. Made here; a record of three
.. global ids (the ends, the new point) to the peers whose A holds an old
.. or a new triangle, who replay it on the triangles on the edge they hold
.. (the midpoint and the fields the same bits); a new triangle's closure
.. to the peers whose A holds it but not the triangle it came from (tag
.. 710). Then the owners at the changed points (the new point's by its
.. position, the rest by the min rule), the tops not in A and the faces
.. left bare dropped: every held set stays A, every copy current
.. (doc/remesh.tex, "splits by records"). A refused split is not tried
.. again. The refresh at the end, unless P->deferred. The splits over
.. every process, or -1 (a bug)
*/
static long part_split_long (HmPart * P, double lmax)
{
  Hmesh * M = P->M;
  int m = M->dim, me = tree_rank (), bad = 0;
  if (m < 1 || m > 2 || !(lmax > 0))
    return 0;
  const int * peer;
  int np = hm_part_peers (&peer);
  if (hm_part_reduce_sum (np > 64)) {
    if (np > 64)
      fprintf (stderr, "hmesh-remesh: more than 64 peers\n");
    return -1;
  }
  unsigned char * mark = grow (NULL, (size_t) np + 1, 1);
  double * refused = NULL;            /* by edge id: its length, as the
                                         one-process loop does */
  uint32_t rcap = 0;
  long made = 0;
  Ids T = { NULL, 0, 0 }, E = { NULL, 0, 0 }, L = { NULL, 0, 0 },
    changed = { NULL, 0, 0 };
  unsigned char * inL = NULL;
  uint32_t lcap = 0;
  hm_part_set_owners (P);
#ifdef HM_REMESH_CHECK
  bad |= check_held_sets (P, np, peer) != 0;
#endif
  hm_foreach (M, 1, e)
    if (edge_length (M, e) > lmax)
      ids_push (&L, e);
  {
    uint32_t end1 = hm_end (M, 1);
    inL = calloc (end1 + 1, 1), lcap = end1 + 1;
    for (uint32_t i = 0; i < L.n; i++)
      inL[L.v[i]] = 1;
  }
  for (int round = 0; ; round++) {
    uint32_t end1 = hm_end (M, 1);
    unsigned char * cand = calloc (end1 + 1, 1);
    EdgeKey * K = grow (NULL, end1 + 1, sizeof (EdgeKey));
    unsigned char * keyed = calloc (end1 + 1, 1);
    Ids own = { NULL, 0, 0 };
    const int32_t * o0 = owner_of (P, 0), * o1 = owner_of (P, 1);

    /* 1. the candidates this process decides, in id order */
    for (uint32_t i = 0; i < L.n; i++) {
      uint32_t e = L.v[i];
      if (!hm_alive (M, 1, e) || o1[e] != me)
        continue;
      double l = edge_length (M, e);
      if (l > lmax && !(e < rcap && refused[e] == l))
        cand[e] = 1, ids_push (&own, e);
    }

    /* A. announced to the owners of the points of their regions */
    HmBuf * send = calloc ((size_t) np + 1, sizeof (HmBuf));
    HmBuf * recv = calloc ((size_t) np + 1, sizeof (HmBuf));
    for (uint32_t i = 0; i < own.n; i++) {
      uint32_t e = own.v[i];
      region_tops (M, e, &T);
      int rk[64], n = 0;
      for (uint32_t t = 0; t < T.n; t++)
        for (int j = 0; j <= m && n < 64; j++)
          rk[n++] = o0[hm_vertex (M, m, T.v[t], j)];
      memset (mark, 0, (size_t) np + 1);
      bad |= to_peers (peer, np, me, rk, n, mark);
      for (int q = 0; q < np; q++)
        if (mark[q])
          put_ids (P, &send[q], 1, e);
    }
    hm_part_exchange (np, peer, send, recv, 700);
    for (int q = 0; q < np; q++) {
      HmBuf * b = &recv[q];
      while (b->at < b->n) {
        int k;
        uint64_t g[2];
        hm_part_get (b, &k, sizeof (int));
        hm_part_get (b, g, 2 * sizeof (uint64_t));
        uint32_t e = local_simplex (P, 1, g);
        if (e != HM_NONE)
          cand[e] = 1;
      }
      free (send[q].p), free (recv[q].p);
    }
    free (send), free (recv);

    /* 2. the winners: no competitor of a smaller key */
    Ids win = { NULL, 0, 0 };
    for (uint32_t i = 0; i < own.n; i++) {
      uint32_t e = own.v[i];
      if (!keyed[e])
        edge_key (M, e, lmax, 1, &K[e]), keyed[e] = 1;
      region_tops (M, e, &T);
      int wins = 1;
      for (uint32_t t = 0; t < T.n && wins && m == 2; t++)
        for (int j = 0; j < 3 && wins; j++) {
          uint32_t f = hm_half_facet (M, 2, hm_half (2, T.v[t], j));
          if (f == e || !cand[f])
            continue;
          if (!keyed[f])
            edge_key (M, f, lmax, 1, &K[f]), keyed[f] = 1;
          wins = key_cmp (&K[e], &K[f]) < 0;
        }
      if (wins)
        ids_push (&win, e);
    }

    HM_TRACE (P, "split", round, 0, 1, &own, &win);

    /* 3. made here; the records and the closures */
    HmBuf * rec = calloc ((size_t) np + 1, sizeof (HmBuf));
    HmBuf * ent = calloc ((size_t) np + 1, sizeof (HmBuf));
    uint32_t * nrec = calloc ((size_t) np + 1, sizeof (uint32_t));
    Ids fresh = { NULL, 0, 0 };       /* the new points made here */
    changed.n = 0;
    for (uint32_t i = 0; i < win.n; i++) {
      uint32_t e = win.v[i];
      double l = edge_length (M, e);
      uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
      uint64_t ga = gid_of (P)[a], gb = gid_of (P)[b];
      /* the old tops: their holders, and (a surface) their third points */
      region_tops (M, e, &T);
      uint64_t hold[2] = { 0, 0 }, to = 0;
      uint32_t third_of[2] = { HM_NONE, HM_NONE }, nold = 0;
      double hold_h[2] = { 0., 0. };
      for (uint32_t t = 0; t < T.n && nold < 2; t++, nold++) {
        hold[nold] = top_holders_h (P, np, peer, T.v[t], &hold_h[nold]);
        to |= hold[nold];
        if (m == 2)
          third_of[nold] = third (M, T.v[t], a, b);
      }
      uint32_t p = split_core (M, e, NULL, 0);
      if (p == HM_NONE) {             /* refused: not tried again */
        if (e >= rcap) {
          uint32_t cap = hm_end (M, 1) > e + 1 ? hm_end (M, 1) : e + 1;
          refused = grow (refused, cap, sizeof (double));
          for (uint32_t r = rcap; r < cap; r++)
            refused[r] = NAN;
          rcap = cap;
        }
        refused[e] = l;
        continue;
      }
      made++;
      gid_of (P)[p] = (uint64_t) me << HM_GID_SHIFT | P->counter++;
      hm_part_hash_put (P, p);
      ids_push (&fresh, p);
      ids_push (&changed, a), ids_push (&changed, b);
      for (uint32_t t = 0; t < nold && m == 2; t++)
        ids_push (&changed, third_of[t]);
      /* the new tops: to their holders, as closures where the old top
         they came from was not held; none when p's cell is not larger
         than the old top's largest (its holders then hold the old top,
         doc/remesh.tex "splits by records") */
      double hp = 0.;
      if (np) {
        double xp[3];
        point_of (M, p, xp);
        hp = hm_tree_cell_size (M, xp);
      }
      tops_at (M, p, &T);
      for (uint32_t t = 0; t < T.n && np; t++) {
        uint64_t had = hold[0];
        double hcell = hold_h[0];
        if (m == 2) {
          had = 0, hcell = 0.;
          for (uint32_t o = 0; o < nold; o++)
            for (int j = 0; j < 3; j++)
              if (hm_vertex (M, 2, T.v[t], j) == third_of[o])
                had |= hold[o], hcell = hold_h[o];
        }
        if (hp > 0. && hp <= hcell)
          continue;                   /* within had */
        uint64_t tn = top_holders (P, np, peer, T.v[t]);
        to |= tn;
        for (int q = 0; q < np; q++)
          if ((tn & ~had) >> q & 1)
            hm_part_put_closure (P, &ent[q], m, T.v[t]);
      }
      for (int q = 0; q < np; q++)
        if (to >> q & 1) {
          hm_part_put (&rec[q], &ga, sizeof (uint64_t));
          hm_part_put (&rec[q], &gb, sizeof (uint64_t));
          hm_part_put (&rec[q], &gid_of (P)[p], sizeof (uint64_t));
          nrec[q]++;
        }
    }

    /* B. the records replayed, then the closures inserted */
    send = calloc ((size_t) np + 1, sizeof (HmBuf));
    recv = calloc ((size_t) np + 1, sizeof (HmBuf));
    for (int q = 0; q < np; q++)
      if (nrec[q] || ent[q].n)
        put_sections (&send[q], 1, &rec[q], &nrec[q], &ent[q]);
    hm_part_exchange (np, peer, send, recv, 710);
    uint64_t * gp = NULL;
    uint32_t ngp = 0;
    HmBuf * rest = calloc ((size_t) np + 1, sizeof (HmBuf));
    for (int q = 0; q < np; q++) {
      if (recv[q].n) {
        uint32_t k;
        hm_part_get (&recv[q], &k, sizeof (uint32_t));
        gp = grow (gp, ngp + k + 1, sizeof (uint64_t));
        for (uint32_t r = 0; r < k; r++) {
          uint64_t g[3];
          hm_part_get (&recv[q], g, sizeof (g));
          replay_split (P, g[0], g[1], g[2]);
          gp[ngp++] = g[2];
        }
        rest_of (&recv[q], &rest[q]);
      }
      free (send[q].p), free (recv[q].p);
    }
    bad |= hm_part_insert (P, np, rest) != 0;
    for (int q = 0; q < np; q++)
      free (rest[q].p);
    free (rest), free (send), free (recv), free (rec), free (ent),
      free (nrec);

    /* 4. the owners at the changed points: the new points' (and every
       point at a received one, some just come) by position, the rest
       known; then the drops */
    uint32_t known = changed.n;
    for (uint32_t i = 0; i < fresh.n; i++)
      ids_push (&changed, fresh.v[i]);
    for (uint32_t i = 0; i < ngp; i++) {
      uint32_t p = local_point (P, gp[i]);
      if (p == HM_NONE)
        continue;
      ids_push (&changed, p);
      tops_at (M, p, &T);
      for (uint32_t t = 0; t < T.n; t++)
        for (int j = 0; j <= m; j++)
          ids_push (&changed, hm_vertex (M, m, T.v[t], j));
    }
    free (gp);
    own_changed (P, &changed, known, known, &T);
    if (np)
      drop_at (P, &changed, &T);
    HM_TRACE (P, "split", round, 1, 1, NULL, NULL);
#ifdef HM_REMESH_CHECK
    bad |= check_held_sets (P, np, peer) != 0;
#endif
    long_update (M, lmax, &L, &inL, &lcap, &changed, &E);

    long left = hm_part_reduce_sum ((long) own.n);
    free (cand), free (K), free (keyed), free (own.v), free (win.v),
      free (fresh.v);
    if (!left)
      break;
  }
  hm_part_set_owners (P);
  bad |= (P->deferred ? hm_part_compact (P) : hm_part_refresh (P)) != 0;
  HM_TRACE (P, "refresh", 0, 1, 0, NULL, NULL);
  free (mark), free (refused), free (T.v), free (E.v), free (L.v),
    free (inL), free (changed.v);
  if (hm_part_reduce_sum (bad)) {    /* a bug: said on every process */
    if (bad)
      fprintf (stderr, "hmesh-remesh: rank %d: the rounds went wrong\n",
               me);
    return -1;
  }
  P->mine += made;
  return hm_part_reduce_sum (made);
}


/* -------- the loop on a partitioned mesh -------- */

/* hm_remesh () in rounds: the loops of one process in the same order,
   each the same on any number of processes, so the loop is too; the
   smoothing and the projection as one call (hm_smooth_project (): one
   colouring, no refresh between) where the volume is not kept. The
   counts summed over the processes; the edges left above 4L/3 too; -1
   if a call went wrong */
static long part_remesh (HmPart * P, double L, int iterations, HmTarget T,
                         int volume, int last, HmRemeshCounts * c)
{
  Hmesh * M = P->M;
  HmRemeshCounts z;
  memset (&z, 0, sizeof z);
  if (!c)
    c = &z;
  *c = z;
  if (M->dim < 1 || M->dim > 2 || !(L > 0))
    return -1;
  int keep = volume && encloses (M);
  double lmax = 4 * L / 3, lmin = HM_REMESH_LMIN * L, unb = 0;
  /* the volume owed back by each point, a field so that it is carried
     and renumbered with the point (zero between the calls) */
  int owe = keep ? hm_field_new (M, 0, "hm_remesh owe", 1,
                                 sizeof (double)) : -1;
  long n, bad = keep && owe < 0, m;  /* m: this process's count before a
                                        call; the give-backs' moves are
                                        not counted */
  for (int it = 0; it < iterations && !bad; it++) {
    m = P->mine;
    bad |= (n = part_split_long (P, lmax)) < 0, c->split += n;
    c->mine.split += P->mine - m, m = P->mine;
    if (!bad)
      bad |= (n = part_collapse_short (P, lmin, lmax, keep)) < 0,
        c->collapse += n;
    c->mine.collapse += P->mine - m, m = P->mine;
    if (!bad && M->dim == 2)
      bad |= (n = part_flip_valence (P, 10, owe, &unb)) < 0, c->flip += n;
    c->mine.flip += P->mine - m;
    if (!bad && P->deferred) {       /* the calls above ended with the
                                        compaction alone: the moves need
                                        the held sets */
      hm_part_set_owners (P);
      bad |= hm_part_refresh (P) != 0;
    }
    if (!bad && keep && M->dim == 2)
      bad |= part_give_back (P, owe, &unb);
    if (!bad && !keep) {
      long projected = 0;
      m = P->mine;
      bad |= (n = part_smooth_project (P, 0.5, T, NULL, &projected)) < 0;
      c->smooth += n, c->project += projected;
      c->mine.smooth += P->mine_smooth;
      c->mine.project += P->mine - m - P->mine_smooth;
    }
    else if (!bad) {                 /* the smoothing keeps the volume */
      int pb = 0;
      m = P->mine;
      bad |= (n = part_smooth (P, 0.5, NULL)) < 0, c->smooth += n;
      c->mine.smooth += P->mine - m, m = P->mine;
      if (!bad)
        n = part_project_volume (P, T.ctx, owe, &pb), c->project += n;
      c->mine.project += P->mine - m;
      bad |= pb || n < 0;
      if (!bad)
        bad |= part_give_back (P, owe, &unb);
    }
  }
  if (keep) {
    if (owe >= 0)
      hm_field_free (M, owe);
    c->unbalanced = hm_part_reduce_sum_double (unb);
  }
  m = P->mine;
  if (!bad)                          /* the bound again */
    bad |= (n = part_split_long (P, lmax)) < 0, c->split += n;
  c->mine.split += P->mine - m;
  if (!bad && P->deferred) {
    hm_part_set_owners (P);
    bad |= hm_part_refresh (P) != 0;
  }
  if (!bad && last) {                /* the last splits' midpoints too */
    m = P->mine;
    bad |= (n = part_project (P, T, NULL, &c->off)) < 0, c->project += n;
    c->mine.project += P->mine - m;
  }
  if (bad)
    return -1;
  long over = 0;
  hm_foreach (M, 1, e)
    over += hm_part_owner (P, 1, e) == tree_rank () && edge_length (M, e) > lmax;
  return hm_part_reduce_sum (over);
}

#endif
