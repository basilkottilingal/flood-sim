/*
.. hm_split (), hm_collapse () and their loops (hmesh-remesh.h), in the
.. dimension it is built with, against what the test computes itself:
..   counts of points, edges, triangles and the Euler characteristic, by
..   the formulas of doc/remesh.tex; hm_check (); the orientation coherent
..   (each directed edge once, from the vertex tuples); the area (2D) or
..   volume (3D) kept by midpoint splits; normals of a sphere outward
..   after collapses; fields: a point's linear function interpolated, a
..   triangle's area carried to its children, an edge's tag to its halves
..   and to the edge made again on the point kept
..   split: a pair of triangles (the shared edge, a boundary edge), a
..   junction of three, a curve; refused off the box, or turning a
..   triangle, the mesh left bit for bit (every level, every coordinate)
..   collapse: a grid's inside edge; refused on the boundary, by the link
..   condition (a tetrahedron, a triangular bipyramid, a tube of rings of
..   three), by a turn, by lmax; allowed on an octahedron; a curve, a loop
..   of three refused
..   the loops: an icosahedron split to every edge within lmax, projected
..   to the sphere, then collapsed below lmin (no edge above lmax made)
..   flip: a pair (the edge c d made, its field, the area, flipped back);
..   refused on a boundary edge, a concave quad, a fold; a grid's
..   diagonals turned, flipped back by hm_flip_valence () (the energy
..   sum (valence - target)^2 counted by the test); on the sphere
..   smoothing refused where a triangle would turn (a ring point just
..   below the point); flip refused on a squashed tetrahedron, and where
..   c d is an edge of a triangle elsewhere
..   smoothing: a grid's inside points pushed about, smoothed (the
..   smallest angle up, the area kept, the border and a kept point bit for
..   bit); a straight curve's uneven points evened on their line; the
..   sphere (within L^2 / 3 of it with no projection, the volume within
..   1%)
..   the closest point: one triangle (tilted in 3D) and one segment
..   against a fine sampling of them; on a sphere's mesh each answer on a
..   triangle and no farther than the nearest vertex of all; a mesh
..   projected onto itself unmoved; smoothing's drift projected back; the
..   points on the box's faces kept
..   hm_remesh (): an ellipsoid (edges within 4L/3, volume, near the
..   surface before, the smallest angle), a planar grid (area and border
..   kept), a circle of uneven points
..   the volume: g . delta against the change of a sphere's volume (a
..   circle's area) for moves of one point; collapses at
..   hm_collapse_point () keeping it to 1e-14 where the midpoint's do not;
..   smoothing keeping it; hm_remesh () with the volume kept (an
..   ellipsoid, a circle: to 1e-13); no gradient where there is no volume
..   -DEULERIAN_LAGRANGIAN: a collapse whose new edges do not fit refused;
..   splits of edges longer than their cells: a triangle with two, one
..   whose median does not fit (hm_split () refuses it, hm_split_long ()
..   ends with every edge within lmax);
..   smoothing with cells just above the longest edge, no edge past its
..   cell
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "hmesh-remesh-impl.h"

#define D HM_DIMENSION

static int fails = 0;

#define CHECK(c, ...) do {                                        \
    if (!(c)) {                                                   \
      fprintf (stderr, "%s:%d: ", __FILE__, __LINE__);            \
      fprintf (stderr, __VA_ARGS__);                              \
      fputc ('\n', stderr);                                       \
      fails++;                                                    \
    }                                                             \
  } while (0)

/* -------- building -------- */

static uint32_t point (Hmesh * M, double x, double y, double z)
{
  double p[3] = { x, y, z };
  return hm_vertex_add (M, p);
}

#if D >= 2
static uint32_t tri (Hmesh * M, uint32_t a, uint32_t b, uint32_t c)
{
  uint32_t v[3] = { a, b, c };
  return hm_add (M, 2, v);
}
#endif

static uint32_t edge (Hmesh * M, uint32_t a, uint32_t b)
{
  uint32_t v[2] = { a, b };
  return hm_add (M, 1, v);
}

static uint32_t find_edge (const Hmesh * M, uint32_t a, uint32_t b)
{
  uint32_t v[2] = { a, b };
  return hm_find (M, 1, v);
}

/* -------- what the test computes itself -------- */

static inline void xyz (const Hmesh * M, uint32_t v, double * x)
{
  for (int d = 0; d < 3; d++)
    x[d] = d < D ? hm_x (M, d)[v] : 0.;
}

static long euler (const Hmesh * M)
{
  long chi = 0;
  for (int k = 0; k <= M->dim; k++)
    chi += (k % 2 ? -1 : 1) * (long) hm_count (M, k);
  return chi;
}

static int cmp_u64 (const void * a, const void * b)
{
  uint64_t x = *(const uint64_t *) a, y = *(const uint64_t *) b;
  return x < y ? -1 : x > y;
}

/* each directed edge of the triangles at most once (m = 2), each point
   of the curve the start of one edge at most (m = 1) */
static int coherent (const Hmesh * M)
{
  int m = M->dim;
  uint32_t n = hm_count (M, m), a = 0;
  uint64_t * de = malloc (((size_t) n * (size_t) (m == 2 ? 3 : 1) + 1) *
                          sizeof (uint64_t));
  hm_foreach (M, m, s) {
    if (m == 1)
      de[a++] = hm_vertex (M, 1, s, 0);
    else
      for (int i = 0; i < 3; i++)
        de[a++] = (uint64_t) hm_vertex (M, 2, s, i) << 32 |
          hm_vertex (M, 2, s, (i + 1) % 3);
  }
  qsort (de, a, sizeof (uint64_t), cmp_u64);
  int ok = 1;
  for (uint32_t i = 1; i < a; i++)
    ok &= de[i] != de[i - 1];
  free (de);
  return ok;
}

#if D >= 2
static void tri_normal (const Hmesh * M, uint32_t t, double * n,
                        double * centroid)
{
  double p[3][3];
  for (int j = 0; j < 3; j++)
    xyz (M, hm_vertex (M, 2, t, j), p[j]);
  double u[3], w[3];
  for (int d = 0; d < 3; d++) {
    u[d] = p[1][d] - p[0][d], w[d] = p[2][d] - p[0][d];
    if (centroid)
      centroid[d] = (p[0][d] + p[1][d] + p[2][d]) / 3;
  }
  n[0] = u[1]*w[2] - u[2]*w[1];
  n[1] = u[2]*w[0] - u[0]*w[2];
  n[2] = u[0]*w[1] - u[1]*w[0];
}

static double tri_area (const Hmesh * M, uint32_t t)
{
  double n[3];
  tri_normal (M, t, n, NULL);
  return 0.5 * sqrt (n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
}

/* the signed area (m = 2 in 2D, the z of the normals) or the volume
   (a closed surface in 3D) */
static double content (const Hmesh * M)
{
  double v = 0;
  hm_foreach (M, 2, t) {
    double p[3][3];
    for (int j = 0; j < 3; j++)
      xyz (M, hm_vertex (M, 2, t, j), p[j]);
    if (D == 2) {
      double n[3];
      tri_normal (M, t, n, NULL);
      v += 0.5 * n[2];
    }
    else
      v += (p[0][0] * (p[1][1]*p[2][2] - p[1][2]*p[2][1]) -
            p[0][1] * (p[1][0]*p[2][2] - p[1][2]*p[2][0]) +
            p[0][2] * (p[1][0]*p[2][1] - p[1][1]*p[2][0])) / 6;
  }
  return v;
}

#endif

#if D >= 2
static void lengths (const Hmesh * M, double * lmin, double * lmax)
{
  *lmin = HUGE_VAL, *lmax = 0;
  hm_foreach (M, 1, e) {
    double a[3], b[3], l = 0;
    xyz (M, hm_vertex (M, 1, e, 0), a);
    xyz (M, hm_vertex (M, 1, e, 1), b);
    for (int d = 0; d < 3; d++)
      l += (b[d] - a[d])*(b[d] - a[d]);
    l = sqrt (l);
    *lmin = fmin (*lmin, l), *lmax = fmax (*lmax, l);
  }
}
#endif

/* every level (which ids are alive, their vertices) and every coordinate,
   as words: equal before and after means nothing changed */
typedef struct {
  uint64_t * w;
  size_t     n, cap;
} Snap;

static void snap_put (Snap * S, uint64_t x)
{
  if (S->n == S->cap) {
    S->cap = S->cap ? 2 * S->cap : 1024;
    S->w = realloc (S->w, S->cap * sizeof (uint64_t));
  }
  S->w[S->n++] = x;
}

static Snap snap (const Hmesh * M)
{
  Snap S = { NULL, 0, 0 };
  for (int k = 0; k <= M->dim; k++) {
    snap_put (&S, hm_end (M, k));
    for (uint32_t s = 0; s < hm_end (M, k); s++) {
      int alive = hm_alive (M, k, s);
      snap_put (&S, (uint64_t) alive);
      if (!alive)
        continue;
      for (int i = 0; k && i <= k; i++)
        snap_put (&S, hm_vertex (M, k, s, i));
      if (k == 0)
        for (int d = 0; d < D; d++) {
          uint64_t b;
          double x = hm_x (M, d)[s];
          memcpy (&b, &x, sizeof (b));
          snap_put (&S, b);
        }
    }
  }
  return S;
}

static int snap_same (const Snap * A, const Snap * B)
{
  return A->n == B->n && !memcmp (A->w, B->w, A->n * sizeof (uint64_t));
}

static void unchanged (const Hmesh * M, const Snap * before, const char * w)
{
  Snap after = snap (M);
  CHECK (snap_same (before, &after), "%s: the mesh changed", w);
  CHECK (hm_check (M) == 0, "%s: invariants", w);
  free (after.w);
}

/* the counts, the Euler characteristic, the invariants, the orientation */
static void sound (const Hmesh * M, long chi, const char * w)
{
  CHECK (hm_check (M) == 0, "%s: invariants", w);
  CHECK (euler (M) == chi, "%s: Euler %ld, not %ld", w, euler (M), chi);
  CHECK (coherent (M), "%s: orientation not coherent", w);
}

/* -------- split -------- */

#if D >= 2
/* two triangles a b c, b a d, a field of each kind */
static Hmesh * pair (uint32_t * v, int * f)
{
  Hmesh * M = hmesh_new (2);
  double z = D == 3 ? 0.1 : 0.;
  v[0] = point (M, 0, 0, 0), v[1] = point (M, 1, 0, 0);
  v[2] = point (M, 0.5, 0.8, z), v[3] = point (M, 0.4, -0.7, -z);
  tri (M, v[0], v[1], v[2]), tri (M, v[1], v[0], v[3]);
  f[0] = hm_scalar_new (M, 0, "lin");          /* x + 2 y */
  f[1] = hm_scalar_new (M, 1, "tag");          /* 10 a + b, sorted */
  f[2] = hm_scalar_new (M, 2, "area");
  hm_foreach (M, 0, p) {
    double x[3];
    xyz (M, p, x);
    hm_val (M, f[0], 0)[p] = (HmReal) (x[0] + 2 * x[1]);
  }
  hm_foreach (M, 1, e) {
    uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
    hm_val (M, f[1], 0)[e] = (HmReal) (10 * (a < b ? a : b) +
                                       (a < b ? b : a));
  }
  hm_foreach (M, 2, t)
    hm_val (M, f[2], 0)[t] = (HmReal) tri_area (M, t);
  return M;
}

static void test_split_pair (void)
{
  uint32_t v[4];
  int f[3];
  Hmesh * M = pair (v, f);
  long chi = euler (M);
  double c0 = content (M);
  uint32_t e = find_edge (M, v[0], v[1]);
  HmReal tag = hm_val (M, f[1], 0)[e];
  uint32_t p = hm_split (M, e, NULL);
  CHECK (p != HM_NONE, "split pair: refused");
  CHECK (hm_count (M, 0) == 5 && hm_count (M, 1) == 8 &&
         hm_count (M, 2) == 4, "split pair: counts %u %u %u",
         hm_count (M, 0), hm_count (M, 1), hm_count (M, 2));
  sound (M, chi, "split pair");
  CHECK (fabs (content (M) - c0) <= 1e-15, "split pair: content %g, not %g",
         content (M), c0);
  double x[3];
  xyz (M, p, x);
  CHECK (x[0] == 0.5 && x[1] == 0 && x[2] == 0, "split pair: not the "
         "midpoint");
  /* fields: the point's linear function, the halves' tag, zeros on the
     new edges, each child its parent's area (twice its own) */
  CHECK (fabs (hm_val (M, f[0], 0)[p] - (HmReal) 0.5) < 1e-6,
         "split pair: the point field %g", (double) hm_val (M, f[0], 0)[p]);
  uint32_t ap = find_edge (M, v[0], p), pb = find_edge (M, p, v[1]);
  CHECK (ap != HM_NONE && pb != HM_NONE && hm_val (M, f[1], 0)[ap] == tag &&
         hm_val (M, f[1], 0)[pb] == tag, "split pair: the halves' tag");
  uint32_t pc = find_edge (M, p, v[2]), pd = find_edge (M, p, v[3]);
  CHECK (pc != HM_NONE && pd != HM_NONE && hm_val (M, f[1], 0)[pc] == 0 &&
         hm_val (M, f[1], 0)[pd] == 0, "split pair: new edges not zero");
  hm_foreach (M, 2, t)
    CHECK (fabs (hm_val (M, f[2], 0)[t] - 2 * tri_area (M, t)) < 1e-6,
           "split pair: child %u area field %g, own %g", t,
           (double) hm_val (M, f[2], 0)[t], tri_area (M, t));
  /* each child turned as its parent: both parents' normals have z > 0 */
  hm_foreach (M, 2, t) {
    double n[3];
    tri_normal (M, t, n, NULL);
    CHECK (n[2] > 0, "split pair: child %u turned", t);
  }

  /* a boundary edge: one triangle */
  uint32_t eb = find_edge (M, v[0], v[2]);
  uint32_t n0 = hm_count (M, 0), n1 = hm_count (M, 1), n2 = hm_count (M, 2);
  CHECK (hm_split (M, eb, NULL) != HM_NONE, "split boundary: refused");
  CHECK (hm_count (M, 0) == n0 + 1 && hm_count (M, 1) == n1 + 2 &&
         hm_count (M, 2) == n2 + 1, "split boundary: counts");
  sound (M, chi, "split boundary");
  CHECK (fabs (content (M) - c0) <= 1e-15, "split boundary: content");

  /* refused: off the box, and a child turned; the mesh left as it was */
  double o[3] = { -1, -1, -1 };
  hm_set_domain (M, o, 2.5);
  Snap S = snap (M);
  uint32_t e2 = find_edge (M, v[1], v[2]);
  double far[3] = { 3, 3, 0 };
  CHECK (hm_split (M, e2, far) == HM_NONE, "split off the box: made");
  unchanged (M, &S, "split off the box");
  double beyond[3] = { -0.5, -0.9, 0 };      /* across the triangle */
  CHECK (hm_split (M, e2, beyond) == HM_NONE, "split turning: made");
  unchanged (M, &S, "split turning");
  free (S.w);
  hmesh_free (M);
}

/* three triangles on one edge */
static void test_split_junction (void)
{
  Hmesh * M = hmesh_new (2);
  double z = D == 3 ? 0.7 : 0.;
  uint32_t a = point (M, 0, 0, 0), b = point (M, 1, 0, 0);
  uint32_t c = point (M, 0.5, 0.9, 0), d = point (M, 0.5, -0.9, 0);
  uint32_t g = point (M, 0.5, 0.2, z);
  tri (M, a, b, c), tri (M, b, a, d), tri (M, a, b, g);
  long chi = euler (M);
  uint32_t e = find_edge (M, a, b);
  CHECK (hm_split (M, e, NULL) != HM_NONE, "split junction: refused");
  CHECK (hm_count (M, 0) == 6 && hm_count (M, 1) == 4 + 3 + 3 + 1 &&
         hm_count (M, 2) == 6, "split junction: counts %u %u %u",
         hm_count (M, 0), hm_count (M, 1), hm_count (M, 2));
  CHECK (hm_check (M) == 0 && euler (M) == chi, "split junction: sound");
  hmesh_free (M);
}
#endif

static void test_split_curve (void)
{
  Hmesh * M = hmesh_new (1);
  uint32_t v[4];
  for (int i = 0; i < 4; i++)
    v[i] = point (M, i, D >= 2 ? 0.3 * i * i : 0, 0);
  for (int i = 0; i < 3; i++)
    edge (M, v[i], v[i + 1]);
  long chi = euler (M);
  uint32_t e = find_edge (M, v[1], v[2]);
  uint32_t p = hm_split (M, e, NULL);
  CHECK (p != HM_NONE, "split curve: refused");
  CHECK (hm_count (M, 0) == 5 && hm_count (M, 1) == 4, "split curve: "
         "counts");
  sound (M, chi, "split curve");
  uint32_t e1 = find_edge (M, v[1], p), e2 = find_edge (M, p, v[2]);
  CHECK (e1 != HM_NONE && e2 != HM_NONE && hm_vertex (M, 1, e1, 0) == v[1] &&
         hm_vertex (M, 1, e2, 1) == v[2], "split curve: the direction");
  hmesh_free (M);
}

/* -------- collapse -------- */

#if D >= 2
/* an n x n grid of squares, each cut by the diagonal (i, j) (i+1, j+1):
   valence 6 inside */
static Hmesh * grid (int n, uint32_t * id)
{
  Hmesh * M = hmesh_new (2);
  for (int j = 0; j <= n; j++)
    for (int i = 0; i <= n; i++)
      id[j * (n + 1) + i] = point (M, i, j, D == 3 ? 0.05 * i * j : 0);
  for (int j = 0; j < n; j++)
    for (int i = 0; i < n; i++) {
      uint32_t p00 = id[j * (n + 1) + i], p10 = id[j * (n + 1) + i + 1];
      uint32_t p01 = id[(j + 1) * (n + 1) + i];
      uint32_t p11 = id[(j + 1) * (n + 1) + i + 1];
      tri (M, p00, p10, p11), tri (M, p00, p11, p01);
    }
  return M;
}

static void test_collapse_grid (void)
{
  int n = 6;
  uint32_t id[49];
  Hmesh * M = grid (n, id);
  int fl = hm_scalar_new (M, 0, "lin"), ft = hm_scalar_new (M, 1, "tag");
  hm_foreach (M, 0, p) {
    double x[3];
    xyz (M, p, x);
    hm_val (M, fl, 0)[p] = (HmReal) (x[0] + 2 * x[1]);
  }
  hm_foreach (M, 1, e) {
    uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
    hm_val (M, ft, 0)[e] = (HmReal) (1000 * (a < b ? a : b) +
                                     (a < b ? b : a));
  }
  long chi = euler (M);
  double c0 = content (M);
  uint32_t e = find_edge (M, id[3 * (n + 1) + 2], id[3 * (n + 1) + 3]);
  uint32_t a = hm_vertex (M, 1, e, 0), b = hm_vertex (M, 1, e, 1);
  /* the edges at b, and their tags, before */
  uint32_t u_of[16], nu = 0;
  HmReal tag_of[16];
  hm_foreach (M, 1, s) {
    uint32_t p = hm_vertex (M, 1, s, 0), q = hm_vertex (M, 1, s, 1);
    if ((p == b || q == b) && s != e) {
      u_of[nu] = p == b ? q : p;
      tag_of[nu++] = hm_val (M, ft, 0)[s];
    }
  }
  uint32_t n0 = hm_count (M, 0), n1 = hm_count (M, 1), n2 = hm_count (M, 2);
  CHECK (hm_collapse (M, e, NULL, 0) == a, "collapse grid: refused");
  CHECK (hm_count (M, 0) == n0 - 1 && hm_count (M, 1) == n1 - 3 &&
         hm_count (M, 2) == n2 - 2, "collapse grid: counts");
  sound (M, chi, "collapse grid");
  CHECK (!hm_alive (M, 0, b), "collapse grid: b alive");
  double x[3];
  xyz (M, a, x);
  CHECK (x[0] == 2.5 && x[1] == 3, "collapse grid: a not at the midpoint");
  CHECK (fabs (hm_val (M, fl, 0)[a] - (HmReal) 8.5) < 1e-5,
         "collapse grid: a's field %g", (double) hm_val (M, fl, 0)[a]);
  /* each edge (b, u) made again as (a, u) keeps its tag; (a, c), (a, d)
     their own */
  for (uint32_t i = 0; i < nu; i++) {
    uint32_t s = find_edge (M, a, u_of[i]);
    CHECK (s != HM_NONE, "collapse grid: no edge (a, %u)", u_of[i]);
    if (s == HM_NONE)
      continue;
    HmReal own = (HmReal) (1000 * (a < u_of[i] ? a : u_of[i]) +
                           (a < u_of[i] ? u_of[i] : a));
    CHECK (hm_val (M, ft, 0)[s] == tag_of[i] || hm_val (M, ft, 0)[s] == own,
           "collapse grid: edge (a, %u) tag %g", u_of[i],
           (double) hm_val (M, ft, 0)[s]);
  }
  if (D == 2)
    CHECK (fabs (content (M) - c0) < 1e-12, "collapse grid: the area "
           "changed (a planar patch, its border kept)");

  /* refused: a boundary edge, an edge at the boundary, a turn, lmax */
  Snap S = snap (M);
  CHECK (hm_collapse (M, find_edge (M, id[0], id[1]), NULL, 0) == HM_NONE,
         "collapse boundary edge: made");
  unchanged (M, &S, "collapse boundary edge");
  CHECK (hm_collapse (M, find_edge (M, id[1], id[n + 2]), NULL, 0) ==
         HM_NONE, "collapse at the boundary: made");
  unchanged (M, &S, "collapse at the boundary");
  uint32_t a2 = id[2 * (n + 1) + 4], b2 = id[2 * (n + 1) + 5];
  uint32_t e2 = find_edge (M, a2, b2);
  double far[3] = { 4.5, 6.5, 0 };          /* beyond the next row */
  CHECK (hm_collapse (M, e2, far, 0) == HM_NONE, "collapse turning: made");
  unchanged (M, &S, "collapse turning");
  CHECK (hm_collapse (M, e2, NULL, 1.2) == HM_NONE, "collapse lmax: made");
  unchanged (M, &S, "collapse lmax");
  CHECK (hm_collapse (M, e2, NULL, 2.0) != HM_NONE, "collapse lmax 2: "
         "refused");
  sound (M, chi, "collapse lmax 2");
  free (S.w);
  hmesh_free (M);
}
#endif


/* -------- flip -------- */

#if D >= 2
/* the valences, and the boundary points (an edge with one triangle), by
   the test's own count over the tuples */
static long valence_energy (const Hmesh * M)
{
  uint32_t end0 = hm_end (M, 0), end1 = hm_end (M, 1);
  long * val = calloc (end0 + 1, sizeof (long));
  char * border = calloc (end0 + 1, 1);
  uint32_t * ntri = calloc (end1 + 1, sizeof (uint32_t));
  hm_foreach (M, 2, t)
    for (int i = 0; i < 3; i++) {
      uint32_t v[2] = { hm_vertex (M, 2, t, i), hm_vertex (M, 2, t,
                                                           (i + 1) % 3) };
      ntri[hm_find (M, 1, v)]++;
    }
  hm_foreach (M, 1, e) {
    for (int i = 0; i < 2; i++) {
      val[hm_vertex (M, 1, e, i)]++;
      if (ntri[e] == 1)
        border[hm_vertex (M, 1, e, i)] = 1;
    }
  }
  long E = 0;
  hm_foreach (M, 0, v) {
    long t = border[v] ? 4 : 6;
    E += (val[v] - t) * (val[v] - t);
  }
  free (val), free (border), free (ntri);
  return E;
}

static double min_angle (const Hmesh * M)
{
  double amin = 180;
  hm_foreach (M, 2, t) {
    double p[3][3];
    for (int j = 0; j < 3; j++)
      xyz (M, hm_vertex (M, 2, t, j), p[j]);
    for (int j = 0; j < 3; j++) {
      double u[3], w[3], uu = 0, ww = 0, uw = 0;
      for (int d = 0; d < 3; d++) {
        u[d] = p[(j + 1) % 3][d] - p[j][d], w[d] = p[(j + 2) % 3][d] - p[j][d];
        uu += u[d]*u[d], ww += w[d]*w[d], uw += u[d]*w[d];
      }
      amin = fmin (amin, acos (uw / sqrt (uu * ww)) * 180 / M_PI);
    }
  }
  return amin;
}

static void test_flip_pair (void)
{
  uint32_t v[4];
  int f[3];
  Hmesh * M = pair (v, f);
  double c0 = content (M);
  uint32_t e = find_edge (M, v[0], v[1]);
  HmReal tag = hm_val (M, f[1], 0)[e];
  Snap S = snap (M);
  /* the pair's a and b are boundary points of valence 3: they may keep two */
  uint32_t g = hm_flip (M, e);
  CHECK (g != HM_NONE, "flip pair: refused");
  CHECK (hm_count (M, 0) == 4 && hm_count (M, 1) == 5 && hm_count (M, 2) == 2,
         "flip pair: counts");
  CHECK (find_edge (M, v[0], v[1]) == HM_NONE && g == find_edge (M, v[2], v[3]),
         "flip pair: not the edge c d");
  sound (M, 1, "flip pair");
  if (D == 2)
    CHECK (fabs (content (M) - c0) < 1e-15, "flip pair: area %g, not %g",
           content (M), c0);
  CHECK (hm_val (M, f[1], 0)[g] == tag, "flip pair: the edge's field");
  /* flipped back: the same two triangles' areas as before */
  CHECK (hm_flip (M, g) != HM_NONE, "flip pair back: refused");
  CHECK (find_edge (M, v[0], v[1]) != HM_NONE, "flip pair back: no a b");
  sound (M, 1, "flip pair back");
  free (S.w);

  /* refused: c and d joined by a triangle elsewhere (a and b on the
     boundary, so only that test refuses it) */
  hmesh_free (M);
  M = pair (v, f);
  uint32_t x = point (M, 0.5, 0, D == 3 ? 1.5 : 0.);
  tri (M, v[2], v[3], x);
  S = snap (M);
  CHECK (hm_flip (M, find_edge (M, v[0], v[1])) == HM_NONE, "flip onto an "
         "edge there: made");
  unchanged (M, &S, "flip onto an edge there");
  free (S.w);
  hmesh_free (M);
  M = pair (v, f);

  /* refused: a boundary edge, a concave quad, a fold */
  S = snap (M);
  CHECK (hm_flip (M, find_edge (M, v[0], v[2])) == HM_NONE, "flip boundary: "
         "made");
  unchanged (M, &S, "flip boundary");
  free (S.w);
  hmesh_free (M);
  M = hmesh_new (2);
  uint32_t a = point (M, 0, 0, 0), b = point (M, 1, 0, 0);
  uint32_t c = point (M, 0.5, 0.8, 0), d = point (M, 1.6, -0.2, 0);
  tri (M, a, b, c), tri (M, b, a, d);
  S = snap (M);
  CHECK (hm_flip (M, find_edge (M, a, b)) == HM_NONE, "flip concave: made");
  unchanged (M, &S, "flip concave");
  free (S.w);
  hmesh_free (M);
#if D == 3
  M = hmesh_new (2);
  a = point (M, 0, 0, 0), b = point (M, 1, 0, 0);
  c = point (M, 0.5, 0.5, 0.6), d = point (M, 0.5, -0.5, 0.6);
  tri (M, a, b, c), tri (M, b, a, d);
  S = snap (M);
  CHECK (hm_flip (M, find_edge (M, a, b)) == HM_NONE, "flip fold: made");
  unchanged (M, &S, "flip fold");
  free (S.w);
  hmesh_free (M);
  /* the tetrahedron: c and d are joined already, every flip refused */
  M = hmesh_new (2);
  uint32_t p[4];
  p[0] = point (M, 1, 1, 1), p[1] = point (M, 1, -1, -1);
  p[2] = point (M, -1, 1, -1), p[3] = point (M, -1, -1, 1);
  tri (M, p[0], p[1], p[2]), tri (M, p[0], p[3], p[1]);
  tri (M, p[0], p[2], p[3]), tri (M, p[1], p[3], p[2]);
  S = snap (M);
  int made = 0;
  hm_foreach (M, 1, s)
    made += hm_flip (M, s) != HM_NONE;
  CHECK (made == 0, "flip tetrahedron: %d made", made);
  unchanged (M, &S, "flip tetrahedron");
  free (S.w);
  hmesh_free (M);
  /* a squashed tetrahedron: the two faces on a b nearly flat, c d joined
     by the other two: only that refuses the flip */
  M = hmesh_new (2);
  p[0] = point (M, 0, 0, 0), p[1] = point (M, 1, 0, 0);
  p[2] = point (M, 0.5, 0.8, 0), p[3] = point (M, 0.5, -0.8, 0.05);
  tri (M, p[0], p[1], p[2]), tri (M, p[0], p[3], p[1]);
  tri (M, p[0], p[2], p[3]), tri (M, p[1], p[3], p[2]);
  S = snap (M);
  CHECK (hm_flip (M, find_edge (M, p[0], p[1])) == HM_NONE, "flip squashed "
         "tetrahedron: made");
  unchanged (M, &S, "flip squashed tetrahedron");
  free (S.w);
  hmesh_free (M);
#endif
}

/* a grid whose diagonals are turned here and there, flipped back to
   valences near 6 */
static void test_flip_valence (void)
{
  int n = 6;
  uint32_t id[49];
  Hmesh * M = grid (n, id);
  long E0 = valence_energy (M);
  for (int j = 1; j < n - 1; j += 2)
    for (int i = 1; i < n - 1; i += 2) {
      uint32_t e = find_edge (M, id[j * (n + 1) + i],
                              id[(j + 1) * (n + 1) + i + 1]);
      CHECK (hm_flip (M, e) != HM_NONE, "flip grid diagonal (%d, %d)", i, j);
    }
  long chi = euler (M);
  double c0 = content (M);
  long E1 = valence_energy (M);
  CHECK (E1 > E0, "flip grid: the energy %ld not above %ld", E1, E0);
  long made = hm_flip_valence (M, 50);
  long E2 = valence_energy (M);
  CHECK (made > 0 && E2 < E1, "flip_valence: %ld flips, energy %ld from %ld",
         made, E2, E1);
  /* converged: no inside edge left whose flip would lower the energy, as
     the test counts it, and that hm_flip () would make (tried, then
     undone) */
  int left = 0;
  uint32_t end1 = hm_end (M, 1);
  for (uint32_t e = 0; e < end1; e++) {
    if (!hm_alive (M, 1, e))
      continue;
    long Eb = valence_energy (M);
    uint32_t g = hm_flip (M, e);
    if (g == HM_NONE)
      continue;
    long Ea = valence_energy (M);
    left += Ea < Eb;
    CHECK (hm_flip (M, g) != HM_NONE, "flip_valence: not undone");
  }
  CHECK (!left, "flip_valence: %d flips left that lower the energy", left);
  sound (M, chi, "flip_valence");
  if (D == 2)
    CHECK (fabs (content (M) - c0) < 1e-12, "flip_valence: area");
  CHECK (hm_count (M, 2) == 2u * (uint32_t) (n * n), "flip_valence: counts");
  hmesh_free (M);
}

/* -------- smoothing -------- */

/* a grid with its inside points pushed about, smoothed back */
static void test_smooth_grid (void)
{
  int n = 6;
  uint32_t id[49];
  Hmesh * M = grid (n, id);
  for (int j = 1; j < n; j++)
    for (int i = 1; i < n; i++) {
      uint32_t p = id[j * (n + 1) + i];
      double x[3];
      xyz (M, p, x);
      x[0] += 0.3 * sin (7.1 * i + 3.3 * j);
      x[1] += 0.3 * cos (5.7 * i - 2.9 * j);
      CHECK (hm_vertex_move (M, p, x) == 0, "smooth grid: the push");
    }
  long chi = euler (M);
  double c0 = content (M), a0 = min_angle (M);
  /* the border, and one inside point kept, bit for bit */
  unsigned char * keep = calloc (hm_end (M, 0), 1);
  uint32_t kept = id[3 * (n + 1) + 3];
  keep[kept] = 1;
  double xk[3], xb[3];
  xyz (M, kept, xk), xyz (M, id[2], xb);
  long moved = 0;
  for (int it = 0; it < 40; it++)
    moved += hm_smooth (M, 0.5, keep);
  double a1 = min_angle (M);
  CHECK (moved > 0 && a1 > a0 + 5, "smooth grid: the smallest angle %.2f "
         "from %.2f", a1, a0);
  sound (M, chi, "smooth grid");
  if (D == 2)
    CHECK (fabs (content (M) - c0) < 1e-12, "smooth grid: area %.17g, not "
           "%.17g", content (M), c0);
  double yk[3], yb[3];
  xyz (M, kept, yk), xyz (M, id[2], yb);
  CHECK (!memcmp (xk, yk, sizeof (xk)) && !memcmp (xb, yb, sizeof (xb)),
         "smooth grid: a kept point moved");
  fprintf (stderr, "smoothing a grid: the smallest angle %.1f to %.1f\n",
           a0, a1);
  free (keep);
  hmesh_free (M);
}
#endif

#if D >= 2
/* a point whose ring has a point just below it: its area-weighted
   centroid lies beyond that point, so the full move (lambda 1) would turn
   two triangles; the point stays */
static void test_smooth_turn (void)
{
  Hmesh * M = hmesh_new (2);
  uint32_t v = point (M, 0, 0, 0);
  uint32_t r[5];
  double ring[5][2] = { { -2, -2 }, { 0, -0.1 }, { 2, -2 }, { 1, 1 },
                        { -1, 1 } };
  for (int i = 0; i < 5; i++)
    r[i] = point (M, ring[i][0], ring[i][1], 0);
  for (int i = 0; i < 5; i++)
    tri (M, v, r[i], r[(i + 1) % 5]);
  Snap S = snap (M);
  CHECK (hm_smooth (M, 1.0, NULL) == 0, "smooth turn: moved");
  unchanged (M, &S, "smooth turn");
  free (S.w);
  hmesh_free (M);
}
#endif

/* a straight curve with uneven points evened, its ends kept, on its line */
static void test_smooth_curve (void)
{
  Hmesh * M = hmesh_new (1);
  uint32_t v[7];
  for (int i = 0; i < 7; i++)
    v[i] = point (M, i * i, 0, 0);
  for (int i = 0; i < 6; i++)
    edge (M, v[i], v[i + 1]);
  for (int it = 0; it < 400; it++)
    hm_smooth (M, 0.5, NULL);
  double lo = HUGE_VAL, hi = 0;
  for (int i = 0; i < 6; i++) {
    double l = hm_x (M, 0)[v[i + 1]] - hm_x (M, 0)[v[i]];
    lo = fmin (lo, l), hi = fmax (hi, l);
  }
  CHECK (hm_x (M, 0)[v[0]] == 0 && hm_x (M, 0)[v[6]] == 36, "smooth curve: "
         "an end moved");
  CHECK (lo > 0 && hi / lo < 1.01, "smooth curve: spacing %g to %g", lo, hi);
#if D >= 2
  int off = 0;
  hm_foreach (M, 0, p)
    off += hm_x (M, 1)[p] != 0;
  CHECK (!off, "smooth curve: %d points off the line", off);
#endif
  sound (M, 1, "smooth curve");
  hmesh_free (M);

#if D >= 2
  /* an arc of the unit circle, its points at uneven angles: evened along
     it, still near it (a move to the neighbours' midpoint would pull it
     in by about L^2 / 8 a pass) */
  M = hmesh_new (1);
  uint32_t w[9];
  for (int i = 0; i < 9; i++) {
    double th = 0.15 * i * i / 8.;
    w[i] = point (M, cos (th), sin (th), 0);
  }
  for (int i = 0; i < 8; i++)
    edge (M, w[i], w[i + 1]);
  for (int it = 0; it < 200; it++)
    hm_smooth (M, 0.5, NULL);
  double rdev = 0, amin = HUGE_VAL, amax = 0;
  for (int i = 0; i < 9; i++) {
    double x = hm_x (M, 0)[w[i]], y = hm_x (M, 1)[w[i]];
    rdev = fmax (rdev, fabs (sqrt (x*x + y*y) - 1));
    if (i) {
      double dx = x - hm_x (M, 0)[w[i - 1]], dy = y - hm_x (M, 1)[w[i - 1]];
      amin = fmin (amin, sqrt (dx*dx + dy*dy));
      amax = fmax (amax, sqrt (dx*dx + dy*dy));
    }
  }
  /* within the chords' sagitta, L^2 / 8; a move to the midpoints would
     pull the arc toward its chord, 0.17 off */
  CHECK (amax / amin < 1.05 && rdev < amax * amax / 6, "smooth arc: "
         "spacing %g to %g, "
         "off the circle %g", amin, amax, rdev);
  hmesh_free (M);
#endif
}

#if D == 3
/* closed surfaces: the tetrahedron and the bipyramid refuse every
   collapse (the link condition), the octahedron allows one */
static void test_collapse_closed (void)
{
  Hmesh * M = hmesh_new (2);
  uint32_t p[6];
  p[0] = point (M, 1, 1, 1), p[1] = point (M, 1, -1, -1);
  p[2] = point (M, -1, 1, -1), p[3] = point (M, -1, -1, 1);
  tri (M, p[0], p[1], p[2]), tri (M, p[0], p[3], p[1]);
  tri (M, p[0], p[2], p[3]), tri (M, p[1], p[3], p[2]);
  Snap S = snap (M);
  int made = 0;
  hm_foreach (M, 1, e)
    made += hm_collapse (M, e, NULL, 0) != HM_NONE;
  CHECK (made == 0, "collapse tetrahedron: %d made", made);
  unchanged (M, &S, "collapse tetrahedron");
  free (S.w);
  hmesh_free (M);

  /* the triangular bipyramid: the equator's three points all joined */
  M = hmesh_new (2);
  uint32_t q[5];
  for (int i = 0; i < 3; i++)
    q[i] = point (M, cos (2 * M_PI * i / 3), sin (2 * M_PI * i / 3), 0);
  q[3] = point (M, 0, 0, 1), q[4] = point (M, 0, 0, -1);
  for (int i = 0; i < 3; i++) {
    tri (M, q[3], q[i], q[(i + 1) % 3]);
    tri (M, q[4], q[(i + 1) % 3], q[i]);
  }
  S = snap (M);
  CHECK (hm_collapse (M, find_edge (M, q[0], q[1]), NULL, 0) == HM_NONE,
         "collapse bipyramid equator: made");
  unchanged (M, &S, "collapse bipyramid");
  free (S.w);
  hmesh_free (M);

  /* a tube of rings of three points, capped: every valence 4 or more,
     but a ring edge's ends have a third common neighbour (the ring's
     third point): only the link condition refuses it */
  M = hmesh_new (2);
  uint32_t r[4][3];
  for (int k = 0; k < 4; k++)
    for (int i = 0; i < 3; i++)
      r[k][i] = point (M, cos (2 * M_PI * i / 3), sin (2 * M_PI * i / 3), k);
  for (int k = 0; k < 3; k++)
    for (int i = 0; i < 3; i++) {
      int j = (i + 1) % 3;
      tri (M, r[k][i], r[k][j], r[k + 1][j]);
      tri (M, r[k][i], r[k + 1][j], r[k + 1][i]);
    }
  tri (M, r[0][0], r[0][2], r[0][1]), tri (M, r[3][0], r[3][1], r[3][2]);
  sound (M, 2, "tube");
  CHECK (content (M) > 0, "tube: inward");
  S = snap (M);
  CHECK (hm_collapse (M, find_edge (M, r[1][0], r[1][1]), NULL, 0) ==
         HM_NONE, "collapse tube ring edge: made");
  unchanged (M, &S, "collapse tube");
  free (S.w);
  hmesh_free (M);

  /* the octahedron */
  M = hmesh_new (2);
  uint32_t o[6];
  o[0] = point (M, 1, 0, 0), o[1] = point (M, -1, 0, 0);
  o[2] = point (M, 0, 1, 0), o[3] = point (M, 0, -1, 0);
  o[4] = point (M, 0, 0, 1), o[5] = point (M, 0, 0, -1);
  uint32_t ring[4] = { o[0], o[2], o[1], o[3] };
  for (int i = 0; i < 4; i++) {
    tri (M, o[4], ring[i], ring[(i + 1) % 4]);
    tri (M, o[5], ring[(i + 1) % 4], ring[i]);
  }
  CHECK (content (M) > 0, "octahedron: inward");
  CHECK (hm_collapse (M, find_edge (M, o[4], o[0]), NULL, 0) != HM_NONE,
         "collapse octahedron: refused");
  CHECK (hm_count (M, 0) == 5 && hm_count (M, 1) == 9 &&
         hm_count (M, 2) == 6, "collapse octahedron: counts");
  sound (M, 2, "collapse octahedron");
  hmesh_free (M);
}

/* an icosahedron split to every edge within lmax, onto the sphere, then
   collapsed below lmin */
static void test_loops (void)
{
  Hmesh * M = hmesh_new (2);
  double t = (1 + sqrt (5.)) / 2, r = sqrt (1 + t * t);
  double P[12][3] = {
    { -1, t, 0 }, { 1, t, 0 }, { -1, -t, 0 }, { 1, -t, 0 },
    { 0, -1, t }, { 0, 1, t }, { 0, -1, -t }, { 0, 1, -t },
    { t, 0, -1 }, { t, 0, 1 }, { -t, 0, -1 }, { -t, 0, 1 } };
  int F[20][3] = {
    { 0, 11, 5 }, { 0, 5, 1 }, { 0, 1, 7 }, { 0, 7, 10 }, { 0, 10, 11 },
    { 1, 5, 9 }, { 5, 11, 4 }, { 11, 10, 2 }, { 10, 7, 6 }, { 7, 1, 8 },
    { 3, 9, 4 }, { 3, 4, 2 }, { 3, 2, 6 }, { 3, 6, 8 }, { 3, 8, 9 },
    { 4, 9, 5 }, { 2, 4, 11 }, { 6, 2, 10 }, { 8, 6, 7 }, { 9, 8, 1 } };
  uint32_t v[12];
  for (int i = 0; i < 12; i++)
    v[i] = point (M, P[i][0] / r, P[i][1] / r, P[i][2] / r);
  for (int i = 0; i < 20; i++)
    tri (M, v[F[i][0]], v[F[i][1]], v[F[i][2]]);
  CHECK (content (M) > 0, "icosahedron: inward");
  double V0 = content (M), lmax = 0.3, lo, hi;
  long n = hm_split_long (M, lmax);
  lengths (M, &lo, &hi);
  CHECK (n > 0 && hi <= lmax, "split_long: %ld splits, longest %g", n, hi);
  CHECK ((long) hm_count (M, 0) == 12 + n, "split_long: %u points after %ld",
         hm_count (M, 0), n);
  sound (M, 2, "split_long");
  CHECK (fabs (content (M) - V0) < 1e-13, "split_long: volume %.17g, not "
         "%.17g", content (M), V0);

  /* onto the sphere, then collapse the short */
  hm_foreach (M, 0, p) {
    double x[3];
    xyz (M, p, x);
    double l = sqrt (x[0]*x[0] + x[1]*x[1] + x[2]*x[2]);
    for (int d = 0; d < 3; d++)
      x[d] /= l;
    CHECK (hm_vertex_move (M, p, x) == 0, "onto the sphere");
  }
  /* the chords grew outward: split again, so that every edge is within
     lmax before the collapses */
  n += hm_split_long (M, lmax);
  lengths (M, &lo, &hi);
  CHECK (hi <= lmax, "split_long on the sphere: longest %g", hi);
  double lmin = 0.6 * lmax;
  uint32_t np = hm_count (M, 0);
  long c = hm_collapse_short (M, lmin, lmax);
  CHECK (c > 0 && hm_count (M, 0) == np - (uint32_t) c, "collapse_short: "
         "%ld collapses, %u points of %u", c, hm_count (M, 0), np);
  sound (M, 2, "collapse_short");
  lengths (M, &lo, &hi);
  CHECK (hi <= lmax, "collapse_short: an edge of %g above %g", hi, lmax);
  int inward = 0;
  hm_foreach (M, 2, s) {
    double nn[3], g[3];
    tri_normal (M, s, nn, g);
    inward += nn[0]*g[0] + nn[1]*g[1] + nn[2]*g[2] <= 0;
  }
  CHECK (inward == 0, "collapse_short: %d triangles turned in", inward);
  fprintf (stderr, "the sphere: %ld splits to %u points, %ld collapses to "
           "%u; edges %.3f to %.3f\n", n, np, c, hm_count (M, 0), lo, hi);
  /* flips toward valence 6, then smoothing: on the sphere still */
  long E0 = valence_energy (M);
  double V1 = content (M), a0 = min_angle (M);
  long fl = hm_flip_valence (M, 10);
  long E1 = valence_energy (M);
  CHECK (E1 <= E0, "sphere flips: energy %ld from %ld", E1, E0);
  sound (M, 2, "sphere flips");
  for (int it = 0; it < 10; it++)
    hm_smooth (M, 0.5, NULL);
  sound (M, 2, "sphere smoothing");
  double a1 = min_angle (M), rmax = 0;
  hm_foreach (M, 0, p) {
    double x[3];
    xyz (M, p, x);
    rmax = fmax (rmax, fabs (sqrt (x[0]*x[0] + x[1]*x[1] + x[2]*x[2]) - 1));
  }
  /* no projection: each pass leaves the sphere by about L^2 / 8 in the
     tangent planes; ten of them stay within L^2 / 3 */
  CHECK (a1 >= a0 && rmax < lmax * lmax / 3 &&
         fabs (content (M) - V1) < 0.01 * V1,
         "sphere smoothing: angle %.2f from %.2f, off the sphere %g, volume "
         "%g from %g", a1, a0, rmax, content (M), V1);
  fprintf (stderr, "the sphere: %ld flips, valence energy %ld to %ld; "
           "smoothed, the smallest angle %.1f to %.1f, %.1e off the sphere\n",
           fl, E0, E1, a0, a1, rmax);
  hmesh_free (M);
}
#endif

static void test_collapse_curve (void)
{
  Hmesh * M = hmesh_new (1);
  uint32_t v[6];
  for (int i = 0; i < 6; i++)
    v[i] = point (M, i, D >= 2 ? 0.1 * i * i : 0, 0);
  for (int i = 0; i < 5; i++)
    edge (M, v[i], v[i + 1]);
  long chi = euler (M);
  CHECK (hm_collapse (M, find_edge (M, v[2], v[3]), NULL, 0) == v[2],
         "collapse curve: refused");
  CHECK (hm_count (M, 0) == 5 && hm_count (M, 1) == 4, "collapse curve: "
         "counts");
  sound (M, chi, "collapse curve");
  uint32_t e = find_edge (M, v[2], v[4]);
  CHECK (e != HM_NONE && hm_vertex (M, 1, e, 0) == v[2], "collapse curve: "
         "the direction");
  Snap S = snap (M);
  CHECK (hm_collapse (M, find_edge (M, v[0], v[1]), NULL, 0) == HM_NONE,
         "collapse curve end: made");
  unchanged (M, &S, "collapse curve end");
  free (S.w);
  hmesh_free (M);

#if D >= 2
  /* a loop of three: refused; of four: allowed, to three */
  for (int k = 3; k <= 4; k++) {
    M = hmesh_new (1);
    for (int i = 0; i < k; i++)
      v[i] = point (M, cos (2 * M_PI * i / k), sin (2 * M_PI * i / k), 0);
    for (int i = 0; i < k; i++)
      edge (M, v[i], v[(i + 1) % k]);
    S = snap (M);
    uint32_t r = hm_collapse (M, find_edge (M, v[0], v[1]), NULL, 0);
    if (k == 3) {
      CHECK (r == HM_NONE, "collapse loop of 3: made");
      unchanged (M, &S, "collapse loop of 3");
    }
    else {
      CHECK (r != HM_NONE && hm_count (M, 1) == 3, "collapse loop of 4");
      sound (M, 0, "collapse loop of 4");
    }
    free (S.w);
    hmesh_free (M);
  }
#endif
}

#if defined (EULERIAN_LAGRANGIAN) && D >= 2
static double cell_of (const double * x, void * ctx)
{
  (void) x;
  return *(double *) ctx;
}

/* a triangle of sides ab, bc, ca, made with no cell size */
static Hmesh * sides (double ab, double bc, double ca)
{
  Hmesh * M = hmesh_new (2);
  double x = (ab * ab + ca * ca - bc * bc) / (2. * ab);
  uint32_t a = point (M, 0, 0, 0), b = point (M, ab, 0, 0),
    c = point (M, x, sqrt (ca * ca - x * x), 0);
  CHECK (tri (M, a, b, c) != HM_NONE, "sides: no triangle");
  return M;
}

/* edges longer than their cells (a step's stretch), cells of size 1 */
static void test_split_cells (void)
{
  double h = 1., lo, hi;
  /* two long edges: the split of one keeps the other in a new triangle */
  Hmesh * M = sides (1.05, 1.02, 0.6);
  hm_set_cell_size (M, cell_of, &h);
  CHECK (hm_long_edges (M) == 2, "two long: %u", hm_long_edges (M));
  CHECK (hm_split (M, find_edge (M, 0, 1), NULL) != HM_NONE,
         "two long: the split refused");
  CHECK (M->no_edge_check == 0, "two long: the check left off");
  CHECK (hm_long_edges (M) == 1, "two long: %u left", hm_long_edges (M));
  hmesh_free (M);
  /* the loop, and a triangle whose medians do not fit either */
  for (int k = 0; k < 2; k++) {
    M = k ? sides (1.9, 1.5, 1.5) : sides (1.05, 1.02, 0.6);
    hm_set_cell_size (M, cell_of, &h);
    double area = content (M);
    if (k) {
      Snap S = snap (M);
      CHECK (hm_split (M, find_edge (M, 0, 1), NULL) == HM_NONE,
             "a median too long: made");
      hm_set_cell_size (M, NULL, NULL);      /* hm_check () in it: the
                                                edges are long here */
      unchanged (M, &S, "a median too long");
      hm_set_cell_size (M, cell_of, &h);
      free (S.w);
    }
    CHECK (hm_split_long (M, 0.93) > 0, "long edges %d: no split", k);
    lengths (M, &lo, &hi);
    CHECK (hi <= 0.93, "long edges %d: %g left", k, hi);
    CHECK (hm_check (M) == 0 && hm_long_edges (M) == 0 && coherent (M),
           "long edges %d: invariants", k);
    CHECK (fabs (content (M) - area) <= 1e-14 * area || D == 3,
           "long edges %d: the area", k);
    hmesh_free (M);
  }
}

/* a collapse whose new edges do not fit refused, the mesh unchanged */
static void test_cells (void)
{
  uint32_t id[49];
  Hmesh * M = grid (6, id);
  double h = 1.6;                    /* the grid's edges fit: 1, 1.41 */
  hm_set_cell_size (M, cell_of, &h);
  CHECK (hm_check (M) == 0, "cells: the grid fits");
  Snap S = snap (M);
  uint32_t e = find_edge (M, id[3 * 7 + 2], id[3 * 7 + 3]);
  CHECK (hm_collapse (M, e, NULL, 0) == HM_NONE, "cells: made");
  unchanged (M, &S, "cells");
  h = 2.5;
  CHECK (hm_collapse (M, e, NULL, 0) != HM_NONE, "cells 2.5: refused");
  CHECK (hm_check (M) == 0, "cells 2.5: invariants");
  /* smoothing with cells just above the longest edge: the moves that
     would stretch an edge past its cell are not made */
  double lo = HUGE_VAL, hi = 0;
  hm_foreach (M, 1, s) {
    double p[3], q[3], l = 0;
    xyz (M, hm_vertex (M, 1, s, 0), p), xyz (M, hm_vertex (M, 1, s, 1), q);
    for (int d = 0; d < 3; d++)
      l += (q[d] - p[d])*(q[d] - p[d]);
    lo = fmin (lo, sqrt (l)), hi = fmax (hi, sqrt (l));
  }
  h = 1.0001 * hi;
  for (int it = 0; it < 5; it++)
    hm_smooth (M, 0.5, NULL);
  CHECK (hm_check (M) == 0 && hm_long_edges (M) == 0, "cells smoothing: an "
         "edge past its cell");
  free (S.w);
  hmesh_free (M);
}
#endif


/* -------- projection and the loop -------- */

static uint64_t lcg = 88172645463325252ull;
static inline double urand (void)
{
  lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
  return (double) (lcg >> 11) / 9007199254740992.;
}

#if D >= 2
static double d3 (const double * a, const double * b)
{
  double l = 0;
  for (int d = 0; d < 3; d++)
    l += (b[d] - a[d])*(b[d] - a[d]);
  return sqrt (l);
}

/* the closest point on one triangle (3D: tilted) or one segment, against
   the nearest of a fine sampling of it */
static void test_closest (void)
{
  for (int m = 1; m <= 2; m++) {
    if (m == 2 && D < 2)
      continue;
    Hmesh * S = hmesh_new (m);
    double A[3] = { 0.1, 0.2, 0 }, B[3] = { 1.3, 0.4, D == 3 ? 0.5 : 0 },
      C[3] = { 0.5, 1.1, D == 3 ? -0.3 : 0 };
    uint32_t a = point (S, A[0], A[1], A[2]), b = point (S, B[0], B[1], B[2]);
    if (m == 2) {
      uint32_t c = point (S, C[0], C[1], C[2]);
      tri (S, a, b, c);
    }
    else
      edge (S, a, b);
    HmRef * R = hm_ref_new (S);
    int bad = 0, n = 300, ns = 120;
    for (int i = 0; i < n; i++) {
      double p[3] = { 3 * urand () - 1, 3 * urand () - 1,
                      D == 3 ? 3 * urand () - 1.5 : 0 }, q[3] = { 0, 0, 0 };
      CHECK (hm_ref_closest (R, p, q) == 0, "closest: none");
      double dq = d3 (p, q), dmin = HUGE_VAL;
      for (int u = 0; u <= ns; u++)
        for (int w = 0; w <= (m == 2 ? ns - u : 0); w++) {
          double s[3];
          for (int d = 0; d < 3; d++)
            s[d] = m == 2 ? A[d] + (B[d] - A[d]) * u / ns +
              (C[d] - A[d]) * w / ns : A[d] + (B[d] - A[d]) * u / ns;
          dmin = fmin (dmin, d3 (p, s));
        }
      /* never farther than a sample, and not nearer than the samples by
         more than their spacing */
      bad += dq > dmin + 1e-12 || dq < dmin - 2.0 / ns;
    }
    CHECK (!bad, "closest, m = %d: %d of %d points", m, bad, n);
    hm_ref_free (R);
    hmesh_free (S);
  }
  /* a flat triangle (its three points on a line): its nearest side */
  Hmesh * S = hmesh_new (2);
  uint32_t a = point (S, 0, 0, 0), b = point (S, 1, 0.5, 0),
    c = point (S, 2, 1, 0);
  tri (S, a, b, c);
  HmRef * R = hm_ref_new (S);
  int bad = 0;
  for (int i = 0; i < 200; i++) {
    double p[3] = { 4 * urand () - 1, 4 * urand () - 1.5,
                    D == 3 ? urand () - 0.5 : 0 }, q[3] = { 0, 0, 0 };
    hm_ref_closest (R, p, q);
    double dmin = HUGE_VAL;
    for (int u = 0; u <= 400; u++) {
      double s[3] = { 2.0 * u / 400, 1.0 * u / 400, 0 };
      dmin = fmin (dmin, d3 (p, s));
    }
    bad += !(d3 (p, q) <= dmin + 1e-12) || d3 (p, q) < dmin - 0.01;
  }
  CHECK (!bad, "closest, a flat triangle: %d of 200 points", bad);
  hm_ref_free (R);
  hmesh_free (S);
}
#endif

#if D == 3
/* an icosahedron split to edges within lmax, on the unit sphere */
static Hmesh * sphere (double lmax)
{
  Hmesh * M = hmesh_new (2);
  double t = (1 + sqrt (5.)) / 2, r = sqrt (1 + t * t);
  double P[12][3] = {
    { -1, t, 0 }, { 1, t, 0 }, { -1, -t, 0 }, { 1, -t, 0 },
    { 0, -1, t }, { 0, 1, t }, { 0, -1, -t }, { 0, 1, -t },
    { t, 0, -1 }, { t, 0, 1 }, { -t, 0, -1 }, { -t, 0, 1 } };
  int F[20][3] = {
    { 0, 11, 5 }, { 0, 5, 1 }, { 0, 1, 7 }, { 0, 7, 10 }, { 0, 10, 11 },
    { 1, 5, 9 }, { 5, 11, 4 }, { 11, 10, 2 }, { 10, 7, 6 }, { 7, 1, 8 },
    { 3, 9, 4 }, { 3, 4, 2 }, { 3, 2, 6 }, { 3, 6, 8 }, { 3, 8, 9 },
    { 4, 9, 5 }, { 2, 4, 11 }, { 6, 2, 10 }, { 8, 6, 7 }, { 9, 8, 1 } };
  uint32_t v[12];
  for (int i = 0; i < 12; i++)
    v[i] = point (M, P[i][0] / r, P[i][1] / r, P[i][2] / r);
  for (int i = 0; i < 20; i++)
    tri (M, v[F[i][0]], v[F[i][1]], v[F[i][2]]);
  for (int pass = 0; pass < 3; pass++) {
    hm_split_long (M, lmax);
    hm_foreach (M, 0, p) {
      double x[3];
      xyz (M, p, x);
      double l = sqrt (x[0]*x[0] + x[1]*x[1] + x[2]*x[2]);
      for (int d = 0; d < 3; d++)
        x[d] /= l;
      hm_vertex_move (M, p, x);
    }
  }
  return M;
}

/* the distance from p to the segment a b, and to the triangle a b c by
   another way than Ericson's: the plane if the foot is inside, else the
   nearest side */
static double seg_dist (const double * p, const double * a, const double * b)
{
  double ab = 0, ap = 0, q[3];
  for (int d = 0; d < 3; d++)
    ab += (b[d] - a[d])*(b[d] - a[d]), ap += (p[d] - a[d])*(b[d] - a[d]);
  double t = ab > 0 ? fmin (1, fmax (0, ap / ab)) : 0;
  for (int d = 0; d < 3; d++)
    q[d] = a[d] + t * (b[d] - a[d]);
  return d3 (p, q);
}

static double tri_dist (const double * p, const double * a, const double * b,
                        const double * c)
{
  double u[3], w[3], r[3], n[3];
  for (int d = 0; d < 3; d++)
    u[d] = b[d] - a[d], w[d] = c[d] - a[d], r[d] = p[d] - a[d];
  n[0] = u[1]*w[2] - u[2]*w[1], n[1] = u[2]*w[0] - u[0]*w[2];
  n[2] = u[0]*w[1] - u[1]*w[0];
  double nn = n[0]*n[0] + n[1]*n[1] + n[2]*n[2];
  double side = fmin (seg_dist (p, a, b), fmin (seg_dist (p, b, c),
                                                seg_dist (p, c, a)));
  if (!(nn > 0))
    return side;
  double h = (r[0]*n[0] + r[1]*n[1] + r[2]*n[2]) / nn, f[3];
  for (int d = 0; d < 3; d++)
    f[d] = r[d] - h * n[d];                  /* the foot, from a */
  double uu = u[0]*u[0] + u[1]*u[1] + u[2]*u[2],
    ww = w[0]*w[0] + w[1]*w[1] + w[2]*w[2], uw = u[0]*w[0] + u[1]*w[1] +
    u[2]*w[2], fu = f[0]*u[0] + f[1]*u[1] + f[2]*u[2],
    fw = f[0]*w[0] + f[1]*w[1] + f[2]*w[2], den = uu * ww - uw * uw;
  double s1 = (fu * ww - fw * uw) / den, s2 = (fw * uu - fu * uw) / den;
  if (s1 >= 0 && s2 >= 0 && s1 + s2 <= 1)
    return fabs (h) * sqrt (nn);
  return side;
}

/* the ring search on a sphere: each answer on a triangle of it, never
   farther than the nearest vertex of all, at the distance of the nearest
   triangle of all; projecting twice moves nothing */
static void test_closest_sphere (void)
{
  Hmesh * M = sphere (0.3);
  HmRef * R = hm_ref_new (M);
  int bad = 0, off = 0, wrong = 0;
  for (int i = 0; i < 400; i++) {
    double rad = i % 4 == 3 ? 3 : 0.8 + 0.4 * urand ();
    double z = 2 * urand () - 1, ph = 2 * M_PI * urand ();
    double p[3] = { rad * sqrt (1 - z*z) * cos (ph),
                    rad * sqrt (1 - z*z) * sin (ph), rad * z }, q[3];
    hm_ref_closest (R, p, q);
    double dq = d3 (p, q), dv = HUGE_VAL, dt = HUGE_VAL;
    hm_foreach (M, 2, t) {
      double a[3], b[3], c[3];
      xyz (M, hm_vertex (M, 2, t, 0), a), xyz (M, hm_vertex (M, 2, t, 1), b);
      xyz (M, hm_vertex (M, 2, t, 2), c);
      dt = fmin (dt, tri_dist (p, a, b, c));
    }
    wrong += fabs (dq - dt) > 1e-12;
    hm_foreach (M, 0, v) {
      double x[3];
      xyz (M, v, x);
      dv = fmin (dv, d3 (p, x));
    }
    bad += dq > dv + 1e-12;
    /* on some triangle: in its plane, its barycentric coordinates >= 0 */
    int on = 0;
    hm_foreach (M, 2, t) {
      double a[3], b[3], c[3], n[3], u[3], w[3], r[3];
      xyz (M, hm_vertex (M, 2, t, 0), a), xyz (M, hm_vertex (M, 2, t, 1), b);
      xyz (M, hm_vertex (M, 2, t, 2), c);
      for (int d = 0; d < 3; d++)
        u[d] = b[d] - a[d], w[d] = c[d] - a[d], r[d] = q[d] - a[d];
      n[0] = u[1]*w[2] - u[2]*w[1], n[1] = u[2]*w[0] - u[0]*w[2];
      n[2] = u[0]*w[1] - u[1]*w[0];
      double nn = n[0]*n[0] + n[1]*n[1] + n[2]*n[2];
      double h = (r[0]*n[0] + r[1]*n[1] + r[2]*n[2]) / sqrt (nn);
      double uu = u[0]*u[0] + u[1]*u[1] + u[2]*u[2],
        ww = w[0]*w[0] + w[1]*w[1] + w[2]*w[2],
        uw = u[0]*w[0] + u[1]*w[1] + u[2]*w[2],
        ru = r[0]*u[0] + r[1]*u[1] + r[2]*u[2],
        rw = r[0]*w[0] + r[1]*w[1] + r[2]*w[2];
      double den = uu * ww - uw * uw;
      double s1 = (ru * ww - rw * uw) / den, s2 = (rw * uu - ru * uw) / den;
      on |= fabs (h) < 1e-12 && s1 > -1e-9 && s2 > -1e-9 && s1 + s2 < 1 + 1e-9;
    }
    off += !on;
  }
  CHECK (!bad && !off && !wrong, "closest on the sphere: %d farther than "
         "a vertex, %d on no triangle, %d not at the nearest triangle's "
         "distance", bad, off, wrong);
  /* projecting the sphere onto itself: nothing moves */
  CHECK (hm_project (M, R, NULL) == 0, "projecting onto itself moved");
  hm_ref_free (R);
  hmesh_free (M);
}

/* smoothing drifts off the sphere; projection brings the points back onto
   the surface before */
static void test_project (void)
{
  Hmesh * M = sphere (0.3);
  HmRef * R = hm_ref_new (M);
  for (int it = 0; it < 10; it++)
    hm_smooth (M, 0.5, NULL);
  double far = 0;
  hm_foreach (M, 0, v) {
    double x[3], q[3];
    xyz (M, v, x);
    hm_ref_closest (R, x, q);
    far = fmax (far, d3 (x, q));
  }
  /* one point kept where it is */
  unsigned char * keep = calloc (hm_end (M, 0), 1);
  uint32_t k0 = hm_alive_from (M, 0, 0);
  double xk[3], yk[3];
  xyz (M, k0, xk);
  keep[k0] = 1;
  long n = hm_project (M, R, keep);
  xyz (M, k0, yk);
  CHECK (!memcmp (xk, yk, sizeof (xk)), "project: a kept point moved");
  keep[k0] = 0;
  n += hm_project (M, R, keep);
  free (keep);
  double after = 0;
  hm_foreach (M, 0, v) {
    double x[3], q[3];
    xyz (M, v, x);
    hm_ref_closest (R, x, q);
    after = fmax (after, d3 (x, q));
  }
  CHECK (far > 1e-3 && n > 0 && after < 1e-14, "project: %ld moved, off "
         "the surface %g before, %g after", n, far, after);
  sound (M, 2, "project");
  fprintf (stderr, "projection: %ld points back from %.1e off the "
           "surface\n", n, far);
  hm_ref_free (R);
  hmesh_free (M);
}

/* an ellipsoid (the sphere stretched 1.6 along x) remeshed to L */
static void test_remesh_ellipsoid (void)
{
  Hmesh * M = sphere (0.3);
  hm_foreach (M, 0, v) {
    double x[3];
    xyz (M, v, x);
    x[0] *= 1.6;
    hm_vertex_move (M, v, x);
  }
  HmRef * R = hm_ref_new (M);              /* the surface before, for the
                                              test */
  double V0 = content (M), L = 0.15, a0 = min_angle (M);
  HmRemeshCounts c;
  long over = hm_remesh (M, L, 3, 0, &c);
  double lo, hi;
  lengths (M, &lo, &hi);
  CHECK (over == 0 && hi <= 4 * L / 3, "remesh ellipsoid: %ld above, the "
         "longest %g", over, hi);
  CHECK (c.split > 0 && c.collapse > 0 && c.flip > 0 && c.smooth > 0 &&
         c.project > 0, "remesh ellipsoid: counts %ld %ld %ld %ld %ld",
         c.split, c.collapse, c.flip, c.smooth, c.project);
  sound (M, 2, "remesh ellipsoid");
  double V1 = content (M), a1 = min_angle (M), far = 0;
  uint32_t in_band = 0, ne = hm_count (M, 1);
  hm_foreach (M, 1, e) {
    double a[3], b[3];
    xyz (M, hm_vertex (M, 1, e, 0), a), xyz (M, hm_vertex (M, 1, e, 1), b);
    in_band += d3 (a, b) >= HM_REMESH_LMIN * L * 0.75;
  }
  hm_foreach (M, 0, v) {
    double x[3], q[3];
    xyz (M, v, x);
    hm_ref_closest (R, x, q);
    far = fmax (far, d3 (x, q));
  }
  /* the last splits put midpoints on the new chords, which may cross a
     fold of the surface before: within a tenth of an edge of it */
  CHECK (fabs (V1 - V0) < 0.01 * V0 && far < 0.1 * hi && a1 > 20 &&
         in_band > 0.95 * ne, "remesh ellipsoid: volume %g from %g, %g off "
         "the surface, smallest angle %.1f, %u of %u edges above %.2f L",
         V1, V0, far, a1, in_band, ne, HM_REMESH_LMIN * 0.75);
  fprintf (stderr, "remesh ellipsoid L %.2f: %ld splits, %ld collapses, "
           "%ld flips; %u points; edges %.3f to %.3f; the smallest angle "
           "%.1f to %.1f; volume %.2e off; %.1e off the surface\n", L,
           c.split, c.collapse, c.flip, hm_count (M, 0), lo, hi, a0, a1,
           fabs (V1 - V0) / V0, far);
  hm_ref_free (R);
  hmesh_free (M);
}
#endif

#if D == 2
/* a planar grid remeshed: the area and the border kept exactly */
static void test_remesh_plane (void)
{
  uint32_t id[49];
  Hmesh * M = grid (6, id);
  double A0 = content (M), L = 0.5;
  long chi = euler (M);
  long over = hm_remesh (M, L, 3, 0, NULL);
  double lo, hi;
  lengths (M, &lo, &hi);
  CHECK (over == 0 && hi <= 4 * L / 3, "remesh plane: the longest %g", hi);
  sound (M, chi, "remesh plane");
  CHECK (fabs (content (M) - A0) < 1e-12, "remesh plane: area %.17g, not "
         "%.17g", content (M), A0);
  int out = 0;
  hm_foreach (M, 0, v) {
    double x[3];
    xyz (M, v, x);
    out += x[0] < 0 || x[0] > 6 || x[1] < 0 || x[1] > 6;
  }
  CHECK (!out && min_angle (M) > 20, "remesh plane: %d out, the smallest "
         "angle %.1f", out, min_angle (M));
  hmesh_free (M);
}
#endif

#if D >= 2
/* a circle of uneven points remeshed to L */
static void test_remesh_circle (void)
{
  Hmesh * M = hmesh_new (1);
  int n = 24;
  uint32_t v[24];
  for (int i = 0; i < n; i++) {
    double th = 2 * M_PI * (i + 0.4 * sin (3.0 * i)) / n;
    v[i] = point (M, cos (th), sin (th), 0);
  }
  for (int i = 0; i < n; i++)
    edge (M, v[i], v[(i + 1) % n]);
  HmRef * R = hm_ref_new (M);             /* the polygon before */
  double L = 0.12;
  long over = hm_remesh (M, L, 3, 0, NULL);
  double lo = HUGE_VAL, hi = 0, rdev = 0;
  hm_foreach (M, 1, e) {
    double a[3], b[3];
    xyz (M, hm_vertex (M, 1, e, 0), a), xyz (M, hm_vertex (M, 1, e, 1), b);
    lo = fmin (lo, d3 (a, b)), hi = fmax (hi, d3 (a, b));
  }
  /* off the polygon before: on it, but for the last splits' midpoints on
     chords across its corners */
  hm_foreach (M, 0, p) {
    double x[3], q[3] = { 0, 0, 0 };
    xyz (M, p, x);
    hm_ref_closest (R, x, q);
    rdev = fmax (rdev, d3 (x, q));
  }
  CHECK (over == 0 && hi <= 4 * L / 3 && lo >= 0.5 * L && rdev < 0.1 * hi,
         "remesh circle: edges %g to %g, %g off the polygon", lo, hi, rdev);
  sound (M, 0, "remesh circle");
  hm_ref_free (R);
  hmesh_free (M);
}
#endif

/* -------- the volume -------- */

#if D == 2
/* the area a closed curve encloses, from its oriented edges */
static double curve_area (const Hmesh * M)
{
  double A = 0;
  hm_foreach (M, 1, e) {
    double a[3], b[3];
    xyz (M, hm_vertex (M, 1, e, 0), a), xyz (M, hm_vertex (M, 1, e, 1), b);
    A += 0.5 * (a[0] * b[1] - b[0] * a[1]);
  }
  return A;
}

/* a circle of n uneven points, counterclockwise */
static Hmesh * circle (int n, uint32_t * v)
{
  Hmesh * M = hmesh_new (1);
  for (int i = 0; i < n; i++) {
    double th = 2 * M_PI * (i + 0.4 * sin (3.0 * i)) / n;
    v[i] = point (M, cos (th), sin (th), 0);
  }
  for (int i = 0; i < n; i++)
    edge (M, v[i], v[(i + 1) % n]);
  return M;
}

/* a curve: the gradient against moves, collapses at the point that keeps
   the area, the loop with the volume kept */
static void test_area (void)
{
  uint32_t v[48];
  Hmesh * M = circle (48, v);
  double A0 = curve_area (M), g[3];
  int bad = 0;
  for (int i = 0; i < 48; i += 5) {
    CHECK (hm_volume_gradient (M, v[i], g) == 0, "area gradient: none");
    double x[3], y[3], before = curve_area (M);
    xyz (M, v[i], x);
    for (int d = 0; d < 3; d++)
      y[d] = d < 2 ? x[d] + 0.05 * (urand () - 0.5) : 0;
    hm_vertex_move (M, v[i], y);
    double dA = curve_area (M) - before;
    bad += fabs (dA - (g[0] * (y[0] - x[0]) + g[1] * (y[1] - x[1]))) > 1e-15;
  }
  CHECK (!bad, "area gradient: %d moves not g . delta", bad);
  A0 = curve_area (M);
  for (int i = 2; i < 40; i += 7) {
    uint32_t e = find_edge (M, v[i], v[i + 1]);
    double x[3];
    CHECK (hm_collapse_point (M, e, x) == 0, "area collapse point: none");
    CHECK (hm_collapse (M, e, x, 0) != HM_NONE, "area collapse: refused");
  }
  CHECK (fabs (curve_area (M) - A0) < 1e-15, "area collapses: %g from %g",
         curve_area (M), A0);
  sound (M, 0, "area collapses");
  hmesh_free (M);

  M = circle (24, v);
  A0 = curve_area (M);
  HmRemeshCounts c;
  long over = hm_remesh (M, 0.12, 3, 1, &c);
  CHECK (over == 0 && c.unbalanced == 0 &&
         fabs (curve_area (M) - A0) < 1e-14, "remesh circle, area kept: %g "
         "from %g, %g unbalanced", curve_area (M), A0, c.unbalanced);
  sound (M, 0, "remesh circle, area kept");
  hmesh_free (M);
}
#endif

#if D == 3
/* a surface: the gradient against moves, collapses, smoothing and the
   loop keeping the volume */
static void test_volume (void)
{
  Hmesh * M = sphere (0.3);
  double g[3];
  int bad = 0;
  uint32_t k = 0;
  hm_foreach (M, 0, v) {
    if (k++ % 17)
      continue;
    CHECK (hm_volume_gradient (M, v, g) == 0, "volume gradient: none");
    double x[3], y[3], before = content (M);
    xyz (M, v, x);
    for (int d = 0; d < 3; d++)
      y[d] = x[d] + 0.1 * (urand () - 0.5);
    hm_vertex_move (M, v, y);
    double dV = content (M) - before;
    bad += fabs (dV - (g[0] * (y[0] - x[0]) + g[1] * (y[1] - x[1]) +
                       g[2] * (y[2] - x[2]))) > 1e-14;
  }
  CHECK (!bad, "volume gradient: %d moves not g . delta", bad);
  hmesh_free (M);

  /* collapses at the point that keeps the volume, and at the midpoint */
  M = sphere (0.3);
  double V0 = content (M);
  int made = 0;
  uint32_t end = hm_end (M, 1);
  for (uint32_t e = 0; e < end && made < 12; e += 37) {
    double x[3];
    if (!hm_alive (M, 1, e) || hm_collapse_point (M, e, x))
      continue;
    made += hm_collapse (M, e, x, 0) != HM_NONE;
  }
  double V1 = content (M);
  CHECK (made > 5 && fabs (V1 - V0) < 1e-14, "volume collapses: %d, %g "
         "from %g", made, V1, V0);
  sound (M, 2, "volume collapses");
  int mid = 0;
  for (uint32_t e = 1; e < hm_end (M, 1) && mid < 12; e += 37)
    if (hm_alive (M, 1, e))
      mid += hm_collapse (M, e, NULL, 0) != HM_NONE;
  CHECK (mid > 5 && fabs (content (M) - V1) > 1e-6, "midpoint collapses: "
         "%d, the volume unchanged (%g)", mid, content (M) - V1);
  hmesh_free (M);

  /* smoothing: the volume exact */
  M = sphere (0.3);
  V0 = content (M);
  for (int it = 0; it < 10; it++)
    hm_smooth (M, 0.5, NULL);
  CHECK (fabs (content (M) - V0) < 1e-14 * V0, "smoothing: volume %.17g from "
         "%.17g", content (M), V0);
  hmesh_free (M);

  /* the loop with the volume kept: the ellipsoid */
  M = sphere (0.3);
  hm_foreach (M, 0, v) {
    double x[3];
    xyz (M, v, x);
    x[0] *= 1.6;
    hm_vertex_move (M, v, x);
  }
  HmRef * R = hm_ref_new (M);
  V0 = content (M);
  double L = 0.15, lo, hi, far = 0;
  HmRemeshCounts c;
  long over = hm_remesh (M, L, 3, 1, &c);
  lengths (M, &lo, &hi);
  hm_foreach (M, 0, v) {
    double x[3], q[3];
    xyz (M, v, x);
    hm_ref_closest (R, x, q);
    far = fmax (far, d3 (x, q));
  }
  double V1e = content (M), a1 = min_angle (M);
  /* the projection's changes shared over each ring keep the points
     nearer the surface than given back by each point alone (measured:
     7.4e-3 against 1.1e-2, the longest edge 0.2) */
  CHECK (over == 0 && c.unbalanced == 0 && fabs (V1e - V0) < 1e-13 * V0 &&
         far < 0.05 * hi && a1 > 20, "remesh, volume kept: %g from %g, %g "
         "unbalanced, %g off the surface, smallest angle %.1f", V1e, V0,
         c.unbalanced, far, a1);
  sound (M, 2, "remesh, volume kept");
  fprintf (stderr, "remesh ellipsoid, volume kept: %ld splits, %ld "
           "collapses, %ld flips; volume %.1e off; %.1e off the surface; "
           "the smallest angle %.1f\n", c.split, c.collapse, c.flip,
           fabs (V1e - V0) / V0, far, a1);
  hm_ref_free (R);
  hmesh_free (M);
}
#endif

#if D >= 2
/* projection keeps the points on the box's faces: a grid in the box
   [0, 6], projected onto a copy of itself lifted off it (3D) or shrunk
   to half (2D) */
static void test_project_faces (void)
{
  uint32_t id[49], jd[49];
  Hmesh * M = grid (6, id), * S = grid (6, jd);
  double o[3] = { 0, 0, -3 };
  CHECK (hm_set_domain (M, o, 6) == 0, "project faces: the box");
  hm_foreach (S, 0, v) {
    double x[3];
    xyz (S, v, x);
    if (D == 3)                         /* lifted off the plane */
      x[1] += 0.25, x[2] += 0.25;
    else                                /* shrunk: the points about it
                                           drawn onto its border */
      x[0] = 3 + 0.5 * (x[0] - 3), x[1] = 3 + 0.5 * (x[1] - 3);
    hm_vertex_move (S, v, x);
  }
  HmRef * R = hm_ref_new (S);
  Snap before = snap (M);
  long n = hm_project (M, R, NULL);
  int moved_face = 0, still = 0;
  for (int j = 0; j <= 6; j++)
    for (int i = 0; i <= 6; i++) {
      uint32_t v = id[j * 7 + i];
      int face = i == 0 || i == 6 || j == 0 || j == 6;
      double x[3];
      xyz (M, v, x);
      if (face)
        moved_face += x[0] != i || x[1] != j;
      else if (D == 3 || i == 1 || i == 5 || j == 1 || j == 5)
        still += x[0] == i && x[1] == j;   /* in 2D, those out of it */
    }
  CHECK (n > 0 && !moved_face && !still, "project faces: %ld moved, %d on "
         "the faces moved, %d inside unmoved", n, moved_face, still);
  free (before.w);
  hm_ref_free (R);
  hmesh_free (M), hmesh_free (S);
}

/* collapses at the box's faces: a grid that fills the box's section [0, 6]^2
   (3D: lifted to z = 3 + w (x, y), walls at x, y = 0, 6) */
static int on_box (Hmesh * M, uint32_t a, uint32_t b, const double * want,
                   const char * what)
{
  uint32_t v = hm_collapse (M, find_edge (M, a, b), NULL, 0);
  CHECK (v != HM_NONE, "walls, %s: refused", what);
  if (v == HM_NONE)
    return -1;
  double x[3];
  xyz (M, v, x);
  CHECK (x[0] == want[0] && x[1] == want[1], "walls, %s: at %g %g, not "
         "%g %g", what, x[0], x[1], want[0], want[1]);
  CHECK (hm_check (M) == 0, "walls, %s: the invariants", what);
  return 0;
}

static void not_on_box (Hmesh * M, uint32_t a, uint32_t b, const double * x,
                        const char * what)
{
  Snap S = snap (M);
  CHECK (hm_collapse (M, find_edge (M, a, b), x, 0) == HM_NONE,
         "walls, %s: made", what);
  unchanged (M, &S, what);
  free (S.w);
}

static void test_collapse_walls (void)
{
  uint32_t id[49];
  #define AT(i, j) id[(j) * 7 + (i)]
  Hmesh * M = grid (6, id);
  double o[3] = { 0, 0, -3 };
  double c0 = content (M);
  not_on_box (M, AT (2, 0), AT (3, 0), NULL, "no box");
  CHECK (hm_set_domain (M, o, 6) == 0, "walls: the box");
  double off[3] = { 2.5, 0.1, 0 }, in[3] = { 1, 2.9, 0 };
  not_on_box (M, AT (2, 0), AT (3, 0), off, "along, to a point off it");
  not_on_box (M, AT (0, 3), AT (1, 3), in, "onto, to a point off it");
  on_box (M, AT (2, 0), AT (3, 0), (double[]) { 2.5, 0 }, "along");
  on_box (M, AT (0, 3), AT (1, 3), (double[]) { 0, 3 }, "onto");
  on_box (M, AT (6, 3), AT (5, 3), (double[]) { 6, 3 }, "onto, the far one");
  on_box (M, AT (5, 6), AT (6, 6), (double[]) { 6, 6 }, "onto a corner");
  if (D == 2)
    CHECK (fabs (content (M) - c0) < 1e-12, "walls: the area %g, then %g",
           c0, content (M));
  hmesh_free (M);

  /* across: the ends on two walls, or on one, by an edge inside; a corner's
     triangle */
  M = hmesh_new (2);
  double p[6][3] = { { 0, 0 }, { 6, 0 }, { 6, 6 }, { 0, 6 }, { 3, 0 },
                     { 6, 3 } };
  uint32_t v[6];
  for (int i = 0; i < 6; i++)
    v[i] = hm_vertex_add (M, p[i]);
  uint32_t t[4][3] = { { v[0], v[4], v[3] }, { v[4], v[5], v[3] },
                       { v[5], v[2], v[3] }, { v[4], v[1], v[5] } };
  for (int i = 0; i < 4; i++)
    hm_add (M, 2, t[i]);
  CHECK (hm_set_domain (M, o, 6) == 0, "walls, across: the box");
  not_on_box (M, v[4], v[5], NULL, "across, two walls");
  not_on_box (M, v[4], v[3], NULL, "across, a wall and a corner");
  not_on_box (M, v[0], v[3], NULL, "along, from a corner to a corner");
  hmesh_free (M);

  /* a triangle alone in a corner: it would vanish */
  M = hmesh_new (2);
  double c[3][3] = { { 0, 0 }, { 1, 0 }, { 0, 1 } };
  for (int i = 0; i < 3; i++)
    v[i] = hm_vertex_add (M, c[i]);
  hm_add (M, 2, v);
  CHECK (hm_set_domain (M, o, 6) == 0, "walls, alone: the box");
  not_on_box (M, v[0], v[1], NULL, "along, a triangle alone");
  hmesh_free (M);

#if D == 3
  /* across a strip that lies on a wall: both ends on it, a pinch; and a
     contact line from wall to wall by a single edge: it would leave one */
  for (int bent = 0; bent < 2; bent++) {
    uint32_t s[2][5];
    M = hmesh_new (2);
    for (int i = 0; i < 5; i++) {
      s[0][i] = hm_vertex_add (M, bent ? (double[]) { 0, 2, i } :
                               (double[]) { 1 + i, 2, 0 });
      s[1][i] = hm_vertex_add (M, bent ? (double[]) { 2, 0, i } :
                               (double[]) { 1 + i, 3, 0 });
    }
    for (int i = 0; i < 4; i++) {
      hm_add (M, 2, (uint32_t[]) { s[0][i], s[0][i + 1], s[1][i + 1] });
      hm_add (M, 2, (uint32_t[]) { s[0][i], s[1][i + 1], s[1][i] });
    }
    CHECK (hm_set_domain (M, (double[]) { 0, 0, 0 }, 6) == 0,
           "walls, a strip: the box");
    if (bent)
      not_on_box (M, s[0][0], s[1][0], NULL, "along, from wall to wall");
    else
      not_on_box (M, s[0][2], s[1][2], NULL, "across, one wall");
    hmesh_free (M);
  }
#endif

  /* an open surface whose edge meets the box at a point: that edge is the
     surface's own, and stays */
  M = grid (6, id);
  double big[3] = { 0, -3, -6 };
  CHECK (hm_set_domain (M, big, 12) == 0, "walls, open: the box");
  not_on_box (M, AT (0, 0), AT (1, 0), NULL, "an open edge's end");
  not_on_box (M, AT (0, 0), AT (0, 1), NULL, "along, an open edge at it");
  not_on_box (M, AT (2, 0), AT (3, 0), NULL, "an open edge");
  on_box (M, AT (0, 2), AT (0, 3), (double[]) { 0, 2.5 }, "along, beside");
  hmesh_free (M);
  #undef AT
}

/* a mesh that touches the box with no boundary there: its points are inside
   ones, merged at the midpoint as anywhere, on the face or off it */
static void test_touch_walls (void)
{
  double o[3] = { 0, 0, 0 }, q[6][3] = { { 1, 3 }, { 2, 1 }, { 2.6, 0 },
    { 3.4, 0 }, { 4, 1 }, { 5, 3 } };
  for (int off = 0; off < 2; off++) {  /* 1: an end off the face */
    Hmesh * M = hmesh_new (1);
    uint32_t v[6];
    for (int i = 0; i < 6; i++)
      v[i] = hm_vertex_add (M, q[i]);
    for (int i = 0; i < 5; i++)
      hm_add (M, 1, (uint32_t[]) { v[i], v[i + 1] });
    CHECK (hm_set_domain (M, o, 6) == 0, "touch, a curve: the box");
    on_box (M, v[off ? 1 : 2], v[off ? 2 : 3], off ? (double[]) { 2.3, 0.5 } :
            (double[]) { 3, 0 }, "touch, a curve");
    hmesh_free (M);
  }
#if D == 3
  for (int off = 0; off < 2; off++) {
    uint32_t id[49];
    Hmesh * M = grid (6, id);
    for (int i = 0; i < 49; i++) {     /* a dent down to z = 0 */
      double x[3];
      xyz (M, id[i], x);
      x[2] = i == 3 * 7 + 2 || i == 3 * 7 + 3 ? 0 : 0.3;
      hm_vertex_move (M, id[i], x);
    }
    CHECK (hm_set_domain (M, o, 6) == 0, "touch: the box");
    uint32_t a = id[3 * 7 + 3], b = id[3 * 7 + (off ? 4 : 2)];
    CHECK (hm_domain_faces (M, 0, a) && off == !hm_domain_faces (M, 0, b),
           "touch: the points' faces");
    uint32_t s = hm_collapse (M, find_edge (M, a, b), NULL, 0);
    CHECK (s != HM_NONE, "touch: refused");
    if (s != HM_NONE) {
      double x[3];
      xyz (M, s, x);
      CHECK (x[0] == (off ? 3.5 : 2.5) && x[1] == 3 &&
             x[2] == (off ? 0.5 * 0.3 : 0), "touch: at %g %g %g", x[0], x[1],
             x[2]);
      CHECK (hm_count (M, 2) == 70 && hm_check (M) == 0, "touch: %u "
             "triangles", hm_count (M, 2));
    }
    hmesh_free (M);
  }
#endif
}

static void test_curve_walls (void)
{
  /* volume 2: too steep by the wall, the point that keeps the area farther
     than half the edge */
  for (int volume = 0; volume < (D == 2 ? 3 : 1); volume++) {
    Hmesh * M = hmesh_new (1);
    double o[3] = { 0, 0, 0 }, q[5][3] = { { 0, 1 },
      { 0.2, volume == 2 ? 1.3 : 1.1 }, { 1, 1.1 }, { 1.9, 1.05 }, { 2, 1 } };
    uint32_t v[5];
    for (int i = 0; i < 5; i++)
      v[i] = hm_vertex_add (M, q[i]);
    for (int i = 0; i < 4; i++)
      hm_add (M, 1, (uint32_t[]) { v[i], v[i + 1] });
    CHECK (hm_set_domain (M, o, 2) == 0, "curve walls: the box");
    double x[3];
    if (volume == 2) {
      CHECK (hm_collapse_point (M, find_edge (M, v[0], v[1]), x) == -1,
             "curve walls: a point too far");
      hmesh_free (M);
      continue;
    }
    double under[2] = { 0, 0 };          /* the area between it and y = 0 */
    for (int pass = 0; pass < 2; pass++) {
      hm_foreach (M, 1, e) {
        double a[3], b[3];
        xyz (M, hm_vertex (M, 1, e, 0), a), xyz (M, hm_vertex (M, 1, e, 1), b);
        under[pass] += 0.5 * (a[1] + b[1]) * (b[0] - a[0]);
      }
      if (pass)
        break;
      uint32_t e = find_edge (M, v[0], v[1]), s;
      if (volume)
        CHECK (hm_collapse_point (M, e, x) == 0, "curve walls: no point");
      s = hm_collapse (M, e, volume ? x : NULL, 0);
      CHECK (s != HM_NONE, "curve walls: refused");
      if (s != HM_NONE) {
        xyz (M, s, x);
        CHECK (x[0] == 0 && (volume ? x[1] != 1 : x[1] == 1), "curve walls: "
               "at %g %g", x[0], x[1]);
      }
      e = find_edge (M, v[4], v[3]);
      if (volume)
        CHECK (hm_collapse_point (M, e, x) == 0, "curve walls: no point");
      s = hm_collapse (M, e, volume ? x : NULL, 0);
      CHECK (s != HM_NONE, "curve walls, the far end: refused");
    }
    if (volume)
      CHECK (fabs (under[1] - under[0]) < 1e-15, "curve walls: the area %g, "
             "then %g", under[0], under[1]);
    CHECK (hm_count (M, 1) == 2 && hm_check (M) == 0, "curve walls: %u "
           "edges", hm_count (M, 1));
    /* down to one segment, no further */
    hm_collapse_short (M, 10, 0);
    CHECK (hm_count (M, 1) == 1, "curve walls: %u edges at the end",
           hm_count (M, 1));
    hmesh_free (M);
  }
}

#if D == 3
/* the volume between the surface and z = 0: the integral of z n_z, to
   which walls of constant x or y give nothing */
static double below (const Hmesh * M)
{
  double v = 0;
  hm_foreach (M, 2, t) {
    double p[3][3];
    for (int j = 0; j < 3; j++)
      xyz (M, hm_vertex (M, 2, t, j), p[j]);
    v += (p[0][2] + p[1][2] + p[2][2]) / 6 *
      ((p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) -
       (p[1][1] - p[0][1]) * (p[2][0] - p[0][0]));
  }
  return v;
}

static void test_volume_walls (void)
{
  uint32_t id[49];
  for (int loop = 0; loop < 2; loop++) {
    Hmesh * M = grid (6, id);
    hm_foreach (M, 0, v) {
      double x[3];
      xyz (M, v, x);
      x[2] = 3 + 0.4 * sin (1.1 * x[0] + 0.3) * cos (0.8 * x[1]) +
        0.1 * x[1];
      hm_vertex_move (M, v, x);
    }
    double o[3] = { 0, 0, 0 }, V = below (M), x[3];
    CHECK (hm_set_domain (M, o, 6) == 0, "volume walls: the box");
    int made = 0, slid = 0;
    if (!loop)
      for (int i = 1; i < 6; i += 2)
        for (int side = 0; side < 4; side++) {
          int a = side == 0 ? i : side == 1 ? 42 + i : side == 2 ? 7 * i :
            7 * i + 6;
          int b = i < 5 ? (side < 2 ? a + 1 : a + 7) :
            side == 0 ? a + 7 : side == 1 ? a - 7 : side == 2 ? a + 1 : a - 1;
          if (!hm_alive (M, 0, id[a]) || !hm_alive (M, 0, id[b]))
            continue;
          uint32_t e = find_edge (M, id[a], id[b]);
          if (e == HM_NONE || hm_collapse_point (M, e, x))
            continue;
          uint32_t s = hm_collapse (M, e, x, 0);
          made += s != HM_NONE;
          double d = side == 0 ? x[1] : side == 1 ? x[1] - 6 :
            side == 2 ? x[0] : x[0] - 6;
          CHECK (d == 0, "volume walls: %g off its wall", d);
          slid += s != HM_NONE && fabs (below (M) - V) < 1e-12;
        }
    else {
      HmRemeshCounts c;
      uint32_t n = hm_count (M, 0);
      long over = hm_remesh (M, 1.8, 3, 1, &c);
      made = c.unbalanced == 0 && over == 0 ? 9 : 0, slid = made;
      int walls = 0;
      hm_foreach (M, 0, v)
        walls += hm_domain_faces (M, 0, v) != 0;
      CHECK (c.collapse > 0 && walls < 24 && walls >= 4 &&
             hm_count (M, 0) < n, "volume walls, remesh: %ld collapses, %d "
             "points on walls", c.collapse, walls);
    }
    CHECK (made > 7 && slid == made, "volume walls: %d made, %d kept the "
           "volume", made, slid);
    CHECK (fabs (below (M) - V) < 1e-12 * V, "volume walls: %.17g from "
           "%.17g", below (M), V);
    CHECK (hm_check (M) == 0, "volume walls: the invariants");
    hmesh_free (M);
  }
}
#endif

/* where there is no volume: a boundary edge, a planar surface */
static void test_no_volume (void)
{
  uint32_t id[49];
  Hmesh * M = grid (6, id);
  double x[3], g[3];
  if (D == 2) {                          /* m = 2 = D: no volume */
    CHECK (hm_volume_gradient (M, id[3 * 7 + 3], g) == -1,
           "no volume: a gradient in the plane");
  }
  else {
    CHECK (hm_collapse_point (M, find_edge (M, id[0], id[1]), x) == -1,
           "no volume: a boundary edge's point");
    CHECK (hm_volume_gradient (M, id[1], g) == -1, "no volume: a boundary "
           "point's gradient");
  }
  hmesh_free (M);
}
#endif

int main (void)
{
#if D >= 2
  test_split_pair ();
  test_split_junction ();
  test_collapse_grid ();
  test_collapse_walls ();
  test_curve_walls ();
  test_touch_walls ();
#if D == 3
  test_volume_walls ();
#endif
  test_flip_pair ();
  test_flip_valence ();
  test_smooth_grid ();
  test_smooth_turn ();
#endif
  test_split_curve ();
  test_collapse_curve ();
  test_smooth_curve ();
#if D == 3
  test_collapse_closed ();
  test_loops ();
#endif
#if D >= 2
  test_closest ();
  test_remesh_circle ();
#endif
#if D == 2
  test_remesh_plane ();
#endif
#if D == 2
  test_area ();
#endif
#if D >= 2
  test_no_volume ();
  test_project_faces ();
#endif
#if D == 3
  test_volume ();
  test_closest_sphere ();
  test_project ();
  test_remesh_ellipsoid ();
#endif
#if defined (EULERIAN_LAGRANGIAN) && D >= 2
  test_cells ();
  test_split_cells ();
#endif
  if (fails)
    printf ("%d failed\n", fails);
  else
    printf ("passed, %dD\n", D);
  return fails != 0;
}
