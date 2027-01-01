/*
.. hm_cube_table (): the pieces of an interface in a cube, in 2D and 3D
..   each case alone, from its signs: the points on the edges that change
..   sign, all of them and no other; round each point one segment in, one
..   out; the segments on the cube's faces cut off in corners, on their
..   right from outside (3D), on their left (2D); 3D: every other side of a
..   triangle has two, oppositely oriented, and joins no two points of one
..   face
..   the cases worked out in doc/hmesh.tex, and its counts
..   random signs on lattices, out on the boundary: the mesh closed, its
..   invariants (hm_check ()), one fan round every point
..   a circle, a sphere: closed, the Euler characteristic, the content
..   positive (the normals point out) and second order
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "hmesh.h"
#include "hmesh-cubes.h"

static int fails = 0;

#define CHECK(c, ...) do {                                        \
    if (!(c)) {                                                   \
      fprintf (stderr, "%s:%d: ", __FILE__, __LINE__);            \
      fprintf (stderr, __VA_ARGS__);                              \
      fputc ('\n', stderr);                                       \
      fails++;                                                    \
    }                                                             \
  } while (0)

#define D   HM_DIMENSION
#define NE  HM_CUBE_EDGES

static HmCubeTable T;

/* -------- each case alone -------- */

static int in (int S, int a)
{
  return S >> a & 1;
}

static int crossed (int S, int e)
{
  return in (S, T.corner[e]) != in (S, T.corner[e] | 1 << T.axis[e]);
}

/* the middle of edge e, doubled: integers */
static void middle (int e, int * x)
{
  for (int d = 0; d < D; d++)
    x[d] = 2 * (T.corner[e] >> d & 1) + (d == T.axis[e]);
}

/* the in end of edge e, doubled */
static void in_end (int S, int e, int * x)
{
  int a = T.corner[e];
  if (!in (S, a))
    a |= 1 << T.axis[e];
  for (int d = 0; d < D; d++)
    x[d] = 2 * (a >> d & 1);
}

/* (q - p) x (c - p) along axis k (the plane of the other two, k = 2 in 2D) */
static int turn (const int * p, const int * q, const int * c, int k)
{
  int u = (k + 1) % 3, v = (k + 2) % 3;
  return (q[u] - p[u]) * (c[v] - p[v]) - (q[v] - p[v]) * (c[u] - p[u]);
}

#if D == 3
/* the face e0 and e1 are both on, 2 k + t, or -1: never two faces for
   edges of a case that are joined */
static int common_face (int e0, int e1)
{
  int a[3], b[3];
  middle (e0, a), middle (e1, b);
  for (int k = 0; k < 3; k++)
    if (a[k] == b[k] && a[k] != 1)
      return 2 * k + a[k] / 2;
  return -1;
}
#endif

static void test_cases (void)
{
  long total = 0, thin = 0;
  int count[HM_CUBE_PIECES + 1] = { 0 };
  for (int S = 0; S < HM_CUBE_CASES; S++) {
    int side[NE][NE], enters[NE] = { 0 }, leaves[NE] = { 0 };
    int used[NE] = { 0 }, bad = 0, n = T.n[S];
    memset (side, 0, sizeof side);
    CHECK (n <= HM_CUBE_PIECES, "case %d: %d pieces", S, n);
    total += n, count[n]++, thin += T.thin[S];
    for (int i = 0; i < n; i++) {
      const uint8_t * p = T.piece[S][i];
      for (int j = 0; j < D; j++)
        used[p[j]] = 1;
      for (int j = 0; j < (D == 2 ? 1 : 3); j++)
        side[p[j]][p[(j + 1) % D]]++;
    }
    for (int e = 0; e < NE; e++)
      bad += used[e] != crossed (S, e);
    CHECK (!bad, "case %d: %d edges with a point missing or too many", S, bad);

    bad = 0;
    for (int a = 0; a < NE; a++)
      for (int b = 0; b < NE; b++) {
        if (!side[a][b])
          continue;
        bad += side[a][b] > 1;
        int k = 2, out = 1;
#if D == 3
        int f = common_face (a, b);
        if (side[b][a]) {              /* inside the cube: on no face */
          bad += f >= 0;
          continue;
        }
        if (f < 0) {
          bad++;
          continue;
        }
        k = f / 2, out = f % 2 ? -1 : 1;    /* in on the right */
#endif
        /* a segment on a face: the in ends of its edges on its side */
        int p[D], q[D], c0[D], c1[D];
        middle (a, p), middle (b, q);
        in_end (S, a, c0), in_end (S, b, c1);
        bad += out * turn (p, q, c0, k) <= 0 || out * turn (p, q, c1, k) <= 0;
        leaves[a]++, enters[b]++;
      }
    CHECK (!bad, "case %d: %d sides wrong", S, bad);
    bad = 0;
    for (int e = 0; e < NE; e++) {
#if D == 3
      bad += leaves[e] != crossed (S, e) || enters[e] != crossed (S, e);
#else
      bad += leaves[e] + enters[e] != crossed (S, e);
#endif
    }
    CHECK (!bad, "case %d: %d points with their segments wrong", S, bad);

    /* an ambiguous face: thin */
    int amb = 0;
    for (int a = 0; a < 1 << D; a++)
      for (int u = 0; u < D; u++)
        for (int v = u + 1; v < D; v++) {
          int U = 1 << u, V = 1 << v;
          if (!(a & (U | V)))
            amb |= in (S, a) == in (S, a | U | V) &&
              in (S, a | U) == in (S, a | V) && in (S, a) != in (S, a | U);
        }
    CHECK (!amb || T.thin[S], "case %d: an ambiguous face, not thin", S);
  }
#if D == 2
  static const int want[] = { 2, 12, 2 };
  CHECK (total == 16 && thin == 2, "%ld segments, %ld thin", total, thin);
#else
  static const int want[] = { 2, 16, 50, 80, 76, 32 };
  CHECK (total == 820 && thin == 128, "%ld triangles, %ld thin", total, thin);
#endif
  CHECK (!memcmp (count, want, sizeof want), "the cases by their pieces");
  printf ("%d cases: %ld pieces, at most %d a case, %ld thin\n",
          HM_CUBE_CASES, total, HM_CUBE_PIECES, thin);
}

/* the cases of doc/hmesh.tex's table: S, pieces, their edges */
static void test_worked (void)
{
#if D == 2
  static const int w[][6] = {
    { 1, 1, 0, 2 }, { 3, 1, 3, 2 }, { 6, 2, 3, 0, 2, 1 },
    { 9, 2, 0, 2, 1, 3 }, { 14, 1, 2, 0 } };
#else
  static const int w[][14] = {
    { 1, 1, 0, 4, 8 }, { 3, 2, 4, 8, 5, 8, 9, 5 },
    { 9, 2, 0, 4, 8, 1, 5, 11 },
    { 246, 4, 0, 8, 5, 8, 4, 11, 4, 1, 11, 8, 11, 5 } };
#endif
  for (size_t i = 0; i < sizeof w / sizeof w[0]; i++) {
    int S = w[i][0], n = w[i][1], bad = T.n[S] != n;
    for (int j = 0; !bad && j < n * D; j++)
      bad = T.piece[S][j / D][j % D] != w[i][2 + j];
    CHECK (!bad, "case %d is not the one of the doc", S);
  }
}

/* -------- a lattice marched -------- */

/* M from f on the nodes of n^D cubes of the unit box, f <= 0 in: the
   pieces of the table, or -1 if one of them was not made */
static long march (Hmesh * M, const double * f, int n)
{
  size_t nn = 1, np = 0, step[D];
  for (int d = 0; d < D; d++)
    step[d] = nn, nn *= (size_t) n + 1;
  uint32_t * id = malloc (nn * D * sizeof (uint32_t));
  for (size_t i = 0; i < nn * D; i++)
    id[i] = HM_NONE;
  for (size_t c = 0; c < nn; c++) {
    int x[D], inside = 1, S = 0;
    size_t r = c;
    for (int d = 0; d < D; d++) {
      x[d] = (int) (r % ((size_t) n + 1));
      r /= (size_t) n + 1;
      inside &= x[d] < n;
    }
    if (!inside)
      continue;
    size_t node[1 << D];
    for (int a = 0; a < 1 << D; a++) {
      node[a] = c;
      for (int d = 0; d < D; d++)
        if (a >> d & 1)
          node[a] += step[d];
      S |= (f[node[a]] <= 0) << a;
    }
    for (int i = 0; i < T.n[S]; i++) {
      uint32_t v[D];
      for (int j = 0; j < D; j++) {
        int e = T.piece[S][i][j], a = T.corner[e], d = T.axis[e];
        size_t k = node[a] * D + (size_t) d;
        if (id[k] == HM_NONE) {
          double f0 = f[node[a]], f1 = f[node[a] + step[d]], y[D];
          for (int q = 0; q < D; q++)
            y[q] = (x[q] + (a >> q & 1) + (q == d ? f0 / (f0 - f1) : 0.)) / n;
          id[k] = hm_vertex_add (M, y);
        }
        v[j] = id[k];
      }
      if (hm_add (M, D - 1, v) == HM_NONE) {
        free (id);
        return -1;
      }
      np++;
    }
  }
  free (id);
  return (long) np;
}

/* M closed, oriented, one fan round each point: what is wrong */
static long not_closed (Hmesh * M)
{
  long bad = 0;
  hm_foreach (M, D - 1, s)
    for (int i = 0; i < D; i++) {
      uint32_t h = D * s + (uint32_t) i, t = hm_half_twin (M, D - 1, h);
      bad += t == h || hm_half_twin (M, D - 1, t) != h ||
        hm_half_sign (M, D - 1, t) == hm_half_sign (M, D - 1, h);
    }
#if D == 3
  if (bad)
    return bad;
  /* the triangles at each point, and those one walk round it meets */
  uint32_t nv = hm_end (M, 0);
  uint32_t * all = calloc (nv, sizeof (uint32_t));
  uint32_t * from = malloc (nv * sizeof (uint32_t));
  hm_foreach (M, 2, s)
    for (int i = 0; i < 3; i++) {
      uint32_t v = hm_vertex (M, 2, s, i);
      all[v]++;
      from[v] = 3 * s + (uint32_t) (i + 2) % 3;    /* the half leaving v */
    }
  hm_foreach (M, 0, v) {
    uint32_t n = 0, h = from[v];
    do {
      h = hm_half_next (2, hm_half_twin (M, 2, h));
      n++;
    } while (h != from[v] && n <= all[v]);
    bad += n != all[v];
  }
  free (all), free (from);
#endif
  return bad;
}

/* the area (2D), volume (3D) enclosed, positive if the normals point out */
static double content (Hmesh * M)
{
  double c = 0.;
  hm_foreach (M, D - 1, s) {
    double x[D][D];
    for (int i = 0; i < D; i++)
      for (int d = 0; d < D; d++)
        x[i][d] = (double) hm_x (M, d)[hm_vertex (M, D - 1, s, i)];
#if D == 2
    c += (x[0][0]*x[1][1] - x[0][1]*x[1][0]) / 2.;
#else
    c += (x[0][0]*(x[1][1]*x[2][2] - x[1][2]*x[2][1]) -
          x[0][1]*(x[1][0]*x[2][2] - x[1][2]*x[2][0]) +
          x[0][2]*(x[1][0]*x[2][1] - x[1][1]*x[2][0])) / 6.;
#endif
  }
  return c;
}

static long euler (Hmesh * M)
{
  long c = 0;
  for (int k = 0; k < D; k++)
    c += (k % 2 ? -1 : 1) * (long) hm_count (M, k);
  return c;
}

static double * nodes (int n, size_t * nn)
{
  *nn = 1;
  for (int d = 0; d < D; d++)
    *nn *= (size_t) n + 1;
  return malloc (*nn * sizeof (double));
}

static uint64_t seed = 88172645463325252ull;
static double uniform (void)
{
  seed ^= seed << 13, seed ^= seed >> 7, seed ^= seed << 17;
  return (double) (seed >> 11) / 9007199254740992.;
}

static void test_random (void)
{
  static const double share[] = { 0.1, 0.3, 0.5, 0.7, 0.9 };
  int n = D == 2 ? 24 : 9, seen[HM_CUBE_CASES] = { 0 }, cases = 0;
  long pieces = 0;
  for (int t = 0; t < (D == 2 ? 50 : 20); t++) {
    size_t nn, m = (size_t) n + 1;
    double * f = nodes (n, &nn);
    for (size_t c = 0; c < nn; c++) {
      size_t r = c;
      int edge = 0;
      for (int d = 0; d < D; d++, r /= m)
        edge |= r % m == 0 || r % m == m - 1;
      f[c] = !edge && uniform () < share[t % 5] ? -1. : 1.;
    }
    for (size_t c = 0; c < nn; c++) {
      size_t r = c, step = 1;
      int S = f[c] <= 0, ok = 1;
      size_t at[D];
      for (int d = 0; d < D; d++, r /= m, step *= m)
        at[d] = step, ok &= r % m < m - 1;
      for (int a = 1; ok && a < 1 << D; a++) {
        size_t q = c;
        for (int d = 0; d < D; d++)
          q += (a >> d & 1) ? at[d] : 0;
        S |= (f[q] <= 0) << a;
      }
      if (ok && !seen[S])
        seen[S] = 1, cases++;
    }
    Hmesh * M = hmesh_new (D - 1);
    long np = march (M, f, n);
    CHECK (np > 0 && np == (long) hm_count (M, D - 1),
           "lattice %d: %ld pieces, %ld in the mesh", t, np,
           (long) hm_count (M, D - 1));
    CHECK (hm_check (M) == 0, "lattice %d: the invariants", t);
    long bad = not_closed (M);
    CHECK (bad == 0, "lattice %d: %ld facets or points wrong", t, bad);
    CHECK (content (M) > 0, "lattice %d: the normals point in", t);
    pieces += np;
    hmesh_free (M);
    free (f);
  }
  CHECK (cases == HM_CUBE_CASES, "only %d cases met", cases);
  printf ("random signs: %ld pieces, %d cases met, every mesh closed\n",
          pieces, cases);
}

static void test_ball (void)
{
  static const double o[] = { 0.503, 0.497, 0.511 };
  double exact = D == 2 ? M_PI*0.09 : 4./3.*M_PI*0.027, err[2];
  for (int l = 0; l < 2; l++) {
    int n = 20 << l;
    size_t nn;
    double * f = nodes (n, &nn);
    for (size_t c = 0; c < nn; c++) {
      size_t r = c;
      double d2 = 0.;
      for (int d = 0; d < D; d++, r /= (size_t) n + 1) {
        double x = (double) (r % ((size_t) n + 1)) / n - o[d];
        d2 += x*x;
      }
      f[c] = sqrt (d2) - 0.3;
    }
    Hmesh * M = hmesh_new (D - 1);
    march (M, f, n);
    CHECK (hm_check (M) == 0 && not_closed (M) == 0, "n %d: closed", n);
    CHECK (euler (M) == (D == 2 ? 0 : 2), "n %d: Euler %ld", n, euler (M));
    err[l] = 1. - content (M) / exact;
    printf ("%s, n %d: %ld points, %ld pieces, content %.4f of the exact\n",
            D == 2 ? "circle" : "sphere", n, (long) hm_count (M, 0),
            (long) hm_count (M, D - 1), 1. - err[l]);
    hmesh_free (M);
    free (f);
  }
  double order = log2 (err[0] / err[1]);
  CHECK (err[1] > 0 && err[1] < 0.01 && order > 1.7 && order < 2.3,
         "the content: errors %g, %g, order %g", err[0], err[1], order);
}

int main (void)
{
  hm_cube_table (&T);
  test_cases ();
  test_worked ();
  test_random ();
  test_ball ();
  printf (fails ? "%d failed\n" : "passed, %dD\n", fails ? fails : D);
  return fails != 0;
}
