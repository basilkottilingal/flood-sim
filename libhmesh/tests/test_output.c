/*
.. hm_output () and hm_restart () (hmesh-output.h), in the euclidean
.. dimension it is built with, for every manifold dimension m <= D:
..   meshes with holes in their ids (simplices added and removed), faces
..   of their own orientation (not always the one their first coface
..   induces), lower simplices that are the face of none, made with and
..   without a box (without: hm_output () refuses it, then it is given
..   one), points of one finest cell added out of their order,
..   the empty mesh
..   the file against the mesh by the test's own reader: the header, the
..   layout and padding, every point, every simplex's points in order,
..   every field's bytes, in the file's order found by the test's own
..   Morton key (bit by bit) and qsort: points by key, position, id;
..   simplices by their sorted points' places
..   the restart against the mesh: counts, positions bit for bit, each
..   simplex's points in order, each half's facet and sign, the fields
..   (one of 3 bytes, one of int pairs, HmReal scalars and vectors), a
..   field not in the file zero, hm_check (); then written again: the
..   same bytes
..   the real fields converted: the file rewritten in the other precision
..   by the test, restarted, each value the conversion of the original
..   what is refused: each corruption of the file, the restart leaving
..   the mesh bit for bit (its output the same bytes); bad arguments to
..   hm_output ()
..   with -DEULERIAN_LAGRANGIAN: a restart is not refused by long edges,
..   which hm_long_edges () counts, and the checks are on again after
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <math.h>

#include "hmesh.h"
#include "hmesh-output.h"



static int fails = 0, checks = 0;

#define CHECK(c, ...) do {                                        \
    checks++;                                                     \
    if (!(c)) {                                                   \
      fprintf (stderr, "%s:%d: ", __FILE__, __LINE__);            \
      fprintf (stderr, __VA_ARGS__);                              \
      fputc ('\n', stderr);                                       \
      fails++;                                                    \
    }                                                             \
  } while (0)

static uint64_t seed = 88172645463325252ull;

static uint32_t rnd (uint32_t n)
{
  seed ^= seed << 13;
  seed ^= seed >> 7;
  seed ^= seed << 17;
  return (uint32_t) (seed % n);
}

static double rndx (void)
{
  return rnd (1u << 30) / (double) (1u << 30);
}

static char dir[4096];

static void path_of (char * p, const char * name)
{
  snprintf (p, 4200, "%s/%s", dir, name);
}

/* -------- files as bytes -------- */

typedef struct {
  unsigned char * b;
  size_t n;
} Bytes;

static Bytes slurp (const char * path)
{
  Bytes B = { NULL, 0 };
  FILE * fp = fopen (path, "rb");
  if (!fp)
    return B;
  fseek (fp, 0, SEEK_END);
  B.n = (size_t) ftell (fp);
  fseek (fp, 0, SEEK_SET);
  B.b = malloc (B.n + 64);
  if (fread (B.b, 1, B.n, fp) != B.n)
    B.n = 0;
  fclose (fp);
  return B;
}

static void spill (const char * path, const unsigned char * b, size_t n)
{
  FILE * fp = fopen (path, "wb");
  if (!fp || fwrite (b, 1, n, fp) != n)
    fprintf (stderr, "cannot write %s\n", path), exit (1);
  fclose (fp);
}

static int same_file (const char * a, const char * b)
{
  Bytes A = slurp (a), B = slurp (b);
  int same = A.b && B.b && A.n == B.n && !memcmp (A.b, B.b, A.n);
  free (A.b), free (B.b);
  return same;
}

static uint32_t rd32 (const unsigned char * p)
{
  uint32_t v = 0;
  for (int b = 3; b >= 0; b--)
    v = v << 8 | p[b];
  return v;
}

static uint64_t rd64 (const unsigned char * p)
{
  return rd32 (p) | (uint64_t) rd32 (p + 4) << 32;
}

static void wr32 (unsigned char * p, uint32_t v)
{
  for (int b = 0; b < 4; b++)
    p[b] = (unsigned char) (v >> 8 * b);
}

static double rdd (const unsigned char * p)
{
  uint64_t v = rd64 (p);
  double x;
  memcpy (&x, &v, 8);
  return x;
}

static size_t up8 (size_t n)
{
  return (n + 7) & ~(size_t) 7;
}

/* the layout of a file, by the test's own reading of the format */
typedef struct {
  int m, n;
  uint64_t N[4];
  size_t names;              /* the first field's descriptor */
  size_t H, x, v[4];
  int level[64], ncomp[64], real[64];
  uint32_t esize[64];
  char name[64][64];
  size_t field[64];          /* each field's first component */
  size_t end;
} Layout;

static Layout layout (const Bytes * B)
{
  Layout L;
  memset (&L, 0, sizeof (L));
  L.m = (int) rd32 (B->b + 20), L.n = (int) rd32 (B->b + 24);
  for (int k = 0; k < 4; k++)
    L.N[k] = rd64 (B->b + 32 + 8 * k);
  size_t at = L.names = 104;
  for (int j = 0; j < L.n; j++) {
    const unsigned char * p = B->b + at;
    L.level[j] = (int) rd32 (p), L.ncomp[j] = (int) rd32 (p + 4);
    L.esize[j] = rd32 (p + 8), L.real[j] = (int) rd32 (p + 12);
    uint32_t len = rd32 (p + 16);
    memcpy (L.name[j], p + 20, len);
    L.name[j][len] = '\0';
    at += 20 + len;
  }
  L.H = at = up8 (at);
  L.x = at;
  at += HM_DIMENSION * up8 (8 * L.N[0]);
  for (int k = 1; k <= L.m; k++) {
    L.v[k] = at;
    at += up8 (4 * (size_t) (k + 1) * L.N[k]);
  }
  for (int j = 0; j < L.n; j++) {
    L.field[j] = at;
    at += (size_t) L.ncomp[j] * up8 (L.esize[j] * L.N[L.level[j]]);
  }
  L.end = at;
  return L;
}

/* -------- meshes -------- */

/* each level's ids in use, and the place the file gives them: the order
   of hmesh-output.h, found here by the test's own key and qsort */
typedef struct {
  uint32_t * id[HM_LEVELS];
} Map;

/* the Morton key, bit by bit */
static uint64_t test_key (const double * x, const double * o, double h)
{
  const int b = HM_DIMENSION == 1 ? 52 : HM_DIMENSION == 2 ? 32 : 21;
  const double s = ldexp (1., b);
  uint64_t q[3] = { 0, 0, 0 }, k = 0;
  for (int d = 0; d < HM_DIMENSION; d++) {
    double u = (x[d] - o[d]) / h * s;
    q[d] = !(u > 0.) ? 0 : u >= s ? ((uint64_t) 1 << b) - 1 : (uint64_t) u;
  }
  for (int bit = 0; bit < b; bit++)
    for (int d = 0; d < HM_DIMENSION; d++)
      k |= (q[d] >> bit & 1) << (HM_DIMENSION * bit + d);
  return k;
}

typedef struct {
  uint64_t key;
  double x[3];
  uint32_t t[4];                /* a simplex's sorted places, or a point's
                                   id in t[0] */
  uint32_t id;
} Entry;

static int entry_cmp (const void * a, const void * b)
{
  const Entry * u = a, * w = b;
  if (u->key != w->key)
    return u->key < w->key ? -1 : 1;
  for (int d = 0; d < 3; d++)
    if (u->x[d] != w->x[d])
      return u->x[d] < w->x[d] ? -1 : 1;
  for (int i = 0; i < 4; i++)
    if (u->t[i] != w->t[i])
      return u->t[i] < w->t[i] ? -1 : 1;
  return 0;
}

static Map map_of (const Hmesh * M)
{
  Map R;
  memset (&R, 0, sizeof (R));
  /* the keys in M's box */
  double o[3] = { 0, 0, 0 }, h = M->size;
  for (int d = 0; d < HM_DIMENSION; d++)
    o[d] = M->origin[d];
  for (int k = 0; k <= M->dim; k++) {
    R.id[k] = malloc ((hm_end (M, k) + 1) * sizeof (uint32_t));
    Entry * e = calloc (hm_count (M, k) + 1, sizeof (Entry));
    uint32_t n = 0;
    hm_foreach (M, k, s) {
      Entry * E = &e[n++];
      E->id = s;
      if (k == 0) {
        for (int d = 0; d < HM_DIMENSION; d++)
          E->x[d] = M->x[d][s];
        E->key = test_key (E->x, o, h);
        E->t[0] = s;
      }
      else {
        for (int i = 0; i < 4; i++)
          E->t[i] = i <= k ? R.id[0][hm_vertex (M, k, s, i)] : 0;
        for (int i = 1; i <= k; i++)          /* sorted, by insertion */
          for (int j = i; j > 0 && E->t[j - 1] > E->t[j]; j--) {
            uint32_t t = E->t[j];
            E->t[j] = E->t[j - 1], E->t[j - 1] = t;
          }
      }
    }
    qsort (e, n, sizeof (Entry), entry_cmp);
    for (uint32_t a = 0; a < n; a++)
      R.id[k][e[a].id] = a;
    free (e);
  }
  return R;
}

static void map_free (Map * R)
{
  for (int k = 0; k < HM_LEVELS; k++)
    free (R->id[k]);
}

typedef struct {
  int p, u, flag, b, skip;      /* the fields */
} Fields;

/* the k-simplex of the points w, its faces made first in an orientation
   of their own (a random one) */
static void add_random_faces (Hmesh * M, int k, uint32_t * w)
{
  for (int i = 0; k >= 2 && i <= k; i++) {
    uint32_t u[3];
    for (int a = 0, b = 0; a <= k; a++)
      if (a != i)
        u[b++] = w[a];
    if (rnd (2)) {
      uint32_t t = u[0];
      u[0] = u[1], u[1] = t;
    }
    if (rnd (2))
      add_random_faces (M, k - 1, u);
  }
  if (rnd (2) && k >= 1) {
    uint32_t t = w[0];
    w[0] = w[1], w[1] = t;
  }
  hm_add (M, k, w);
}

/* a mesh of dimension m: a grid of 3^m cubes of Kuhn simplices (m >= 1)
   or points, with junk added and removed between, an isolated face, a
   box or not; its fields set at random */
static Hmesh * mesh (int m, int box, int junk, Fields * f)
{
  Hmesh * M = hmesh_new (m);
  double o[3] = { -0.5, 0.25, 2. }, h = 4.;
  if (box)
    hm_set_domain (M, o, h);
  const int n = m == 1 ? 12 : 3;          /* cells a side */
  int np = m == 0 ? 20 : 1;               /* m = 0: 20 points */
  for (int d = 0; d < m; d++)
    np *= n + 1;
  uint32_t * pid = malloc ((size_t) np * sizeof (uint32_t));
  uint32_t * jp = malloc (64 * sizeof (uint32_t));
  for (int q = 0; q < np; q++) {
    double x[3];
    for (int d = 0; d < HM_DIMENSION; d++)
      x[d] = o[d] + h * rndx ();
    pid[q] = hm_vertex_add (M, x);
    if (junk && rnd (3) == 0)               /* junk points between */
      jp[q % 64] = hm_vertex_add (M, x);
  }
  /* the cells: m! Kuhn simplices each */
  int nc = 1;
  for (int d = 0; d < m; d++)
    nc *= n;
  for (int c = 0; c < nc && m >= 1; c++) {
    int ci[3] = { 0 }, r = c;
    for (int d = 0; d < m; d++)
      ci[d] = r % n, r /= n;
    int perm[6][3] = { { 0, 1, 2 }, { 0, 2, 1 }, { 1, 0, 2 }, { 1, 2, 0 },
                       { 2, 0, 1 }, { 2, 1, 0 } };
    int np_ = m == 1 ? 1 : m == 2 ? 2 : 6;
    for (int q = 0; q < np_; q++) {
      int a[3] = { ci[0], ci[1], ci[2] };
      uint32_t w[4];
      for (int i = 0; i <= m; i++) {
        if (i)
          a[m == 2 ? (q ? 1 - (i - 1) : i - 1) : perm[q][i - 1]]++;
        int lin = 0;
        for (int d = m - 1; d >= 0; d--)
          lin = lin * (n + 1) + a[d];
        w[i] = pid[lin];
      }
      add_random_faces (M, m, w);
      if (junk && rnd (2)) {                /* junk simplices between */
        uint32_t z[4];
        double x[3];
        for (int d = 0; d < HM_DIMENSION; d++)
          x[d] = o[d] + h * rndx ();
        z[0] = hm_vertex_add (M, x);
        for (int i = 1; i <= m; i++)
          z[i] = w[i];
        uint32_t s = hm_add (M, m, z);
        if (s != HM_NONE && rnd (2))
          hm_remove_closure (M, m, s);
      }
    }
  }
  /* junk out: every simplex at a junk point (the closure of its star) */
  if (junk) {
    for (int k = m; k >= 1; k--)
      hm_foreach (M, k, s) {
        int bad = 0;
        for (int i = 0; i <= k; i++) {
          uint32_t v = hm_vertex (M, k, s, i);
          int keep = 0;
          for (int q = 0; q < np; q++)
            keep |= pid[q] == v;
          bad |= !keep;
        }
        if (bad && (k == m || hm_use (M, k, s) == HM_NONE))
          hm_remove (M, k, s);
      }
    hm_foreach (M, 0, v) {
      int keep = 0;
      for (int q = 0; q < np; q++)
        keep |= pid[q] == v;
      if (!keep && (m == 0 || hm_use (M, 0, v) == HM_NONE))
        hm_remove (M, 0, v);
    }
  }
  /* three points in one finest cell, the box's corner, added in an
     order not theirs by position: A
     (3, 1), B (1, 3), C (2, 2) in units of 2^-52: by position B, C, A */
  {
    /* 2^-52, exact on coordinates below 1, below a finest cell (2^-50
       in 1D, the box of side 4) */
    double t = ldexp (1., -52), at[3][2] = { { 3, 1 }, { 1, 3 }, { 2, 2 } };
    for (int q = 0; q < 3; q++) {
      double x[3] = { o[0], o[1], o[2] };
      x[0] += at[q][0] * t;
      if (HM_DIMENSION > 1)
        x[1] += at[q][1] * t;
      hm_vertex_add (M, x);
    }
  }
  /* a face of none: an edge (m >= 2) between two new points, and a point */
  if (m >= 2) {
    double x[3];
    uint32_t w[2];
    for (int i = 0; i < 2; i++) {
      for (int d = 0; d < HM_DIMENSION; d++)
        x[d] = o[d] + h * rndx ();
      w[i] = hm_vertex_add (M, x);
    }
    hm_add (M, 1, w);
    for (int d = 0; d < HM_DIMENSION; d++)   /* the upper corner: the */
      x[d] = o[d] + h;                       /* largest key, N_0 - 1 */
    hm_vertex_add (M, x);
  }
  /* a hole at level 0 for sure (the points above took freed ids): two
     points, the first removed */
  if (junk) {
    double x[3] = { o[0], o[1], o[2] };
    uint32_t a = hm_vertex_add (M, x);
    hm_vertex_add (M, x);
    hm_remove (M, 0, a);
  }
  free (pid), free (jp);

  /* the fields */
  int top = m, low = m >= 1 ? 1 : 0;
  f->skip = hm_scalar_new (M, top, "skip");
  f->p = hm_scalar_new (M, 0, "p");
  f->u = hm_vector_new (M, top, "u");
  f->flag = hm_field_new (M, low, "flag", 2, 4);
  f->b = hm_field_new (M, 0, "three bytes", 1, 3);
  hm_foreach (M, 0, v) {
    hm_val (M, f->p, 0)[v] = (HmReal) (rndx () - 0.5);
    unsigned char * b = hm_field (M, f->b, 0);
    for (int i = 0; i < 3; i++)
      b[3 * v + (uint32_t) i] = (unsigned char) rnd (256);
  }
  hm_foreach (M, top, s) {
    for (int d = 0; d < HM_DIMENSION; d++)
      hm_val (M, f->u, d)[s] = (HmReal) (rndx () * 1e3);
    hm_val (M, f->skip, 0)[s] = 1;
  }
  hm_foreach (M, low, s)
    for (int c = 0; c < 2; c++)
      ((int32_t *) hm_field (M, f->flag, c))[s] = (int32_t) rnd (1u << 31);
  return M;
}

/* -------- the checks -------- */

/* the file against the mesh, by the test's own reading */
static void check_file (const char * path, const Hmesh * M, const int * fl,
                        int n)
{
  Bytes B = slurp (path);
  CHECK (B.b && B.n >= 104, "%s: not read", path);
  if (!B.b || B.n < 104)
    return;
  Layout L = layout (&B);
  Map R = map_of (M);
  CHECK (!memcmp (B.b, "HMESHMAN", 8), "magic");
  CHECK (rd32 (B.b + 8) == 1 && rd32 (B.b + 12) == 0x01020304u, "version");
  CHECK (rd32 (B.b + 16) == HM_DIMENSION && L.m == M->dim && L.n == n,
         "D, m, n");
  CHECK (rd32 (B.b + 28) == 1, "box flag");
  for (int k = 0; k < 4; k++)
    CHECK (L.N[k] == (k <= M->dim ? hm_count (M, k) : 0), "N_%d", k);
  for (int d = 0; d < 3; d++)
    CHECK (rdd (B.b + 64 + 8 * d) == (d < HM_DIMENSION ?
                                       M->origin[d] : 0.), "origin");
  CHECK (rdd (B.b + 88) == M->size, "size");
  CHECK (rd32 (B.b + 96) == 0 && rd32 (B.b + 100) == 0, "codec");
  CHECK (L.end == B.n, "size %zu, layout %zu", B.n, L.end);
  CHECK (L.H % 8 == 0, "H");
  if (L.end != B.n) {
    free (B.b), map_free (&R);
    return;
  }
  /* the header's padding zero */
  size_t hat = L.names;
  for (int j = 0; j < n; j++)
    hat += 20 + strlen (L.name[j]);
  for (size_t a = hat; a < L.H; a++)
    CHECK (B.b[a] == 0, "header padding at %zu", a);
  /* points */
  hm_foreach (M, 0, v)
    for (int d = 0; d < HM_DIMENSION; d++) {
      double x;
      memcpy (&x, B.b + L.x + (size_t) d * up8 (8 * L.N[0]) +
              8 * R.id[0][v], 8);
      CHECK (!memcmp (&x, &M->x[d][v], 8), "point %u, %d", v, d);
    }
  /* simplices */
  for (int k = 1; k <= M->dim; k++) {
    hm_foreach (M, k, s)
      for (int i = 0; i <= k; i++)
        CHECK (rd32 (B.b + L.v[k] + 4 * ((uint32_t) (k + 1) * R.id[k][s] +
                                         (uint32_t) i)) ==
               R.id[0][hm_vertex (M, k, s, i)], "simplex %d %u", k, s);
    size_t e = L.v[k] + 4 * (size_t) (k + 1) * L.N[k];
    for (size_t a = e; a < up8 (e); a++)
      CHECK (B.b[a] == 0, "padding after level %d", k);
  }
  /* fields */
  for (int j = 0; j < n; j++) {
    const HmField * F = &M->field[fl[j]];
    CHECK (!strcmp (L.name[j], F->name) && L.level[j] == F->level &&
           L.ncomp[j] == F->ncomp && L.esize[j] == F->esize &&
           L.real[j] == F->real, "field %d: %s", j, L.name[j]);
    size_t bytes = F->esize * L.N[F->level];
    for (int c = 0; c < F->ncomp; c++) {
      const unsigned char * at = B.b + L.field[j] + (size_t) c * up8 (bytes);
      hm_foreach (M, F->level, s)
        CHECK (!memcmp (at + F->esize * R.id[F->level][s],
                        (const char *) F->data[c] + F->esize * s, F->esize),
               "field %s, %d, simplex %u", F->name, c, s);
      for (size_t a = bytes; a < up8 (bytes); a++)
        CHECK (at[a] == 0, "padding after %s", F->name);
    }
  }
  free (B.b);
  map_free (&R);
}

/* the restart R against the mesh M */
static void check_same (const Hmesh * M, const Hmesh * R, const Fields * fm,
                        const Fields * fr)
{
  Map A = map_of (M);
  CHECK (hm_check (R) == 0, "hm_check");
  CHECK (R->domain == M->domain, "box");
  if (M->domain) {
    CHECK (R->size == M->size, "box size");
    for (int d = 0; d < HM_DIMENSION; d++)
      CHECK (R->origin[d] == M->origin[d], "box origin");
  }
  int counts = 1;
  for (int k = 0; k <= M->dim; k++) {
    CHECK (hm_count (R, k) == hm_count (M, k), "count %d", k);
    CHECK (hm_dense (R, k), "dense %d", k);
    counts &= hm_count (R, k) == hm_count (M, k) && hm_dense (R, k);
  }
  if (!counts) {                 /* nothing to compare simplex by simplex */
    map_free (&A);
    return;
  }
  hm_foreach (M, 0, v)
    for (int d = 0; d < HM_DIMENSION; d++)
      CHECK (!memcmp (&R->x[d][A.id[0][v]], &M->x[d][v], 8), "point %u", v);
  for (int k = 1; k <= M->dim; k++)
    hm_foreach (M, k, s) {
      uint32_t t = A.id[k][s];
      for (int i = 0; i <= k; i++) {
        uint32_t h = hm_half (k, s, i), g = hm_half (k, t, i);
        CHECK (hm_vertex (R, k, t, i) == A.id[0][hm_vertex (M, k, s, i)],
               "level %d simplex %u vertex %d", k, s, i);
        CHECK (hm_half_facet (R, k, g) == A.id[k - 1][hm_half_facet (M, k, h)]
               && hm_half_sign (R, k, g) == hm_half_sign (M, k, h),
               "level %d simplex %u facet %d", k, s, i);
      }
    }
  /* fields */
  int fmv[4] = { fm->p, fm->u, fm->flag, fm->b };
  int frv[4] = { fr->p, fr->u, fr->flag, fr->b };
  for (int j = 0; j < 4; j++) {
    const HmField * F = &M->field[fmv[j]], * G = &R->field[frv[j]];
    for (int c = 0; c < F->ncomp; c++)
      hm_foreach (M, F->level, s)
        CHECK (!memcmp ((const char *) G->data[c] +
                        F->esize * A.id[F->level][s],
                        (const char *) F->data[c] + F->esize * s, F->esize),
               "field %s simplex %u", F->name, s);
  }
  hm_foreach (R, M->dim, s)
    CHECK (hm_val (R, fr->skip, 0)[s] == 0, "skip not zero");
  map_free (&A);
}

/* R's fields, in another order than the writer's, one more not in the
   file; R holding a mesh of its own first */
static Hmesh * restart_target (int m, Fields * f)
{
  Hmesh * R = hmesh_new (m);
  f->flag = hm_field_new (R, m >= 1 ? 1 : 0, "flag", 2, 4);
  hm_scalar_new (R, 0, "q");
  f->skip = hm_scalar_new (R, m, "skip");
  f->b = hm_field_new (R, 0, "three bytes", 1, 3);
  f->u = hm_vector_new (R, m, "u");
  f->p = hm_scalar_new (R, 0, "p");
  /* something to replace */
  uint32_t w[4];
  for (int i = 0; i <= m; i++) {
    double x[3] = { 9. * i, 8. - i, 7. };
    w[i] = hm_vertex_add (R, x);
  }
  if (m >= 1)
    hm_add (R, m, w);
  hm_foreach (R, m, s)
    hm_val (R, f->skip, 0)[s] = 5;
  return R;
}

/* the file in the other precision: real fields of 8 bytes to 4, 4 to 8 */
static void convert (const char * in, const char * out)
{
  Bytes B = slurp (in);
  Layout L = layout (&B);
  unsigned char * o = calloc (1, 2 * B.n + 1024);
  size_t w = L.n ? L.field[0] : L.end;
  memcpy (o, B.b, w);
  size_t at = L.names;
  for (int j = 0; j < L.n; j++) {
    if (L.real[j])
      wr32 (o + at + 8, 12 - L.esize[j]);
    at += 20 + strlen (L.name[j]);
  }
  for (int j = 0; j < L.n; j++) {
    uint64_t N = L.N[L.level[j]];
    uint32_t e = L.real[j] ? 12 - L.esize[j] : L.esize[j];
    for (int c = 0; c < L.ncomp[j]; c++) {
      const unsigned char * p = B.b + L.field[j] +
        (size_t) c * up8 (L.esize[j] * N);
      for (uint64_t s = 0; s < N; s++)
        if (!L.real[j])
          memcpy (o + w + e * s, p + e * s, e);
        else if (e == 4) {
          double y;
          memcpy (&y, p + 8 * s, 8);
          float z = (float) y;
          memcpy (o + w + 4 * s, &z, 4);
        }
        else {
          float y;
          memcpy (&y, p + 4 * s, 4);
          double z = y;
          memcpy (o + w + 8 * s, &z, 8);
        }
      w += up8 (e * N);
    }
  }
  spill (out, o, w);
  free (o), free (B.b);
}

/* a corruption of the file: the restart refuses it, R unchanged */
typedef void (* Break) (unsigned char * b, size_t * n, const Layout * L);

static void b_magic (unsigned char * b, size_t * n, const Layout * L)
{ b[3] = 'X'; (void) n, (void) L; }
static void b_version (unsigned char * b, size_t * n, const Layout * L)
{ wr32 (b + 8, 2); (void) n, (void) L; }
static void b_order (unsigned char * b, size_t * n, const Layout * L)
{ wr32 (b + 12, 0x04030201u); (void) n, (void) L; }
static void b_dim (unsigned char * b, size_t * n, const Layout * L)
{ wr32 (b + 16, HM_DIMENSION % 3 + 1); (void) n, (void) L; }
static void b_m (unsigned char * b, size_t * n, const Layout * L)
{ wr32 (b + 20, (uint32_t) (L->m + 1)); (void) n; }
static void b_codec (unsigned char * b, size_t * n, const Layout * L)
{ wr32 (b + 96, 1); (void) n, (void) L; }
static void b_short (unsigned char * b, size_t * n, const Layout * L)
{ (*n)--; (void) b, (void) L; }
static void b_long (unsigned char * b, size_t * n, const Layout * L)
{ memset (b + *n, 0, 8); *n += 8; (void) L; }
static void b_count (unsigned char * b, size_t * n, const Layout * L)
{ wr32 (b + 32, (uint32_t) L->N[0] + 1); (void) n; }
static void b_box (unsigned char * b, size_t * n, const Layout * L)
{ wr32 (b + 28, 2); (void) n, (void) L; }
static void b_nobox (unsigned char * b, size_t * n, const Layout * L)
{ wr32 (b + 28, 0); (void) n, (void) L; }
static void b_outside (unsigned char * b, size_t * n, const Layout * L)
{                               /* the last point past the upper face along
                                   x: its key the top's, the order kept */
  double o, h, x;
  memcpy (&o, b + 64, 8), memcpy (&h, b + 88, 8);
  x = o + 1.5 * h;
  memcpy (b + L->x + 8 * (L->N[0] - 1), &x, 8);
  (void) n;
}
/* the place of the largest index of the last top simplex: changed, the
   order is kept */
static unsigned char * last_max (unsigned char * b, const Layout * L)
{
  size_t e = 4 * (size_t) (L->m + 1);
  unsigned char * p = b + L->v[L->m] + e * (L->N[L->m] - 1), * q = p;
  for (int i = 1; i <= L->m; i++)
    if (rd32 (p + 4 * i) > rd32 (q))
      q = p + 4 * i;
  return q;
}
static void b_range (unsigned char * b, size_t * n, const Layout * L)
{ wr32 (last_max (b, L), (uint32_t) L->N[0]); (void) n; }
static void b_repeat (unsigned char * b, size_t * n, const Layout * L)
{                               /* the first top simplex's smallest index
                                   over its largest: its tuple only lower,
                                   the order kept */
  unsigned char * p = b + L->v[L->m], * lo = p, * hi = p;
  for (int i = 1; i <= L->m; i++) {
    if (rd32 (p + 4 * i) < rd32 (lo))
      lo = p + 4 * i;
    if (rd32 (p + 4 * i) > rd32 (hi))
      hi = p + 4 * i;
  }
  memcpy (hi, lo, 4);
  (void) n;
}
static void b_twice (unsigned char * b, size_t * n, const Layout * L)
{                               /* the last top simplex as the first's */
  size_t e = 4 * (size_t) (L->m + 1);
  memcpy (b + L->v[L->m] + e * (L->N[L->m] - 1), b + L->v[L->m], e);
  (void) n;
}
static void b_facet (unsigned char * b, size_t * n, const Layout * L)
{                               /* the last top simplex's largest point
                                   made the last point (the upper corner:
                                   no edge at it), the order kept */
  wr32 (last_max (b, L), (uint32_t) L->N[0] - 1);
  (void) n;
}
static void b_tie (unsigned char * b, size_t * n, const Layout * L)
{                               /* the first two points, of one key, by
                                   position the wrong way */
  for (int d = 0; d < HM_DIMENSION; d++) {
    unsigned char t[8], * p = b + L->x + (size_t) d * up8 (8 * L->N[0]);
    memcpy (t, p, 8), memcpy (p, p + 8, 8), memcpy (p + 8, t, 8);
  }
  (void) n;
}
static void b_points (unsigned char * b, size_t * n, const Layout * L)
{                               /* the first and last points swapped */
  for (int d = 0; d < HM_DIMENSION; d++) {
    unsigned char t[8], * p = b + L->x + (size_t) d * up8 (8 * L->N[0]);
    size_t e = 8 * (L->N[0] - 1);
    memcpy (t, p, 8), memcpy (p, p + e, 8), memcpy (p + e, t, 8);
  }
  (void) n;
}
static void b_simplices (unsigned char * b, size_t * n, const Layout * L)
{                               /* the first and last top simplices */
  size_t e = 4 * (size_t) (L->m + 1), f = e * (L->N[L->m] - 1);
  unsigned char t[16], * p = b + L->v[L->m];
  memcpy (t, p, e), memcpy (p, p + f, e), memcpy (p + f, t, e);
  (void) n;
}
static void b_level (unsigned char * b, size_t * n, const Layout * L)
{ wr32 (b + L->names, (uint32_t) L->m + 1); (void) n; }
static void b_esize (unsigned char * b, size_t * n, const Layout * L)
{                                /* the first field, "p", real of 3 bytes */
  wr32 (b + L->names + 8, 3);
  (void) n;
}
static void b_name (unsigned char * b, size_t * n, const Layout * L)
{                                /* "p" renamed "u": twice */
  b[L->names + 20] = 'u';
  (void) n;
}

static void refusals (const char * good, const char * keep, Hmesh * R,
                      const Fields * g, int m)
{
  struct { Break f; const char * name; int when; } breaks[] = {
    { b_magic, "magic", 1 }, { b_version, "version", 1 },
    { b_order, "byte order", 1 }, { b_dim, "D", 1 }, { b_m, "m", 1 },
    { b_codec, "codec", 1 }, { b_short, "short", 1 },
    { b_long, "long", 1 }, { b_count, "N_0", 1 }, { b_box, "box flag", 1 },
    { b_nobox, "no box", 1 },
    { b_outside, "outside the box", 1 },
    { b_range, "point out of range", m >= 1 },
    { b_repeat, "point repeated", m >= 1 },
    { b_twice, "simplex twice", m >= 1 },
    { b_facet, "facet missing", m >= 2 },
    { b_level, "field level", 1 }, { b_esize, "real of 3 bytes", 1 },
    { b_name, "names twice", 1 },
    { b_points, "points out of order", 1 },
    { b_tie, "points of one key out of order", 1 },
    { b_simplices, "simplices out of order", m >= 1 },
  };
  char bad[4300], again[4300];
  path_of (bad, "bad.hmesh");
  path_of (again, "again.hmesh");
  for (size_t t = 0; t < sizeof (breaks) / sizeof (breaks[0]); t++) {
    if (!breaks[t].when)
      continue;
    Bytes B = slurp (good);
    Layout L = layout (&B);
    breaks[t].f (B.b, &B.n, &L);
    spill (bad, B.b, B.n);
    free (B.b);
    unsigned gen = R->generation;
    CHECK (hm_restart (R, bad) == -1, "m %d: %s not refused", m,
           breaks[t].name);
    CHECK (R->generation == gen, "m %d: %s: R changed", m, breaks[t].name);
  }
  /* R as it was: its output the same bytes */
  int fl[4] = { g->p, g->u, g->flag, g->b };
  CHECK (hm_output (R, again, fl, 4) == 0, "output R");
  CHECK (same_file (again, keep), "m %d: R changed by a refusal", m);
}

/* a field of the restart target not as in the file */
static void mismatch (const char * good, int m)
{
  Hmesh * R = hmesh_new (m);
  hm_field_new (R, 0, "p", 2, sizeof (HmReal));   /* p of 2 components */
  CHECK (hm_restart (R, good) == -1, "m %d: p of 2 components", m);
  hmesh_free (R);
  R = hmesh_new (m);
  hm_field_new (R, 0, "three bytes", 1, 4);
  CHECK (hm_restart (R, good) == -1, "m %d: 4 bytes, not refused", m);
  hmesh_free (R);
  if (m >= 1) {
    R = hmesh_new (m);
    hm_field_new (R, 0, "flag", 2, 4);      /* on points, not edges */
    CHECK (hm_restart (R, good) == -1, "m %d: level, not refused", m);
    hmesh_free (R);
  }
  if (m < HM_DIMENSION) {
    R = hmesh_new (m + 1);
    CHECK (hm_restart (R, good) == -1, "m %d: into m + 1", m);
    CHECK (hm_count (R, 0) == 0, "m + 1 changed");
    hmesh_free (R);
  }
  /* a field read whatever its type if not real, by name only: a 4 byte
     int in R reads a 4 byte field */
  if (sizeof (HmReal) == 4) {
    R = hmesh_new (m);
    int g = hm_field_new (R, 0, "p", 1, 4);
    CHECK (hm_restart (R, good) == 1 && g == 0, "m %d: p as bytes", m);
    hmesh_free (R);
  }
}

static void output_refusals (Hmesh * M, const Fields * f)
{
  char p[4300];
  path_of (p, "refused");
  int ok[2] = { f->p, f->u };
  CHECK (hm_output (M, p, ok, -1) == -1, "n < 0");
  CHECK (hm_output (M, p, NULL, 1) == -1, "NULL list");
  CHECK (hm_output (NULL, p, ok, 1) == -1, "NULL mesh");
  CHECK (hm_output (M, NULL, ok, 1) == -1, "NULL name");
  int twice[2] = { f->p, f->p };
  CHECK (hm_output (M, p, twice, 2) == -1, "a field twice");
  int unnamed = hm_scalar_new (M, 0, NULL);
  int empty = hm_scalar_new (M, 0, "");
  int same = hm_scalar_new (M, 0, "p");
  int l1[1] = { unnamed }, l2[1] = { empty }, l3[2] = { f->p, same };
  CHECK (hm_output (M, p, l1, 1) == -1, "no name");
  CHECK (hm_output (M, p, l2, 1) == -1, "empty name");
  CHECK (hm_output (M, p, l3, 2) == -1, "two named p");
  hm_field_free (M, unnamed);
  int l4[1] = { unnamed }, l5[1] = { 999 }, l6[1] = { -1 };
  CHECK (hm_output (M, p, l4, 1) == -1, "a freed field");
  CHECK (hm_output (M, p, l5, 1) == -1, "no such field");
  CHECK (hm_output (M, p, l6, 1) == -1, "field -1");
  hm_field_free (M, empty), hm_field_free (M, same);
  path_of (p, "no/such/dir/x");
  CHECK (hm_output (M, p, ok, 2) == -1, "a directory not there");
  CHECK (hm_restart (M, p) == -1, "no file");
  /* the extension: added without one, kept with one */
  path_of (p, "ext");
  char q[4300];
  path_of (q, "ext.hmesh");
  unlink (q);
  CHECK (hm_output (M, p, ok, 2) == 0 && access (q, R_OK) == 0,
         ".hmesh added");
  path_of (p, "ext.dat");
  CHECK (hm_output (M, p, ok, 2) == 0 && access (p, R_OK) == 0,
         "extension kept");
}

#ifdef EULERIAN_LAGRANGIAN
static double tiny (const double * x, void * ctx)
{
  (void) x, (void) ctx;
  return 1e-3;
}

static void long_edges (const char * good, const Hmesh * M, int m)
{
  if (m < 1)
    return;
  Hmesh * R = hmesh_new (m);
  hm_set_cell_size (R, tiny, NULL);
  CHECK (hm_restart (R, good) == 0, "m %d: long edges refused", m);
  CHECK (hm_count (R, 1) == hm_count (M, 1) && hm_long_edges (R) ==
         hm_count (R, 1), "m %d: long edges %u of %u", m,
         hm_long_edges (R), hm_count (R, 1));
  CHECK (R->no_edge_check == 0, "edge checks left off");
  uint32_t w[2];
  double a[3] = { 0., 0.5, 2.5 }, b[3] = { 1., 0.5, 2.5 };
  w[0] = hm_vertex_add (R, a), w[1] = hm_vertex_add (R, b);
  CHECK (hm_add (R, 1, w) == HM_NONE, "a long edge added after");
  hmesh_free (R);
}
#endif

/* one mesh: written, checked, restarted, written again, converted,
   corrupted */
static void one (int m, int box, int junk, int empty)
{
  Fields f, g;
  Hmesh * M = mesh (m, box, junk, &f);
  if (empty) {
    for (int k = m; k >= 0; k--)
      hm_foreach (M, k, s)
        hm_remove (M, k, s);
  }
  CHECK (hm_check (M) == 0, "m %d: the mesh itself", m);
  /* the test's own premises: holes in the ids, faces of their own
     orientation (their use's sign -1: not the one their first coface
     induced) */
  if (junk && !empty)
    for (int k = 0; k <= m; k++)
      CHECK (!hm_dense (M, k) || (k > 0 && k < m), "m %d: no holes at %d",
             m, k);
  if (m >= 2 && !empty)
    for (int k = 1; k < m; k++) {
      uint32_t own = 0;
      hm_foreach (M, k, s)
        own += hm_use (M, k, s) != HM_NONE &&
          hm_half_sign (M, k + 1, hm_use (M, k, s)) < 0;
      CHECK (own > 0, "m %d: no face of its own orientation at %d", m, k);
    }
  char a[4300], b[4300], c[4300];
  path_of (a, "a.hmesh");
  path_of (b, "b.hmesh");
  path_of (c, "c.hmesh");
  int fl[4] = { f.p, f.u, f.flag, f.b };
  if (!box) {
    /* without a box: refused, then given one (the points are in it) */
    CHECK (hm_output (M, a, fl, 4) == -1, "m %d: no box, not refused", m);
    double o[3] = { -0.5, 0.25, 2. };
    CHECK (hm_set_domain (M, o, 4.) == 0, "m %d: the box", m);
  }
  CHECK (hm_output (M, a, fl, 4) == 0, "m %d: output", m);
  check_file (a, M, fl, 4);

  Hmesh * R = restart_target (m, &g);
  int ok = hm_restart (R, a) == 4;
  CHECK (ok, "m %d: restart", m);
  if (!ok) {                     /* nothing to compare: stop this mesh */
    hmesh_free (R), hmesh_free (M);
    return;
  }
  check_same (M, R, &f, &g);
  int gl[4] = { g.p, g.u, g.flag, g.b };
  CHECK (hm_output (R, b, gl, 4) == 0 && same_file (a, b),
         "m %d: written again, not the same bytes", m);

  /* the other precision */
  convert (a, c);
  Hmesh * C = restart_target (m, &g);
  ok = hm_restart (C, c) == 4;
  CHECK (ok, "m %d: restart, converted", m);
  Map A = map_of (M);
  hm_foreach (M, 0, v) {
    if (!ok)
      break;
    HmReal x = hm_val (M, f.p, 0)[v], y = hm_val (C, g.p, 0)[A.id[0][v]];
    HmReal z = sizeof (HmReal) == 8 ? (HmReal) (float) x : x;
    CHECK (!memcmp (&y, &z, sizeof (HmReal)), "m %d: p converted", m);
  }
  hm_foreach (M, m, s)
    for (int d = 0; d < HM_DIMENSION && ok; d++) {
      HmReal x = hm_val (M, f.u, d)[s], y = hm_val (C, g.u, d)[A.id[m][s]];
      HmReal z = sizeof (HmReal) == 8 ? (HmReal) (float) x : x;
      CHECK (!memcmp (&y, &z, sizeof (HmReal)), "m %d: u converted", m);
    }
  CHECK (hm_check (C) == 0, "m %d: converted, hm_check", m);
  map_free (&A);
  hmesh_free (C);

  if (!empty) {
    refusals (a, b, R, &g, m);
    mismatch (a, m);
#ifdef EULERIAN_LAGRANGIAN
    long_edges (a, M, m);
#endif
  }
  if (m == HM_DIMENSION && box && junk)
    output_refusals (M, &f);
  hmesh_free (R);
  hmesh_free (M);
}

int main (void)
{
  const char * t = getenv ("TMPDIR");
  snprintf (dir, sizeof (dir), "%s/hmesh-output-XXXXXX", t ? t : "/tmp");
  if (!mkdtemp (dir)) {
    fprintf (stderr, "no temporary directory\n");
    return 1;
  }
  for (int m = 0; m <= HM_DIMENSION; m++)
    for (int box = 0; box < 2; box++)
      for (int junk = 0; junk < 2; junk++)
        one (m, box, junk, 0);
  for (int m = 0; m <= HM_DIMENSION; m++)
    one (m, 1, 0, 1);
  char cmd[4400];
  snprintf (cmd, sizeof (cmd), "rm -rf '%s'", dir);
  if (system (cmd))
    fprintf (stderr, "%s left\n", dir);
  if (fails)
    fprintf (stderr, "%d of %d checks failed\n", fails, checks);
  printf ("%s, D = %d, %s: %d checks\n", fails ? "FAILED" : "passed",
          HM_DIMENSION, sizeof (HmReal) == 8 ? "double" : "float", checks);
  return fails != 0;
}
