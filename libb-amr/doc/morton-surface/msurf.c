/*
.. msurf.c: the surface of a run of the Morton curve over the leaves of a
.. tree, against its volume. A numerical companion of morton-surface.tex.
..
.. A tree is built in the index space of libb-amr (levels from 0, 2^D
.. children, 2:1 balance across faces, edges and corners), its leaves sorted
.. by Morton key. For a set S of leaves:
..
..   V (S)    its volume, in finest cells
..   A (S)    the measure of its boundary, in finest faces (the domain's
..            boundary included)
..   k (S)    its number of leaves
..   F (S)    the face pairs (p in S, q not in S) that touch with positive
..            measure: the node-count surface
..   H (S)    the leaves outside S that touch S (face, edge or corner)
..
.. normalised as a cube would be, sigma = A / (2D V^((D-1)/D)) and
.. sigma_node = F / (2D k^((D-1)/D)): 1 for a cube in the middle of a
.. uniform grid.
..
.. The program
..   - scans every segment of the curve, a run [a, b], adding leaf b to
..     [a, b - 1] in O(degree): the largest sigma for each size class of k;
..   - cuts the curve into P pieces (libb-amr's middle rule, with and
..     without the family rule) and compares with the Hilbert curve and
..     recursive coordinate bisection (RCB);
..   - writes the tables (tab-*.tex) and plot data (*.dat) the document
..     reads, and checks itself (the Hilbert order steps by faces, a Morton
..     piece has at most two face-connected parts).
..
.. Build: gcc -O2 -fopenmp msurf.c -lm -o msurf; run: ./msurf (about a
.. minute on 16 threads).
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <assert.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static int D;                          /* the dimension, 2 or 3 */
static int L;                          /* the finest level */

typedef struct { int l, x[3]; } Idx;

/* ------------------------------------------------------------ the tree */

typedef struct {
  int n, cap;
  Idx * p;
  unsigned char * leaf;
  uint64_t * hk;                       /* hash: key + 1, 0 empty */
  int * hv;
  size_t hcap;
} Tree;

static uint64_t pack (Idx a)
{
  return (uint64_t) a.l << 57 | (uint64_t) a.x[0] << 38
    | (uint64_t) a.x[1] << 19 | (uint64_t) a.x[2];
}

static size_t slot (uint64_t k, size_t cap)
{
  return (size_t) ((k * 0x9E3779B97F4A7C15ull) >> 20) & (cap - 1);
}

static void hput (Tree * T, uint64_t k, int v)
{
  size_t s = slot (k, T->hcap);
  while (T->hk[s])
    s = (s + 1) & (T->hcap - 1);
  T->hk[s] = k + 1, T->hv[s] = v;
}

static int find (const Tree * T, Idx a)
{
  for (int d = 0; d < D; d++)
    if (a.x[d] < 0 || a.x[d] >= 1 << a.l)
      return -1;
  uint64_t k = pack (a) + 1;
  size_t s = slot (k - 1, T->hcap);
  while (T->hk[s]) {
    if (T->hk[s] == k)
      return T->hv[s];
    s = (s + 1) & (T->hcap - 1);
  }
  return -1;
}

static int add (Tree * T, Idx a)
{
  if (T->n == T->cap) {
    T->cap = T->cap ? 2 * T->cap : 1024;
    T->p = realloc (T->p, T->cap * sizeof (Idx));
    T->leaf = realloc (T->leaf, T->cap);
  }
  if (2 * (size_t) (T->n + 1) > T->hcap) {
    size_t old = T->hcap;
    uint64_t * hk = T->hk;
    int * hv = T->hv;
    T->hcap = old ? 4 * old : 4096;
    T->hk = calloc (T->hcap, sizeof (uint64_t));
    T->hv = malloc (T->hcap * sizeof (int));
    for (size_t s = 0; s < old; s++)
      if (hk[s])
        hput (T, hk[s] - 1, hv[s]);
    free (hk), free (hv);
  }
  T->p[T->n] = a, T->leaf[T->n] = 1;
  hput (T, pack (a), T->n);
  return T->n++;
}

static Idx child (Idx a, int c)
{
  Idx b = { a.l + 1, { 0, 0, 0 } };
  for (int d = 0; d < D; d++)
    b.x[d] = 2 * a.x[d] + (c >> d & 1);
  return b;
}

static Idx parent (Idx a)
{
  Idx b = { a.l - 1, { 0, 0, 0 } };
  for (int d = 0; d < D; d++)
    b.x[d] = a.x[d] / 2;
  return b;
}

static void refine (Tree * T, int id)
{
  Idx a = T->p[id];
  T->leaf[id] = 0;
  for (int c = 0; c < 1 << D; c++)
    add (T, child (a, c));
}

static void tree_free (Tree * T)
{
  free (T->p), free (T->leaf), free (T->hk), free (T->hv);
}

/* the box of a node in [0,1]^D */
static void box (Idx a, double * lo, double * hi)
{
  double h = 1. / (1 << a.l);
  for (int d = 0; d < D; d++)
    lo[d] = a.x[d] * h, hi[d] = (a.x[d] + 1) * h;
}

/* ------------------------------------------------------------ criteria */

typedef int (* Crit) (Idx a);

static int crit_uniform (Idx a)
{
  (void) a;
  return 1;
}

static const double C0[3] = { 0.45, 0.42, 0.47 }, R0 = 0.3;

static int crit_sphere (Idx a)          /* the box meets the sphere */
{
  double lo[3], hi[3], dmin = 0, dmax = 0;
  box (a, lo, hi);
  for (int d = 0; d < D; d++) {
    double u = C0[d] < lo[d] ? lo[d] - C0[d] : C0[d] > hi[d] ? C0[d] - hi[d] : 0;
    double v = fmax (fabs (C0[d] - lo[d]), fabs (C0[d] - hi[d]));
    dmin += u * u, dmax += v * v;
  }
  return sqrt (dmin) <= R0 && R0 <= sqrt (dmax);
}

static int crit_points (Idx a)          /* a box about one of three points */
{
  static const double P[3][3] = {
    { 0.21, 0.73, 0.33 }, { 0.62, 0.18, 0.71 }, { 0.83, 0.86, 0.12 } };
  double lo[3], hi[3];
  box (a, lo, hi);
  double h = hi[0] - lo[0];
  for (int k = 0; k < 3; k++) {
    int in = 1;
    for (int d = 0; d < D; d++)
      in &= P[k][d] >= lo[d] - h && P[k][d] <= hi[d] + h;
    if (in)
      return 1;
  }
  return 0;
}

static int crit_random (Idx a)          /* by a hash of the index */
{
  uint64_t k = pack (a) * 0x9E3779B97F4A7C15ull;
  k ^= k >> 29, k *= 0xBF58476D1CE4E5B9ull, k ^= k >> 32;
  return (double) (k >> 11) / 9007199254740992. < 0.38;
}

static int crit_boxedge (Idx a)         /* the box meets the boundary of
                                           B = [0, 1/2]^D inside Omega */
{
  double lo[3], hi[3];
  box (a, lo, hi);
  for (int d = 0; d < D; d++) {
    if (!(lo[d] <= 0.5 && 0.5 <= hi[d]))
      continue;
    int in = 1;
    for (int e = 0; e < D; e++)
      if (e != d)
        in &= lo[e] <= 0.5;
    if (in)
      return 1;
  }
  return 0;
}

/* refine where crit holds, from level 2 down to L, then 2:1 balance */
static void build (Tree * T, Crit crit)
{
  memset (T, 0, sizeof (Tree));
  Idx root = { 0, { 0, 0, 0 } };
  add (T, root);
  int * stack = malloc (sizeof (int)), ns = 0, cap = 1;
  stack[ns++] = 0;
  while (ns) {
    int id = stack[--ns];
    Idx a = T->p[id];
    if (a.l < L && (a.l < 2 || crit (a))) {
      int first = T->n;
      refine (T, id);
      if (ns + (1 << D) > cap)
        stack = realloc (stack, (cap = 2 * cap + (1 << D)) * sizeof (int));
      for (int c = 0; c < 1 << D; c++)
        stack[ns++] = first + c;
    }
  }
  free (stack);
  int changed = 1;
  while (changed) {
    changed = 0;
    int n = T->n;
    for (int id = 0; id < n; id++) {
      if (!T->leaf[id])
        continue;
      Idx a = T->p[id];
      int nd = 1;
      for (int d = 0; d < D; d++)
        nd *= 3;
      for (int t = 0; t < nd; t++) {
        Idx b = a;
        int u = t, zero = 1;
        for (int d = 0; d < D; d++, u /= 3) {
          b.x[d] += u % 3 - 1;
          zero &= u % 3 == 1;
        }
        if (zero)
          continue;
        int inside = 1;
        for (int d = 0; d < D; d++)
          inside &= b.x[d] >= 0 && b.x[d] < 1 << b.l;
        if (!inside)
          continue;
        int m;
        while ((m = find (T, b)) < 0)
          b = parent (b);
        if (T->leaf[m] && T->p[m].l < a.l - 1) {
          refine (T, m);
          changed = 1;
        }
      }
    }
  }
}

/* ------------------------------------------------------------ leaves */

typedef struct {
  int n;
  int * id;                            /* curve position -> node */
  int * pos;                           /* node -> curve position */
  Idx * p;                             /* the leaves in curve order */
  int * fo, * fn;                      /* face neighbours (CSR) */
  int64_t * fa;                        /* their contact, finest faces */
  int * ao, * an;                      /* all neighbours, deduplicated */
  int64_t * bd;                        /* own faces on the domain's boundary */
} Leaves;

static uint64_t morton (Idx a)
{
  uint64_t k = 0;
  for (int b = 0; b < L; b++)
    for (int d = 0; d < D; d++)
      k |= (uint64_t) ((a.x[d] << (L - a.l)) >> b & 1) << (D * b + d);
  return k;
}

typedef struct { uint64_t k; int id; } KeyId;

static int cmp_key (const void * a, const void * b)
{
  uint64_t x = ((const KeyId *) a)->k, y = ((const KeyId *) b)->k;
  return x < y ? -1 : x > y;
}

static int64_t side (int l)
{
  return (int64_t) 1 << (L - l);
}

static int64_t facemeas (int l)
{
  int64_t s = side (l), m = 1;
  for (int d = 1; d < D; d++)
    m *= s;
  return m;
}

/* the neighbours of leaf id (definition of N(p) for a leaf): faces only,
   or faces, edges and corners */
static int neighbours (const Tree * T, int id, int faces, int * out)
{
  Idx a = T->p[id];
  int n = 0, nd = 1;
  for (int d = 0; d < D; d++)
    nd *= 3;
  for (int t = 0; t < nd; t++) {
    int dl[3] = { 0, 0, 0 }, u = t, nz = 0;
    for (int d = 0; d < D; d++, u /= 3) {
      dl[d] = u % 3 - 1;
      nz += dl[d] != 0;
    }
    if (!nz || (faces && nz != 1))
      continue;
    Idx b = a;
    for (int d = 0; d < D; d++)
      b.x[d] += dl[d];
    int inside = 1;
    for (int d = 0; d < D; d++)
      inside &= b.x[d] >= 0 && b.x[d] < 1 << b.l;
    if (!inside)
      continue;
    int m = find (T, b);
    if (m >= 0 && T->leaf[m])
      out[n++] = m;
    else if (m >= 0) {
      for (int c = 0; c < 1 << D; c++) {
        int ok = 1;
        for (int d = 0; d < D; d++)
          if (dl[d])
            ok &= (c >> d & 1) == (dl[d] < 0);
        if (!ok)
          continue;
        int q = find (T, child (b, c));
        assert (q >= 0 && T->leaf[q]);
        out[n++] = q;
      }
    }
    else {
      int q = find (T, parent (b));
      assert (q >= 0 && T->leaf[q]);
      out[n++] = q;
    }
  }
  return n;
}

static void leaves_make (const Tree * T, Leaves * S)
{
  int n = 0;
  for (int i = 0; i < T->n; i++)
    n += T->leaf[i];
  KeyId * k = malloc (n * sizeof (KeyId));
  n = 0;
  for (int i = 0; i < T->n; i++)
    if (T->leaf[i])
      k[n].k = morton (T->p[i]), k[n++].id = i;
  qsort (k, n, sizeof (KeyId), cmp_key);
  assert (n > 0);
  S->n = n;
  S->id = malloc (n * sizeof (int));
  S->pos = malloc (T->n * sizeof (int));
  S->p = malloc (n * sizeof (Idx));
  for (int g = 0; g < n; g++)
    S->id[g] = k[g].id, S->pos[k[g].id] = g, S->p[g] = T->p[k[g].id];
  free (k);
  int buf[256];
  S->fo = malloc ((n + 1) * sizeof (int));
  S->ao = malloc ((n + 1) * sizeof (int));
  S->bd = calloc ((size_t) n, sizeof (int64_t));
  size_t nf = 0, na = 0, cf = 8 * (size_t) n, ca = 32 * (size_t) n;
  S->fn = malloc (cf * sizeof (int));
  S->fa = malloc (cf * sizeof (int64_t));
  S->an = malloc (ca * sizeof (int));
  int * stamp = calloc ((size_t) n, sizeof (int));
  for (int g = 0; g < n; g++) {
    int id = S->id[g];
    Idx a = S->p[g];
    S->fo[g] = (int) nf;
    int m = neighbours (T, id, 1, buf);
    if (nf + m > cf) {
      cf *= 2;
      S->fn = realloc (S->fn, cf * sizeof (int));
      S->fa = realloc (S->fa, cf * sizeof (int64_t));
    }
    int64_t inner = 0;
    for (int j = 0; j < m; j++) {
      Idx b = T->p[buf[j]];
      S->fn[nf] = S->pos[buf[j]];
      S->fa[nf] = facemeas (a.l > b.l ? a.l : b.l);
      inner += S->fa[nf++];
    }
    S->bd[g] = 2 * D * facemeas (a.l) - inner;
    assert (S->bd[g] >= 0);
    S->ao[g] = (int) na;
    m = neighbours (T, id, 0, buf);
    if (na + m > ca)
      S->an = realloc (S->an, (ca *= 2) * sizeof (int));
    for (int j = 0; j < m; j++) {
      int q = S->pos[buf[j]];
      if (stamp[q] != g + 1)
        stamp[q] = g + 1, S->an[na++] = q;
    }
  }
  S->fo[n] = (int) nf, S->ao[n] = (int) na;
  free (stamp);
}

static void leaves_free (Leaves * S)
{
  free (S->id), free (S->pos), free (S->p), free (S->fo), free (S->fn);
  free (S->fa), free (S->ao), free (S->an), free (S->bd);
}

/* ------------------------------------------------------------ all segments */

#define NBIN 32

typedef struct {
  double geo[NBIN], inner[NBIN], node[NBIN];  /* max of A^D / V^(D-1) ... */
  long ka, kb;                                /* the argmax of node */
  long ga, gb;                                /* the argmax of geo */
} Scan;

static int ilog2 (long k)
{
  int b = 0;
  while (k >>= 1)
    b++;
  return b;
}

static double powd (double x)
{
  return D == 2 ? x * x : x * x * x;
}

static double powd1 (double x)
{
  return D == 2 ? x : x * x;
}

/* every segment [a, b]: the largest A^D / V^(D-1), its interior part, and
   F^D / k^(D-1), in each class floor (log2 k) */
static void scan (const Leaves * S, Scan * out)
{
  int n = S->n;
  memset (out, 0, sizeof (Scan));
  out->ka = out->ga = n;
  #pragma omp parallel
  {
    Scan me;
    memset (&me, 0, sizeof (Scan));
    me.ka = me.ga = n;
    #pragma omp for schedule (dynamic, 16)
    for (int a = 0; a < n; a++) {
      double A = 0, Ai = 0, V = 0, F = 0;
      for (int b = a; b < n; b++) {
        Idx p = S->p[b];
        int64_t sh = 0, cnt = 0;
        for (int j = S->fo[b]; j < S->fo[b + 1]; j++) {
          int q = S->fn[j];
          if (q >= a && q < b)
            sh += S->fa[j], cnt++;
        }
        int64_t s = side (p.l);
        double fm = (double) facemeas (p.l);
        A += 2 * D * fm - 2 * (double) sh;
        Ai += 2 * D * fm - (double) S->bd[b] - 2 * (double) sh;
        V += (double) (s * facemeas (p.l));
        F += (S->fo[b + 1] - S->fo[b]) - 2 * (double) cnt;
        long k = b - a + 1;
        int bin = ilog2 (k);
        double vd = powd1 (V), kd = powd1 ((double) k);
        double rg = powd (A) / vd, ri = powd (Ai) / vd, rn = powd (F) / kd;
        if (rg > me.geo[bin])
          me.geo[bin] = rg;
        if (ri > me.inner[bin])
          me.inner[bin] = ri;
        if (rn > me.node[bin])
          me.node[bin] = rn;
        /* ties to the smallest start, then the shortest: the same run
           whatever the threads */
        if (rn > me.node[NBIN - 1] || (rn == me.node[NBIN - 1]
                                       && a < me.ka))
          me.node[NBIN - 1] = rn, me.ka = a, me.kb = b;
        if (rg > me.geo[NBIN - 1] || (rg == me.geo[NBIN - 1]
                                      && a < me.ga))
          me.geo[NBIN - 1] = rg, me.ga = a, me.gb = b;
      }
    }
    #pragma omp critical
    {
      for (int i = 0; i < NBIN - 1; i++) {
        out->geo[i] = fmax (out->geo[i], me.geo[i]);
        out->inner[i] = fmax (out->inner[i], me.inner[i]);
        out->node[i] = fmax (out->node[i], me.node[i]);
      }
      if (me.node[NBIN - 1] > out->node[NBIN - 1]
          || (me.node[NBIN - 1] == out->node[NBIN - 1] && me.ka < out->ka))
        out->node[NBIN - 1] = me.node[NBIN - 1], out->ka = me.ka,
          out->kb = me.kb;
      if (me.geo[NBIN - 1] > out->geo[NBIN - 1]
          || (me.geo[NBIN - 1] == out->geo[NBIN - 1] && me.ga < out->ga))
        out->geo[NBIN - 1] = me.geo[NBIN - 1], out->ga = me.ga,
          out->gb = me.gb;
    }
  }
}

/* sigma from a ratio X^D / Y^(D-1) */
static double sigma (double r)
{
  return pow (r, 1. / D) / (2 * D);
}

/* ------------------------------------------------------------ Hilbert */

/* J. Skilling, Programming the Hilbert curve, AIP Conf. Proc. 707, 2004 */
static uint64_t hilbert (const int * x0, int bits)
{
  uint32_t X[3];
  for (int d = 0; d < D; d++)
    X[d] = (uint32_t) x0[d];
  uint32_t M = 1u << (bits - 1), P, Q, t;
  for (Q = M; Q > 1; Q >>= 1) {
    P = Q - 1;
    for (int i = 0; i < D; i++)
      if (X[i] & Q)
        X[0] ^= P;
      else {
        t = (X[0] ^ X[i]) & P;
        X[0] ^= t, X[i] ^= t;
      }
  }
  for (int i = 1; i < D; i++)
    X[i] ^= X[i - 1];
  t = 0;
  for (Q = M; Q > 1; Q >>= 1)
    if (X[D - 1] & Q)
      t ^= Q - 1;
  for (int i = 0; i < D; i++)
    X[i] ^= t;
  uint64_t h = 0;
  for (int b = bits - 1; b >= 0; b--)
    for (int i = 0; i < D; i++)
      h = h << 1 | (X[i] >> b & 1);
  return h;
}

/* the leaves in Hilbert order (curve positions) */
static int * hilbert_order (const Leaves * S)
{
  KeyId * k = malloc (S->n * sizeof (KeyId));
  for (int g = 0; g < S->n; g++) {
    int x[3] = { 0, 0, 0 };
    for (int d = 0; d < D; d++)
      x[d] = S->p[g].x[d] << (L - S->p[g].l);
    k[g].k = hilbert (x, L), k[g].id = g;
  }
  qsort (k, S->n, sizeof (KeyId), cmp_key);
  int * o = malloc (S->n * sizeof (int));
  for (int g = 0; g < S->n; g++)
    o[g] = k[g].id;
  free (k);
  return o;
}

/* ------------------------------------------------------------ partitions */

/* libb-amr's middle rule along an order o: piece of the g-th leaf */
static void cut_order (const Leaves * S, const int * o, int P, int * piece)
{
  long n = S->n;
  for (long g = 0; g < n; g++)
    piece[o ? o[g] : g] = (int) ((2 * P * g + P) / (2 * n));
}

/* the family rule: a family of leaves goes whole to child 0's piece */
static void family_rule (const Tree * T, const Leaves * S, int * piece)
{
  for (int g = 0; g < S->n; g++) {
    Idx a = S->p[g];
    int c0 = a.l > 0;
    for (int d = 0; d < D; d++)
      c0 &= a.x[d] % 2 == 0;
    if (!c0)
      continue;
    Idx u = parent (a);
    int all = 1;
    for (int c = 0; c < 1 << D; c++) {
      int q = find (T, child (u, c));
      all &= q >= 0 && T->leaf[q];
    }
    if (all)
      for (int c = 1; c < 1 << D; c++)
        piece[g + c] = piece[g];
  }
}

static const Leaves * rS;
static int raxis;

static int cmp_axis (const void * a, const void * b)
{
  const Idx * p = &rS->p[* (const int *) a], * q = &rS->p[* (const int *) b];
  int64_t u = (2 * (int64_t) p->x[raxis] + 1) * side (p->l);
  int64_t v = (2 * (int64_t) q->x[raxis] + 1) * side (q->l);
  if (u != v)
    return u < v ? -1 : 1;
  return * (const int *) a - * (const int *) b;
}

/* recursive coordinate bisection by leaf counts: P / 2 pieces to the
   lower side, with that share of the leaves */
static void rcb (const Leaves * S, int * v, int n, int P, int base,
                 int * piece)
{
  if (P == 1) {
    for (int i = 0; i < n; i++)
      piece[v[i]] = base;
    return;
  }
  int64_t lo[3], hi[3];
  for (int d = 0; d < D; d++)
    lo[d] = INT64_MAX, hi[d] = INT64_MIN;
  for (int i = 0; i < n; i++)
    for (int d = 0; d < D; d++) {
      const Idx * p = &S->p[v[i]];
      int64_t c = (2 * (int64_t) p->x[d] + 1) * side (p->l);
      lo[d] = c < lo[d] ? c : lo[d], hi[d] = c > hi[d] ? c : hi[d];
    }
  int ax = 0;
  for (int d = 1; d < D; d++)
    if (hi[d] - lo[d] > hi[ax] - lo[ax])
      ax = d;
  rS = S, raxis = ax;
  qsort (v, n, sizeof (int), cmp_axis);
  int P0 = P / 2, n0 = (int) ((long) n * P0 / P);
  rcb (S, v, n0, P0, base, piece);
  rcb (S, v + n0, n - n0, P - P0, base + P0, piece);
}

typedef struct {
  long cut;                            /* face pairs between pieces */
  double hmax, hmean;                  /* halo leaves of a piece */
  double smax, smean;                  /* sigma_node of a piece */
  int parts;                           /* most face-connected parts */
  double imb;                          /* largest piece / mean */
} Metrics;

static int uf_find (int * u, int i)
{
  while (u[i] != i)
    i = u[i] = u[u[i]];
  return i;
}

static Metrics measure (const Leaves * S, const int * piece, int P)
{
  int n = S->n;
  Metrics M = { 0, 0, 0, 0, 0, 0, 0 };
  int * cnt = calloc (P + 1, sizeof (int)), * list = malloc (n * sizeof (int));
  for (int g = 0; g < n; g++)
    cnt[piece[g] + 1]++;
  for (int r = 0; r < P; r++)
    cnt[r + 1] += cnt[r];
  int * at = malloc (P * sizeof (int));
  memcpy (at, cnt, P * sizeof (int));
  for (int g = 0; g < n; g++)
    list[at[piece[g]]++] = g;
  int * stamp = calloc (n, sizeof (int)), * uf = malloc (n * sizeof (int));
  for (int g = 0; g < n; g++)
    uf[g] = g;
  for (int g = 0; g < n; g++)
    for (int j = S->fo[g]; j < S->fo[g + 1]; j++) {
      int q = S->fn[j];
      if (piece[q] != piece[g])
        M.cut += q > g;
      else {
        int x = uf_find (uf, g), y = uf_find (uf, q);
        if (x != y)
          uf[x] = y;
      }
    }
  int kmax = 0;
  for (int r = 0; r < P; r++) {
    int k = cnt[r + 1] - cnt[r];
    if (!k)
      continue;
    kmax = k > kmax ? k : kmax;
    long F = 0, H = 0;
    int parts = 0;
    for (int i = cnt[r]; i < cnt[r + 1]; i++) {
      int g = list[i];
      parts += uf_find (uf, g) == g;
      for (int j = S->fo[g]; j < S->fo[g + 1]; j++)
        F += piece[S->fn[j]] != r;
      for (int j = S->ao[g]; j < S->ao[g + 1]; j++) {
        int q = S->an[j];
        if (piece[q] != r && stamp[q] != r + 1)
          stamp[q] = r + 1, H++;
      }
    }
    double s = F / (2. * D * pow (k, (D - 1.) / D));
    M.hmax = fmax (M.hmax, H), M.hmean += (double) H / P;
    M.smax = fmax (M.smax, s), M.smean += s / P;
    M.parts = parts > M.parts ? parts : M.parts;
  }
  M.imb = kmax / ((double) n / P);
  free (cnt), free (list), free (at), free (stamp), free (uf);
  return M;
}

/* ------------------------------------------------------------ checks */

static void check (const Leaves * S, const int * o)
{
  /* face neighbours are symmetric */
  for (int g = 0; g < S->n; g++)
    for (int j = S->fo[g]; j < S->fo[g + 1]; j++) {
      int q = S->fn[j], found = 0;
      for (int i = S->fo[q]; i < S->fo[q + 1]; i++)
        found |= S->fn[i] == g;
      assert (found);
    }
  /* the Hilbert order steps by faces */
  for (int g = 0; g + 1 < S->n; g++) {
    int a = o[g], b = o[g + 1], found = 0;
    for (int j = S->fo[a]; j < S->fo[a + 1]; j++)
      found |= S->fn[j] == b;
    assert (found);
  }
}

/* ------------------------------------------------------------ the study */

typedef struct { const char * name; Crit crit; } Kind;

static const Kind kinds[] = {
  { "uniform", crit_uniform }, { "sphere", crit_sphere },
  { "points", crit_points }, { "random", crit_random },
  { "boxedge", crit_boxedge } };

static Kind kind (const char * name)
{
  for (int i = 0; i < 5; i++)
    if (!strcmp (kinds[i].name, name))
      return kinds[i];
  abort ();
}

static void tree_at (const char * name, int d, int l, Tree * T, Leaves * S)
{
  D = d, L = l;
  build (T, kind (name).crit);
  leaves_make (T, S);
}

static void sep (FILE * f, long v)          /* 262144 as 262\,144 */
{
  if (v >= 1000)
    fprintf (f, "%ld\\,%03ld", v / 1000, v % 1000);
  else
    fprintf (f, "%ld", v);
}

/* the run of largest s in the uniform 2D grid of level l, drawn */
static void worst (int l)
{
  Tree T;
  Leaves S;
  tree_at ("uniform", 2, l, &T, &S);
  Scan sc;
  scan (&S, &sc);
  FILE * f = fopen ("fig-worst.tex", "w");
  double u = 6.0 / (1 << l);                /* cm a cell */
  for (int g = 0; g < S.n; g++) {
    Idx a = S.p[g];
    int in = g >= sc.ga && g <= sc.gb;
    fprintf (f, "\\filldraw[fill=%s, draw=black!20, line width=0.1pt] "
             "(%.3f,%.3f) rectangle ++(%.3f,%.3f);\n",
             in ? "r1!70" : "white", a.x[0] * u, a.x[1] * u, u, u);
  }
  for (int s = 1 << l; s >= 4; s /= 2)      /* the dyadic squares */
    for (int i = 0; i < (1 << l) / s; i++) {
      fprintf (f, "\\draw[black!45, line width=%.2fpt] (%.3f,0) -- (%.3f,%.3f);\n",
               0.25 + 0.1 * (s / 4), i * s * u, i * s * u, 6.0);
      fprintf (f, "\\draw[black!45, line width=%.2fpt] (0,%.3f) -- (%.3f,%.3f);\n",
               0.25 + 0.1 * (s / 4), i * s * u, 6.0, i * s * u);
    }
  fprintf (f, "\\draw[black, line width=0.6pt] (0,0) rectangle (6,6);\n");
  fclose (f);
  f = fopen ("tab-worst.tex", "w");
  fprintf (f, "\\newcommand{\\worstk}{%ld}\\newcommand{\\worsts}{%.3f}"
           "\\newcommand{\\worstl}{%d}\\newcommand{\\worsta}{%ld}\n",
           sc.gb - sc.ga + 1, sigma (sc.geo[NBIN - 1]), l, sc.ga);
  fclose (f);
  leaves_free (&S), tree_free (&T);
}

int main (int argc, char ** argv)
{
  if (argc > 1 && !strcmp (argv[1], "worst")) {
    worst (5);
    return 0;
  }
  /* 1. uniform grids: every segment */
  FILE * t1 = fopen ("tab-uniform.tex", "w");
  static const int ul[2][2] = { { 1, 9 }, { 1, 6 } };
  for (int d = 2; d <= 3; d++) {
    char fn[64];
    snprintf (fn, sizeof fn, "bins-uniform-%dd.dat", d);
    FILE * fb = fopen (fn, "w");
    fprintf (fb, "L k sigma inner\n");
    if (d == 3)
      fprintf (t1, "\\midrule\n");
    for (int l = ul[d - 2][0]; l <= ul[d - 2][1]; l++) {
      Tree T;
      Leaves S;
      tree_at ("uniform", d, l, &T, &S);
      if (l == 3) {
        int * o = hilbert_order (&S);
        check (&S, o);
        free (o);
      }
      Scan sc;
      scan (&S, &sc);
      double big = 0, bigi = 0, small = 0;
      for (int b = 0; b < NBIN - 1; b++) {
        if (sc.geo[b] > 0)
          fprintf (fb, "%d %ld %.4f %.4f\n", l, 1L << b, sigma (sc.geo[b]),
                   sigma (sc.inner[b]));
        if ((1L << b) >= S.n / 64 && S.n >= 64)
          big = fmax (big, sc.geo[b]), bigi = fmax (bigi, sc.inner[b]);
        if (b < 3)
          small = fmax (small, sc.geo[b]);
      }
      long ga = sc.ga, gb = sc.gb;
      fprintf (t1, "%dD & %d & ", d, l);
      sep (t1, S.n);
      fprintf (t1, " & %.3f & %ld & ", sigma (sc.geo[NBIN - 1]), gb - ga + 1);
      if (big > 0)
        fprintf (t1, "%.3f & %.3f \\\\\n", sigma (big), sigma (bigi));
      else
        fprintf (t1, "-- & -- \\\\\n");
      fprintf (stderr, "uniform %dD L %d n %d sup %.4f (k %ld) large %.4f "
               "small %.4f\n", d, l, S.n, sigma (sc.geo[NBIN - 1]),
               gb - ga + 1, sigma (big), sigma (small));
      fprintf (fb, "\n");
      leaves_free (&S), tree_free (&T);
    }
    fclose (fb);
  }
  fclose (t1);

  /* 2. adaptive trees: every segment, nodes and geometry */
  FILE * t2 = fopen ("tab-adaptive.tex", "w");
  static const struct { const char * k; int d, l0, l1; } ad[] = {
    { "sphere", 2, 5, 10 }, { "points", 2, 5, 11 }, { "random", 2, 5, 9 },
    { "boxedge", 2, 4, 10 }, { "sphere", 3, 3, 6 }, { "points", 3, 3, 7 },
    { "random", 3, 3, 6 }, { "boxedge", 3, 3, 6 } };
  for (int i = 0; i < 8; i++) {
    char fn[64];
    if (i)
      fprintf (t2, "\\midrule\n");
    snprintf (fn, sizeof fn, "bins-%s-%dd.dat", ad[i].k, ad[i].d);
    FILE * fb = fopen (fn, "w");
    fprintf (fb, "L k node\n");
    for (int l = ad[i].l0; l <= ad[i].l1; l++) {
      Tree T;
      Leaves S;
      tree_at (ad[i].k, ad[i].d, l, &T, &S);
      if (S.n > 70000) {
        leaves_free (&S), tree_free (&T);
        break;
      }
      int * o = hilbert_order (&S);
      check (&S, o);
      free (o);
      Scan sc;
      scan (&S, &sc);
      for (int b = 0; b < NBIN - 1; b++)
        if (sc.node[b] > 0)
          fprintf (fb, "%d %ld %.4f\n", l, 1L << b, sigma (sc.node[b]));
      fprintf (fb, "\n");
      fprintf (t2, "%s & %dD & %d & ", ad[i].k, ad[i].d, l);
      sep (t2, S.n);
      fprintf (t2, " & %.3f & %.3f & ", sigma (sc.geo[NBIN - 1]),
               sigma (sc.node[NBIN - 1]));
      sep (t2, sc.kb - sc.ka + 1);
      fprintf (t2, " \\\\\n");
      fprintf (stderr, "%s %dD L %d n %d geo %.4f node %.4f (k %ld)\n",
               ad[i].k, ad[i].d, l, S.n, sigma (sc.geo[NBIN - 1]),
               sigma (sc.node[NBIN - 1]), sc.kb - sc.ka + 1);
      leaves_free (&S), tree_free (&T);
    }
    fclose (fb);
  }
  fclose (t2);

  /* 3. the segment B = [0, 1/2]^D of the boxedge trees */
  FILE * t3 = fopen ("tab-boxedge.tex", "w");
  for (int d = 2; d <= 3; d++)
    for (int l = 4; l <= (d == 2 ? 14 : 9); l++) {
      if (d == 3 && l == 4)
        fprintf (t3, "\\midrule\n");
      Tree T;
      Leaves S;
      tree_at ("boxedge", d, l, &T, &S);
      int * piece = malloc (S.n * sizeof (int));
      uint64_t half = (uint64_t) 1 << (D * L - D);   /* child 0's keys */
      long k = 0;
      for (int g = 0; g < S.n; g++) {
        Idx a = S.p[g];
        piece[g] = morton (a) >= half;
        k += !piece[g];
      }
      long F = 0;
      for (int g = 0; g < S.n; g++)
        if (!piece[g])
          for (int j = S.fo[g]; j < S.fo[g + 1]; j++)
            F += piece[S.fn[j]];
      fprintf (t3, "%dD & %d & ", d, l);
      sep (t3, S.n);
      fprintf (t3, " & ");
      sep (t3, k);
      fprintf (t3, " & ");
      sep (t3, F);
      fprintf (t3, " & %.2f & %.3f \\\\\n",
               F / (2. * D * pow (k, (D - 1.) / D)), (double) F / k);
      free (piece);
      leaves_free (&S), tree_free (&T);
    }
  fclose (t3);

  /* 4. partitions: Morton (middle rule, family rule), Hilbert, RCB */
  FILE * t4 = fopen ("tab-parts.tex", "w");
  static const int Ps[] = { 4, 12, 16, 48, 64, 192, 256, 768, 1024, 3072,
                            4096 };
  static const struct { const char * k; int d, l; } pt[] = {
    { "uniform", 2, 9 }, { "sphere", 2, 13 }, { "points", 2, 16 },
    { "random", 2, 10 }, { "uniform", 3, 6 }, { "sphere", 3, 8 },
    { "points", 3, 11 }, { "random", 3, 7 } };
  int maxparts = 0;
  for (int i = 0; i < 8; i++) {
    Tree T;
    Leaves S;
    tree_at (pt[i].k, pt[i].d, pt[i].l, &T, &S);
    if (i)
      fprintf (t4, "\\midrule\n");
    int * o = hilbert_order (&S);
    int * v = malloc (S.n * sizeof (int)), * piece = malloc (S.n * sizeof (int));
    char fn[64];
    snprintf (fn, sizeof fn, "parts-%s-%dd.dat", pt[i].k, pt[i].d);
    FILE * f4 = fopen (fn, "w");
    fprintf (f4, "P n cutM cutMF cutH cutR hM hMF hH hR sM sMF sH sR "
             "pM pMF pH pR iM iMF iH iR rcut rcutH rh rhH\n");
    for (int ip = 0; ip < 11 && S.n / Ps[ip] >= 16; ip++) {
      int P = Ps[ip];
      Metrics m[4];
      cut_order (&S, NULL, P, piece);
      m[0] = measure (&S, piece, P);
      family_rule (&T, &S, piece);
      m[1] = measure (&S, piece, P);
      cut_order (&S, o, P, piece);
      m[2] = measure (&S, piece, P);
      for (int g = 0; g < S.n; g++)
        v[g] = g;
      rcb (&S, v, S.n, P, 0, piece);
      m[3] = measure (&S, piece, P);
      maxparts = m[0].parts > maxparts ? m[0].parts : maxparts;
      maxparts = m[1].parts > maxparts ? m[1].parts : maxparts;
      fprintf (f4, "%d %d", P, S.n);
      for (int j = 0; j < 4; j++) fprintf (f4, " %ld", m[j].cut);
      for (int j = 0; j < 4; j++) fprintf (f4, " %.0f", m[j].hmax);
      for (int j = 0; j < 4; j++) fprintf (f4, " %.3f", m[j].smax);
      for (int j = 0; j < 4; j++) fprintf (f4, " %d", m[j].parts);
      for (int j = 0; j < 4; j++) fprintf (f4, " %.3f", m[j].imb);
      fprintf (f4, " %.4f %.4f %.4f %.4f\n", (double) m[1].cut / m[3].cut,
               (double) m[2].cut / m[3].cut, m[1].hmax / m[3].hmax,
               m[2].hmax / m[3].hmax);
      if (P != 16 && P != 48 && P != 768 && P != 3072)
        continue;
      fprintf (t4, "%s & %dD & ", pt[i].k, D);
      sep (t4, S.n);
      fprintf (t4, " & %d & %.2f & %.2f & %.2f & %.2f & %.2f & %.2f & "
               "%d & %d & %d \\\\\n", P,
               (double) m[1].cut / m[3].cut, (double) m[2].cut / m[3].cut,
               m[1].hmax / m[3].hmax, m[2].hmax / m[3].hmax,
               m[1].smax, m[3].smax, m[1].parts, m[2].parts, m[3].parts);
      fprintf (stderr, "parts %s %dD n %d P %d cut M %ld MF %ld H %ld R %ld; "
               "hmax %.0f %.0f %.0f %.0f; smax %.2f %.2f %.2f %.2f; "
               "parts %d %d %d %d\n", pt[i].k, D, S.n, P, m[0].cut, m[1].cut,
               m[2].cut, m[3].cut, m[0].hmax, m[1].hmax, m[2].hmax, m[3].hmax,
               m[0].smax, m[1].smax, m[2].smax, m[3].smax, m[0].parts,
               m[1].parts, m[2].parts, m[3].parts);
    }
    fclose (f4);
    free (o), free (v), free (piece);
    leaves_free (&S), tree_free (&T);
  }
  fclose (t4);
  FILE * fc = fopen ("tab-counts.tex", "w");
  fprintf (fc, "\\newcommand{\\maxmortonparts}{%d}\n", maxparts);
  fclose (fc);
  assert (maxparts <= 2);
  return 0;
}
