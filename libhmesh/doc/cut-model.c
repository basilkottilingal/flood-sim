/* cut-model.c: the edge cut of Morton (Z-order) partitions, for
   doc/remesh.tex, chapter "Scalability of an m-manifold in R^D".
     gcc -O2 cut-model.c -lm -o cut-model && ./cut-model
   (about a minute, 0.5 GB).

   Meshes, all in the unit cube:
     surface  a sphere (centre 1/2, radius 0.3) as a cube-sphere: each
              face of a cube a k x k grid of quads, each cut in two
              triangles, projected on the sphere; m = 2, D = 3
     rough d  the same graph, each point moved along its radius by a sum
              of plane waves, wave number 4 2^j and amplitude 2^((d - 3) j)
              at level j (a Weierstrass-like function): a surface of
              box-counting dimension about d over the scales the mesh
              resolves (the graph is the sphere's: only the embedding,
              so the partition, changes)
     curve    a (3, 2) torus knot of n points, m = 1, D = 3
     sphere h the cube-sphere at k = 60, its edges as long as the
              volume grid's cells (h = 1/128): the two at one spacing
     volume   a G^3 grid of cells, the dual graph (cells by faces);
              m = D = 3
     fractal  the cells of a 256^3 grid met by a graph z = f (x, y), f a
              Weierstrass-like sum of 7 octaves, amplitude 2^(-H j), H =
              3 - d (d = 2.0, 2.3, 2.6, 2.9); the cells a column spans
              between f's least and most over the column (sampled 4 x 4);
              the graph: occupied cells by faces. Printed: the box count
              N (G') for G' = 16 ... 256 and the fitted dimension, the
              fraction occupied, then the cut as above
   Partition: each point (or cell centre) its Morton key, 21 bits an axis;
   sorted; p runs of equal count (the library cuts the leaves' Morton
   order by their load). An edge is owned by its lower end's part (as the
   min rule). Printed for each mesh and p: the edges a part (n, the
   mean), the whole cut over all edges, the mean and the largest of a
   part's cut over its edges (a cut edge counts at both of its parts);
   the exponents s of cut / n ~ n^-s fitted for p >= 16. Then the coupled
   case: the sphere's points owned by the parts of the volume grid that
   hold them (the tree's partition, by cells): how many parts hold any
   point, the largest share over the mean of the parts holding some, and
   N / largest, the bound on the surface's speedup; the same for the
   fractal surfaces, against p^(d/3). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef struct { uint32_t a, b; } Edge;

static uint64_t spread (uint64_t v)
{
  v &= 0x1fffff;
  v = (v | v << 32) & 0x1f00000000ffffull;
  v = (v | v << 16) & 0x1f0000ff0000ffull;
  v = (v | v << 8) & 0x100f00f00f00f00full;
  v = (v | v << 4) & 0x10c30c30c30c30c3ull;
  v = (v | v << 2) & 0x1249249249249249ull;
  return v;
}

static uint64_t morton (const double * x)
{
  uint64_t k = 0;
  for (int d = 0; d < 3; d++) {
    double t = x[d] * (double) (1 << 21);
    uint64_t q = t < 0 ? 0 : t >= (1 << 21) ? (1 << 21) - 1 : (uint64_t) t;
    k |= spread (q) << d;
  }
  return k;
}

static const uint64_t * sort_keys;
static int key_cmp (const void * a, const void * b)
{
  uint64_t x = sort_keys[*(const uint32_t *) a],
    y = sort_keys[*(const uint32_t *) b];
  return x < y ? -1 : x > y;
}

/* the order of the points by key: rank[i] its place */
static uint32_t * ranks (const uint64_t * key, uint32_t n)
{
  uint32_t * o = malloc (n * sizeof (uint32_t)), * r = malloc (n * sizeof
                                                               (uint32_t));
  for (uint32_t i = 0; i < n; i++)
    o[i] = i;
  sort_keys = key;
  qsort (o, n, sizeof (uint32_t), key_cmp);
  for (uint32_t i = 0; i < n; i++)
    r[o[i]] = i;
  free (o);
  return r;
}

static int edge_cmp (const void * a, const void * b)
{
  const Edge * x = a, * y = b;
  if (x->a != y->a)
    return x->a < y->a ? -1 : 1;
  return x->b < y->b ? -1 : x->b > y->b;
}

/* the cube-sphere: points on the unit sphere, edges */
static int K;
static int32_t * lid;                  /* lattice (k+1)^3 -> point, -1 */
static double (* X)[3];
static uint32_t NX;
static Edge * E;
static uint32_t NE, CE;

static uint32_t point (int i, int j, int l)
{
  size_t s = ((size_t) i * (K + 1) + j) * (K + 1) + l;
  if (lid[s] < 0) {
    double y[3] = { 2. * i / K - 1, 2. * j / K - 1, 2. * l / K - 1 };
    double r = sqrt (y[0]*y[0] + y[1]*y[1] + y[2]*y[2]);
    for (int d = 0; d < 3; d++)
      X[NX][d] = y[d] / r;
    lid[s] = (int32_t) NX++;
  }
  return (uint32_t) lid[s];
}

static void edge (uint32_t a, uint32_t b)
{
  if (NE == CE)
    CE = 2 * CE + 1024, E = realloc (E, CE * sizeof (Edge));
  E[NE].a = a < b ? a : b, E[NE].b = a < b ? b : a, NE++;
}

static void cube_sphere (int k)
{
  K = k;
  lid = malloc ((size_t) (k + 1) * (k + 1) * (k + 1) * sizeof (int32_t));
  memset (lid, 0xff, (size_t) (k + 1) * (k + 1) * (k + 1) * sizeof
          (int32_t));
  X = malloc ((size_t) 6 * (k + 1) * (k + 1) * sizeof (*X));
  for (int ax = 0; ax < 3; ax++)
    for (int side = 0; side < 2; side++)
      for (int i = 0; i < k; i++)
        for (int j = 0; j < k; j++) {
          uint32_t q[2][2];
          for (int di = 0; di < 2; di++)
            for (int dj = 0; dj < 2; dj++) {
              int c[3];
              c[ax] = side * k;
              c[(ax + 1) % 3] = i + di, c[(ax + 2) % 3] = j + dj;
              q[di][dj] = point (c[0], c[1], c[2]);
            }
          edge (q[0][0], q[1][0]), edge (q[0][0], q[0][1]);
          edge (q[0][0], q[1][1]);
          if (i == k - 1)
            edge (q[1][0], q[1][1]);
          if (j == k - 1)
            edge (q[0][1], q[1][1]);
        }
  qsort (E, NE, sizeof (Edge), edge_cmp);
  uint32_t m = 0;
  for (uint32_t i = 0; i < NE; i++)
    if (!m || E[i].a != E[m - 1].a || E[i].b != E[m - 1].b)
      E[m++] = E[i];
  NE = m;
  free (lid);
}

/* a seeded normal deviate */
static uint64_t seed = 88172645463325252ull;
static double uniform (void)
{
  seed ^= seed << 13, seed ^= seed >> 7, seed ^= seed << 17;
  return (seed >> 11) * (1.0 / 9007199254740992.0);
}
static double normal (void)
{
  double u = uniform () + 1e-300, v = uniform ();
  return sqrt (-2 * log (u)) * cos (2 * M_PI * v);
}

/* the points: centre 1/2, radius 0.3 (1 + f), f the rough function of
   dimension d (none if d <= 2) */
static void embed (double d, int levels, double (* Y)[3])
{
  double * f = calloc (NX, sizeof (double));
  if (d > 2) {
    seed = 88172645463325252ull;
    for (int j = 0; j < levels; j++)
      for (int w = 0; w < 3; w++) {
        double u[3], n = 0, ph = 2 * M_PI * uniform ();
        for (int c = 0; c < 3; c++)
          u[c] = normal (), n += u[c] * u[c];
        n = sqrt (n);
        double kk = 4 * pow (2, j), amp = pow (2, (d - 3) * j);
        for (uint32_t i = 0; i < NX; i++)
          f[i] += amp * sin (kk * (X[i][0]*u[0] + X[i][1]*u[1] +
                                   X[i][2]*u[2]) / n + ph);
      }
    double mx = 0;
    for (uint32_t i = 0; i < NX; i++)
      mx = fmax (mx, fabs (f[i]));
    for (uint32_t i = 0; i < NX; i++)
      f[i] *= 0.04 / mx;
    printf ("\nrough embedding, d = %.1f: a wave's amplitude over its "
            "wavelength, octave 0 ... %d:", d, levels - 1);
    for (int j = 0; j < levels; j++)
      printf (" %.4f", 0.3 * 0.04 / mx * pow (2, (d - 3) * j) /
              (0.3 * 2 * M_PI / (4 * pow (2, j))));
    printf ("\n");
  }
  for (uint32_t i = 0; i < NX; i++)
    for (int c = 0; c < 3; c++)
      Y[i][c] = 0.5 + 0.3 * (1 + f[i]) * X[i][c];
  free (f);
}

/* the statistics of p parts: part of point i = rank[i] * p / n */
typedef struct { double n, whole, mean, most; } Stats;

static Stats stats (const uint32_t * rank, uint32_t n, const Edge * e,
                    uint32_t ne, int p)
{
  long * own = calloc (p, sizeof (long)), * cut = calloc (p, sizeof (long));
  long whole = 0;
  for (uint32_t i = 0; i < ne; i++) {
    int a = (int) ((uint64_t) rank[e[i].a] * p / n),
      b = (int) ((uint64_t) rank[e[i].b] * p / n);
    own[a < b ? a : b]++;
    if (a != b)
      whole++, cut[a]++, cut[b]++;
  }
  Stats s = { (double) ne / p, (double) whole / ne, 0, 0 };
  for (int q = 0; q < p; q++) {
    double r = own[q] ? (double) cut[q] / own[q] : 0;
    s.mean += r / p;
    s.most = fmax (s.most, r);
  }
  free (own), free (cut);
  return s;
}

/* the exponent s of y ~ x^-s, least squares in logs */
static double fit (const double * x, const double * y, int n)
{
  double sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (int i = 0; i < n; i++) {
    double a = log (x[i]), b = log (y[i]);
    sx += a, sy += b, sxx += a * a, sxy += a * b;
  }
  return -(n * sxy - sx * sy) / (n * sxx - sx * sx);
}

#define NP 12

static int u64_cmp (const void * a, const void * b)
{
  uint64_t x = *(const uint64_t *) a, y = *(const uint64_t *) b;
  return x < y ? -1 : x > y;
}

/* the box counts of points (21-bit keys) at G' = 16 ... 256, fitted */
static void box_dim (const uint64_t * key, uint32_t n)
{
  uint64_t * k = malloc (n * sizeof (uint64_t));
  memcpy (k, key, n * sizeof (uint64_t));
  qsort (k, n, sizeof (uint64_t), u64_cmp);
  double sx = 0, sy = 0, sxx = 0, sxy = 0;
  printf ("  box counts:");
  for (int g = 4; g <= 8; g++) {
    int sh = 3 * (21 - g);
    uint32_t c = 0;
    for (uint32_t i = 0; i < n; i++)
      c += !i || k[i] >> sh != k[i - 1] >> sh;
    double a = log (1 << g), b = log (c);
    sx += a, sy += b, sxx += a * a, sxy += a * b;
    printf (" N(%d) = %u", 1 << g, c);
  }
  printf ("\n  fitted box-counting dimension %.3f\n",
          (5 * sxy - sx * sy) / (5 * sxx - sx * sx));
  free (k);
}
static void report (const char * name, const uint32_t * rank, uint32_t n,
                    const Edge * e, uint32_t ne);

/* the voxelised fractal: d, its report; the coupled count */
static void fractal (double d)
{
  const int G = 256, S = 4, L = G * S + 1, J = 7;
  double H = 3 - d, * f = malloc ((size_t) L * L * sizeof (double));
  for (size_t i = 0; i < (size_t) L * L; i++)
    f[i] = 0;
  seed = 88172645463325252ull;
  for (int j = 0; j < J; j++)
    for (int w = 0; w < 3; w++) {
      double a = 2 * M_PI * uniform (), u[2] = { cos (a), sin (a) },
        ph = 2 * M_PI * uniform (), kk = 2 * M_PI * 2 * pow (2, j),
        amp = pow (2, -H * j);
      for (int i = 0; i < L; i++)
        for (int l = 0; l < L; l++) {
          double x = (double) i / (L - 1), y = (double) l / (L - 1);
          f[(size_t) i * L + l] += amp * sin (kk * (u[0] * x + u[1] * y)
                                              + ph);
        }
    }
  double mx = 0;
  for (size_t i = 0; i < (size_t) L * L; i++)
    mx = fmax (mx, fabs (f[i]));
  /* the occupied cells, their Morton keys (dense: integer coordinates) */
  uint32_t n = 0, cap = 1 << 20;
  uint64_t * key = malloc (cap * sizeof (uint64_t));
  for (int i = 0; i < G; i++)
    for (int l = 0; l < G; l++) {
      double lo = 1e30, hi = -1e30;
      for (int a = 0; a <= S; a++)
        for (int b = 0; b <= S; b++) {
          double z = 0.5 + 0.35 * f[(size_t) (i * S + a) * L + l * S + b]
            / mx;
          lo = fmin (lo, z), hi = fmax (hi, z);
        }
      int k0 = (int) (lo * G), k1 = (int) (hi * G);
      for (int k = k0; k <= k1; k++) {
        if (n == cap)
          cap *= 2, key = realloc (key, cap * sizeof (uint64_t));
        key[n++] = spread (i) | spread (l) << 1 | spread (k) << 2;
      }
    }
  free (f);
  /* sorted keys: a cell's rank is its place */
  uint32_t * o = malloc (n * sizeof (uint32_t));
  for (uint32_t i = 0; i < n; i++)
    o[i] = i;
  sort_keys = key;
  qsort (o, n, sizeof (uint32_t), key_cmp);
  uint64_t * sk = malloc (n * sizeof (uint64_t));
  for (uint32_t i = 0; i < n; i++)
    sk[i] = key[o[i]];
  free (o), free (key);
  /* box counts at coarser grids */
  double lg[5], ln[5];
  printf ("\nfractal graph, d = %.1f (H = %.1f): %u cells of %d^3 "
          "(%.3f %%)\n  box counts:", d, H, n, G,
          100. * n / ((double) G * G * G));
  for (int s = 4; s >= 0; s--) {
    uint32_t c = 0;
    for (uint32_t i = 0; i < n; i++)
      c += !i || sk[i] >> 3 * s != sk[i - 1] >> 3 * s;
    lg[4 - s] = log (G >> s), ln[4 - s] = log (c);
    printf (" N(%d) = %u", G >> s, c);
  }
  double sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (int i = 0; i < 5; i++)
    sx += lg[i], sy += ln[i], sxx += lg[i] * lg[i], sxy += lg[i] * ln[i];
  printf ("\n  fitted box-counting dimension %.3f\n",
          (5 * sxy - sx * sy) / (5 * sxx - sx * sx));
  /* the edges: face neighbours, found by binary search in sk */
  uint32_t ne = 0, ecap = 3 * n;
  Edge * e = malloc ((size_t) ecap * sizeof (Edge));
  for (uint32_t i = 0; i < n; i++) {
    for (int ax = 0; ax < 3; ax++) {
      uint64_t m = 0x1249249249249249ull << ax, kq = sk[i];
      /* the key one step up along ax: add 1 in the masked bits */
      uint64_t nk = (((kq | ~m) + 1) & m) | (kq & ~m);
      if ((nk & m) == 0)
        continue;                 /* past the grid */
      uint32_t lo = 0, hi = n;
      while (lo < hi) {
        uint32_t mid = lo + (hi - lo) / 2;
        if (sk[mid] < nk) lo = mid + 1; else hi = mid;
      }
      if (lo < n && sk[lo] == nk)
        e[ne].a = i, e[ne++].b = lo;
    }
  }
  uint32_t * rank = malloc (n * sizeof (uint32_t));
  for (uint32_t i = 0; i < n; i++)
    rank[i] = i;
  char name[64];
  snprintf (name, sizeof name, "fractal graph, d = %.1f, occupied cells",
            d);
  report (name, rank, n, e, ne);
  /* the coupled case: the volume's parts (all G^3 cells, equal runs) */
  printf ("  owned by the volume's parts:\n    p  holding  p^(d/3)  "
          "most/mean  N/most\n");
  long * cnt = malloc (((size_t) 1 << NP) * sizeof (long));
  for (int i = 1; i <= NP; i++) {
    int pp = 1 << i, holding = 0;
    long most = 0;
    memset (cnt, 0, (size_t) pp * sizeof (long));
    for (uint32_t c = 0; c < n; c++)
      cnt[sk[c] * pp / ((uint64_t) G * G * G)]++;
    for (int q = 0; q < pp; q++)
      holding += cnt[q] > 0, most = cnt[q] > most ? cnt[q] : most;
    printf ("%5d %8d %8.1f %10.2f %9.1f\n", pp, holding, pow (pp, d / 3),
            most / ((double) n / holding), (double) n / most);
  }
  free (cnt), free (rank), free (e), free (sk);
}

static void report (const char * name, const uint32_t * rank, uint32_t n,
                    const Edge * e, uint32_t ne)
{
  double xs[NP], ym[NP], yw[NP];
  int nf = 0;
  printf ("\n%s: %u points, %u edges\n"
          "    p  edges/part   whole%%   mean%%    most%%\n", name, n, ne);
  for (int i = 1; i <= NP; i++) {
    int p = 1 << i;
    Stats s = stats (rank, n, e, ne, p);
    printf ("%5d %11.0f %8.3f %8.3f %8.3f\n", p, s.n, 100 * s.whole,
            100 * s.mean, 100 * s.most);
    if (p >= 16)
      xs[nf] = s.n, ym[nf] = s.mean, yw[nf] = s.whole, nf++;
  }
  printf ("  fitted (p >= 16): a part's cut / n ~ n^-%.3f, "
          "whole cut ~ n^-%.3f\n", fit (xs, ym, nf), fit (xs, yw, nf));
}

int main (void)
{
  int k = 256, G = 128;
  cube_sphere (k);
  double (* Y)[3] = malloc (NX * sizeof (*Y));
  uint64_t * key = malloc (NX * sizeof (uint64_t));
  const double dims[3] = { 2.0, 2.3, 2.6 };
  uint32_t * srank = NULL;
  for (int t = 0; t < 3; t++) {
    embed (dims[t], 7, Y);
    for (uint32_t i = 0; i < NX; i++)
      key[i] = morton (Y[i]);
    uint32_t * r = ranks (key, NX);
    char name[64];
    snprintf (name, sizeof name, t ? "rough surface, d = %.1f" :
              "surface (sphere), d = %.1f", dims[t]);
    report (name, r, NX, E, NE);
    box_dim (key, NX);
    if (t == 0)
      srank = r;
    else
      free (r);
  }

  /* the sphere at the volume grid's spacing */
  free (X), free (E), E = NULL, NE = CE = NX = 0;
  cube_sphere (60);
  embed (2.0, 0, Y);
  for (uint32_t i = 0; i < NX; i++)
    key[i] = morton (Y[i]);
  {
    uint32_t * r = ranks (key, NX);
    report ("sphere at h = 1/128 (k = 60)", r, NX, E, NE);
    free (r);
  }
  free (X), free (E), E = NULL, NE = CE = NX = 0;
  cube_sphere (k);
  embed (2.0, 0, Y);

  /* the curve: a (3, 2) torus knot */
  {
    uint32_t nc = 1u << 20;
    uint64_t * ckey = malloc (nc * sizeof (uint64_t));
    Edge * ce = malloc (nc * sizeof (Edge));
    for (uint32_t i = 0; i < nc; i++) {
      double t = 2 * M_PI * i / nc, x[3];
      x[0] = 0.5 + 0.12 * (2 + cos (2 * t)) * cos (3 * t);
      x[1] = 0.5 + 0.12 * (2 + cos (2 * t)) * sin (3 * t);
      x[2] = 0.5 + 0.12 * sin (2 * t);
      ckey[i] = morton (x);
      ce[i].a = i, ce[i].b = (i + 1) % nc;
    }
    uint32_t * r = ranks (ckey, nc);
    report ("curve, (3, 2) torus knot, m = 1", r, nc, ce, nc);
    free (r), free (ce), free (ckey);
  }

  /* the volume grid */
  uint32_t NC = (uint32_t) G * G * G, nge = 0;
  Edge * Eg = malloc ((size_t) 3 * NC * sizeof (Edge));
  uint64_t * ck = malloc (NC * sizeof (uint64_t));
  for (int i = 0; i < G; i++)
    for (int j = 0; j < G; j++)
      for (int l = 0; l < G; l++) {
        uint32_t c = ((uint32_t) i * G + j) * G + l;
        double x[3] = { (i + 0.5) / G, (j + 0.5) / G, (l + 0.5) / G };
        ck[c] = morton (x);
        if (i + 1 < G)
          Eg[nge].a = c, Eg[nge++].b = c + G * G;
        if (j + 1 < G)
          Eg[nge].a = c, Eg[nge++].b = c + G;
        if (l + 1 < G)
          Eg[nge].a = c, Eg[nge++].b = c + 1;
      }
  uint32_t * vrank = ranks (ck, NC);
  report ("volume grid, m = D = 3", vrank, NC, Eg, nge);

  /* the coupled case: the sphere's points owned by the volume's parts */
  embed (2.0, 0, Y);
  printf ("\nthe sphere (%u points) owned by the volume grid's parts "
          "(G = %d)\n    p  holding  share    most/mean  N/most\n", NX, G);
  long * cnt = malloc (((size_t) 1 << NP) * sizeof (long));
  for (int i = 1; i <= NP; i++) {
    int p = 1 << i;
    memset (cnt, 0, (size_t) p * sizeof (long));
    for (uint32_t v = 0; v < NX; v++) {
      int c[3];
      for (int d = 0; d < 3; d++) {
        c[d] = (int) (Y[v][d] * G);
        c[d] = c[d] < 0 ? 0 : c[d] >= G ? G - 1 : c[d];
      }
      uint32_t cell = ((uint32_t) c[0] * G + c[1]) * G + c[2];
      cnt[(uint64_t) vrank[cell] * p / NC]++;
    }
    int holding = 0;
    long most = 0;
    for (int q = 0; q < p; q++)
      holding += cnt[q] > 0, most = cnt[q] > most ? cnt[q] : most;
    printf ("%5d %8d %6.3f %10.2f %9.1f\n", p, holding,
            (double) holding / p, most / ((double) NX / holding),
            (double) NX / most);
  }
  free (cnt), free (vrank), free (ck), free (Eg), free (srank);
  const double fd[4] = { 2.0, 2.3, 2.6, 2.9 };
  for (int i = 0; i < 4; i++)
    fractal (fd[i]);
  free (Y), free (key), free (X), free (E);
  return 0;
}
