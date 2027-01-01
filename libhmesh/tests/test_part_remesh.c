/*
.. Remeshing a partitioned mesh in rounds (hmesh-remesh.h, hmesh-mpi.h):
.. hm_split_long (), hm_smooth (), hm_project (), hm_flip_valence () on a
.. circle (2D) or a sphere (3D) made on the whole
.. tree, then partitioned and distributed. New points carry the deciding
.. rank in their global ids, so everything is compared by positions:
..   (3D, before the partition) closest points of two references of the
..   same triangles in opposite orders, just off every shared edge: the
..   same bits
..   the cut real: two processes or more own top simplices, some straddle
..   it (a tree of one level is one family of leaves, never cut: in 3D the
..   tree is two levels deep, the sphere smaller)
..   the count of splits, the same on every process
..   every owned edge within lmax; hm_check (); a field linear in position
..   still exact at the new midpoints
..   the whole mesh gathered: every point's position and every top simplex
..   as its points' positions, bit for bit those of one process (HM_REF:
..   one process writes it, the others compare)
..   the held set by brute force from the gathered mesh and the gathered
..   leaf boxes: each point's owner by the box that holds it, each
..   simplex's by the min rule; held: owned, or the box grown by half the
..   largest cell at its points meets a leaf here, closed under faces;
..   compared level by level as sets, with the owners and the coface
..   counts
..   a step of hm_part_advect () after it, the checks again; splits once
..   more, shorter, after the step (the counters go on): compared again
..   hm_smooth () after it, three passes: points must change hands; the
..   same count, one process's mesh bit for bit, the held sets, the
..   enclosed volume (an area in 2D) kept to 1e-12;
..   hm_project () onto the mesh as before the smoothing: the same checks;
..   hm_smooth_project () after it (one colouring, no refresh between):
..   the same checks, the colouring proper (no edge with one colour at
..   both ends, at most the largest valence + 1 colours), every point
..   coloured the first time; again after the flips and collapses: at most
..   one point recoloured a collapse or flip;
..   hm_flip_valence () (3D): the same checks, the sum of (valence - 6)^2
..   down
..   what is refused on a partitioned mesh until it is written: the
..   collapses, hm_remesh (), one process's split
..   with -DHM_REMESH_CHECK (run.sh): at the start of each split, flip and
..   collapse call and after each of its rounds, every held set is A and
..   every copy current (no stale copy, doc/remesh.tex "replay")
..   with -DTEST_DEFERRED (run.sh, 3 processes): the splits, flips and
..   collapses end without their refreshes (they keep the held sets); the
..   checks that read a refreshed state (coface counts, owned first) are
..   skipped after them, a refresh comes before the step, before the moves
..   and after the last collapse (the moves need it), and
..   the meshes after the smoothing, the projection and the last
..   collapses are compared with one process's
.. Build with cwrap -DEULERIAN_LAGRANGIAN -D_MPI (tests/mpi-fork), run on
.. 1, 2, 3 ... processes (MPI_FORK_NP), one process first.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "tree.h"
#include "tree-mpi.h"
#include "block-ghosts.h"
#include "hmesh-mpi.h"
#include "hmesh-remesh-impl.h"
#include "hmesh-mpi-impl.h"         /* P->deferred, P->ncolour */
#ifdef TEST_DEFERRED
# define DEFERRED 1
#else
# define DEFERRED 0
#endif

#define D HM_DIMENSION

static int fails = 0, checks = 0, rank = 0, npe = 1;

#define CHECK(c, ...) do {                                        \
    checks++;                                                     \
    if (!(c)) {                                                   \
      fprintf (stderr, "rank %d: %s:%d: ", rank, __FILE__, __LINE__); \
      fprintf (stderr, __VA_ARGS__);                              \
      fputc ('\n', stderr);                                       \
      fails++;                                                    \
    }                                                             \
  } while (0)

/* in 3D a smaller sphere: a tree two levels deep (so that the partition
   cuts it: a family of leaves is never cut) with fewer triangles */
static const double R0 = D == 2 ? 0.31 : 0.15,
  C0[3] = { 0.47, 0.52, 0.49 };

#if D == 2
static double shape (double x, double y)
{
  return sqrt ((x - C0[0])*(x - C0[0]) + (y - C0[1])*(y - C0[1])) - R0;
}
#else
static double shape (double x, double y, double z)
{
  return sqrt ((x - C0[0])*(x - C0[0]) + (y - C0[1])*(y - C0[1]) +
               (z - C0[2])*(z - C0[2])) - R0;
}
#endif

static void refine_near (int to)
{
  for (int pass = 0; pass < 2 * to; pass++) {
    const TreeCaches * tc = tree_caches ();
    int n = 0;
    Index * todo = malloc ((size_t) tc->nleaves * sizeof (Index));
    for (int q = 0; q < tc->nleaves; q++) {
      Index p = tc->leaves[q].p;
      double w = 1. / (double) (1L << p.level), r2 = 0.;
      double c[3] = { (p.i + 0.5) * w, 0, 0 };
#if D >= 2
      c[1] = (p.j + 0.5) * w;
#endif
#if D >= 3
      c[2] = (p.k + 0.5) * w;
#endif
      for (int d = 0; d < D; d++)
        r2 += (c[d] - C0[d]) * (c[d] - C0[d]);
      if (p.level < to && fabs (sqrt (r2) - R0) < w)
        todo[n++] = p;
    }
    for (int a = 0; a < n; a++)
      tree_refine (todo[a]);
    free (todo);
    if (!n)
      break;
  }
}

static void fill (face_vector uf)
{
#if D == 2
  foreach_face_x ()
    uf.x[] = (Real) (-(y - 0.5));
  foreach_face_y ()
    uf.y[] = (Real) (x - 0.5);
#else
  foreach_face_x ()
    uf.x[] = (Real) (-(y - 0.5) + 0.3 * (z - 0.5));
  foreach_face_y ()
    uf.y[] = (Real) (x - 0.5);
  foreach_face_z ()
    uf.z[] = (Real) (0.2 * (x - 0.5));
#endif
}

/* a field linear in position: exact at a midpoint, to rounding */
static double linear (const double * x)
{
  return x[0] - 2. * x[D - 1] + 0.25 * x[D > 1 ? 1 : 0];
}

/* -------- the whole mesh, gathered, by positions -------- */

static int cmp_pt (const void * a, const void * b)
{
  const double * u = a, * w = b;
  for (int d = 0; d < D; d++)
    if (u[d] != w[d])
      return u[d] < w[d] ? -1 : 1;
  return 0;
}

static int cmp_u64 (const void * a, const void * b)
{
  uint64_t x = *(const uint64_t *) a, y = *(const uint64_t *) b;
  return x < y ? -1 : x > y;
}

static int tl;                     /* the tuples' length, for the sorts */
static int cmp_u32t (const void * a, const void * b)
{
  const uint32_t * u = a, * w = b;
  for (int i = 0; i < tl; i++)
    if (u[i] != w[i])
      return u[i] < w[i] ? -1 : 1;
  return 0;
}

typedef struct {
  int m;
  uint32_t np;
  double * x;                     /* D a point, sorted */
  uint32_t n[HM_LEVELS];
  uint32_t * v[HM_LEVELS];        /* k + 1 point indices, sorted, sorted */
} Whole;

static void whole_free (Whole * W)
{
  free (W->x);
  for (int k = 0; k < HM_LEVELS; k++)
    free (W->v[k]);
}

static uint32_t pt_index (const Whole * W, const double * x)
{
  const double * f = bsearch (x, W->x, W->np, D * sizeof (double), cmp_pt);
  return f ? (uint32_t) ((f - W->x) / D) : UINT32_MAX;
}

static double * gather_doubles (const double * mine, int n, int * total)
{
  int * cnt = malloc ((size_t) npe * sizeof (int));
  int * dsp = malloc ((size_t) npe * sizeof (int));
  MPI_Allgather (&n, 1, MPI_INT, cnt, 1, MPI_INT, MPI_COMM_WORLD);
  int tot = 0;
  for (int r = 0; r < npe; r++)
    dsp[r] = tot, tot += cnt[r];
  double * all = malloc ((size_t) (tot + 1) * sizeof (double));
  MPI_Allgatherv (mine, n, MPI_DOUBLE, all, cnt, dsp, MPI_DOUBLE,
                  MPI_COMM_WORLD);
  free (cnt), free (dsp);
  *total = tot;
  return all;
}

/* every owned simplex of every level, gathered on every process */
static Whole gather_whole (HmPart * P, Hmesh * M)
{
  Whole W;
  memset (&W, 0, sizeof (W));
  W.m = M->dim;
  int n = 0, tot;
  double * mine = malloc ((size_t) (hm_count (M, 0) + 1) * D *
                          sizeof (double));
  hm_foreach (M, 0, v)
    if (hm_part_owner (P, 0, v) == rank)
      for (int d = 0; d < D; d++)
        mine[n++] = M->x[d][v];
  W.x = gather_doubles (mine, n, &tot);
  W.np = (uint32_t) (tot / D);
  qsort (W.x, W.np, D * sizeof (double), cmp_pt);
  free (mine);
  for (int k = 1; k <= W.m; k++) {
    mine = malloc ((size_t) (hm_count (M, k) + 1) * (size_t) (k + 1) * D *
                   sizeof (double));
    n = 0;
    hm_foreach (M, k, s)
      if (hm_part_owner (P, k, s) == rank)
        for (int i = 0; i <= k; i++)
          for (int d = 0; d < D; d++)
            mine[n++] = M->x[d][hm_vertex (M, k, s, i)];
    double * all = gather_doubles (mine, n, &tot);
    int e = (k + 1) * D;
    W.n[k] = (uint32_t) (tot / e);
    W.v[k] = malloc ((size_t) (W.n[k] + 1) * (size_t) (k + 1) *
                     sizeof (uint32_t));
    for (uint32_t a = 0; a < W.n[k]; a++) {
      uint32_t * t = W.v[k] + (size_t) a * (size_t) (k + 1);
      for (int i = 0; i <= k; i++)
        t[i] = pt_index (&W, all + (size_t) a * (size_t) e + i * D);
      for (int i = 1; i <= k; i++)          /* sorted, by insertion */
        for (int j = i; j > 0 && t[j - 1] > t[j]; j--) {
          uint32_t z = t[j];
          t[j] = t[j - 1], t[j - 1] = z;
        }
    }
    tl = k + 1;
    qsort (W.v[k], W.n[k], (size_t) (k + 1) * sizeof (uint32_t), cmp_u32t);
    free (mine), free (all);
  }
  W.n[0] = W.np;
  return W;
}

/* the reference: one process writes the whole mesh, the others compare */
static void compare_ref (const Whole * W, const char * path)
{
  if (!path)
    return;
  int ok = 1;
  if (rank == 0 && npe == 1) {
    FILE * fp = fopen (path, "wb");
    ok = fp != NULL;
    for (int k = 0; ok && k <= W->m; k++)
      ok = fwrite (&W->n[k], sizeof (uint32_t), 1, fp) == 1;
    ok = ok && fwrite (W->x, sizeof (double), (size_t) W->np * D, fp) ==
      (size_t) W->np * D;
    for (int k = 1; ok && k <= W->m; k++)
      ok = fwrite (W->v[k], sizeof (uint32_t), (size_t) W->n[k] * (k + 1),
                   fp) == (size_t) W->n[k] * (k + 1);
    if (fp)
      fclose (fp);
    CHECK (ok, "the reference %s not written", path);
  }
  else if (rank == 0) {
    FILE * fp = fopen (path, "rb");
    ok = fp != NULL;
    uint32_t n[HM_LEVELS] = { 0 };
    for (int k = 0; ok && k <= W->m; k++)
      ok = fread (&n[k], sizeof (uint32_t), 1, fp) == 1 && n[k] == W->n[k];
    CHECK (ok, "%s: counts %u %u %u, here %u %u %u", path, n[0], n[1], n[2],
           W->n[0], W->n[1], W->n[2]);
    if (ok) {
      double * x = malloc ((size_t) W->np * D * sizeof (double) + 8);
      ok = fread (x, sizeof (double), (size_t) W->np * D, fp) ==
        (size_t) W->np * D && !memcmp (x, W->x, (size_t) W->np * D *
                                       sizeof (double));
      CHECK (ok, "%s: the points, not bit for bit", path);
      free (x);
      for (int k = 1; ok && k <= W->m; k++) {
        size_t c = (size_t) W->n[k] * (k + 1);
        uint32_t * v = malloc (c * sizeof (uint32_t) + 4);
        ok = fread (v, sizeof (uint32_t), c, fp) == c &&
          !memcmp (v, W->v[k], c * sizeof (uint32_t));
        CHECK (ok, "%s: level %d, not the same simplices", path, k);
        free (v);
      }
    }
    if (fp)
      fclose (fp);
  }
}

/* -------- the held set by brute force -------- */

typedef struct {
  int n;
  double * box;                 /* lo[3], w */
  int * rank;
} Boxes;

static Boxes gather_boxes (void)
{
  const TreeCaches * tc = tree_caches ();
  int n = tc->nowned;
  double * mine = malloc ((size_t) (n + 1) * 5 * sizeof (double));
  for (int q = 0; q < n; q++) {
    Index p = tc->owned[q].p;
    double w = tree_get_size () / (double) (1L << p.level);
    double * b = mine + 5 * q;
    b[0] = tree_get_origin (0) + p.i * w, b[1] = b[2] = 0.;
#if D >= 2
    b[1] = tree_get_origin (1) + p.j * w;
#endif
#if D >= 3
    b[2] = tree_get_origin (2) + p.k * w;
#endif
    b[3] = w, b[4] = rank;
  }
  int tot;
  double * all = gather_doubles (mine, 5 * n, &tot);
  Boxes B;
  B.n = tot / 5;
  B.box = malloc ((size_t) (B.n + 1) * 4 * sizeof (double));
  B.rank = malloc ((size_t) (B.n + 1) * sizeof (int));
  for (int a = 0; a < B.n; a++) {
    memcpy (B.box + 4 * a, all + 5 * a, 4 * sizeof (double));
    B.rank[a] = (int) all[5 * a + 4];
  }
  free (mine), free (all);
  return B;
}

/* the leaf box holding x: half-open, closed at the domain's upper face */
static int holder (const Boxes * B, const double * x)
{
  double top = tree_get_size ();
  for (int a = 0; a < B->n; a++) {
    const double * b = B->box + 4 * a;
    int in = 1;
    for (int d = 0; d < D && in; d++) {
      double hi = b[d] + b[3], o = tree_get_origin (d);
      in = x[d] >= b[d] && (x[d] < hi || (hi == o + top && x[d] <= hi));
    }
    if (in)
      return a;
  }
  return -1;
}

static void check_held (HmPart * P, Hmesh * M, const char * when)
{
  Whole W = gather_whole (P, M);
  Boxes B = gather_boxes ();
  int m = W.m, f0 = fails;
  double cells = (double) tree_get_block_m ();
  int * po = malloc ((size_t) (W.np + 1) * sizeof (int));
  double * ph = malloc ((size_t) (W.np + 1) * sizeof (double));
  for (uint32_t v = 0; v < W.np; v++) {
    int a = holder (&B, W.x + (size_t) v * D);
    CHECK (a >= 0, "%s: a point in no leaf", when);
    po[v] = a >= 0 ? B.rank[a] : -1;
    ph[v] = a >= 0 ? B.box[4 * a + 3] / cells : 0.;
  }
  /* held: owned or reached, then closed under faces */
  unsigned char * held[HM_LEVELS] = { NULL };
  int * own[HM_LEVELS] = { NULL };
  uint32_t * nf[HM_LEVELS] = { NULL };
  for (int k = 0; k <= m; k++) {
    held[k] = calloc (W.n[k] + 1, 1);
    own[k] = malloc ((size_t) (W.n[k] + 1) * sizeof (int));
    nf[k] = calloc (W.n[k] + 1, sizeof (uint32_t));
  }
  for (int k = 0; k <= m; k++)
    for (uint32_t a = 0; a < W.n[k]; a++) {
      uint32_t one = a, * t = k ? W.v[k] + (size_t) a * (k + 1) : &one;
      double lo[3] = { 0 }, hi[3] = { 0 }, hmax = 0.;
      int o = INT32_MAX;
      for (int i = 0; i <= k; i++) {
        const double * x = W.x + (size_t) t[i] * D;
        o = po[t[i]] < o ? po[t[i]] : o;
        hmax = fmax (hmax, ph[t[i]]);
        for (int d = 0; d < D; d++) {
          lo[d] = i ? fmin (lo[d], x[d]) : x[d];
          hi[d] = i ? fmax (hi[d], x[d]) : x[d];
        }
      }
      own[k][a] = o;
      int reached = o == rank;
      for (int b = 0; b < B.n && !reached; b++) {
        if (B.rank[b] != rank)
          continue;
        const double * bx = B.box + 4 * b;
        int meets = 1;
        for (int d = 0; d < D && meets; d++)
          meets = !(hi[d] + 0.5 * hmax < bx[d] ||
                    lo[d] - 0.5 * hmax > bx[d] + bx[3]);
        reached = meets;
      }
      held[k][a] = (unsigned char) reached;
    }
  /* faces: closure and coface counts, from the top down */
  for (int k = m; k >= 1; k--) {
    tl = k;
    for (uint32_t a = 0; a < W.n[k]; a++) {
      const uint32_t * t = W.v[k] + (size_t) a * (k + 1);
      for (int i = 0; i <= k; i++) {
        uint32_t f[3], c = 0;
        for (int j = 0; j <= k; j++)
          if (j != i)
            f[c++] = t[j];
        uint32_t fa;
        if (k == 1)
          fa = f[0];
        else {
          const uint32_t * hit = bsearch (f, W.v[k - 1], W.n[k - 1],
                                          (size_t) k * sizeof (uint32_t),
                                          cmp_u32t);
          CHECK (hit != NULL, "%s: a facet missing in the whole", when);
          if (!hit)
            continue;
          fa = (uint32_t) ((size_t) (hit - W.v[k - 1]) / (size_t) k);
        }
        nf[k - 1][fa]++;
        if (held[k][a])
          held[k - 1][fa] = 1;
      }
    }
  }
  /* the local mesh against it */
  for (int k = 0; k <= m; k++) {
    unsigned char * seen = calloc (W.n[k] + 1, 1);
    uint32_t nheld = 0, nlocal = 0;
    for (uint32_t a = 0; a < W.n[k]; a++)
      nheld += held[k][a];
    tl = k + 1;
    hm_foreach (M, k, s) {
      nlocal++;
      uint32_t t[4];
      for (int i = 0; i <= k; i++) {
        double x[3];
        uint32_t v = hm_vertex (M, k, s, i);
        for (int d = 0; d < D; d++)
          x[d] = M->x[d][v];
        t[i] = pt_index (&W, x);
      }
      for (int i = 1; i <= k; i++)
        for (int j = i; j > 0 && t[j - 1] > t[j]; j--) {
          uint32_t z = t[j];
          t[j] = t[j - 1], t[j - 1] = z;
        }
      uint32_t a = UINT32_MAX;
      if (k == 0)
        a = t[0];
      else {
        const uint32_t * hit = bsearch (t, W.v[k], W.n[k],
                                        (size_t) (k + 1) * sizeof (uint32_t),
                                        cmp_u32t);
        if (hit)
          a = (uint32_t) ((size_t) (hit - W.v[k]) / (size_t) (k + 1));
      }
      if (a == UINT32_MAX || !held[k][a]) {
        CHECK (0, "%s: level %d: a simplex held, not in the held set",
               when, k);
        continue;
      }
      seen[a] = 1;
      CHECK (hm_part_owner (P, k, s) == own[k][a], "%s: level %d: owner %d,"
             " %d by the boxes", when, k, hm_part_owner (P, k, s),
             own[k][a]);
      if (k < m)
        CHECK (hm_part_cofaces (P, k, s) == nf[k][a], "%s: level %d: "
               "%u cofaces, %u in the whole", when, k,
               hm_part_cofaces (P, k, s), nf[k][a]);
    }
    uint32_t missing = 0;
    for (uint32_t a = 0; a < W.n[k]; a++)
      missing += held[k][a] && !seen[a];
    CHECK (missing == 0 && nlocal == nheld, "%s: level %d: %u held, %u "
           "should, %u missing", when, k, nlocal, nheld, missing);
    free (seen);
  }
  for (int k = 0; k <= m; k++)
    free (held[k]), free (own[k]), free (nf[k]);
  free (po), free (ph), free (B.box), free (B.rank);
  whole_free (&W);
  (void) f0;
}

/* -------- closest points: the same bits whatever the reference's order -------- */

#if D == 3
static int cmp_u32 (const void * a, const void * b)
{
  uint32_t x = *(const uint32_t *) a, y = *(const uint32_t *) b;
  return x < y ? -1 : x > y;
}

/* two references of the same triangles, in opposite orders of ids (so
   their bins hold them in opposite orders); queried just off every edge
   with two triangles, along their mean normal, where the closest point
   is on the edge and both triangles are as near: the same bits */
static void closest_ties (Hmesh * M)
{
  HmRef * R1 = hm_ref_new (M);
  uint32_t * order[HM_LEVELS] = { NULL };
  for (int k = 0; k <= M->dim; k++) {
    uint32_t n = 0;
    order[k] = malloc ((size_t) (hm_count (M, k) + 1) * sizeof (uint32_t));
    hm_foreach (M, k, s)
      order[k][n++] = s;
    for (uint32_t a = 0; a < n / 2; a++) {
      uint32_t t = order[k][a];
      order[k][a] = order[k][n - 1 - a], order[k][n - 1 - a] = t;
    }
  }
  CHECK (hm_compact_order (M, order, NULL) == 0, "reversed");
  for (int k = 0; k <= M->dim; k++)
    free (order[k]);
  HmRef * R2 = hm_ref_new (M);
  long tried = 0, differ = 0;
  hm_foreach (M, 1, e) {
    uint32_t h0 = hm_use (M, 1, e);
    if (h0 == HM_NONE || hm_half_twin (M, 2, h0) == h0)
      continue;
    uint32_t t[2] = { hm_half_simplex (2, h0),
                      hm_half_simplex (2, hm_half_twin (M, 2, h0)) };
    double n[3] = { 0, 0, 0 }, mid[3], len = 0.;
    for (int i = 0; i < 2; i++) {
      double p[3][3];
      for (int j = 0; j < 3; j++)
        for (int d = 0; d < 3; d++)
          p[j][d] = M->x[d][hm_vertex (M, 2, t[i], j)];
      double u[3], w[3];
      for (int d = 0; d < 3; d++)
        u[d] = p[1][d] - p[0][d], w[d] = p[2][d] - p[0][d];
      double c[3] = { u[1]*w[2] - u[2]*w[1], u[2]*w[0] - u[0]*w[2],
                      u[0]*w[1] - u[1]*w[0] };
      double l = sqrt (c[0]*c[0] + c[1]*c[1] + c[2]*c[2]);
      for (int d = 0; d < 3; d++)
        n[d] += c[d] / l;
    }
    for (int d = 0; d < 3; d++) {
      double a = M->x[d][hm_vertex (M, 1, e, 0)], b = M->x[d][hm_vertex (M,
                                                                1, e, 1)];
      mid[d] = 0.5 * (a + b);
      len += (a - b) * (a - b);
    }
    double ln = sqrt (n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
    if (!(ln > 0))
      continue;
    double q[3], c1[3], c2[3];
    for (int d = 0; d < 3; d++)
      q[d] = mid[d] + 1e-3 * sqrt (len) * n[d] / ln;
    hm_ref_closest (R1, q, c1), hm_ref_closest (R2, q, c2);
    tried++;
    differ += memcmp (c1, c2, sizeof (c1)) != 0;
  }
  CHECK (tried > 0 && differ == 0, "closest points: %ld of %ld differ "
         "with the order of the reference", differ, tried);
  hm_ref_free (R1), hm_ref_free (R2);
  (void) cmp_u32;
}
#endif

/* -------- the volume (an area in 2D) the mesh encloses -------- */

static double volume (HmPart * P, Hmesh * M)
{
  double v = 0.;
  hm_foreach (M, D - 1, s) {
    if (hm_part_owner (P, D - 1, s) != rank)
      continue;
    double x[3][3] = { { 0 } };
    for (int i = 0; i < D; i++)
      for (int d = 0; d < D; d++)
        x[i][d] = M->x[d][hm_vertex (M, D - 1, s, i)];
#if D == 2
    v += 0.5 * (x[0][0] * x[1][1] - x[1][0] * x[0][1]);
#else
    v += (x[0][0] * (x[1][1] * x[2][2] - x[1][2] * x[2][1]) -
          x[0][1] * (x[1][0] * x[2][2] - x[1][2] * x[2][0]) +
          x[0][2] * (x[1][0] * x[2][1] - x[1][1] * x[2][0])) / 6.;
#endif
  }
  double all = 0.;
  MPI_Allreduce (&v, &all, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return all;
}

/* the sum of (valence - 6)^2 over the points, each by its owner (its
   coface count: the edges at it in the whole mesh) */
static double energy (HmPart * P, Hmesh * M)
{
  double e = 0., all = 0.;
  hm_foreach (M, 0, v)
    if (hm_part_owner (P, 0, v) == rank) {
      double d = (double) hm_part_cofaces (P, 0, v) - 6.;
      e += d * d;
    }
  MPI_Allreduce (&e, &all, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return all;
}

/* with -DTEST_DEFERRED: the refresh the deferred calls skipped, before
   a call or check that reads it */
static void deferred_refresh (HmPart * P, const char * when)
{
#ifdef TEST_DEFERRED
  P->deferred = 0;
  hm_part_set_owners (P);
  CHECK (hm_part_refresh (P) == 0, "%s", when);
  P->deferred = 1;
#else
  (void) P, (void) when;
#endif
}

/* after moves of points: the count, the invariants, one process's mesh,
   the held sets */
/* each process's share of hm_remesh ()'s counts: none below 0, summed
   over the processes each kind's total */
static void check_mine (const HmRemeshCounts * rc, const char * what)
{
  long m[5] = { rc->mine.split, rc->mine.collapse, rc->mine.flip,
                rc->mine.smooth, rc->mine.project }, t[5],
    all[5] = { rc->split, rc->collapse, rc->flip, rc->smooth,
               rc->project };
  const char * kind[5] = { "splits", "collapses", "flips", "smoothed",
                           "projected" };
  MPI_Allreduce (m, t, 5, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  for (int k = 0; k < 5; k++) {
    CHECK (m[k] >= 0, "%s: %ld %s on this process", what, m[k], kind[k]);
    CHECK (t[k] == all[k], "%s: %s summed over the processes %ld, not "
           "%ld", what, kind[k], t[k], all[k]);
  }
}

static void check_moves (HmPart * P, Hmesh * M, long n, const char * ref,
                         const char * when)
{
  long lo = n, hi = n;
  MPI_Allreduce (&n, &lo, 1, MPI_LONG, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce (&n, &hi, 1, MPI_LONG, MPI_MAX, MPI_COMM_WORLD);
  CHECK (n > 0 && lo == hi, "%s: %ld moves (%ld to %ld)", when, n, lo, hi);
  CHECK (hm_check (M) == 0, "%s: hm_check", when);
  Whole W = gather_whole (P, M);
  compare_ref (&W, ref);
  whole_free (&W);
  check_held (P, M, when);
}

/* -------- after the splits -------- */

static void check_split (HmPart * P, Hmesh * M, int field, double lmax,
                         long n, const char * ref, const char * when)
{
  long lo = n, hi = n;
  MPI_Allreduce (&n, &lo, 1, MPI_LONG, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce (&n, &hi, 1, MPI_LONG, MPI_MAX, MPI_COMM_WORLD);
  CHECK (n > 0 && lo == hi, "%s: %ld splits (%ld to %ld)", when, n, lo, hi);
  CHECK (hm_check (M) == 0, "%s: hm_check", when);
  long longer = 0;
  hm_foreach (M, 1, e) {
    if (hm_part_owner (P, 1, e) != rank)
      continue;
    double a[3] = { 0 }, b[3] = { 0 }, l = 0.;
    for (int d = 0; d < D; d++) {
      a[d] = M->x[d][hm_vertex (M, 1, e, 0)];
      b[d] = M->x[d][hm_vertex (M, 1, e, 1)];
      l += (a[d] - b[d]) * (a[d] - b[d]);
    }
    longer += sqrt (l) > lmax;
  }
  CHECK (longer == 0, "%s: %ld owned edges above lmax", when, longer);
  double worst = 0.;
  hm_foreach (M, 0, v) {
    double x[3] = { 0 };
    for (int d = 0; d < D; d++)
      x[d] = M->x[d][v];
    worst = fmax (worst, fabs (hm_val (M, field, 0)[v] - linear (x)));
  }
  CHECK (worst < 1e-12, "%s: the linear field off by %g", when, worst);
  Whole W = gather_whole (P, M);
  compare_ref (&W, ref);
  whole_free (&W);
  check_held (P, M, when);
}

/* the colouring hm_smooth_project () left: every owned point coloured,
   none sharing its colour with a held neighbour (the refresh at the end
   made the held colours the owners'), fewer colours than P->ncolour, and
   P->ncolour at most the largest valence + 1 */
static void check_colours (HmPart * P, Hmesh * M, const char * when)
{
  long bad = 0, over = 0, valence = 0, all[3] = { 0 }, mine[3];
  hm_foreach (M, 0, v) {
    if (hm_part_owner (P, 0, v) != rank)
      continue;
    long nv = hm_part_cofaces (P, 0, v);
    valence = nv > valence ? nv : valence;
    over += M->colour[v] == HM_NO_COLOUR || M->colour[v] >= P->ncolour;
    uint32_t h = hm_use (M, 0, v), g = h;
    if (h == HM_NONE)
      continue;
    do {                                /* the edges at v */
      uint32_t e = hm_half_simplex (1, g);
      for (int j = 0; j < 2; j++) {
        uint32_t u = hm_vertex (M, 1, e, j);
        bad += u != v && M->colour[u] == M->colour[v];
      }
      g = hm_half_twin (M, 1, g);
    } while (g != h);
  }
  mine[0] = bad, mine[1] = over, mine[2] = valence;
  MPI_Allreduce (mine, all, 2, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (&mine[2], &all[2], 1, MPI_LONG, MPI_MAX, MPI_COMM_WORLD);
  CHECK (all[0] == 0, "%s: %ld edges with one colour at both ends", when,
         all[0]);
  CHECK (all[1] == 0, "%s: %ld points without a colour below %d", when,
         all[1], P->ncolour);
  CHECK (P->ncolour >= 1 && P->ncolour <= all[2] + 1, "%s: %d colours, "
         "the largest valence %ld", when, P->ncolour, all[2]);

  /* every point held: its owner's colour (gathered as global id and
     colour pairs) */
  int n = 0, * counts = malloc ((size_t) npe * sizeof (int)),
    * displs = malloc ((size_t) npe * sizeof (int));
  const uint64_t * gid = hm_field (M, P->gid, 0);
  hm_foreach (M, 0, v)
    n += hm_part_owner (P, 0, v) == rank;
  uint64_t * mine2 = malloc ((size_t) (2 * n + 1) * sizeof (uint64_t));
  n = 0;
  hm_foreach (M, 0, v)
    if (hm_part_owner (P, 0, v) == rank)
      mine2[2 * n] = gid[v], mine2[2 * n + 1] = M->colour[v], n++;
  n *= 2;
  MPI_Allgather (&n, 1, MPI_INT, counts, 1, MPI_INT, MPI_COMM_WORLD);
  int total = 0;
  for (int r = 0; r < npe; r++)
    displs[r] = total, total += counts[r];
  uint64_t * pairs = malloc ((size_t) (total + 1) * sizeof (uint64_t));
  MPI_Allgatherv (mine2, n, MPI_LONG_LONG, pairs, counts, displs,
                  MPI_LONG_LONG, MPI_COMM_WORLD);   /* 8 bytes */
  qsort (pairs, (size_t) total / 2, 2 * sizeof (uint64_t), cmp_u64);
  long stale = 0, missing = 0;
  hm_foreach (M, 0, v) {
    const uint64_t * hit = bsearch (&gid[v], pairs, (size_t) total / 2,
                                    2 * sizeof (uint64_t), cmp_u64);
    if (!hit)
      missing++;
    else
      stale += hit[1] != M->colour[v];
  }
  CHECK (missing == 0 && stale == 0, "%s: %ld held points of another "
         "colour than their owner's, %ld with no owner", when, stale,
         missing);
  free (counts), free (displs), free (mine2), free (pairs);
}

/* cells barely larger than the splits' bound */
static double small_cell (const double * x, void * ctx)
{
  (void) x;
  return *(double *) ctx;
}

int main (void)
{
  int depth = D == 2 ? 4 : 2;
  tree_replicated (depth, 4);
  rank = tree_rank (), npe = tree_npe ();
  refine_near (depth);

  Hmesh * M = hmesh_new (D - 1);
  CHECK (hm_tree_from_function (M, shape) > 0, "the interface");
#if D == 3
  closest_ties (M);
#endif
  int field = hm_scalar_new (M, 0, "linear");
  hm_foreach (M, 0, v) {
    double x[3] = { 0 };
    for (int d = 0; d < D; d++)
      x[d] = M->x[d][v];
    hm_val (M, field, 0)[v] = linear (x);
  }
  scalar c = scalar_new ();
  hm_vof (M, c);
  double sum = 0.;
  hm_foreach (M, 1, e) {
    double l = 0.;
    for (int d = 0; d < D; d++) {
      double t = M->x[d][hm_vertex (M, 1, e, 0)] -
        M->x[d][hm_vertex (M, 1, e, 1)];
      l += t * t;
    }
    sum += sqrt (l);
  }
  double lmean = sum / (double) hm_count (M, 1);
  CHECK (tree_mpi_partition (NULL) == 0, "the tree partitioned");
  HmPart * P = hm_part_new (M);
  CHECK (P != NULL && hm_part_distribute (P) == 0, "distributed");
#ifdef TEST_DEFERRED
  P->deferred = 1;
#endif
  /* the cut is real: two processes or more own tops, some straddle it */
  if (npe > 1) {
    long mine = 0, straddle = 0, owners_with = 0, cut = 0;
    hm_foreach (M, D - 1, s) {
      if (hm_part_owner (P, D - 1, s) != rank)
        continue;
      mine++;
      for (int i = 1; i < D; i++)
        if (hm_part_owner (P, 0, hm_vertex (M, D - 1, s, i)) !=
            hm_part_owner (P, 0, hm_vertex (M, D - 1, s, 0))) {
          straddle++;
          break;
        }
    }
    long has = mine > 0;
    MPI_Allreduce (&has, &owners_with, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce (&straddle, &cut, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    CHECK (owners_with >= 2 && cut > 0, "no cut: %ld processes own tops, "
           "%ld tops straddle", owners_with, cut);
  }

  /* one edge alone: refused on a partitioned mesh */
  hm_foreach (M, 1, e) {
    CHECK (hm_split (M, e, NULL) == HM_NONE, "one process's split");
    break;
  }

  char ref[11][512];
  const char * base = getenv ("HM_REF");
  for (int i = 0; i < 11; i++)
    snprintf (ref[i], sizeof (ref[i]), "%s-%d", base ? base : "", i);
  /* shorter by these factors: fewer splits in 3D, for the time */
  const double f1 = 0.6, f2 = D == 2 ? 0.6 : 0.95;
  double lmax = f1 * lmean;
  /* as after a step that stretched them: most edges, and the medians the
     first splits make, longer than their cells */
  double cell = 1.01 * lmax;
  double (* cell_size) (const double *, void *) = M->cell_size;
  void * cell_ctx = M->cell_ctx;
  hm_set_cell_size (M, small_cell, &cell);
  CHECK (hm_long_edges (M) > 0, "no edge longer than its cell");
  long n = hm_split_long (M, lmax);
  CHECK (hm_long_edges (M) == 0, "edges left longer than their cells");
  hm_set_cell_size (M, cell_size, cell_ctx);
  if (!DEFERRED)
    check_split (P, M, field, lmax, n, base ? ref[0] : NULL, "split");

  /* a step, then shorter still */
  face_vector uf;
  fill (uf);
  double hmin = tree_get_size () / ((double) tree_get_block_m () *
                                    (double) (1L << depth));
  deferred_refresh (P, "the refresh after the splits");
  CHECK (hm_part_advect (P, uf, c, 0.4 * hmin, uf, 0.) >= 0, "a step");
  CHECK (hm_check (M) == 0, "hm_check after the step");
  check_held (P, M, "after the step");
  hm_foreach (M, 0, v) {               /* the points moved: linear again */
    double x[3] = { 0 };
    for (int d = 0; d < D; d++)
      x[d] = M->x[d][v];
    hm_val (M, field, 0)[v] = linear (x);
  }
  n = hm_split_long (M, f2 * lmax);
  if (!DEFERRED)
    check_split (P, M, field, f2 * lmax, n, base ? ref[1] : NULL,
                 "split again");

  /* smoothing keeps the enclosed volume, exactly to rounding; then the
     projection onto the mesh as it was before it */
  deferred_refresh (P, "the refresh before the moves");
  HmRef * R = hm_ref_new (M);
  double v0 = volume (P, M);
  /* the owned points' global ids before: how many change hands */
  uint64_t * before = malloc ((size_t) (hm_count (M, 0) + 1) *
                              sizeof (uint64_t));
  uint32_t nbefore = 0;
  hm_foreach (M, 0, v)
    if (hm_part_owner (P, 0, v) == rank)
      before[nbefore++] = hm_part_gid (P, v);
  qsort (before, nbefore, sizeof (uint64_t), cmp_u64);
  n = 0;
  for (int pass = 0; pass < 3; pass++) {
    long np1 = hm_smooth (M, 0.5, NULL);
    CHECK (np1 > 0, "smooth: pass %d moved %ld", pass, np1);
    n += np1;
  }
  long changed = 0, all_changed = 0;
  hm_foreach (M, 0, v) {
    uint64_t g = hm_part_gid (P, v);
    if (hm_part_owner (P, 0, v) == rank &&
        !bsearch (&g, before, nbefore, sizeof (uint64_t), cmp_u64))
      changed++;
  }
  free (before);
  MPI_Allreduce (&changed, &all_changed, 1, MPI_LONG, MPI_SUM,
                 MPI_COMM_WORLD);
  CHECK (npe == 1 || all_changed > 0, "smooth: no point changed hands");
  if (rank == 0 && npe > 1)
    printf ("smoothing: %ld points changed hands\n", all_changed);
  check_moves (P, M, n, base ? ref[2] : NULL, "smooth");
  double v1 = volume (P, M);
  CHECK (fabs (v1 - v0) <= 1e-12 * fabs (v0), "smooth: the volume %.17g, "
         "%.17g before", v1, v0);
  n = hm_project (M, R, NULL);
  check_moves (P, M, n, base ? ref[3] : NULL, "project");
  hm_ref_free (R);

  /* both in one call: the smoothing's colouring replayed by the
     projection, no refresh between (the owners' stars checked with
     -DHM_REMESH_CHECK) */
  deferred_refresh (P, "the refresh before smooth+project");
  R = hm_ref_new (M);
  {
    long projected = -1, lo = 0, hi = 0;
    n = hm_smooth_project (M, 0.5, R, NULL, &projected);
    MPI_Allreduce (&projected, &lo, 1, MPI_LONG, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce (&projected, &hi, 1, MPI_LONG, MPI_MAX, MPI_COMM_WORLD);
    CHECK (projected > 0 && lo == hi, "smooth+project: %ld projected "
           "(%ld to %ld)", projected, lo, hi);
    check_moves (P, M, n, base ? ref[7] : NULL, "smooth+project");
    check_colours (P, M, "smooth+project");
    long points = 0, pall = 0;
    hm_foreach (M, 0, v)
      points += hm_part_owner (P, 0, v) == rank;
    MPI_Allreduce (&points, &pall, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    CHECK (P->recoloured == pall, "smooth+project: %ld coloured of %ld "
           "points, the first time", P->recoloured, pall);
    if (rank == 0)
      printf ("smooth+project: %ld smoothed, %ld projected, %d colours\n",
              n, projected, P->ncolour);
  }
  hm_ref_free (R);
  long ops = 0;                       /* collapses and flips since */

  /* flips toward valence 6 (surfaces): the energy down */
  if (D == 3) {
    double e0 = energy (P, M);
    n = hm_flip_valence (M, 10);
    ops += n;
    if (!DEFERRED)
      check_moves (P, M, n, base ? ref[4] : NULL, "flip");
    deferred_refresh (P, "the refresh before the energy");
    double e1 = energy (P, M);
    CHECK (e1 < e0, "flip: the valence energy %g, %g before", e1, e0);
    if (rank == 0)
      printf ("flips: %ld, the energy %g -> %g\n", n, e0, e1);
  }

  /* collapses of the short edges, to the mean length's band */
  {
    double sl = 0., all = 0.;
    long ne = 0, nall = 0;
    hm_foreach (M, 1, e)
      if (hm_part_owner (P, 1, e) == rank) {
        double l = 0.;
        for (int d = 0; d < D; d++) {
          double t = M->x[d][hm_vertex (M, 1, e, 0)] -
            M->x[d][hm_vertex (M, 1, e, 1)];
          l += t * t;
        }
        sl += sqrt (l), ne++;
      }
    MPI_Allreduce (&sl, &all, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce (&ne, &nall, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    double L = all / (double) nall, lmin = 0.8 * L, lhi = 4. / 3. * L;
    long before = 0, bsum = 0;
    hm_foreach (M, 1, e) {
      if (hm_part_owner (P, 1, e) != rank)
        continue;
      double l = 0.;
      for (int d = 0; d < D; d++) {
        double t = M->x[d][hm_vertex (M, 1, e, 0)] -
          M->x[d][hm_vertex (M, 1, e, 1)];
        l += t * t;
      }
      before += sqrt (l) > lhi;
    }
    MPI_Allreduce (&before, &bsum, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    n = hm_collapse_short (M, lmin, lhi);
    ops += n;
    if (!DEFERRED)
      check_moves (P, M, n, base ? ref[5] : NULL, "collapse");
    long longer = 0, shorter = 0, lsum = 0, ssum = 0;
    hm_foreach (M, 1, e) {
      if (hm_part_owner (P, 1, e) != rank)
        continue;
      double l = 0.;
      for (int d = 0; d < D; d++) {
        double t = M->x[d][hm_vertex (M, 1, e, 0)] -
          M->x[d][hm_vertex (M, 1, e, 1)];
        l += t * t;
      }
      longer += sqrt (l) > lhi, shorter += sqrt (l) < lmin;
    }
    MPI_Allreduce (&longer, &lsum, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce (&shorter, &ssum, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    /* a collapse makes no edge above lmax; those there before stay */
    CHECK (lsum <= bsum, "collapse: %ld edges above 4/3 L, %ld before",
           lsum, bsum);
    if (rank == 0)
      printf ("collapses: %ld, %ld edges left below 0.8 L\n", n, ssum);
  }

  double L = 0;
  /* collapses again, heavier: below the mean length, up to 2 L: many
     points move to midpoints, some into another process's leaves */
  {
    double sl = 0., all = 0.;
    long ne = 0, nall = 0;
    hm_foreach (M, 1, e)
      if (hm_part_owner (P, 1, e) == rank) {
        double l = 0.;
        for (int d = 0; d < D; d++) {
          double t = M->x[d][hm_vertex (M, 1, e, 0)] -
            M->x[d][hm_vertex (M, 1, e, 1)];
          l += t * t;
        }
        sl += sqrt (l), ne++;
      }
    MPI_Allreduce (&sl, &all, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce (&ne, &nall, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    L = all / (double) nall;
    n = hm_collapse_short (M, L, 2. * L);
    ops += n;
    deferred_refresh (P, "the refresh after the collapses");
    check_moves (P, M, n, base ? ref[6] : NULL, "collapse again");
    if (rank == 0)
      printf ("collapses again: %ld\n", n);
  }

  /* smooth+project again: the colouring repaired where the flips and
     collapses changed the point graph (at most one point a collapse or
     a flip: no splits since) */
  R = hm_ref_new (M);
  {
    long projected = -1;
    n = hm_smooth_project (M, 0.5, R, NULL, &projected);
    check_moves (P, M, n, base ? ref[8] : NULL, "smooth+project again");
    check_colours (P, M, "smooth+project again");
    CHECK (P->recoloured <= ops, "smooth+project again: %ld recoloured, "
           "%ld collapses and flips", P->recoloured, ops);
    if (rank == 0)
      printf ("smooth+project again: %ld recoloured (%ld collapses and "
              "flips), %d colours\n", P->recoloured, ops, P->ncolour);
  }
  hm_ref_free (R);

  /* the whole loop, twice, at the mean length (no volume): each call
     the same on any number of processes, so the loop */
  {
    HmRemeshCounts rc;
    n = hm_remesh (M, L, 2, 0, &rc);
    CHECK (n >= 0, "hm_remesh: %ld", n);
    check_moves (P, M, rc.split + rc.collapse + rc.flip + rc.smooth +
                 rc.project, base ? ref[9] : NULL, "remesh");
    check_mine (&rc, "remesh");
    if (rank == 0)
      printf ("remesh: %ld splits, %ld collapses, %ld flips, %ld "
              "smoothed, %ld projected, %ld edges left above 4L/3\n",
              rc.split, rc.collapse, rc.flip, rc.smooth, rc.project, n);
  }

  /* again, keeping the volume: collapses at the volume's point, each
     flip's and projection's change given back by moves along the
     gradients; the volume kept to rounding, but for what no move could
     give back (rc.unbalanced) */
  {
    HmRemeshCounts rc;
    double va = volume (P, M);
    n = hm_remesh (M, L, 2, 1, &rc);
    CHECK (n >= 0, "hm_remesh, volume: %ld", n);
    double vb = volume (P, M);
    check_moves (P, M, rc.split + rc.collapse + rc.flip + rc.smooth +
                 rc.project, base ? ref[10] : NULL, "remesh, volume");
    check_mine (&rc, "remesh, volume");
    double err = fabs (vb - va - rc.unbalanced) / fabs (va);
    CHECK (err < 1e-12, "remesh, volume: %g -> %g, unbalanced %g "
           "(relative error %g)", va, vb, rc.unbalanced, err);
    if (rank == 0)
      printf ("remesh, volume: %ld splits, %ld collapses, %ld flips, "
              "%ld projected; the volume %.15g -> %.15g, unbalanced %g "
              "(%g relative)\n", rc.split, rc.collapse, rc.flip,
              rc.project, va, vb, rc.unbalanced, err);
  }

  int fa = 0, nc = 0;
  MPI_Allreduce (&fails, &fa, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (&checks, &nc, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  long tops = 0, all = 0;
  hm_foreach (M, D - 1, s)
    tops += hm_part_owner (P, D - 1, s) == rank;
  MPI_Allreduce (&tops, &all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0) {
    if (fa)
      printf ("%d of %d checks failed on %d processes\n", fa, nc, npe);
    else
      printf ("%d checks passed on %d processes: %ld top simplices after "
              "the splits\n", nc, npe, all);
  }
  hm_part_free (P);
  hmesh_free (M);
  scalar_free (c);
  return fa != 0;
}
