/*
.. The partitioned mesh, stage 1: the data. See hmesh-mpi.h, and
.. doc/hmesh.tex, "Partitioned hmesh: design". Built with cwrap on
.. libb-amr's tree, -DEULERIAN_LAGRANGIAN; nothing without it.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "tree.h"
#include "tree-mpi.h"
#include "block-ghosts.h"
#include "hmesh-mpi.h"
#include "hmesh-vof.h"
#include "hmesh-morton.h"
#include "hmesh-mpi-impl.h"
#include "hmesh-utils.h"
#ifdef _MPI
#include <mpi.h>
#endif

#ifdef EULERIAN_LAGRANGIAN



static void save_K (HmPart * P);

static uint64_t * gids (const HmPart * P)
{
  return hm_field (P->M, P->gid, 0);
}

static int32_t * owners (const HmPart * P, int k)
{
  return hm_field (P->M, P->owner[k], 0);
}

static uint32_t * cofaces (const HmPart * P, int k)
{
  return hm_field (P->M, P->nf[k], 0);
}

/* -------- the tree: indices, keys, the owners' ranges -------- */

static Index index_of (int level, const long * i)
{
  Index p;
  memset (&p, 0, sizeof (p));
  p.level = level;
  p.i = (int) i[0];
#if D >= 2
  p.j = (int) i[1];
#endif
#if D >= 3
  p.k = (int) i[2];
#endif
  return p;
}

/* the inverse: i[] of an index, 0 above the dimension */
static void ijk_of (Index p, long * i)
{
  i[0] = p.i, i[1] = i[2] = 0;
#if D >= 2
  i[1] = p.j;
#endif
#if D >= 3
  i[2] = p.k;
#endif
}

/* the owner of key under the first keys K[0 ... npe] (the last
   UINT64_MAX; a process with no leaves has the next one's) */
static int key_owner (const uint64_t * K, int npe, uint64_t key)
{
  int lo = 0, hi = npe;                /* K [lo] <= key < K [hi] */
  while (hi - lo > 1) {
    int mid = (lo + hi) / 2;
    if (K[mid] <= key)
      lo = mid;
    else
      hi = mid;
  }
  return lo;
}

static int owner_of_key (const TreePartition * T, uint64_t key)
{
  return key_owner (T->key_first, T->npe, key);
}

/* the key of the node of the deepest level at x */
static uint64_t point_key (const double * x)
{
  int L = tree_get_depth_max ();
  double h0 = tree_get_size ();
  long n = 1L << L, i[3] = { 0, 0, 0 };
  for (int d = 0; d < D; d++) {
    double t = floor ((x[d] - tree_get_origin (d)) / h0 * (double) n);
    i[d] = t < 0. ? 0 : t >= (double) n ? n - 1 : (long) t;
  }
  return tree_morton_key (index_of (L, i));
}

int hm_part_point_owner (const HmPart * P, const double * x)
{
  const TreePartition * T = tree_get_partition ();
  if (!T)
    return P->rank;
  return owner_of_key (T, point_key (x));
}

/* the box [lo, hi] meets the node (level, i) and its key range is
   partly or wholly this process's: a walk from the root. Exact for any
   box: used for a leaf's own box (as wide as the leaves beside it, so
   its corners miss a neighbour on a face) and to check the corners */
static int meets (int rank, const TreePartition * T, int level,
                  const long * i, const double * lo, const double * hi)
{
  double h0 = tree_get_size (), w = h0 / (double) (1L << level);
  for (int d = 0; d < D; d++) {
    double a = tree_get_origin (d) + (double) i[d] * w;
    if (hi[d] < a || lo[d] > a + w)
      return 0;
  }
  uint64_t s = tree_morton_key (index_of (level, i));
  uint64_t span = (uint64_t) 1 << (D * (BAMR_MAX_DEPTH - level));
  uint64_t a = T->key_first[rank], b = T->key_first[rank + 1];
  if (s >= a && (b == UINT64_MAX || s + span <= b))
    return 1;                          /* wholly this process's */
  if (s + span <= a || s >= b)
    return 0;                          /* wholly another's */
  if (level >= tree_get_depth_max ())
    return s >= a && s < b;
  for (int c = 0; c < 1 << D; c++) {
    long j[3] = { 0, 0, 0 };
    for (int d = 0; d < D; d++)
      j[d] = 2 * i[d] + (c >> d & 1);
    if (meets (rank, T, level + 1, j, lo, hi))
      return 1;
  }
  return 0;
}

/*
.. The processes whose leaves the closed box [lo, hi] meets, from its
.. corners alone: a leaf wider than the box on every axis and meeting it
.. holds one of its 2^D corners (on each axis an interval longer than
.. [lo, hi] and meeting it holds lo or hi). Grown boxes are narrower than
.. 2 eta, eta the largest cell at their points, and the leaves they meet
.. are 8 eta wide at least (16 cells, one level finer at most), so the
.. owners of the corners are exactly the processes met (doc/remesh.tex,
.. "Corner probes"). The box is closed: at a corner on a cell face, lo
.. takes the lower cell and hi the upper, so a leaf that only touches the
.. box is met. n distinct owners into r; 0 if the box misses the domain
*/
static int corner_owners (const TreePartition * T, const double * lo,
                          const double * hi, int * r)
{
  int n = 0, L = tree_get_depth_max ();
  double h0 = tree_get_size ();
  long N = 1L << L, il[3] = { 0, 0, 0 }, ih[3] = { 0, 0, 0 };
  for (int d = 0; d < D; d++) {
    double o = tree_get_origin (d);
    if (hi[d] < o || lo[d] > o + h0)
      return 0;
    double a = ceil ((lo[d] - o) / h0 * (double) N) - 1.;
    double b = floor ((hi[d] - o) / h0 * (double) N);
    il[d] = a < 0. ? 0 : a >= (double) N ? N - 1 : (long) a;
    ih[d] = b < 0. ? 0 : b >= (double) N ? N - 1 : (long) b;
  }
  for (int c = 0; c < 1 << D; c++) {
    long i[3] = { 0, 0, 0 };
    for (int d = 0; d < D; d++)
      i[d] = c >> d & 1 ? ih[d] : il[d];
    int q = owner_of_key (T, tree_morton_key (index_of (L, i))), dup = 0;
    for (int j = 0; j < n; j++)
      dup |= r[j] == q;
    if (!dup)
      r[n++] = q;
  }
#ifdef HM_REMESH_CHECK
  for (int q = 0; q < T->npe; q++) {   /* the walk agrees, every process */
    long root[3] = { 0, 0, 0 };
    int in = 0;
    for (int j = 0; j < n; j++)
      in |= r[j] == q;
    if (in != meets (q, T, 0, root, lo, hi)) {
      fprintf (stderr, "hmesh-mpi: the corners of a box and the walk "
               "differ for process %d\n", q);
      abort ();
    }
  }
#endif
  return n;
}

/* the box meets one of process rank's leaves */
static int box_meets_rank (const HmPart * P, int rank, const double * lo,
                           const double * hi)
{
  const TreePartition * T = tree_get_partition ();
  if (!T) {                            /* every leaf this process's */
    if (rank != P->rank)
      return 0;
    double h0 = tree_get_size ();
    for (int d = 0; d < D; d++) {
      double o = tree_get_origin (d);
      if (hi[d] < o || lo[d] > o + h0)
        return 0;
    }
    return 1;
  }
  int r[8], n = corner_owners (T, lo, hi, r);
  for (int j = 0; j < n; j++)
    if (r[j] == rank)
      return 1;
  return 0;
}

/* the peers whose leaves the box meets, bit i for peers[i]: every peer
   from one set of corners */
uint64_t hm_part_box_reach (const HmPart * P, int np, const int * peers,
                            const double * lo, const double * hi)
{
  const TreePartition * T = tree_get_partition ();
  if (!T)
    return 0;
  int r[8], n = corner_owners (T, lo, hi, r);
  uint64_t mask = 0;
  for (int j = 0; j < n; j++)
    if (r[j] != P->rank)
      for (int i = 0; i < np; i++)
        if (peers[i] == r[j])
          mask |= (uint64_t) 1 << i;
  return mask;
}

/* the peers whose leaves touch leaf q (its closed box), bit i for
   peers[i]: a walk for each peer, as the corners hold only for boxes
   narrower than the leaves they meet. memo (by leaf, UINT64_MAX unknown;
   may be NULL) keeps each leaf's answer for the call */
uint64_t hm_part_leaf_reach (const HmPart * P, int np, const int * peers,
                             uint32_t q, uint64_t * memo)
{
  const TreePartition * T = tree_get_partition ();
  if (!T || !np)
    return 0;
  if (memo && memo[q] != UINT64_MAX)
    return memo[q];
  Index p = tree_caches ()->leaves[q].p;
  double w = tree_get_size () / (double) (1L << p.level);
  double lo[3] = { 0, 0, 0 }, hi[3] = { 0, 0, 0 };
  long ijk[3];
  ijk_of (p, ijk);
  for (int d = 0; d < D; d++)
    lo[d] = tree_get_origin (d) + (double) ijk[d] * w, hi[d] = lo[d] + w;
  uint64_t mask = 0;
  for (int i = 0; i < np; i++) {
    long root[3] = { 0, 0, 0 };
    if (peers[i] != P->rank && meets (peers[i], T, 0, root, lo, hi))
      mask |= (uint64_t) 1 << i;
  }
  if (memo)
    memo[q] = mask;
  return mask;
}

/* a memo for hm_part_leaf_reach (), every leaf unknown */
uint64_t * hm_part_leaf_memo (void)
{
  size_t n = (size_t) tree_get_nleaves () + 1;
  uint64_t * memo = grab (n, sizeof (uint64_t));
  memset (memo, 0xff, n * sizeof (uint64_t));
  return memo;
}

int hm_part_box_meets (const HmPart * P, const double * lo,
                       const double * hi)
{
  return box_meets_rank (P, P->rank, lo, hi);
}

/* -------- global ids -------- */

static uint32_t hslot (const HmPart * P, uint64_t g)
{
  return (uint32_t) ((g * 0x9E3779B97F4A7C15ull) >> 32) & (P->hcap - 1);
}

void hm_part_hash_build (HmPart * P)
{
  Hmesh * M = P->M;
  uint32_t n = hm_count (M, 0);
  /* a power of 2, at least twice the points: 0 if it overflows */
  uint32_t cap = n > UINT32_MAX / 2 ? 0 : bits_ceil_pow2_u32 (2 * n);
  if (!cap) {
    fprintf (stderr, "hmesh-mpi: %u points, too many for the id map\n", n);
    abort ();
  }
  cap = cap < 16 ? 16 : cap;
  free (P->hkey), free (P->hval);
  P->hkey = grab (cap, sizeof (uint64_t));
  P->hval = grab (cap, sizeof (uint32_t));
  P->hcap = cap;
  memset (P->hkey, 0xff, cap * sizeof (uint64_t));
  const uint64_t * g = gids (P);
  hm_foreach (M, 0, v) {
    uint32_t a = hslot (P, g[v]);
    while (P->hkey[a] != UINT64_MAX)
      a = (a + 1) & (P->hcap - 1);
    P->hkey[a] = g[v], P->hval[a] = v;
  }
  P->hused = n;
}

uint32_t hm_part_local (const HmPart * P, uint64_t g)
{
  if (!P->hcap || g == UINT64_MAX)
    return HM_NONE;
  uint32_t a = hslot (P, g);
  while (P->hkey[a] != UINT64_MAX) {
    if (P->hkey[a] == g) {            /* the slot of g: its point still? */
      uint32_t v = P->hval[a];
      return hm_alive (P->M, 0, v) && gids (P)[v] == g ? v : HM_NONE;
    }
    a = (a + 1) & (P->hcap - 1);
  }
  return HM_NONE;
}

uint64_t hm_part_gid (const HmPart * P, uint32_t v)
{
  return gids (P)[v];
}

int hm_part_owner (const HmPart * P, int k, uint32_t s)
{
  return owners (P, k)[s];
}

uint32_t hm_part_owned (const HmPart * P, int k)
{
  return P->nowned[k];
}

uint32_t hm_part_cofaces (const HmPart * P, int k, uint32_t f)
{
  if (k < 0 || k >= P->M->dim)
    return 0;
  return cofaces (P, k)[f];
}

/* the cofaces of f held here: the length of its cycle at level k + 1 */
static uint32_t held_cofaces (const Hmesh * M, int k, uint32_t f)
{
  uint32_t h = hm_use (M, k, f), n = 0;
  if (h == HM_NONE)
    return 0;
  uint32_t g = h;
  do {
    n++;
    g = hm_half_twin (M, k + 1, g);
  } while (g != h);
  return n;
}

int hm_part_half_cut (const HmPart * P, int k, uint32_t h)
{
  if (k < 1 || k > P->M->dim)
    return 0;
  uint32_t f = hm_half_facet (P->M, k, h);
  return held_cofaces (P->M, k - 1, f) < cofaces (P, k - 1)[f];
}

/* -------- the partition -------- */

HmPart * hm_part_new (Hmesh * M)
{
  if (!M || !M->domain || !M->cell_size)
    return NULL;
  HmPart * P = grab (1, sizeof (HmPart));
  P->M = M;
  P->rank = tree_rank ();
  P->npe = tree_npe ();
  P->gid = hm_field_new (M, 0, "gid", 1, sizeof (uint64_t));
  for (int k = 0; k < HM_LEVELS; k++)
    P->owner[k] = P->nf[k] = -1;
  for (int k = 0; k <= M->dim; k++) {
    P->owner[k] = hm_field_new (M, k, "owner", 1, sizeof (int32_t));
    if (k < M->dim)
      P->nf[k] = hm_field_new (M, k, "cofaces", 1, sizeof (uint32_t));
  }
  uint64_t * g = gids (P);
  hm_foreach (M, 0, v)
    g[v] = v;                          /* r0 = 0: made alike everywhere */
  P->counter = P->rank == 0 ? hm_end (M, 0) : 0;
  for (int k = 0; k <= M->dim; k++)
    P->nowned[k] = hm_end (M, k);
  hm_part_hash_build (P);
  M->part = P;
  return P;
}

void hm_part_free (HmPart * P)
{
  if (!P)
    return;
  Hmesh * M = P->M;
  if (M->part == P)
    M->part = NULL;
  for (int k = 0; k <= M->dim; k++) {
    hm_field_free (M, P->owner[k]);
    if (P->nf[k] >= 0)
      hm_field_free (M, P->nf[k]);
  }
  hm_field_free (M, P->gid);
  free (P->hkey), free (P->hval), free (P->K);
  free (P);
}

/* owners by the min rule, from the points' */
static void set_owners (HmPart * P)
{
  Hmesh * M = P->M;
  int32_t * o0 = owners (P, 0);
  hm_foreach (M, 0, v) {
    double x[3];
    point_of (M, v, x);
    o0[v] = hm_part_point_owner (P, x);
  }
  for (int k = 1; k <= M->dim; k++) {
    int32_t * o = owners (P, k);
    o0 = owners (P, 0);
    hm_foreach (M, k, s) {
      int32_t r = INT32_MAX;
      for (int i = 0; i <= k; i++) {
        int32_t q = o0[hm_vertex (M, k, s, i)];
        r = q < r ? q : r;
      }
      o[s] = r;
    }
  }
}

static int compact_owned (HmPart * P);

/* the box of simplex s grown by half the largest cell at its points */
static int grown_box (const HmPart * P, int k, uint32_t s, double * lo,
                      double * hi)
{
  Hmesh * M = P->M;
  double hmax = 0.;
  for (int d = 0; d < D; d++)
    lo[d] = HUGE_VAL, hi[d] = -HUGE_VAL;
  for (int i = 0; i <= k; i++) {
    double x[3];
    point_of (M, hm_vertex (M, k, s, i), x);
    double h = hm_tree_cell_size (M, x);
    if (h <= 0.)
      return -1;
    hmax = fmax (hmax, h);
    for (int d = 0; d < D; d++)
      lo[d] = fmin (lo[d], x[d]), hi[d] = fmax (hi[d], x[d]);
  }
  for (int d = 0; d < D; d++)
    lo[d] -= 0.5 * hmax, hi[d] += 0.5 * hmax;
  return 0;
}

/* s in A_r: owned, or its box grown by half the largest cell meets one of
   r's leaves; *far counts owned ones with a point in no leaf here */
static int reached (HmPart * P, int k, uint32_t s, int * far)
{
  int own = owners (P, k)[s] == P->rank;
  double lo[3], hi[3];
  if (grown_box (P, k, s, lo, hi)) {   /* a point in no leaf here */
    *far += own;
    return own;
  }
  return own || hm_part_box_meets (P, lo, hi);
}

int hm_part_distribute (HmPart * P)
{
  Hmesh * M = P->M;
  int m = M->dim, far = 0;
  set_owners (P);
  /* the cofaces in the whole mesh */
  for (int k = 0; k < m; k++) {
    uint32_t * nf = cofaces (P, k);
    hm_foreach (M, k, f)
      nf[f] = held_cofaces (M, k, f);
  }
  /* A_r, then its closure */
  char * held[HM_LEVELS] = { NULL };
  for (int k = 0; k <= m; k++) {
    held[k] = grab (hm_end (M, k), 1);
    hm_foreach (M, k, s)
      held[k][s] = (char) reached (P, k, s, &far);
  }
  for (int k = m; k >= 1; k--)
    hm_foreach (M, k, s)
      if (held[k][s])
        for (int i = 0; i <= k; i++)
          held[k - 1][hm_half_facet (M, k, hm_half (k, s, i))] = 1;
  /* the rest removed, the top first */
  int bad = 0;
  for (int k = m; k >= 0; k--)
    hm_foreach (M, k, s)
      if (!held[k][s] && hm_remove (M, k, s))
        bad++;
  for (int k = 0; k <= m; k++)
    free (held[k]);
  if (compact_owned (P))
    bad++;
  save_K (P);
  if (bad)
    fprintf (stderr, "hmesh-mpi: %d removals or compactions refused\n",
             bad);
  return far || bad ? -1 : 0;
}

/* the orders without the tree's cache: a simplex by the smallest of its
   points' keys (hm_simplex_keys ()), sorted, then owned first */
static void orders_by_keys (HmPart * P, uint32_t ** order)
{
  Hmesh * M = P->M;
  int m = M->dim;
  uint32_t cap = 1;
  for (int k = 0; k <= m; k++)
    cap = hm_count (M, k) > cap ? hm_count (M, k) : cap;
  uint64_t * pkey = grab (hm_end (M, 0), sizeof (uint64_t));
  hm_foreach (M, 0, v) {
    double x[3];
    point_of (M, v, x);
    pkey[v] = hm_morton_key (x, M->origin, M->size);
  }
  uint64_t * key = grab (cap, sizeof (uint64_t));
  uint32_t * by = grab (cap, sizeof (uint32_t));
  void * scratch = grab (hm_sort_scratch (cap), 1);
  for (int k = 0; k <= m; k++) {
    uint32_t nk = hm_simplex_keys (M, k, pkey, key, by);
    hm_sort_keys (key, by, nk, 0, D * HM_MORTON_BITS, scratch);
    const int32_t * o = owners (P, k);
    uint32_t n = 0;
    for (uint32_t a = 0; a < nk; a++)
      if (o[by[a]] == P->rank)
        order[k][n++] = by[a];
    P->nowned[k] = n;
    for (uint32_t a = 0; a < nk; a++)
      if (o[by[a]] != P->rank)
        order[k][n++] = by[a];
  }
  free (pkey), free (key), free (by), free (scratch);
}

/* the orders from the tree's cache, by a counting sort: a point's rank
   is its place in the cache's order (along the curve to the finest
   cells), a simplex goes to the bucket of its point of lowest rank. The
   owners grow along the curve, so the owned points are the ranks [a, b),
   and a simplex is owned if that point is: the buckets taken a ... b - 1,
   then 0 ... a - 1, then b ... n - 1 give the owned simplices first, then
   the ghosts below and above, each along the curve; the scatter in the
   order of the ids keeps it in a bucket. -1 if the owned points are not
   one run, or the cache misses points (a bug) */
static int orders_by_ranks (HmPart * P, const HmTreeCache * C,
                            uint32_t ** order)
{
  Hmesh * M = P->M;
  int m = M->dim;
  const int32_t * o0 = owners (P, 0);
  uint32_t n0 = C->n, a0 = n0, b0 = 0, nown = 0;
  for (uint32_t r = 0; r < n0; r++)
    if (o0[C->order[r]] == P->rank)
      a0 = r < a0 ? r : a0, b0 = r + 1, nown++;
  if (!nown)
    a0 = b0 = 0;
  if (b0 - a0 != nown || n0 != hm_count (M, 0))
    return -1;
  /* a rank's bucket: the owned run first, then those below, then above */
#define BUCKET(r) ((r) < a0 ? nown + (r) : (r) < b0 ? (r) - a0 : (r))
  uint32_t * rank = grab (hm_end (M, 0), sizeof (uint32_t));
  for (uint32_t r = 0; r < n0; r++) {
    rank[C->order[r]] = r;
    order[0][BUCKET (r)] = C->order[r];
  }
  P->nowned[0] = nown;
  uint32_t cap = 1;
  for (int k = 1; k <= m; k++)
    cap = hm_count (M, k) > cap ? hm_count (M, k) : cap;
  uint32_t * start = grab ((size_t) n0 + 1, sizeof (uint32_t));
  uint32_t * bucket = grab (cap, sizeof (uint32_t));
  for (int k = 1; k <= m; k++) {
    memset (start, 0, ((size_t) n0 + 1) * sizeof (uint32_t));
    uint32_t t = 0;
    hm_foreach (M, k, s) {
      uint32_t r = rank[hm_vertex (M, k, s, 0)];
      for (int i = 1; i <= k; i++) {
        uint32_t q = rank[hm_vertex (M, k, s, i)];
        r = q < r ? q : r;
      }
      bucket[t] = BUCKET (r);
      start[bucket[t++] + 1]++;
    }
    for (uint32_t p = 0; p < n0; p++)      /* each bucket's first place */
      start[p + 1] += start[p];
    P->nowned[k] = start[nown];
    t = 0;
    hm_foreach (M, k, s)
      order[k][start[bucket[t++]]++] = s;
  }
#undef BUCKET
  free (rank), free (start), free (bucket);
  return 0;
}

/* every level renumbered along the curve and owned first (S6): from the
   tree's cache by ranks, else by keys; the cache kept up to date
   through the compaction; the map made again */
static int compact_owned (HmPart * P)
{
  Hmesh * M = P->M;
  int m = M->dim, bad = 0;
  uint32_t * order[HM_LEVELS] = { NULL };
  for (int k = 0; k <= m; k++)
    order[k] = grab (hm_count (M, k), sizeof (uint32_t));
  /* sorted again here if the points changed, as the next step would */
  const HmTreeCache * C = hm_tree_cache (M);
  if (!C || orders_by_ranks (P, C, order)) {
    if (C) {
      fprintf (stderr, "hmesh-mpi: the owned points not one run of the "
               "curve\n");
      bad++;
    }
    orders_by_keys (P, order);
  }
  if (hm_tree_compact_order (M, order, NULL))
    bad++;
  for (int k = 0; k <= m; k++)
    free (order[k]);
  hm_part_hash_build (P);
  return bad;
}


/* -------- stage 2: a step -------- */

typedef HmBuf Buf;                 /* hmesh-mpi-impl.h */

static void put (Buf * b, const void * x, size_t n)
{
  if (b->n + n > b->cap) {
    /* a power of 2, 4096 at least: 0 if it overflows */
    size_t cap = (size_t) bits_ceil_pow2_u64 ((uint64_t) (b->n + n));
    cap = cap && cap < 4096 ? 4096 : cap;
    unsigned char * q = cap ? realloc (b->p, cap) : NULL;
    if (!q) {
      fprintf (stderr, "hmesh-mpi: out of memory\n");
      abort ();
    }
    b->p = q, b->cap = cap;
  }
  memcpy (b->p + b->n, x, n);
  b->n += n;
}

static void get (Buf * b, void * x, size_t n)
{
  memcpy (x, b->p + b->at, n);
  b->at += n;
}

/* the peers: the processes this one exchanges with (libb-amr's plan) */
static int peers_of (const int ** peers)
{
#ifdef _MPI
  const TreeMpiPlan * plan = tree_mpi_plan ();
  if (plan) {
    *peers = plan->peers;
    return plan->npeers;
  }
#endif
  *peers = NULL;
  return 0;
}

/* send[i] to peers[i], recv[i] from it: sizes first, then the bytes */
static void exchange (int np, const int * peers, Buf * send, Buf * recv,
                      int tag)
{
#ifdef _MPI
  uint64_t * ns = grab ((size_t) np + 1, sizeof (uint64_t));
  uint64_t * nr = grab ((size_t) np + 1, sizeof (uint64_t));
  MPI_Request * rq = grab (2 * (size_t) np + 1, sizeof (MPI_Request));
  for (int i = 0; i < np; i++) {
    ns[i] = send[i].n;
    MPI_Irecv (&nr[i], 8, MPI_BYTE, peers[i], tag, MPI_COMM_WORLD, &rq[i]);
    MPI_Isend (&ns[i], 8, MPI_BYTE, peers[i], tag, MPI_COMM_WORLD,
               &rq[np + i]);
  }
  MPI_Waitall (2 * np, rq, MPI_STATUSES_IGNORE);
  int nq = 0;
  for (int i = 0; i < np; i++) {
    recv[i].n = recv[i].cap = nr[i], recv[i].at = 0;
    recv[i].p = grab (nr[i] + 1, 1);
    if (nr[i])
      MPI_Irecv (recv[i].p, (int) nr[i], MPI_BYTE, peers[i], tag + 1,
                 MPI_COMM_WORLD, &rq[nq++]);
    if (ns[i])
      MPI_Isend (send[i].p, (int) ns[i], MPI_BYTE, peers[i], tag + 1,
                 MPI_COMM_WORLD, &rq[nq++]);
  }
  MPI_Waitall (nq, rq, MPI_STATUSES_IGNORE);
  free (ns), free (nr), free (rq);
#else
  (void) peers, (void) send, (void) recv, (void) tag, (void) np;
#endif
}

static int reduce_min (int x)
{
#ifdef _MPI
  int y = x;
  MPI_Allreduce (&x, &y, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  return y;
#else
  return x;
#endif
}

static long reduce_sum (long x)
{
#ifdef _MPI
  long y = x;
  MPI_Allreduce (&x, &y, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  return y;
#else
  return x;
#endif
}

/* the user's fields on level k: every field but the partition's */
static int is_ours (const HmPart * P, int f)
{
  if (f == P->gid)
    return 1;
  for (int k = 0; k < HM_LEVELS; k++)
    if (f == P->owner[k] || f == P->nf[k])
      return 1;
  return 0;
}

static size_t field_bytes (const HmPart * P, int k)
{
  const Hmesh * M = P->M;
  size_t n = 0;
  for (int f = 0; f < M->nfield; f++)
    if (M->field[f].level == k && !is_ours (P, f))
      n += M->field[f].esize * (size_t) M->field[f].ncomp;
  return n;
}

static void put_fields (const HmPart * P, int k, uint32_t s, Buf * b)
{
  const Hmesh * M = P->M;
  for (int f = 0; f < M->nfield; f++)
    if (M->field[f].level == k && !is_ours (P, f))
      for (int c = 0; c < M->field[f].ncomp; c++)
        put (b, (char *) M->field[f].data[c] + s * M->field[f].esize,
             M->field[f].esize);
}

static void get_fields (const HmPart * P, int k, uint32_t s, Buf * b)
{
  const Hmesh * M = P->M;
  for (int f = 0; f < M->nfield; f++)
    if (M->field[f].level == k && !is_ours (P, f))
      for (int c = 0; c < M->field[f].ncomp; c++)
        get (b, (char *) M->field[f].data[c] + s * M->field[f].esize,
             M->field[f].esize);
}

/* -------- entries: a simplex as its points' global ids -------- */

/* k, the global ids in the stored order, the position (a point), n_f
   (below the top), the fields */
static void put_entry (const HmPart * P, Buf * b, int k, uint32_t s)
{
  Hmesh * M = P->M;
  put (b, &k, sizeof (int));
  for (int j = 0; j <= k; j++)
    put (b, &gids (P)[hm_vertex (M, k, s, j)], sizeof (uint64_t));
  if (k == 0) {
    for (int d = 0; d < D; d++)
      put (b, &M->x[d][s], sizeof (double));
    put (b, &M->colour[s], 1);
  }
  if (k < M->dim)
    put (b, &cofaces (P, k)[s], sizeof (uint32_t));
  put_fields (P, k, s, b);
}

static size_t entry_bytes (const HmPart * P, int k)
{
  return sizeof (int) + (size_t) (k + 1) * sizeof (uint64_t) +
    (k == 0 ? D * sizeof (double) + 1 : 0) +
    (k < P->M->dim ? sizeof (uint32_t) : 0) + field_bytes (P, k);
}

/* s and every face of it */
static void put_closure (const HmPart * P, Buf * b, int k, uint32_t s)
{
  Hmesh * M = P->M;
  put_entry (P, b, k, s);
  if (k == 0)
    return;
  uint32_t v[HM_LEVELS];
  for (int j = 0; j <= k; j++)
    v[j] = hm_vertex (M, k, s, j);
  /* every face: the subsets of the points, by bit masks */
  for (unsigned mask = 1; mask < (1u << (k + 1)) - 1; mask++) {
    uint32_t u[HM_LEVELS];
    int n = 0;
    for (int j = 0; j <= k; j++)
      if (mask >> j & 1)
        u[n++] = v[j];
    uint32_t f = n == 1 ? u[0] : hm_find (M, n - 1, u);
    if (f != HM_NONE)
      put_entry (P, b, n - 1, f);
  }
}

/* the point of global id g, at x: there already (moved to x), or added
   with g */
uint32_t hm_part_point_add (HmPart * P, uint64_t g, const double * x)
{
  Hmesh * M = P->M;
  uint32_t s = hm_part_local (P, g);
  if (s != HM_NONE && hm_alive (M, 0, s) && gids (P)[s] == g) {
    for (int d = 0; d < D; d++)
      M->x[d][s] = x[d];
    return s;
  }
  s = hm_vertex_add (M, x);
  if (s == HM_NONE)
    return HM_NONE;
  gids (P)[s] = g;
  hm_part_hash_put (P, s);
  return s;
}

void hm_part_hash_put (HmPart * P, uint32_t s)
{
  uint64_t g = gids (P)[s];
  if (2 * (P->hused + 1) > P->hcap) {  /* the stale slots counted */
    hm_part_hash_build (P);
    return;
  }
  uint32_t h = hslot (P, g);
  while (P->hkey[h] != UINT64_MAX && P->hkey[h] != g)
    h = (h + 1) & (P->hcap - 1);
  P->hused += P->hkey[h] == UINT64_MAX;
  P->hkey[h] = g, P->hval[h] = s;
}

/* every entry of the buffers, a level at a time (faces before cofaces,
   in the sender's orientation); seen[k] the local ids met. The number of
   entries that could not be placed */
static int insert_entries (HmPart * P, int nb, Buf * recv, Ids * seen)
{
  Hmesh * M = P->M;
  int m = M->dim, bad = 0;
  M->no_edge_check = 1;              /* edges stretched by a move */
  for (int k = 0; k <= m; k++)
    for (int i = 0; i < nb; i++) {
      Buf * b = &recv[i];
      b->at = 0;
      while (b->at < b->n) {
        int kk;
        get (b, &kk, sizeof (int));
        if (kk != k) {
          b->at += entry_bytes (P, kk) - sizeof (int);
          continue;
        }
        uint64_t g[HM_LEVELS];
        uint32_t v[HM_LEVELS], s, nf = 0;
        for (int j = 0; j <= k; j++)
          get (b, &g[j], sizeof (uint64_t));
        if (k == 0) {
          double x[3] = { 0, 0, 0 };
          for (int d = 0; d < D; d++)
            get (b, &x[d], sizeof (double));
          s = hm_part_point_add (P, g[0], x);
          if (s == HM_NONE) {
            bad++;
            b->at += entry_bytes (P, 0) - sizeof (int) -
              sizeof (uint64_t) - D * sizeof (double);
            continue;
          }
          get (b, &M->colour[s], 1);
        }
        else {
          int ok = 1;
          for (int j = 0; j <= k; j++)
            ok &= (v[j] = hm_part_local (P, g[j])) != HM_NONE;
          s = ok ? hm_find (M, k, v) : HM_NONE;
          if (ok && s == HM_NONE)
            s = hm_add (M, k, v);
          if (s == HM_NONE) {
            bad++;
            b->at += entry_bytes (P, k) - sizeof (int) -
              (size_t) (k + 1) * sizeof (uint64_t);
            continue;
          }
        }
        if (k < m) {
          get (b, &nf, sizeof (uint32_t));
          cofaces (P, k)[s] = nf;
        }
        get_fields (P, k, s, b);
        if (seen)
          ids_push (&seen[k], s);
      }
    }
  M->no_edge_check = 0;
  hm_touch (M);
  return bad;
}

/* S5 and S6: the refresh. Who must hold each simplex: for each top, the
   peers whose leaves its grown box meets (its corners' owners) or that
   own it, closed under faces from the top down (a face is held where a
   coface top is: the closure of the tops reached is A_r's); each owner sends what it owns; the receivers add,
   and drop what they neither own nor were sent; owned first again */
static int refresh (HmPart * P)
{
  Hmesh * M = P->M;
  int m = M->dim, bad = 0;
  const int * peers;
  int np = peers_of (&peers);
  if (np > 64) {
    fprintf (stderr, "hmesh-mpi: more than 64 peers\n");
    return 1;
  }
  uint64_t * mask[HM_LEVELS] = { NULL };
  for (int k = m; k >= 0; k--)
    mask[k] = grab (hm_end (M, k), sizeof (uint64_t));
  for (int k = m; k >= 0 && np; k--) {   /* the maximal simplices' masks
                                         (the tops, and a simplex with no
                                         coface held, as a lone point):
                                         their closure is every held set
                                         (doc/remesh.tex, "masks from the
                                         tops") */
    const int32_t * o = owners (P, k);
    hm_foreach (M, k, s) {
      if (k < m && hm_use (M, k, s) != HM_NONE)
        continue;                     /* a face of a held coface */
      double lo[3], hi[3];
      uint64_t b = grown_box (P, k, s, lo, hi) == 0 ?
        hm_part_box_reach (P, np, peers, lo, hi) : 0;
      for (int i = 0; i < np; i++)    /* the owner's: a box not made */
        if (o[s] == peers[i])
          b |= (uint64_t) 1 << i;
      mask[k][s] = b;
    }
  }
  for (int k = m; k >= 1; k--)
    hm_foreach (M, k, s)
      for (int i = 0; i <= k; i++)
        mask[k - 1][hm_half_facet (M, k, hm_half (k, s, i))] |= mask[k][s];
  Buf * send = grab ((size_t) np + 1, sizeof (Buf));
  Buf * recv = grab ((size_t) np + 1, sizeof (Buf));
  for (int k = 0; k <= m; k++) {
    const int32_t * o = owners (P, k);
    hm_foreach (M, k, s) {
      if (o[s] != P->rank)
        continue;
      if (k < m)
        cofaces (P, k)[s] = held_cofaces (M, k, s);   /* holds its star */
      for (int i = 0; i < np; i++)
        if (mask[k][s] >> i & 1)
          put_entry (P, &send[i], k, s);
    }
  }
  for (int k = 0; k <= m; k++)
    free (mask[k]);
  exchange (np, peers, send, recv, 300);
  Ids seen[HM_LEVELS];
  memset (seen, 0, sizeof (seen));
  bad += insert_entries (P, np, recv, seen);
  for (int i = 0; i < np; i++)
    free (send[i].p), free (recv[i].p);
  free (send), free (recv);
  set_owners (P);
  for (int k = m; k >= 0; k--) {
    char * keep = grab (hm_end (M, k), 1);
    for (uint32_t a = 0; a < seen[k].n; a++)
      keep[seen[k].v[a]] = 1;
    const int32_t * o = owners (P, k);
    hm_foreach (M, k, s)
      if (o[s] != P->rank && !keep[s] && hm_remove (M, k, s))
        bad++;
    free (keep);
    free (seen[k].v);
  }
  bad += compact_owned (P);
  return bad;
}

/* -------- stage 3: the tree changed -------- */

/* the partition's first keys, as at the last refresh */
static void save_K (HmPart * P)
{
  const TreePartition * T = tree_get_partition ();
  free (P->K);
  P->K = NULL;
  if (!T)
    return;
  P->K = grab ((size_t) T->npe + 1, sizeof (uint64_t));
  memcpy (P->K, T->key_first, ((size_t) T->npe + 1) * sizeof (uint64_t));
}

static int K_changed (const HmPart * P)
{
  const TreePartition * T = tree_get_partition ();
  if (!T || !P->K)
    return T != NULL || P->K != NULL;
  return memcmp (P->K, T->key_first, ((size_t) T->npe + 1) *
                 sizeof (uint64_t)) != 0;
}

/* the owner of x under the saved keys */
static int old_owner (const HmPart * P, const double * x)
{
  if (!P->K)
    return P->rank;
  return key_owner (P->K, P->npe, point_key (x));
}

/* buffers to any process: counts by MPI_Alltoall, then point to point
   where there is something; send and recv have npe entries */
static void exchange_all (HmPart * P, Buf * send, Buf * recv, int tag)
{
#ifdef _MPI
  int npe = P->npe;
  long long * ns = grab ((size_t) npe, sizeof (long long));
  long long * nr = grab ((size_t) npe, sizeof (long long));
  for (int r = 0; r < npe; r++)
    ns[r] = (long long) send[r].n;
  MPI_Alltoall (ns, 1, MPI_LONG_LONG, nr, 1, MPI_LONG_LONG,
                MPI_COMM_WORLD);
  MPI_Request * rq = grab (2 * (size_t) npe, sizeof (MPI_Request));
  int nq = 0;
  for (int r = 0; r < npe; r++) {
    recv[r].n = recv[r].cap = (size_t) nr[r], recv[r].at = 0;
    recv[r].p = grab ((size_t) nr[r] + 1, 1);
    if (r == P->rank) {
      if (send[r].n)
        memcpy (recv[r].p, send[r].p, send[r].n);
      continue;
    }
    if (nr[r])
      MPI_Irecv (recv[r].p, (int) nr[r], MPI_BYTE, r, tag, MPI_COMM_WORLD,
                 &rq[nq++]);
    if (ns[r])
      MPI_Isend (send[r].p, (int) ns[r], MPI_BYTE, r, tag, MPI_COMM_WORLD,
                 &rq[nq++]);
  }
  MPI_Waitall (nq, rq, MPI_STATUSES_IGNORE);
  free (ns), free (nr), free (rq);
#else
  recv[0] = send[0];
  send[0].p = NULL;
  (void) tag;
#endif
}

/* the ranks whose interval of the first keys K2 meets [a, b), in order,
   into list; their number. A run of consecutive ranks (doc, proposition
   "R2's pairs from the keys"), found from the owner of a */
static int meeting (const uint64_t * K2, int npe, uint64_t a, uint64_t b,
                    int * list)
{
  int n = 0;
  if (a >= b)
    return 0;
  for (int r = key_owner (K2, npe, a); r < npe && K2[r] < b; r++) {
    uint64_t lo = K2[r] > a ? K2[r] : a, hi = K2[r + 1] < b ? K2[r + 1] : b;
    if (lo < hi)
      list[n++] = r;
  }
  return n;
}

/* R2's exchange, from the first keys before (K) and after (K2): this
   process receives only from the ranks whose old interval meets its new
   one, and sends only to those whose new interval meets its old one
   (doc, proposition "R2's pairs from the keys"); the sizes first, then
   the bytes, point to point, as exchange (). send[r], recv[r] by rank.
   The number of buffers for a rank outside these (a bug: not sent) */
static int exchange_pairs (HmPart * P, const uint64_t * K,
                           const uint64_t * K2, Buf * send, Buf * recv,
                           int tag)
{
  int npe = P->npe, me = P->rank, bad = 0;
  int * from = grab ((size_t) npe, sizeof (int));
  int * to = grab ((size_t) npe, sizeof (int));
  int nfrom = meeting (K, npe, K2[me], K2[me + 1], from);
  int nto = meeting (K2, npe, K[me], K[me + 1], to);
  for (int r = 0, i = 0; r < npe; r++) {
    while (i < nto && to[i] < r)
      i++;
    if (r != me && send[r].n && !(i < nto && to[i] == r))
      bad++;
  }
  for (int r = 0; r < npe; r++)
    memset (&recv[r], 0, sizeof (Buf));
  if (send[me].n) {
    recv[me].p = grab (send[me].n, 1);
    memcpy (recv[me].p, send[me].p, send[me].n);
    recv[me].n = recv[me].cap = send[me].n;
  }
#ifdef _MPI
  uint64_t * ns = grab ((size_t) nto + 1, sizeof (uint64_t));
  uint64_t * nr = grab ((size_t) nfrom + 1, sizeof (uint64_t));
  MPI_Request * rq = grab ((size_t) (nto + nfrom) + 1, sizeof (MPI_Request));
  int nq = 0;
  for (int i = 0; i < nfrom; i++)
    if (from[i] != me)
      MPI_Irecv (&nr[i], 8, MPI_BYTE, from[i], tag, MPI_COMM_WORLD,
                 &rq[nq++]);
  for (int i = 0; i < nto; i++)
    if (to[i] != me) {
      ns[i] = send[to[i]].n;
      MPI_Isend (&ns[i], 8, MPI_BYTE, to[i], tag, MPI_COMM_WORLD,
                 &rq[nq++]);
    }
  MPI_Waitall (nq, rq, MPI_STATUSES_IGNORE);
  nq = 0;
  for (int i = 0; i < nfrom; i++) {
    int r = from[i];
    if (r == me || !nr[i])
      continue;
    recv[r].n = recv[r].cap = nr[i];
    recv[r].p = grab (nr[i], 1);
    MPI_Irecv (recv[r].p, (int) nr[i], MPI_BYTE, r, tag + 1, MPI_COMM_WORLD,
               &rq[nq++]);
  }
  for (int i = 0; i < nto; i++)
    if (to[i] != me && ns[i])
      MPI_Isend (send[to[i]].p, (int) ns[i], MPI_BYTE, to[i], tag + 1,
                 MPI_COMM_WORLD, &rq[nq++]);
  MPI_Waitall (nq, rq, MPI_STATUSES_IGNORE);
  free (ns), free (nr), free (rq);
#else
  (void) tag, (void) nfrom;            /* one process: nothing comes */
#endif
  free (from), free (to);
  return bad;
}

int hm_part_tree_changed (HmPart * P)
{
  Hmesh * M = P->M;
  int m = M->dim, bad = 0;
  if (K_changed (P)) {
    /* R1: the old owners of the points, then the new ones */
    int32_t * was = grab (hm_end (M, 0), sizeof (int32_t));
    hm_foreach (M, 0, v) {
      double x[3];
      point_of (M, v, x);
      was[v] = old_owner (P, x);
    }
    set_owners (P);
    /* R2: each simplex, with its closure, from the old owner of its
       carrier (its first point owned by the new owner) to the new owner */
    int npe = P->npe;
    Buf * send = grab ((size_t) npe, sizeof (Buf));
    Buf * recv = grab ((size_t) npe, sizeof (Buf));
    const int32_t * o0 = owners (P, 0);
    for (int k = 0; k <= m; k++) {
      const int32_t * o = owners (P, k);
      hm_foreach (M, k, s) {
        int q = o[s];
        if (q == P->rank)
          continue;
        int j = 0;
        while (j < k && o0[hm_vertex (M, k, s, j)] != q)
          j++;
        if (was[hm_vertex (M, k, s, j)] == P->rank)
          put_closure (P, &send[q], k, s);
      }
    }
    free (was);
    /* along the tree's pairs, from the saved and the new first keys;
       to all only if no partition was saved (none at the last refresh) */
    const TreePartition * T = tree_get_partition ();
    if (P->K && T)
      bad += exchange_pairs (P, P->K, T->key_first, send, recv, 400);
    else
      exchange_all (P, send, recv, 400);
    bad += insert_entries (P, npe, recv, NULL);
    for (int r = 0; r < npe; r++) {
      free (send[r].p), free (recv[r].p);
      memset (&send[r], 0, sizeof (Buf)), memset (&recv[r], 0, sizeof (Buf));
    }
    free (send), free (recv);
    set_owners (P);
    /* R3: each maximal simplex owned here, with its closure, to the new
       peers its grown box reaches: then every owner holds its stars */
    const int * peers;
    int np = peers_of (&peers);
    send = grab ((size_t) np + 1, sizeof (Buf));
    recv = grab ((size_t) np + 1, sizeof (Buf));
    for (int k = 0; k <= m; k++) {
      const int32_t * o = owners (P, k);
      hm_foreach (M, k, s) {
        if (o[s] != P->rank || (k < m && hm_use (M, k, s) != HM_NONE))
          continue;
        double lo[3], hi[3];
        if (grown_box (P, k, s, lo, hi))
          continue;
        for (int i = 0; i < np; i++)
          if (box_meets_rank (P, peers[i], lo, hi))
            put_closure (P, &send[i], k, s);
      }
    }
    exchange (np, peers, send, recv, 500);
    bad += insert_entries (P, np, recv, NULL);
    for (int i = 0; i < np; i++)
      free (send[i].p), free (recv[i].p);
    free (send), free (recv);
    set_owners (P);
  }
  /* R4, or the refresh after an adaptation (K kept) */
  bad += refresh (P);
  save_K (P);
  return reduce_sum (bad) ? -3 : 0;
}

int hm_part_advect (HmPart * P, face_vector uf, scalar c, double dt,
                    face_vector uf_prev, double dt_prev)
{
  Hmesh * M = P->M;
  int m = M->dim;
  const int * peers;
  int np = peers_of (&peers);
  if (np > 64) {
    fprintf (stderr, "hmesh-mpi: more than 64 peers\n");
    return -2;
  }

  /* S1: the owned points' displacements; all move, or none */
  uint32_t end0 = hm_end (M, 0);
  char * which = grab (end0, 1);
  const int32_t * o0 = owners (P, 0);
  hm_foreach (M, 0, v)
    which[v] = o0[v] == P->rank;
  HmAdvect * A = hm_advect_begin (M, uf, dt, uf_prev, dt_prev, which);
  int st = reduce_min (hm_advect_status (A));
  if (st) {
    hm_advect_free (A);
    free (which);
    return st;
  }
  /* S2's lists, from the leaves before the move */
  const HmTreeCache * TC = hm_tree_cache (M);
  Buf * sendlist = grab ((size_t) np + 1, sizeof (Buf));
  uint64_t * memo = np ? hm_part_leaf_memo () : NULL;
  hm_foreach (M, 0, v) {
    if (!which[v] || !np)
      continue;
    uint64_t to = hm_part_leaf_reach (P, np, peers, TC->leaf_of[v], memo);
    for (int i = 0; i < np; i++)
      if (to >> i & 1)
        put (&sendlist[i], &v, sizeof (uint32_t));
  }
  free (memo);
  HmVofMark * K = c < 0 ? NULL : hm_vof_mark (M);
  hm_advect_move (A);

  /* S2: the new positions to the peers, exact */
  Buf * send = grab ((size_t) np + 1, sizeof (Buf));
  Buf * recv = grab ((size_t) np + 1, sizeof (Buf));
  for (int i = 0; i < np; i++) {
    for (size_t a = 0; a < sendlist[i].n; a += sizeof (uint32_t)) {
      uint32_t v;
      memcpy (&v, sendlist[i].p + a, sizeof (v));
      uint64_t g = gids (P)[v];
      put (&send[i], &g, sizeof (g));
      for (int d = 0; d < D; d++)
        put (&send[i], &M->x[d][v], sizeof (double));
    }
    free (sendlist[i].p);
  }
  free (sendlist);
  exchange (np, peers, send, recv, 100);
  for (int i = 0; i < np; i++) {
    while (recv[i].at < recv[i].n) {
      uint64_t g;
      double x[3];
      get (&recv[i], &g, sizeof (g));
      for (int d = 0; d < D; d++)
        get (&recv[i], &x[d], sizeof (double));
      uint32_t v = hm_part_local (P, g);
      if (v != HM_NONE)
        for (int d = 0; d < D; d++)
          M->x[d][v] = x[d];
    }
    free (send[i].p), free (recv[i].p);
    memset (&send[i], 0, sizeof (Buf)), memset (&recv[i], 0, sizeof (Buf));
  }
  hm_touch (M);
  free (which);

  /* S3: owners by the min rule, the old ones kept for S4 */
  int32_t * old[HM_LEVELS] = { NULL };
  for (int k = 0; k <= m; k++) {
    old[k] = grab (hm_end (M, k), sizeof (int32_t));
    memcpy (old[k], owners (P, k), hm_end (M, k) * sizeof (int32_t));
  }
  set_owners (P);

  /* S4: the fields of the simplices changing hands, to their new owners
     (who hold them already) */
  int bad = 0;
  for (int k = 0; k <= m; k++) {
    const int32_t * o = owners (P, k);
    hm_foreach (M, k, s) {
      if (old[k][s] != P->rank || o[s] == P->rank)
        continue;
      int i = 0;
      while (i < np && peers[i] != o[s])
        i++;
      if (i == np) {
        bad++;
        continue;
      }
      put (&send[i], &k, sizeof (int));
      for (int j = 0; j <= k; j++) {
        uint64_t g = gids (P)[hm_vertex (M, k, s, j)];
        put (&send[i], &g, sizeof (g));
      }
      put_fields (P, k, s, &send[i]);
    }
  }
  for (int k = 0; k <= m; k++)
    free (old[k]);
  exchange (np, peers, send, recv, 200);
  for (int i = 0; i < np; i++) {
    while (recv[i].at < recv[i].n) {
      int k;
      uint32_t v[HM_LEVELS];
      get (&recv[i], &k, sizeof (int));
      int ok = 1;
      for (int j = 0; j <= k; j++) {
        uint64_t g;
        get (&recv[i], &g, sizeof (g));
        v[j] = hm_part_local (P, g);
        ok &= v[j] != HM_NONE;
      }
      uint32_t s = ok ? hm_find (M, k, v) : HM_NONE;
      if (s == HM_NONE) {
        bad++;
        break;                         /* the rest cannot be read */
      }
      get_fields (P, k, s, &recv[i]);
    }
    free (send[i].p), free (recv[i].p);
    memset (&send[i], 0, sizeof (Buf)), memset (&recv[i], 0, sizeof (Buf));
  }

  free (send), free (recv);

  /* S5 and S6: the refresh, owned first; then c from the mesh as it is
     now */
  bad += refresh (P);
  save_K (P);
  if (K)
    hm_vof_update (M, K, c);
  hm_advect_free (A);
  long own_long = 0;
  if (m >= 1) {
    const int32_t * o = owners (P, 1);
    hm_foreach (M, 1, e) {
      if (o[e] != P->rank)
        continue;
      double a[3], b[3];
      point_of (M, hm_vertex (M, 1, e, 0), a);
      point_of (M, hm_vertex (M, 1, e, 1), b);
      own_long += !hm_edge_fits (M, a, b);
    }
  }
  if (reduce_sum (bad)) {
    if (bad)
      fprintf (stderr, "hmesh-mpi: rank %d: %d messages not applied\n",
               P->rank, bad);
    return -3;
  }
  return (int) reduce_sum (own_long);
}

/* -------- for hmesh-remesh.c: the rounds on a partitioned mesh -------- */

void hm_part_put (HmBuf * b, const void * x, size_t n)
{
  put (b, x, n);
}

void hm_part_get (HmBuf * b, void * x, size_t n)
{
  get (b, x, n);
}

int hm_part_peers (const int ** peers)
{
  return peers_of (peers);
}

void hm_part_exchange (int np, const int * peers, HmBuf * send,
                       HmBuf * recv, int tag)
{
  exchange (np, peers, send, recv, tag);
}

long hm_part_reduce_sum (long x)
{
  return reduce_sum (x);
}

long hm_part_reduce_max (long x)
{
#ifdef _MPI
  long y = x;
  MPI_Allreduce (&x, &y, 1, MPI_LONG, MPI_MAX, MPI_COMM_WORLD);
  return y;
#else
  return x;
#endif
}

/* a sum of doubles over the processes: its last bits may depend on
   their number (for reports, not for the mesh) */
double hm_part_reduce_sum_double (double x)
{
#ifdef _MPI
  double y = x;
  MPI_Allreduce (&x, &y, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return y;
#else
  return x;
#endif
}

void hm_part_set_owners (HmPart * P)
{
  set_owners (P);
}

void hm_part_put_closure (const HmPart * P, HmBuf * b, int k, uint32_t s)
{
  put_closure (P, b, k, s);
}

int hm_part_insert (HmPart * P, int nb, HmBuf * recv)
{
  return insert_entries (P, nb, recv, NULL);
}

int hm_part_refresh (HmPart * P)
{
  return refresh (P);
}

int hm_part_compact (HmPart * P)
{
  return compact_owned (P);
}

int hm_part_box_meets_rank (const HmPart * P, int rank, const double * lo,
                            const double * hi)
{
  return box_meets_rank (P, rank, lo, hi);
}

#endif
