/*
.. The interface from a function on a distributed tree, in 2D and 3D
.. (doc/hmesh.tex, "The interface from a function, in parallel"):
..   G0  one lattice for every process: the tree fine in one corner only,
..       cut so that the last process holds no leaf of the finest level (and
..       the depth given to the tree deeper than any leaf). The mesh of
..       hm_tree_from_function () on each process against the one made
..       before the partition, on the whole tree: the same points, bit for
..       bit, the same simplices, the same ids. Then distributed: owned
..       once over the processes, the invariants
..   G1  hm_tree_march (), each process the cubes of its leaves and a band:
..       on the whole tree against a march of every cube of the lattice;
..       on the partitioned one against the cubes its definition gives,
..       tried one by one: the same pieces, the same bits; every simplex
..       hm_part_distribute () would keep there, with all its cofaces;
..       with a bound on f's slope, the same mesh from fewer evaluations,
..       and refused on every process if the bound is seen to be wrong. A
..       ball, a wave reaching the box, a plane through the nodes, a drop
..       most processes do not see
..   G2  hm_part_from_function (), against the whole mesh made on every
..       process, then distributed: the same held simplices, in the same
..       orientation, owners, cofaces, by the points' bits; each point one
..       global id everywhere, each id one point; the .hmesh file the same
..       bytes as one process's (HM_REF, written by it); the ball moved,
..       split and remeshed, both ways the same, and as on one process but
..       for the edges' directions. Refused on every process: a
..       bound too small, a tree not partitioned
.. Build with cwrap -DEULERIAN_LAGRANGIAN -D_MPI (tests/mpi-fork), run on
.. 1, 2, 3 ... processes (MPI_FORK_NP).
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "tree.h"
#include "tree-mpi.h"
#include "block-ghosts.h"
#include "hmesh-tree.h"
#include "hmesh-mpi.h"
#include "hmesh-march.h"
#include "hmesh-cubes.h"
#include "hmesh-output.h"
#include "hmesh-remesh.h"

static int fails = 0;

#define CHECK(c, ...) do {                                        \
    if (!(c)) {                                                   \
      fprintf (stderr, "%s:%d: ", __FILE__, __LINE__);            \
      fprintf (stderr, __VA_ARGS__);                              \
      fputc ('\n', stderr);                                       \
      fails++;                                                    \
    }                                                             \
  } while (0)

#define D HM_DIMENSION

#define DEPTH  (D == 2 ? 5 : 3)        /* the finest leaves' level */
#define DEPTH_LOW  (D == 2 ? 5 : 2)    /* and for the cases run again */

/* a ball about the middle: in the coarse leaves and the fine ones */
#if D == 2
static double shape (double x, double y)
{
  return sqrt ((x - 0.43)*(x - 0.43) + (y - 0.47)*(y - 0.47)) - 0.37;
}
#else
static double shape (double x, double y, double z)
{
  return sqrt ((x - 0.43)*(x - 0.43) + (y - 0.47)*(y - 0.47) +
               (z - 0.45)*(z - 0.45)) - 0.37;
}
#endif

/* the leaf at the origin divided, down to depth */
static void refine_corner (int depth)
{
  for (int l = tree_get_depth (); l < depth; l++) {
    const TreeCaches * tc = tree_caches ();
    for (int q = 0; q < tc->nleaves; q++) {
      Index p = tc->leaves[q].p;
      int off = p.i + p.j;
#if D == 3
      off += p.k;
#endif
      if (p.level == l && off == 0) {
        tree_refine (p);
        break;
      }
    }
  }
}

/* cut with half the weight on the leaves of level 1, last on the curve */
static int partition_coarse (void)
{
  const TreeCaches * tc = tree_caches ();
  double * w = malloc ((size_t) tc->nleaves * sizeof (double));
  int coarse = 0;
  for (int q = 0; q < tc->nleaves; q++)
    coarse += tc->leaves[q].p.level == 1;
  for (int q = 0; q < tc->nleaves; q++)
    w[q] = tc->leaves[q].p.level == 1 ?
      (double) (tc->nleaves - coarse) / coarse : 1.;
  int r = tree_mpi_partition (w);
  free (w);
  return r;
}

/* M against R, id by id: what differs */
static long differ (Hmesh * M, Hmesh * R)
{
  long bad = 0;
  for (int k = 0; k < D; k++) {
    if (hm_end (M, k) != hm_end (R, k) || hm_count (M, k) != hm_count (R, k))
      return -1;
    hm_foreach (R, k, s) {
      if (!hm_alive (M, k, s)) {
        bad++;
        continue;
      }
      for (int i = 0; k && i <= k; i++)
        bad += hm_vertex (M, k, s, i) != hm_vertex (R, k, s, i);
      for (int d = 0; !k && d < D; d++)
        bad += hm_x (M, d)[s] != hm_x (R, d)[s];
    }
  }
  return bad;
}

static void test_lattice (void)
{
  tree_replicated (DEPTH + 2, 4);
  int rank = tree_rank (), npe = tree_npe ();
  refine_corner (DEPTH);
  Hmesh * R = hmesh_new (D - 1);
  long want = hm_tree_from_function (R, shape);
  CHECK (want > 0, "the interface on the whole tree: %ld", want);

  CHECK (partition_coarse () == 0, "the tree partitioned");
  int depth = tree_get_depth (), lo = depth, hi = depth;
  MPI_Allreduce (&depth, &lo, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce (&depth, &hi, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  CHECK (hi == DEPTH && (npe == 1 || lo < hi), "the depths held, %d to %d: "
         "nothing is tested", lo, hi);

  Hmesh * M = hmesh_new (D - 1);
  long added = hm_tree_from_function (M, shape);
  long bad = differ (M, R);
  CHECK (added == want && bad == 0, "rank %d, depth %d: %ld simplices, not "
         "%ld; %ld differences", rank, depth, added, want, bad);
  hmesh_free (R);

  /* distributed from there */
  HmPart * P = hm_part_new (M);
  CHECK (P && hm_part_distribute (P) == 0, "distributed");
  CHECK (hm_check (M) == 0, "the invariants");
  long own = 0, all = 0;
  hm_foreach (M, D - 1, s)
    own += hm_part_owner (P, D - 1, s) == rank;
  MPI_Allreduce (&own, &all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  CHECK (all == want, "%ld simplices owned, not %ld", all, want);
  if (rank == 0)
    printf ("one lattice: depths held %d to %d, %ld simplices on every "
            "process\n", lo, hi, want);
  hm_part_free (P);
  hmesh_free (M);
  tree_destroy ();
}

/* -------- the march -------- */

static long evals;           /* of f, by this process */

#if D == 2
# define ARGS      double x, double y
# define DIST(a, b, c)  sqrt ((x - a)*(x - a) + (y - b)*(y - b))
#else
# define ARGS      double x, double y, double z
# define DIST(a, b, c)  sqrt ((x - a)*(x - a) + (y - b)*(y - b) +  \
                              (z - c)*(z - c))
#endif

static double ball (ARGS)
{
  evals++;
  return DIST (0.37, 0.34, 0.35) - 0.2;
}

static double wave (ARGS)
{
  evals++;
#if D == 2
  return y - 0.27 - 0.05*sin (2*M_PI*x);
#else
  return z - 0.27 - 0.03*sin (2*M_PI*x) - 0.03*sin (2*M_PI*y);
#endif
}

static double plane (ARGS)
{
  evals++;
#if D == 3
  (void) z;
#endif
  (void) y;
  return x - 0.25;
}

/* through nodes too, where several edges meet on f = 0 */
static double slant (ARGS)
{
#if D == 3
  (void) z;
#endif
  return x + y - 0.5;
}

static double drop (ARGS)
{
  evals++;
  return DIST (0.09, 0.08, 0.07) - 0.05;
}

typedef struct {
  uint64_t k[D];             /* its points' keys, the lowest first */
  int      cube[D], leaf[D], w;     /* its cube, the leaf that is in */
} Piece;

static int by_keys (const void * a, const void * b)
{
  const Piece * p = a, * q = b;
  for (int j = 0; j < D; j++)
    if (p->k[j] != q->k[j])
      return p->k[j] < q->k[j] ? -1 : 1;
  return 0;
}

/* in 3D turned to start at the lowest key: the same orientation. In 2D as
   it is */
static void turn_lowest (Piece * p)
{
#if D == 3
  while (p->k[0] > p->k[1] || p->k[0] > p->k[2]) {
    uint64_t t = p->k[0];
    p->k[0] = p->k[1], p->k[1] = p->k[2], p->k[2] = t;
  }
#else
  (void) p;
#endif
}

static uint64_t edge_key (const int * i, int d, int n)
{
  uint64_t key = 0;
  for (int a = D - 1; a >= 0; a--)
    key = key * ((uint64_t) n + 1) + (uint64_t) i[a];
  return key * D + (uint64_t) d;
}

static void leaf_at (Index p, int n, int * lo, int * w)
{
  *w = n >> p.level;
  lo[0] = p.i * *w;
  lo[1] = p.j * *w;
#if D == 3
  lo[2] = p.k * *w;
#endif
}

static double value (HmFunction f, const int * i, int n)
{
  double x[D];
  for (int d = 0; d < D; d++)
    x[d] = tree_get_origin (d) + i[d] * (tree_get_size () / n);
#if D == 2
  return f (x[0], x[1]);
#else
  return f (x[0], x[1], x[2]);
#endif
}

/* every cube of the lattice, n a side, leaf by leaf of the whole tree: its
   pieces, sorted */
static Piece * every_cube (HmFunction f, int n, long * np)
{
  HmCubeTable * T = malloc (sizeof (HmCubeTable));
  hm_cube_table (T);
  const TreeCaches * tc = tree_caches ();
  Piece * list = NULL;
  long cap = 0, m = 0;
  for (int q = 0; q < tc->nleaves; q++) {
    int lo[D], w;
    leaf_at (tc->leaves[q].p, n, lo, &w);
    size_t s = (size_t) w + 1, nn = D == 2 ? s * s : s * s * s;
    size_t step[3] = { 1, s, s * s };
    char * in = malloc (nn);
    for (size_t c = 0; c < nn; c++) {
      int i[D];
      size_t r = c;
      for (int d = 0; d < D; d++, r /= s)
        i[d] = lo[d] + (int) (r % s);
      in[c] = value (f, i, n) <= 0;
    }
    for (size_t c = 0; c < nn; c++) {
      int i[D], S = 0, last = 0;
      size_t r = c;
      for (int d = 0; d < D; d++, r /= s)
        i[d] = lo[d] + (int) (r % s), last |= (int) (r % s) == w;
      if (last)
        continue;
      for (int a = 0; a < 1 << D; a++) {
        size_t at = c;
        for (int d = 0; d < D; d++)
          at += (a >> d & 1) ? step[d] : 0;
        S |= in[at] << a;
      }
      for (int p = 0; p < T->n[S]; p++) {
        if (m == cap)
          list = realloc (list, (size_t) (cap = 2 * cap + 64) *
                          sizeof (Piece));
        Piece * P = &list[m++];
        memcpy (P->cube, i, sizeof i);
        memcpy (P->leaf, lo, sizeof lo);
        P->w = w;
        for (int j = 0; j < D; j++) {
          int e = T->piece[S][p][j], k[D];
          for (int d = 0; d < D; d++)
            k[d] = i[d] + (T->corner[e] >> d & 1);
          P->k[j] = edge_key (k, T->axis[e], n);
        }
        turn_lowest (P);
      }
    }
    free (in);
  }
  free (T);
  if (m)
    qsort (list, (size_t) m, sizeof (Piece), by_keys);
  *np = m;
  return list;
}

/* a mesh's points by their keys */
typedef struct {
  uint64_t key;
  uint32_t v;
} Point;

static int by_key (const void * a, const void * b)
{
  const Point * p = a, * q = b;
  return p->key < q->key ? -1 : p->key > q->key;
}

static Point * points_of (Hmesh * M, const uint64_t * key)
{
  uint32_t n = 0;
  Point * p = malloc ((hm_count (M, 0) + 1) * sizeof (Point));
  hm_foreach (M, 0, v)
    p[n++] = (Point) { key[v], v };
  qsort (p, n, sizeof (Point), by_key);
  return p;
}

static uint32_t find_point (const Point * p, uint32_t n, uint64_t key)
{
  Point k = { key, 0 };
  const Point * f = n ? bsearch (&k, p, n, sizeof (Point), by_key) : NULL;
  return f ? f->v : HM_NONE;
}

/* M's pieces against the list, sorted: what differs */
static long against (Hmesh * M, const uint64_t * key, const Piece * want,
                     long n)
{
  long m = 0, bad = 0;
  if ((long) hm_count (M, D - 1) != n)
    return -1;
  Piece * p = calloc ((size_t) n + 1, sizeof (Piece));
  hm_foreach (M, D - 1, s) {
    for (int j = 0; j < D; j++)
      p[m].k[j] = key[hm_vertex (M, D - 1, s, j)];
    turn_lowest (&p[m++]);
  }
  qsort (p, (size_t) m, sizeof (Piece), by_keys);
  for (long i = 0; i < n; i++)
    bad += by_keys (&p[i], &want[i]) != 0;
  free (p);
  return bad;
}

static void test_march (const char * name, int depth, HmFunction f,
                        double lipschitz, long chi)
{
  tree_replicated (DEPTH + 2, 4);
  int rank = tree_rank (), npe = tree_npe ();
  refine_corner (depth);
  int n = hm_tree_lattice_side ();

  /* the whole mesh, against every cube */
  long np, bad;
  Piece * all = every_cube (f, n, &np);
  uint64_t * kr = NULL, * km = NULL, * ks = NULL;
  Hmesh * R = hmesh_new (D - 1);
  long made = hm_tree_march (R, f, 0, &kr);
  CHECK (made == np && np > 0, "%s: %ld pieces, not %ld", name, made, np);
  bad = against (R, kr, all, np);
  CHECK (bad == 0, "%s, the whole: %ld pieces differ", name, bad);
  CHECK (hm_check (R) == 0, "%s, the whole: the invariants", name);
  long x = 0;
  for (int k = 0; k < D; k++)
    x += (k % 2 ? -1 : 1) * (long) hm_count (R, k);
  CHECK (x == chi, "%s: the Euler characteristic %ld, not %ld", name, x, chi);
  Point * pr = points_of (R, kr);
  uint32_t nr = hm_count (R, 0);

  CHECK (partition_coarse () == 0, "the tree partitioned");

  /* each process's part */
  Hmesh * M = hmesh_new (D - 1);
  evals = 0;
  made = hm_tree_march (M, f, 0, &km);
  long ev0 = evals;
  CHECK (made == (long) hm_count (M, D - 1), "%s: %ld made, %ld there", name,
         made, (long) hm_count (M, D - 1));
  CHECK (hm_check (M) == 0, "%s: the invariants", name);

  /* the cubes within h + eta of an own leaf, one by one */
  const TreeCaches * tc = tree_caches ();
  Piece * mine = malloc ((size_t) (np + 1) * sizeof (Piece));
  long nm = 0;
  int m = tree_get_block_m ();
  for (long i = 0; i < np; i++) {
    int reach = all[i].w / m + 1, in = 0;
    for (int q = 0; q < tc->nowned && !in; q++) {
      int lo[D], w;
      leaf_at (tc->owned[q].p, n, lo, &w);
      in = 1;
      for (int d = 0; d < D; d++)
        in &= all[i].cube[d] <= lo[d] + w + reach &&
          all[i].cube[d] + 1 >= lo[d] - reach;
    }
    if (in)
      mine[nm++] = all[i];
  }
  bad = against (M, km, mine, nm);
  CHECK (bad == 0, "%s, rank %d: %ld pieces, not %ld; %ld differ", name,
         rank, made, nm, bad);

  /* the points' bits, the edges' directions */
  bad = 0;
  hm_foreach (M, 0, v) {
    uint32_t w = find_point (pr, nr, km[v]);
    bad += w == HM_NONE;
    for (int d = 0; d < D && w != HM_NONE; d++)
      bad += hm_x (M, d)[v] != hm_x (R, d)[w];
  }
#if D == 3
  hm_foreach (M, 1, e)
    bad += km[hm_vertex (M, 1, e, 0)] >= km[hm_vertex (M, 1, e, 1)];
#endif
  CHECK (bad == 0, "%s, rank %d: %ld points or edges differ", name, rank,
         bad);

  /* a bound on the slope: the same, for less */
  Hmesh * S = hmesh_new (D - 1);
  evals = 0;
  long fewer = hm_tree_march (S, f, lipschitz, &ks);
  long ev1 = evals;
  CHECK (fewer == made, "%s, with a bound: %ld, not %ld", name, fewer, made);
  if (fewer == made) {
    bad = against (S, ks, mine, nm);
    hm_foreach (S, 0, v) {
      uint32_t w = find_point (pr, nr, ks[v]);
      for (int d = 0; d < D && w != HM_NONE; d++)
        bad += hm_x (S, d)[v] != hm_x (R, d)[w];
    }
    CHECK (bad == 0, "%s, with a bound: %ld differences", name, bad);
  }
  free (ks);
  hmesh_free (S);

  /* what hm_part_distribute () keeps of the whole mesh is all there, with
     its cofaces */
  Point * pm = points_of (M, km);
  uint32_t nv = hm_count (M, 0);
  HmPart * P = hm_part_new (R);
  CHECK (P && hm_part_distribute (P) == 0, "%s: distributed", name);
  bad = 0;
  long held = 0;
  for (int k = 0; k < D; k++)
    hm_foreach (R, k, s) {
      uint32_t v[D];
      int lost = 0;
      held++;
      for (int j = 0; j <= k; j++) {
        v[j] = find_point (pm, nv, kr[hm_part_gid (P, hm_vertex (R, k, s, j))]);
        lost |= v[j] == HM_NONE;
      }
      uint32_t t = lost ? HM_NONE : k ? hm_find (M, k, v) : v[0];
      if (t == HM_NONE) {
        bad++;
        continue;
      }
      if (k == D - 1)
        continue;
      uint32_t h0 = hm_use (M, k, t), h = h0, c = 0;
      if (h0 != HM_NONE)
        do {
          c++;
          h = hm_half_twin (M, k + 1, h);
        } while (h != h0);
      bad += c != hm_part_cofaces (P, k, s);
    }
  CHECK (bad == 0, "%s, rank %d: %ld of %ld held simplices missing, or short "
         "of a coface", name, rank, bad, held);

  long most = (long) hm_count (M, D - 1), least = most, e0 = ev0, e1 = ev1;
  MPI_Allreduce (&made, &most, 1, MPI_LONG, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce (&made, &least, 1, MPI_LONG, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce (&ev0, &e0, 1, MPI_LONG, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce (&ev1, &e1, 1, MPI_LONG, MPI_MAX, MPI_COMM_WORLD);
  if (rank == 0)
    printf ("march, %s: %ld pieces, %ld to %ld a process; %ld evaluations at "
            "most, %ld with the bound\n", name, np, least, most, e0, e1);
  CHECK (e1 < e0, "%s: the bound saves nothing", name);
  CHECK (f != drop || npe < 2 || least == 0, "the drop is seen by all");

  free (pm), free (pr), free (all), free (mine), free (kr), free (km);
  hm_part_free (P);
  hmesh_free (R);
  hmesh_free (M);
  tree_partition_free ();
  tree_destroy ();
}

/* no two points alike, no flat piece, with f = 0 at the nodes; what is
   refused, on every process */
static void test_edges (void)
{
  tree_replicated (DEPTH + 2, 4);
  refine_corner (DEPTH_LOW);
  double eta = tree_get_size () / hm_tree_lattice_side ();
  Hmesh * M = hmesh_new (D - 1);
  CHECK (hm_tree_march (M, plane, 1, NULL) > 0, "a plane through the nodes");
  long bad = 0;
  hm_foreach (M, 0, v)
    bad += fabs (hm_x (M, 0)[v] - 0.25) > 1.001 * HM_MARCH_TAU * eta;
  hm_foreach (M, D - 1, s) {
    double l = 0;
    for (int d = 0; d < D; d++) {
      double e = hm_x (M, d)[hm_vertex (M, D - 1, s, 1)] -
        hm_x (M, d)[hm_vertex (M, D - 1, s, 0)];
      l += e*e;
    }
    bad += !(l > 0.9 * eta * eta);
  }
  CHECK (bad == 0, "the plane: %ld points or pieces wrong", bad);
  CHECK (hm_tree_march (M, plane, 1, NULL) == -1, "a mesh not empty");
  hmesh_free (M);

  M = hmesh_new (D - 1);
  CHECK (hm_tree_march (M, slant, 1.5, NULL) > 0, "a slanted plane");
  bad = 0;
  hm_foreach (M, 1, e) {
    double l = 0;
    for (int d = 0; d < D; d++) {
      double a = hm_x (M, d)[hm_vertex (M, 1, e, 1)] -
        hm_x (M, d)[hm_vertex (M, 1, e, 0)];
      l += a*a;
    }
    bad += !(sqrt (l) > 0.9 * HM_MARCH_TAU * eta);
  }
  CHECK (bad == 0 && hm_check (M) == 0, "%ld edges of two points alike", bad);
  hmesh_free (M);

  CHECK (partition_coarse () == 0, "the tree partitioned");
  uint64_t * key;
  M = hmesh_new (D - 1);
  CHECK (hm_tree_march (M, drop, 0.3, &key) == -1 && !key,
         "a bound too small");
  hmesh_free (M);
  M = hmesh_new (D - 1);
  CHECK (hm_tree_march (M, drop, -1, &key) == -1 && !key, "a bound below 0");
  hmesh_free (M);
  tree_partition_free ();
  tree_destroy ();
}

/* -------- the partition -------- */

typedef struct {
  double   x[D];
  uint64_t g;
  uint32_t v;
} Place;

static int by_place (const void * a, const void * b)
{
  const Place * p = a, * q = b;
  for (int d = 0; d < D; d++)
    if (p->x[d] != q->x[d])
      return p->x[d] < q->x[d] ? -1 : 1;
  return 0;
}

static int by_gid (const void * a, const void * b)
{
  const Place * p = a, * q = b;
  return p->g < q->g ? -1 : p->g > q->g;
}

static Place * places (Hmesh * M, HmPart * P)
{
  uint32_t n = 0;
  Place * p = calloc (hm_count (M, 0) + 1, sizeof (Place));
  hm_foreach (M, 0, v) {
    for (int d = 0; d < D; d++)
      p[n].x[d] = hm_x (M, d)[v];
    p[n].g = hm_part_gid (P, v);
    p[n++].v = v;
  }
  return p;
}

/* what this process holds of A and of B, by the points' bits: what
   differs. With order, the simplices' points in the same order too, up to a
   rotation of a triangle */
static long same_part (Hmesh * A, HmPart * PA, Hmesh * B, HmPart * PB,
                       int order)
{
  long bad = 0;
  for (int k = 0; k < D; k++)
    bad += hm_count (A, k) != hm_count (B, k) ||
      hm_part_owned (PA, k) != hm_part_owned (PB, k);
  if (bad)
    return bad;
  uint32_t n = hm_count (A, 0);
  Place * a = places (A, PA), * b = places (B, PB);
  uint32_t * to = malloc ((hm_end (A, 0) + 1) * sizeof (uint32_t));
  qsort (a, n, sizeof (Place), by_place);
  qsort (b, n, sizeof (Place), by_place);
  for (uint32_t i = 0; i < n; i++) {
    bad += by_place (&a[i], &b[i]) != 0;
    to[a[i].v] = b[i].v;
  }
  for (int k = 0; k < D; k++)
    hm_foreach (A, k, s) {
      uint32_t v[D];
      for (int j = 0; j <= k; j++)
        v[j] = to[hm_vertex (A, k, s, j)];
      uint32_t t = k ? hm_find (B, k, v) : v[0];
      if (t == HM_NONE) {
        bad++;
        continue;
      }
      if (order && k) {
        int i = 0;
        while (i <= k && hm_vertex (B, k, t, i) != v[0])
          i++;
        if (k == 1)
          bad += i != 0;
        else
          bad += hm_vertex (B, k, t, (i + 1) % 3) != v[1];
      }
      bad += hm_part_owner (PA, k, s) != hm_part_owner (PB, k, t);
      if (k < D - 1)
        bad += hm_part_cofaces (PA, k, s) != hm_part_cofaces (PB, k, t);
    }
  free (a), free (b), free (to);
  return bad;
}

/* each point one global id on every process, each id one point: what is
   wrong here. The owned points of all, by id. fresh: just made, so named
   by their owners (a point may change hands later, its id stays) */
static long gids_wrong (Hmesh * M, HmPart * P, int fresh)
{
  int npe = tree_npe (), rank = tree_rank ();
  long bad = 0;
  int no = (int) hm_part_owned (P, 0) * (int) sizeof (Place), n = 0;
  int * cnt = malloc ((size_t) npe * sizeof (int));
  int * at = malloc ((size_t) npe * sizeof (int));
  MPI_Allgather (&no, 1, MPI_INT, cnt, 1, MPI_INT, MPI_COMM_WORLD);
  for (int r = 0; r < npe; r++)
    at[r] = n, n += cnt[r];
  Place * p = places (M, P), * all = calloc ((size_t) n + 1, 1);
  MPI_Allgatherv (p, no, MPI_BYTE, all, cnt, at, MPI_BYTE, MPI_COMM_WORLD);
  size_t na = (size_t) n / sizeof (Place);
  qsort (all, na, sizeof (Place), by_place);
  for (size_t i = 1; i < na; i++)
    bad += by_place (&all[i - 1], &all[i]) == 0;
  qsort (all, na, sizeof (Place), by_gid);
  for (size_t i = 1; i < na; i++)
    bad += all[i - 1].g == all[i].g;
  for (uint32_t i = 0; i < hm_count (M, 0); i++) {
    Place * f = na ? bsearch (&p[i], all, na, sizeof (Place), by_gid) : NULL;
    bad += !f || by_place (f, &p[i]) != 0;
    bad += hm_part_local (P, p[i].g) != p[i].v;
    bad += fresh &&
      (int) (p[i].g >> HM_GID_SHIFT) != hm_part_owner (P, 0, p[i].v);
    bad += (hm_part_owner (P, 0, p[i].v) == rank) !=
      (p[i].v < hm_part_owned (P, 0));
  }
  free (cnt), free (at), free (p), free (all);
  return bad;
}

/* M to a file, against the one a process alone wrote */
static void same_file (Hmesh * M, const char * name)
{
  const char * ref = getenv ("HM_REF");
  if (!ref)
    return;
  int rank = tree_rank (), npe = tree_npe ();
  char one[512], mine[512];
  snprintf (one, sizeof one, "%s-%s.hmesh", ref, name);
  snprintf (mine, sizeof mine, "%s-%s-%d.hmesh", ref, name, npe);
  const char * out = npe == 1 ? one : mine;
  CHECK (hm_output (M, out, NULL, 0) == 0, "%s: not written", out);
  if (rank || npe == 1)
    return;
  FILE * a = fopen (one, "rb"), * b = fopen (mine, "rb");
  long n = 0, bad = 0;
  int x = 0, y = 0;
  while (a && b && (x != EOF || y != EOF)) {
    x = fgetc (a), y = fgetc (b);
    bad += x != y, n++;
  }
  CHECK (a && b && n > 100 && !bad, "%s: %ld of %ld bytes differ", name, bad,
         n);
  if (a)
    fclose (a);
  if (b)
    fclose (b);
}

static uint64_t mix (uint64_t h)
{
  h ^= h >> 33, h *= 0xff51afd7ed558ccdull;
  h ^= h >> 33, h *= 0xc4ceb9fe1a85ec53ull;
  return h ^ h >> 33;
}

/* the whole mesh's hash, each simplex once, by its owner, from its points'
   bits: a top simplex with its orientation, an edge of a surface without
   (its direction after a remeshing depends on the number of processes,
   PLANS.md). Against the one a process alone left */
static void same_hash (Hmesh * M, HmPart * P, const char * name)
{
  const char * ref = getenv ("HM_REF");
  uint64_t sum[D + 1] = { 0 }, all[D + 1], was[D + 1];
  for (int k = 0; k < D; k++)
    hm_foreach (M, k, s) {
      if (hm_part_owner (P, k, s) != tree_rank ())
        continue;
      uint64_t h[D], t = 0;
      for (int j = 0; j <= k; j++) {
        h[j] = 1;
        for (int d = 0; d < D; d++) {
          double x = hm_x (M, d)[hm_vertex (M, k, s, j)];
          uint64_t b;
          memcpy (&b, &x, sizeof b);
          h[j] = mix (h[j] ^ b) + (uint64_t) d;
        }
      }
      for (int j = 0; j <= k; j++)     /* k = D - 1: turned, the same */
        t += k && k == D - 1 ? mix (h[j] - 3 * h[(j + 1) % (k + 1)] +
                                    (uint64_t) (D == 2 ? j : 0)) : h[j];
      sum[k] += mix (t);
      sum[D]++;
    }
  MPI_Allreduce (sum, all, D + 1, MPI_UNSIGNED_LONG, MPI_SUM, MPI_COMM_WORLD);
  if (!ref || tree_rank ())
    return;
  char path[512];
  snprintf (path, sizeof path, "%s-%s.hash", ref, name);
  FILE * f = fopen (path, tree_npe () == 1 ? "wb" : "rb");
  CHECK (f, "%s: not opened", path);
  if (f && tree_npe () == 1)
    CHECK (fwrite (all, sizeof all, 1, f) == 1, "%s: not written", path);
  else if (f)
    CHECK (fread (was, sizeof was, 1, f) == 1 &&
           !memcmp (was, all, sizeof all), "%s: not one process's mesh", name);
  if (f)
    fclose (f);
}

static void fill (face_vector uf)
{
#if D == 2
  foreach_face_x ()
    uf.x[] = (Real) (0.5 - (y - 0.5));
  foreach_face_y ()
    uf.y[] = (Real) (0.3 + (x - 0.5));
#else
  foreach_face_x ()
    uf.x[] = (Real) (0.5 - (y - 0.5));
  foreach_face_y ()
    uf.y[] = (Real) (0.3 + (x - 0.5));
  foreach_face_z ()
    uf.z[] = (Real) (0.4 + 0.3*sin (5.*x));
#endif
  /* the coarse faces at a level jump made the fine ones' mean, as a
     solver's are: libb-amr's first update of a face vector where they
     disagree leaves some ghosts stale, which ones depends on the number of
     processes (PLANS.md); the next does not */
#if D == 2
  int comp[D] = { uf.x, uf.y };
#else
  int comp[D] = { uf.x, uf.y, uf.z };
#endif
  ghosts_update_list (D, comp, 0);
}

/* M moved by a step, its edges split (new points, so new ids), then
   remeshed: the operations made */
static long step_and_remesh (Hmesh * M, HmPart * P, double h)
{
  face_vector uf;
  fill (uf);
  HmRemeshCounts c;
  int s = hm_part_advect (P, uf, HM_NO_VOF, 0.3 * h / 1.2, uf, 0.);
  CHECK (s >= 0, "the step: %d", s);
  long n = hm_split_long (M, 0.45 * h);
  CHECK (n > 0, "the splits: %ld", n);
  CHECK (gids_wrong (M, P, 0) == 0, "the new points' global ids");
  CHECK (hm_remesh (M, 0.7 * h, 1, 0, &c) >= 0, "the remeshing");
  return n + c.split + c.collapse + c.flip + c.smooth + c.project;
}

static void test_part (const char * name, HmFunction f, double lipschitz,
                       int step)
{
  tree_replicated (DEPTH_LOW + 2, 4);
  int rank = tree_rank (), npe = tree_npe ();
  refine_corner (DEPTH_LOW);
  double h = 2. * tree_get_size () / hm_tree_lattice_side ();

  /* as today: the whole mesh, then distributed */
  Hmesh * A = hmesh_new (D - 1);
  CHECK (hm_tree_march (A, f, 0, NULL) > 0, "%s: the whole", name);
  CHECK (partition_coarse () == 0, "the tree partitioned");
  HmPart * PA = hm_part_new (A);
  CHECK (PA && hm_part_distribute (PA) == 0, "%s: distributed", name);

  Hmesh * B = hmesh_new (D - 1);
  HmPart * PB = hm_part_from_function (B, f, lipschitz);
  CHECK (PB != NULL, "%s: no partition", name);
  if (PB) {
    CHECK (hm_check (B) == 0, "%s: the invariants", name);
    long bad = same_part (A, PA, B, PB, 1);
    CHECK (bad == 0, "%s, rank %d: %ld differences", name, rank, bad);
    bad = gids_wrong (B, PB, 1);
    CHECK (bad == 0, "%s, rank %d: %ld global ids wrong", name, rank, bad);
    same_file (B, name);
    long n = hm_part_owned (PB, D - 1), least = n, all = n, ops = 0;
    MPI_Allreduce (&n, &least, 1, MPI_LONG, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce (&n, &all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    CHECK (f != drop || npe < 2 || least == 0, "the drop: no empty part");

    if (step) {
      long done = step_and_remesh (A, PA, h);
      ops = step_and_remesh (B, PB, h);
      CHECK (ops > 0 && ops == done, "%s: %ld operations, not %ld", name,
             ops, done);
      CHECK (hm_check (B) == 0, "%s, remeshed: the invariants", name);
      bad = same_part (A, PA, B, PB, 0);
      CHECK (bad == 0, "%s, rank %d, remeshed: %ld differences", name, rank,
             bad);
      same_hash (B, PB, name);
    }
    if (rank == 0)
      printf ("partition, %s: %ld pieces, %ld owned at least; %ld operations "
              "after a step\n", name, all, least, ops);
  }
  hm_part_free (PA), hm_part_free (PB);
  hmesh_free (A), hmesh_free (B);
  tree_partition_free ();
  tree_destroy ();
}

static void test_part_refused (void)
{
  tree_replicated (DEPTH_LOW + 2, 4);
  refine_corner (DEPTH_LOW);
  if (tree_npe () > 1) {
    Hmesh * M = hmesh_new (D - 1);
    CHECK (!hm_part_from_function (M, ball, 1), "a tree not partitioned");
    hmesh_free (M);
  }
  CHECK (partition_coarse () == 0, "the tree partitioned");
  Hmesh * M = hmesh_new (D - 1);
  CHECK (!hm_part_from_function (M, ball, 0.3), "a bound too small");
  hmesh_free (M);
  tree_partition_free ();
  tree_destroy ();
}

int main (void)
{
  test_lattice ();
  tree_partition_free ();
  test_march ("ball", DEPTH, ball, 1, D == 2 ? 0 : 2);
  test_march ("wave", DEPTH_LOW, wave, 1.1, 1);
  test_march ("plane", DEPTH_LOW, plane, 1, 1);
  test_march ("drop", DEPTH_LOW, drop, 1, D == 2 ? 0 : 2);
  test_edges ();
  test_part ("ball", ball, 1, 1);
  test_part ("wave", wave, 1.1, 0);
  test_part ("drop", drop, 0, 0);
  test_part_refused ();
  int rank, npe, all = 0;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  MPI_Comm_size (MPI_COMM_WORLD, &npe);
  MPI_Allreduce (&fails, &all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0)
    printf (all ? "%d failed\n" : "passed on %d processes, %dD\n",
            all ? all : npe, D);
  return all != 0;
}
