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
#include "hmesh-tree.h"
#include "hmesh-mpi.h"
#include "hmesh-march.h"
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

int main (void)
{
  test_lattice ();
  tree_partition_free ();
  test_march ("ball", DEPTH, ball, 1, D == 2 ? 0 : 2);
  test_march ("wave", DEPTH_LOW, wave, 1.1, 1);
  test_march ("plane", DEPTH_LOW, plane, 1, 1);
  test_march ("drop", DEPTH_LOW, drop, 1, D == 2 ? 0 : 2);
  test_edges ();
  int rank, npe, all = 0;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  MPI_Comm_size (MPI_COMM_WORLD, &npe);
  MPI_Allreduce (&fails, &all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0)
    printf (all ? "%d failed\n" : "passed on %d processes, %dD\n",
            all ? all : npe, D);
  return all != 0;
}
