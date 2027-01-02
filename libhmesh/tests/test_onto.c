/*
.. hm_project_function () (hmesh-march.h; doc/hmesh.tex, "Onto f = 0"), in
.. 2D and 3D: a marched interface, its edges split and its points smoothed,
.. put back on f = 0.
..   - each point counted as on f = 0 is: |f| / |grad f|, the gradient by
..     differences of the test's own; each other is counted in off
..   - the points on the box's faces stay on them, and go to f = 0 there
..   - no triangle (segment) faces against grad f
..   - called again, nothing moves
..   - the same points and simplices, bit for bit, as one process's
..     (HM_REF, written by it), on any number of processes and threads
..   - f a distance, its square's, its cube (no slope at f = 0), a crease,
..     a plane through the lattice's nodes, a wave that reaches the box
..   - loose points, each process all of them: by the edges and corners of
..     a box, where one line of search is not enough, none is left off; by
..     the domain's walls, f is not called outside it
..   - the reach: a surface 0.3 eta away is reached, one eta away not,
..     and no point moves; keep; a mesh not partitioned, the same result as
..     a partitioned one; a mesh not in the tree refused
.. hm_remesh_function () ("The whole"), on marched interfaces:
..   - every point on f = 0 or counted, no triangle against grad f, the
..     topology and the walls as marched, the edges above 4L/3 as returned;
..     angles above 15 degrees and few short edges, at the walls too
..   - the last splits' midpoints on f = 0 too (no iteration, small edges)
..   - the volume's error a quarter on a lattice twice as fine
..   - one process's mesh, bit for bit; a drop most processes never see
..   - hm_remesh () on a wave that reaches the walls, its volume kept or not;
..     the rounds of collapses alone there
.. Build with cwrap -DEULERIAN_LAGRANGIAN -D_MPI (tests/mpi-fork), run on
.. 1, 2, 3 ... processes (MPI_FORK_NP).
*/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>

#include "tree.h"
#include "tree-mpi.h"
#include "block-ghosts.h"
#include "hmesh-tree.h"
#include "hmesh-mpi.h"
#include "hmesh-march.h"
#include "hmesh-remesh.h"
#include "hmesh-quality.h"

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
#define DEPTH (D == 2 ? 5 : 2)

#if D == 2
  #define ARGS double x, double y
  #define PASS x, y
  #define Z 0.
  static const double z = 0;
#else
  #define ARGS double x, double y, double z
  #define PASS x, y, z
  #define Z (z - 0.45)
#endif

static double radius (ARGS)
{
  return sqrt ((x - 0.43)*(x - 0.43) + (y - 0.47)*(y - 0.47) + Z*Z);
}

static double ball (ARGS)
{
  return radius (PASS) - 0.31;
}

static double square (ARGS)
{
  double r = radius (PASS);
  return 40. * (r * r - 0.31 * 0.31);
}

static double cube (ARGS)
{
  double r = ball (PASS);
  return r * r * r;
}

/* two balls joined: a crease where they meet */
static double joined (ARGS)
{
  double a = sqrt ((x - 0.33)*(x - 0.33) + (y - 0.47)*(y - 0.47) + Z*Z);
  double b = sqrt ((x - 0.61)*(x - 0.61) + (y - 0.52)*(y - 0.52) + Z*Z);
  return fmin (a, b) - 0.21;
}

/* not a distance, and out of the box at its sides */
static double wave (ARGS)
{
  return 3. * (y - 0.5 - 0.1 * sin (6.*x + 2.*z));
}

/* the diagonal plane: through nodes, and along edges of the box, where the
   last point of each wall would have to go: it stays, and is counted */
static double slant (ARGS)
{
  return x + y - 1. + 0. * z;
}

/* a plane, short edges where it meets the walls (2D: height set just below
   a node of the lattice, so by x = 0) */
static double height = 0.3702;
static double slope (ARGS)
{
  return y - height - 0.31 * x - 0.17 * z;
}

static double drop (ARGS)
{
  return radius (PASS) - (D == 2 ? 0.02 : 0.05);
}

static double shifted = 0;             /* set before f is called */
static double moved_ball (ARGS)
{
  return ball (PASS) - shifted;
}

/* a box, its faces not the lattice's: edges, and corners in 3D */
static double edges (ARGS)
{
  double a = fabs (x - 0.43), b = fabs (y - 0.47), c = fabs (Z);
  return fmax (a, fmax (b, c)) - 0.241;
}

static int outside = 0;                /* f called out of the domain */
static double walled (ARGS)
{
  if (x < 0 || y < 0 || z < 0 || x > 1 || y > 1 || z > 1)
    outside = 1;
  return y - 0.4 - 0.2 * x;
}

static double at (HmFunction f, const double * x)
{
#if D == 2
  return f (x[0], x[1]);
#else
  return f (x[0], x[1], x[2]);
#endif
}

/* grad f at x by differences of step h, one-sided at the box's faces */
static double gradient (HmFunction f, const double * x, double h, double * g)
{
  double s = 0;
  for (int d = 0; d < D; d++) {
    double a[D], b[D];
    memcpy (a, x, sizeof a), memcpy (b, x, sizeof b);
    a[d] = fmin (x[d] + h, 1.), b[d] = fmax (x[d] - h, 0.);
    g[d] = (at (f, a) - at (f, b)) / (a[d] - b[d]);
    s += g[d] * g[d];
  }
  return sqrt (s);
}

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

static int mine (HmPart * P, int k, uint32_t s)
{
  return !P || hm_part_owner (P, k, s) == tree_rank ();
}

static long sum (long n)
{
  long all = n;
  MPI_Allreduce (&n, &all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  return all;
}

/* the points, those on the box's faces, those off f = 0, the simplices
   that face against grad f */
typedef struct { long n, walls, off, against; } Seen;

static Seen look (Hmesh * M, HmPart * P, HmFunction f, double eta)
{
  Seen s = { 0, 0, 0, 0 };
  hm_foreach (M, 0, v) {
    if (!mine (P, 0, v))
      continue;
    double x[D], g[D];
    for (int d = 0; d < D; d++)
      x[d] = hm_x (M, d)[v];
    s.n++, s.walls += hm_domain_faces (M, 0, v) != 0;
    /* the cube has no slope at f = 0: its cube root, and less close */
    if (f == cube)
      s.off += !(fabs (cbrt (at (f, x))) <= 1e-5 * eta);
    else
      s.off += !(fabs (at (f, x)) <=
                 1e-10 * eta * gradient (f, x, 1e-3 * eta, g));
  }
  hm_foreach (M, D - 1, t) {
    if (!mine (P, D - 1, t))
      continue;
    double p[D][3] = { { 0 } }, c[D], g[D], n[3], dot = 0;
    for (int j = 0; j < D; j++)
      for (int d = 0; d < D; d++)
        p[j][d] = hm_x (M, d)[hm_vertex (M, D - 1, t, j)];
    for (int d = 0; d < D; d++) {
      c[d] = 0;
      for (int j = 0; j < D; j++)
        c[d] += p[j][d] / D;
    }
#if D == 2
    n[0] = p[1][1] - p[0][1], n[1] = p[0][0] - p[1][0], n[2] = 0;
#else
    for (int d = 0; d < 3; d++) {
      int e = (d + 1) % 3, h = (d + 2) % 3;
      n[d] = (p[1][e] - p[0][e]) * (p[2][h] - p[0][h]) -
             (p[1][h] - p[0][h]) * (p[2][e] - p[0][e]);
    }
#endif
    gradient (f, c, 1e-3 * eta, g);
    for (int d = 0; d < D; d++)
      dot += n[d] * g[d];
    s.against += dot < 0;
  }
  s.n = sum (s.n), s.walls = sum (s.walls);
  s.off = sum (s.off), s.against = sum (s.against);
  return s;
}

static uint64_t mix (uint64_t h)
{
  h ^= h >> 33, h *= 0xff51afd7ed558ccdull;
  h ^= h >> 33, h *= 0xc4ceb9fe1a85ec53ull;
  return h ^ h >> 33;
}

/* the points' and the top simplices' bits, in no order, each once */
static uint64_t hash (Hmesh * M, HmPart * P)
{
  uint64_t all = 0, mysum = 0;
  for (int k = 0; k < D; k += D - 1)
    hm_foreach (M, k, s) {
      if (!mine (P, k, s))
        continue;
      uint64_t t = (uint64_t) k;
      for (int j = 0; j <= k; j++) {
        uint64_t h = 1;
        for (int d = 0; d < D; d++) {
          double c = hm_x (M, d)[hm_vertex (M, k, s, j)];
          uint64_t b;
          memcpy (&b, &c, sizeof b);
          h = mix (h ^ b) + (uint64_t) d;
        }
        t += h;
      }
      mysum += mix (t);
    }
  MPI_Allreduce (&mysum, &all, 1, MPI_UNSIGNED_LONG, MPI_SUM, MPI_COMM_WORLD);
  return all;
}

/* h against the one a process alone left in HM_REF */
static void same_as_one (uint64_t h, const char * name)
{
  const char * ref = getenv ("HM_REF");
  if (!ref || tree_rank ())
    return;
  char path[512];
  uint64_t was = 0;
  int write = tree_npe () == 1 && !getenv ("HM_REF_KEEP");
  snprintf (path, sizeof path, "%s-%s.hash", ref, name);
  FILE * o = fopen (path, write ? "wb" : "rb");
  CHECK (o, "%s: not opened", path);
  if (o && write)
    CHECK (fwrite (&h, sizeof h, 1, o) == 1, "%s: not written", path);
  else if (o)
    CHECK (fread (&was, sizeof was, 1, o) == 1 && was == h,
           "%s: not one process's mesh", name);
  if (o)
    fclose (o);
}

/* may: the points that may stay off f = 0, in a thousand */
static void test_onto (const char * name, HmFunction f, int walls, int may)
{
  tree_replicated (DEPTH + 2, 4);
  refine_corner (DEPTH);
  CHECK (tree_mpi_partition (NULL) == 0, "the tree partitioned");
  double eta = tree_get_size () / hm_tree_lattice_side ();
  Hmesh * M = hmesh_new (D - 1);
  HmPart * P = hm_part_from_function (M, f, 0);
  CHECK (P, "%s: no partition", name);
  if (P) {
    /* off the surface: as a remeshing does (the small edges first) */
    long ops = hm_collapse_short (M, 0.5 * eta, 1.9 * eta);
    ops += hm_split_long (M, eta) + hm_smooth (M, 0.5, NULL);
    Seen a = look (M, P, f, eta);
    long off = -1, moved = hm_project_function (M, f, NULL, &off);
    Seen b = look (M, P, f, eta);
    if (tree_rank () == 0)
      printf ("onto, %s: %ld points, %ld on walls, %ld off f = 0; %ld moved, "
              "%ld left off, %ld simplices against the slope\n", name, a.n,
              a.walls, a.off, moved, off, b.against);
    CHECK (ops > 0 && a.off > a.n / 4, "%s: not off f = 0 before", name);
    CHECK (moved > 0 && off >= 0 && 1000 * off <= may * b.n,
           "%s: %ld moved, %ld left off of %ld", name, moved, off, b.n);
    CHECK (b.off == off, "%s: %ld off f = 0, %ld counted", name, b.off, off);
    CHECK (b.n == a.n && b.walls == a.walls && (a.walls > 0) == walls,
           "%s: %ld points on walls, then %ld", name, a.walls, b.walls);
    CHECK (b.against == 0, "%s: %ld simplices against the slope",
           name, b.against);
    CHECK (hm_check (M) == 0, "%s: the invariants", name);
    uint64_t h = hash (M, P);
    same_as_one (h, name);
    long again = hm_project_function (M, f, NULL, &off);
    CHECK (again == 0 && off == b.off && hash (M, P) == h,
           "%s, again: %ld moved, %ld off", name, again, off);
  }
  hm_part_free (P), hmesh_free (M);
  tree_partition_free (), tree_destroy ();
}

static double frand (unsigned * seed)      /* in [-1, 1] */
{
  *seed = *seed * 1103515245u + 12345u;
  return (double) (*seed >> 8) / (1 << 23) - 1.;
}

/* owned simplices: the Euler characteristic, the edges above 4L/3, the
   shorter than 2L/3 and the smallest angle, at the box's faces too, the
   volume inside (of a closed mesh), the integral of y n_y (walls of
   constant x or z add nothing: the volume under a wave) */
typedef struct {
  long chi, over, small, edges;
  double angle, volume, under;
} Form;

static Form form (Hmesh * M, HmPart * P, double L)
{
  Form s = { 0, 0, 0, 0, 180., 0., 0. };
  for (int k = 0; k < D; k++)
    hm_foreach (M, k, t)
      s.chi += mine (P, k, t) ? (k & 1 ? -1 : 1) : 0;
  hm_foreach (M, 1, e) {
    if (!mine (P, 1, e))
      continue;
    HmShape q;
    hm_shape (M, 1, e, &q);
    s.edges++, s.over += q.measure > 4 * L / 3;
    s.small += q.measure < 2 * L / 3;
  }
  hm_foreach (M, D - 1, t) {
    if (!mine (P, D - 1, t))
      continue;
    double p[3][3] = { { 0 } };
    for (int j = 0; j < D; j++) {
      uint32_t v = hm_vertex (M, D - 1, t, j);
      for (int d = 0; d < D; d++)
        p[j][d] = hm_x (M, d)[v] - 0.5;
    }
#if D == 2
    s.volume += (p[0][0] * p[1][1] - p[0][1] * p[1][0]) / 2;
    s.under += (p[0][1] + p[1][1]) / 2 * (p[0][0] - p[1][0]);
#else
    for (int d = 0; d < 3; d++) {
      int e = (d + 1) % 3, h = (d + 2) % 3;
      s.volume += p[0][d] * (p[1][e] * p[2][h] - p[1][h] * p[2][e]) / 6;
    }
    s.under += (p[0][1] + p[1][1] + p[2][1]) / 6 *
      ((p[1][2] - p[0][2]) * (p[2][0] - p[0][0]) -
       (p[1][0] - p[0][0]) * (p[2][2] - p[0][2]));
    HmShape q;
    hm_shape (M, 2, t, &q);
    s.angle = fmin (s.angle, q.angle_min);
#endif
  }
  long n[4] = { s.chi, s.over, s.small, s.edges }, m[4];
  double v = s.volume, a = s.angle, u = s.under;
  MPI_Allreduce (n, m, 4, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (&v, &s.volume, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (&u, &s.under, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (&a, &s.angle, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  s.chi = m[0], s.over = m[1], s.small = m[2], s.edges = m[3];
  return s;
}

static long nleft = 0;                 /* the points left off, in all */

/* f's interface made, remeshed (L in eta) and looked at; the volume */
static double test_remesh (const char * name, HmFunction f, int depth,
                           double L, int iterations, int part, int may)
{
  tree_replicated (depth + 1, 4);
  refine_corner (depth);
  double eta = tree_get_size () / hm_tree_lattice_side ();
  CHECK (!part || tree_mpi_partition (NULL) == 0, "the tree partitioned");
  Hmesh * M = hmesh_new (D - 1);
  HmPart * P = NULL;
  if (part)
    P = hm_part_from_function (M, f, 0);
  else
    hm_tree_march (M, f, 0, NULL);
  L *= eta;
  Form a = form (M, P, L), b;
  Seen s = look (M, P, f, eta), t;
  HmRemeshCounts c;
  long over = hm_remesh_function (M, L, iterations, f, &c);
  b = form (M, P, L), t = look (M, P, f, eta);
  int npe = part ? 1 : tree_npe ();          /* look () and form () sum */
  if (tree_rank () == 0)
    printf ("remesh, %s%s: %ld edges, then %ld (%ld split, %ld collapsed, "
            "%ld flipped), %ld short, %ld long; angles from %.1f, then %.1f; "
            "%ld left off\n", name, part ? "" : ", no partition",
            a.edges / npe, b.edges / npe, c.split, c.collapse, c.flip,
            b.small / npe, over, a.angle, b.angle, c.off);
  CHECK (s.n > 0, "%s: no mesh", name);
  CHECK (over >= 0 && over * npe == b.over, "%s: %ld edges above 4L/3, %ld "
         "returned", name, b.over, over);
  CHECK (1000 * over * npe <= b.edges, "%s: %ld edges above 4L/3", name,
         over);
  CHECK (c.off * npe == t.off && 1000 * t.off <= may * t.n,
         "%s: %ld off f = 0, %ld counted", name, t.off, c.off);
  CHECK (t.against == 0, "%s: %ld against the slope", name, t.against);
  CHECK (a.chi == b.chi, "%s: Euler %ld, then %ld", name, a.chi, b.chi);
  CHECK ((s.walls > 0) == (t.walls > 0), "%s: %ld points on walls, then %ld",
         name, s.walls, t.walls);
  CHECK (c.mine.project >= 0 && (!part ||
         sum (c.mine.project) == c.project), "%s: the shares", name);
  if (iterations) {
    CHECK (b.angle > 15, "%s: an angle of %g", name, b.angle);
    CHECK (50 * b.small <= b.edges, "%s: %ld short edges of %ld", name,
           b.small, b.edges);
    CHECK (c.collapse > 0, "%s: no collapse", name);
  }
  else
    CHECK (c.split > s.n / 2 / npe, "%s: %ld splits", name, c.split);
  CHECK (hm_check (M) == 0, "%s: the invariants", name);
  if (part) {
    char ref[64];
    snprintf (ref, sizeof ref, "re-%s-%d-%d", name, depth, iterations);
    same_as_one (hash (M, P), ref);
  }
  hm_part_free (P), hmesh_free (M);
  tree_partition_free (), tree_destroy ();
  nleft += c.off;
  return b.volume / npe;
}

/* hm_remesh () on a marched wave, its volume kept or not, the points on the
   walls fewer, still there */
static void test_walls (int volume)
{
  tree_replicated (D == 2 ? 5 : 2, 4);
  refine_corner (D == 2 ? 4 : 1);
  CHECK (tree_mpi_partition (NULL) == 0, "the tree partitioned");
  double eta = tree_get_size () / hm_tree_lattice_side (), L = 1.4 * eta;
  Hmesh * M = hmesh_new (D - 1);
  HmPart * P = hm_part_from_function (M, wave, 0);
  Seen s = look (M, P, wave, eta), t;
  Form a = form (M, P, L), b;
  HmRemeshCounts c;
  long over = hm_remesh (M, L, 3, volume, &c);
  b = form (M, P, L), t = look (M, P, wave, eta);
  double off = fabs (b.under - a.under);
  if (tree_rank () == 0)
    printf ("walls, volume %d: %ld edges, then %ld, %ld short; %ld points on "
            "walls, then %ld; angles from %.1f, then %.1f; the volume off by "
            "%.1e, %.1e unbalanced\n", volume, a.edges, b.edges, b.small,
            s.walls, t.walls, a.angle, b.angle, off, c.unbalanced);
  CHECK (over == 0 && a.chi == b.chi, "walls: %ld long edges, Euler %ld, "
         "then %ld", over, a.chi, b.chi);
  CHECK (D == 2 ? t.walls == 2 : t.walls < 0.8 * s.walls && t.walls > 4,
         "walls: %ld points, then %ld", s.walls, t.walls);
  CHECK (b.angle > 10 && 50 * b.small <= b.edges, "walls: an angle of %g, "
         "%ld short edges", b.angle, b.small);
  if (volume)
    CHECK (fabs (b.under - a.under - c.unbalanced) < 1e-13, "walls: the "
           "volume %.17g from %.17g, %g unbalanced", b.under, a.under,
           c.unbalanced);
  CHECK (hm_check (M) == 0, "walls: the invariants");
  same_as_one (hash (M, P), volume ? "walls-volume" : "walls");
  hm_part_free (P), hmesh_free (M);
  tree_partition_free (), tree_destroy ();
}

/* the edges shorter than l by the ends they have on walls: 0, 1, 2 */
static void short_ends (Hmesh * M, HmPart * P, double l, long * n)
{
  long m[3] = { 0, 0, 0 };
  hm_foreach (M, 1, e) {
    HmShape q;
    hm_shape (M, 1, e, &q);
    if (mine (P, 1, e) && q.measure < l)
      m[(hm_domain_faces (M, 0, hm_vertex (M, 1, e, 0)) != 0) +
        (hm_domain_faces (M, 0, hm_vertex (M, 1, e, 1)) != 0)]++;
  }
  MPI_Allreduce (m, n, 3, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
}

/* the rounds of collapses alone, of edges so short that few are refused:
   those into a wall and along it go as those inside */
static void test_wall_rounds (void)
{
  tree_replicated (D == 2 ? 5 : 2, 4);
  refine_corner (D == 2 ? 4 : 1);
  CHECK (tree_mpi_partition (NULL) == 0, "the tree partitioned");
  double eta = tree_get_size () / hm_tree_lattice_side ();
  if (D == 2)
    height = (floor (0.37 / eta) - 0.05) * eta;
  Hmesh * M = hmesh_new (D - 1);
  HmPart * P = hm_part_from_function (M, slope, 0);
  long a[3], b[3];
  short_ends (M, P, 0.3 * eta, a);
  hm_collapse_short (M, 0.3 * eta, 2 * eta);
  short_ends (M, P, 0.3 * eta, b);
  if (tree_rank () == 0)
    printf ("walls, edges below 0.3 eta: %ld inside, %ld onto, %ld along; "
            "then %ld, %ld, %ld\n", a[0], a[1], a[2], b[0], b[1], b[2]);
  CHECK (a[1] > 0 && (D == 2 || a[2] > 0), "wall rounds: no short edges");
  CHECK (10 * b[1] <= a[1] && 10 * b[2] <= a[2], "wall rounds: %ld onto, "
         "%ld along left of %ld, %ld", b[1], b[2], a[1], a[2]);
  CHECK (hm_check (M) == 0, "wall rounds: the invariants");
  same_as_one (hash (M, P), "wall-rounds");
  hm_part_free (P), hmesh_free (M);
  tree_partition_free (), tree_destroy ();
}

static void test_remeshes (void)
{
  test_wall_rounds ();
  test_walls (0);
  test_walls (1);
  const int d = D == 2 ? 5 : 2;
  double v = D == 2 ? M_PI * 0.31 * 0.31 : 4. / 3. * M_PI * 0.31*0.31*0.31;
  double fine = test_remesh ("ball", ball, d, 1.4, 3, 1, 0);
  double coarse = test_remesh ("ball", ball, d - 1, 1.4, 3, 1, 0);
  double ratio = (coarse - v) / (fine - v);
  if (tree_rank () == 0)
    printf ("remesh, ball: the volume off by %.2e, %.2e of it, ratio %.2f\n",
            coarse / v - 1, fine / v - 1, ratio);
  CHECK (ratio > 3 && ratio < 5, "the volume: a ratio of %g", ratio);
  test_remesh ("ball", ball, d - 1, 1.4, 3, 0, 0);
  test_remesh ("joined", joined, D == 2 ? d : d - 1, 1.4, 3, 1, 5);
  test_remesh ("wave", wave, D == 2 ? d : d - 1, 1.4, 3, 1, 0);
  test_remesh ("drop", drop, d, 1.4, 3, 1, 0);
  /* the splits alone: every new point a last split's */
  test_remesh ("wave", wave, d - 1, 0.5, 0, 1, 0);
  test_remesh ("ball", ball, d - 1, 0.5, 0, 0, 0);
  /* along edges of the box: the points that stay there are counted */
  long off = nleft;
  test_remesh ("slant", slant, d - 1, 0.5, 0, 1, 20);
  CHECK (nleft > off, "slant: none left off");

  tree_replicated (d, 4);
  Hmesh * M = hmesh_new (D - 1);
  CHECK (hm_remesh_function (M, 0.01, 3, ball, NULL) == -1,
         "a mesh not in the tree");
  CHECK (hm_tree_march (M, ball, 0, NULL) > 0, "a march");
  CHECK (hm_remesh_function (M, 0., 3, ball, NULL) == -1, "no length");
  hmesh_free (M), tree_destroy ();
}

static void test_loose (void)
{
  tree_replicated (DEPTH + 2, 4);
  refine_corner (DEPTH);
  double eta = tree_get_size () / hm_tree_lattice_side ();
  unsigned seed = 7;
  const int n = 3000;
  Hmesh * M = hmesh_new (D - 1);
  for (int q = 0; q < n; q++) {        /* half of them by an edge */
    double x[D], c[3] = { 0.43, 0.47, 0.45 };
    int on = q % D, by = (q / D) % D, turn = (q / 7) % 4;
    for (int d = 0; d < D; d++)
      x[d] = 0.241 * frand (&seed);
    x[on] = turn & 1 ? 0.241 : -0.241;
    if (q & 1)
      x[by] = turn & 2 ? 0.241 : -0.241;
    for (int d = 0; d < D; d++)
      x[d] += c[d] + 0.25 * eta * frand (&seed);
    hm_vertex_add (M, x);
  }
  CHECK (hm_tree_bind (M) == 0, "loose points in the tree");
  long off = -1, moved = hm_project_function (M, edges, NULL, &off);
  Seen s = look (M, NULL, edges, eta);
  CHECK (moved > 0.99 * n && off == 0 && s.off == 0,
         "a box's edges: %ld moved, %ld left off, %ld off f = 0", moved, off,
         s.off);
  if (tree_rank () == 0)
    printf ("onto, a box's edges: %ld of %d loose points moved, %ld left "
            "off\n", moved, n, off);
  hmesh_free (M);

  M = hmesh_new (D - 1);
  for (int q = 0; q < 64; q++) {       /* 1e-4 eta from x = 0 or 1 */
    double x[D];
    for (int d = 0; d < D; d++)
      x[d] = 0.5 + 0.4 * frand (&seed);
    x[0] = q & 1 ? 1e-4 * eta : 1. - 1e-4 * eta;
    x[1] = 0.4 + 0.2 * x[0] + 1e-6 * eta * (q % 5 - 2);
    hm_vertex_add (M, x);
  }
  CHECK (hm_tree_bind (M) == 0, "points by the walls in the tree");
  moved = hm_project_function (M, walled, NULL, &off);
  CHECK (moved > 0 && off == 0 && !outside, "by the walls: %ld moved, %ld "
         "left off, f called outside: %d", moved, off, outside);
  hmesh_free (M);
  tree_destroy ();
}

static void test_reach (void)
{
  tree_replicated (DEPTH + 2, 4);
  refine_corner (DEPTH);
  double eta = tree_get_size () / hm_tree_lattice_side ();
  /* not partitioned: each process the whole */
  Hmesh * A = hmesh_new (D - 1);
  CHECK (hm_tree_march (A, ball, 1, NULL) > 0, "the whole");
  long all = hm_count (A, 0), off = -1;
  shifted = 0.3 * eta;
  long na = hm_project_function (A, moved_ball, NULL, &off);
  CHECK (na == all && off == 0, "not partitioned: %ld of %ld moved, %ld off",
         na, all, off);
  CHECK (hm_check (A) == 0, "not partitioned: the invariants");
  CHECK (tree_mpi_partition (NULL) == 0, "the tree partitioned");

  Hmesh * B = hmesh_new (D - 1);
  HmPart * P = hm_part_from_function (B, ball, 1);
  CHECK (P, "no partition");
  if (P) {
    uint64_t h = hash (B, P);
    unsigned char * keep = malloc (hm_end (B, 0) + 1);
    memset (keep, 1, hm_end (B, 0) + 1);
    long n = hm_project_function (B, moved_ball, keep, &off);
    CHECK (n == 0 && off == 0 && hash (B, P) == h, "all kept: %ld moved", n);
    free (keep);
    shifted = 1. * eta;                /* sqrt (3) / 2 along a diagonal */
    n = hm_project_function (B, moved_ball, NULL, &off);
    CHECK (n == 0 && off == all && hash (B, P) == h,
           "out of reach: %ld moved, %ld off of %ld", n, off, all);
    shifted = 0.3 * eta;
    n = hm_project_function (B, moved_ball, NULL, &off);
    CHECK (n == all && off == 0, "within reach: %ld moved, %ld off", n, off);
    /* the same as A: its every simplex, on each process */
    uint64_t mineA = hash (A, NULL), hb = hash (B, P);
    CHECK (mineA == hb * (uint64_t) tree_npe (),
           "partitioned or not: not the same mesh");
  }
  shifted = 0;
  hm_part_free (P), hmesh_free (A), hmesh_free (B);
  Hmesh * C = hmesh_new (D - 1);
  CHECK (hm_project_function (C, ball, NULL, &off) == -1,
         "a mesh not in the tree");
  hmesh_free (C);
  tree_partition_free (), tree_destroy ();
}

int main (void)
{
  test_onto ("ball", ball, 0, 0);
  test_onto ("square", square, 0, 0);
  test_onto ("cube", cube, 0, 0);
  test_onto ("joined", joined, 0, 20);
  test_onto ("wave", wave, 1, 0);
  test_onto ("slant", slant, 1, 5);
  test_loose ();
  test_reach ();
  test_remeshes ();
  int rank, npe, all = 0;
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  MPI_Comm_size (MPI_COMM_WORLD, &npe);
  MPI_Allreduce (&fails, &all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0)
    printf (all ? "%d failed\n" : "passed on %d processes, %dD\n",
            all ? all : npe, D);
  return all != 0;
}
