/*
.. Weak scaling of remeshing a partitioned mesh: the same number of
.. triangles a process on any number of processes. Setup, not timed: a
.. sphere (radius 0.3) by hm_tree_from_function () on a tree refined near
.. it (DEPTH, default 3), made even by the one-process hm_remesh () to
.. 2 L1 on every process alike (L1 the target on one process); the tree
.. partitioned by weight (a leaf's: 1 and the mesh points in it, so that
.. the mesh is balanced, not the cells); the mesh distributed and split to
.. L = sqrt (A / (0.433 TRI npe)), TRI triangles a process (equilateral
.. triangles of side L cover the area A). Then, timed, a step and one
.. remeshing iteration's calls to L' = 0.6 L, in hm_remesh ()'s order:
..
..   advect    one hm_part_advect () step (a rotation and a stretch)
..   split     hm_split_long (M, 4/3 L')
..   collapse  hm_collapse_short (M, 4/5 L', 4/3 L')
..   flip      hm_flip_valence (M, 1)
..   smooth    hm_smooth (M, 0.5, NULL), one pass
..   project   hm_project () onto the mesh before the smoothing
..   (with -DBENCH_SMOOTH_PROJECT the two as one: smoothproject,
..   hm_smooth_project ())
..
.. Each call is timed after a barrier, as the slowest process's time; the
.. MPI calls are intercepted (PMPI) for the time inside them (exchanges
.. waiting for the slowest peer included), the bytes and messages sent,
.. and the Allreduce calls (one a round, a few more a call), the bytes
.. and messages by tag (a line by_tag=tag:bytes/messages,...); the
.. triangles held (owned and ghosts) over those owned, summed.
..
.. Strong scaling: STRONG=k fixes L = L1 / sqrt (k) on every npe, the
.. whole mesh of the weak run on k processes, shared by npe.
..
.. Built with -pg -DBENCH_GPROF, gprof samples the timed calls only
.. (moncontrol ()), not the setup that every process repeats.
..
.. The steady case: STEADY=n remeshes to L' first (three iterations),
.. then makes n steps of an advection and one remeshing iteration each at
.. the same L' (the collapse below LMIN_F L', 0.8 or 2/3; NOREMESH=1 the
.. advection alone), and prints after each a line of the mesh's quality
.. (Q: the angles, the radius ratio 2r/R, the lengths over L', the
.. valences, the volume). For one process: the quality is of the mesh
.. held. bench_part_remesh.py quality makes it a table.
..
.. Built with -DBENCH_REMESH, after the advection one hm_remesh (M,
.. 0.6 L, REMESH_IT, REMESH_VOL) is timed alone (op remesh, or remeshvol
.. with the volume kept; REMESH_IT iterations, 1 by default), its counts
.. and unbalanced volume printed.
..
.. The setup line ends with threads=T: OpenMP's threads a process (1
.. without -fopenmp); the hybrid runs of doc/remesh.tex, H6
.. (tests/bench_hybrid.sh).
..
.. In the steady case each call of each step is timed too (after a
.. barrier, the slowest process; and the mean time inside MPI), and
.. summed over the steps: one line a call at the end, "steady op=..."
.. (ref is hm_ref_new (), the copy projected onto). How much of a step
.. the remeshing takes (doc/remesh.tex, MPI and OpenMP, H0).
..
.. STEADY_SP=1: the steps' smoothing and projection as one
.. hm_smooth_project (), the colouring kept and repaired, timed a step
.. with the points recoloured; STEADY_SP=2 the same, every colour
.. dropped first (all coloured again each step).
..
.. Built with -DBENCH_DEFERRED, the split, collapse and flip calls end
.. without their refreshes (they keep every held set A), and one refresh
.. after them is timed alone (op=refresh).
..
.. Environment: TRI (default 100000), DEPTH, STRONG. Output: one line a
.. call on rank 0, as key=value pairs. Build and run:
.. bench_part_remesh.sh.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <mpi.h>
#ifdef BENCH_GPROF
# include <sys/gmon.h>      /* moncontrol (): only the timed calls */
#endif
#include "tree.h"
#include "tree-mpi.h"
#include "block-ghosts.h"
#include "hmesh.h"
#include "hmesh-tree.h"
#include "hmesh-implicit.h"
#include "hmesh-vof.h"
#include "hmesh-mpi.h"
#include "hmesh-remesh.h"
#include "hmesh-mpi-impl.h"          /* P->recoloured, P->ncolour */
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef BENCH_DEFERRED
# include "hmesh-mpi-impl.h"   /* P->deferred: one refresh, timed alone */
#endif

#if CWRAP_DIMENSION != 3
# error "a surface: -dimension=3"
#endif
#define D 3

/* -------- the MPI calls, intercepted -------- */

static double mpi_time = 0.;
static long mpi_bytes = 0, mpi_msgs = 0, mpi_sums = 0;
#define NTAG 1024
static long tag_bytes[NTAG], tag_msgs[NTAG];   /* by tag, below NTAG */

static double now (void)
{
  struct timespec t;
  clock_gettime (CLOCK_MONOTONIC, &t);
  return (double) t.tv_sec + 1e-9 * (double) t.tv_nsec;
}

int MPI_Isend (const void * buf, int count, MPI_Datatype type, int dest,
               int tag, MPI_Comm comm, MPI_Request * req)
{
  int size;
  PMPI_Type_size (type, &size);
  mpi_bytes += (long) count * size, mpi_msgs++;
  if (tag >= 0 && tag < NTAG)
    tag_bytes[tag] += (long) count * size, tag_msgs[tag]++;
  double t = now ();
  int r = PMPI_Isend (buf, count, type, dest, tag, comm, req);
  mpi_time += now () - t;
  return r;
}

int MPI_Waitall (int n, MPI_Request * req, MPI_Status * st)
{
  double t = now ();
  int r = PMPI_Waitall (n, req, st);
  mpi_time += now () - t;
  return r;
}

/* the input of the last sum of one long: a call's own count, as every
   partitioned remeshing call ends with hm_part_reduce_sum (made) */
static long last_sum = 0;
static long mine_count = -1;          /* a call's own count when the call
                                         gives it (hm_remesh ()), else the
                                         last sum's input */

int MPI_Allreduce (const void * a, void * b, int n, MPI_Datatype type,
                   MPI_Op op, MPI_Comm comm)
{
  if (n == 1 && type == MPI_LONG && op == MPI_SUM)
    last_sum = *(const long *) a;
  double t = now ();
  int r = PMPI_Allreduce (a, b, n, type, op, comm);
  mpi_time += now () - t, mpi_sums++;
  return r;
}

int MPI_Allgather (const void * a, int n, MPI_Datatype ta, void * b, int m,
                   MPI_Datatype tb, MPI_Comm comm)
{
  double t = now ();
  int r = PMPI_Allgather (a, n, ta, b, m, tb, comm);
  mpi_time += now () - t;
  return r;
}

int MPI_Allgatherv (const void * a, int n, MPI_Datatype ta, void * b,
                    const int * m, const int * dis, MPI_Datatype tb,
                    MPI_Comm comm)
{
  double t = now ();
  int r = PMPI_Allgatherv (a, n, ta, b, m, dis, tb, comm);
  mpi_time += now () - t;
  return r;
}

int MPI_Exscan (const void * a, void * b, int n, MPI_Datatype type,
                MPI_Op op, MPI_Comm comm)
{
  double t = now ();
  int r = PMPI_Exscan (a, b, n, type, op, comm);
  mpi_time += now () - t;
  return r;
}

int MPI_Bcast (void * a, int n, MPI_Datatype type, int root, MPI_Comm comm)
{
  double t = now ();
  int r = PMPI_Bcast (a, n, type, root, comm);
  mpi_time += now () - t;
  return r;
}

/* -------- the sphere -------- */

static const double R0 = 0.3, C0[3] = { 0.5, 0.5, 0.5 };

static double shape (double x, double y, double z)
{
  return sqrt ((x - C0[0])*(x - C0[0]) + (y - C0[1])*(y - C0[1]) +
               (z - C0[2])*(z - C0[2])) - R0;
}

static void refine_near (int to)
{
  for (int pass = 0; pass < 2 * to; pass++) {
    const TreeCaches * tc = tree_caches ();
    int n = 0;
    Index * todo = malloc ((size_t) tc->nleaves * sizeof (Index));
    for (int q = 0; q < tc->nleaves; q++) {
      Index p = tc->leaves[q].p;
      double w = 1. / (double) (1L << p.level), r2 = 0.;
      double c[3] = { (p.i + 0.5) * w, (p.j + 0.5) * w, (p.k + 0.5) * w };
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

/* a rotation and a stretch along x, of rates about 0.5 */
static void fill (face_vector uf)
{
  foreach_face_x ()
    uf.x[] = (Real) (-(y - 0.5) + 0.3 * (z - 0.5) + 0.2 * (x - 0.5));
  foreach_face_y ()
    uf.y[] = (Real) (x - 0.5 - 0.1 * (y - 0.5));
  foreach_face_z ()
    uf.z[] = (Real) (0.2 * (x - 0.5) - 0.1 * (z - 0.5));
}

/* the mesh's quality, one line (STEADY) */
static void quality (Hmesh * Q, double Lp, int step, double lf, int remesh)
{
  double amin = 180, amax = 0, sminang = 0, sq = 0, qmin = 1, vol = 0;
  long nt = 0, small = 0, poor = 0;
  hm_foreach (Q, 2, t) {
    double p[3][3];
    for (int j = 0; j < 3; j++) {
      uint32_t v = hm_vertex (Q, 2, t, j);
      for (int d = 0; d < 3; d++)
        p[j][d] = Q->x[d][v];
    }
    double l[3], ang[3];
    for (int j = 0; j < 3; j++) {
      double s = 0;
      for (int d = 0; d < 3; d++)
        s += (p[(j + 1) % 3][d] - p[(j + 2) % 3][d]) *
          (p[(j + 1) % 3][d] - p[(j + 2) % 3][d]);
      l[j] = sqrt (s);                 /* opposite vertex j */
    }
    for (int j = 0; j < 3; j++) {
      double c = (l[(j + 1) % 3] * l[(j + 1) % 3] + l[(j + 2) % 3] *
                  l[(j + 2) % 3] - l[j] * l[j]) /
        (2 * l[(j + 1) % 3] * l[(j + 2) % 3]);
      c = c > 1 ? 1 : c < -1 ? -1 : c;
      ang[j] = acos (c) * 180 / M_PI;
    }
    double mn = fmin (ang[0], fmin (ang[1], ang[2]));
    double mx = fmax (ang[0], fmax (ang[1], ang[2]));
    double qq = (l[1] + l[2] - l[0]) * (l[2] + l[0] - l[1]) *
      (l[0] + l[1] - l[2]) / (l[0] * l[1] * l[2]);
    amin = fmin (amin, mn), amax = fmax (amax, mx), sminang += mn;
    qmin = fmin (qmin, qq), sq += qq, nt++;
    small += mn < 30, poor += qq < 0.5;
    vol += (p[0][0] * (p[1][1] * p[2][2] - p[1][2] * p[2][1]) -
            p[0][1] * (p[1][0] * p[2][2] - p[1][2] * p[2][0]) +
            p[0][2] * (p[1][0] * p[2][1] - p[1][1] * p[2][0])) / 6.;
  }
  uint32_t end0 = hm_end (Q, 0);
  uint32_t * val = calloc (end0 + 1, sizeof (uint32_t));
  double sl = 0, sl2 = 0, lo = 1e30, hi = 0;
  long ne = 0;
  hm_foreach (Q, 1, e) {
    uint32_t a = hm_vertex (Q, 1, e, 0), b = hm_vertex (Q, 1, e, 1);
    val[a]++, val[b]++;
    double s = 0;
    for (int d = 0; d < 3; d++)
      s += (Q->x[d][a] - Q->x[d][b]) * (Q->x[d][a] - Q->x[d][b]);
    s = sqrt (s) / Lp;
    sl += s, sl2 += s * s, lo = fmin (lo, s), hi = fmax (hi, s), ne++;
  }
  long np = 0, six = 0;
  double dev = 0;
  hm_foreach (Q, 0, v) {
    np++, six += val[v] == 6;
    dev += fabs ((double) val[v] - 6);
  }
  free (val);
  double m = sl / ne;
  printf ("Q lf=%.4f remesh=%d step=%d tri=%ld minang=%.3f maxang=%.3f "
          "meanminang=%.3f small30=%.6f qmean=%.5f qmin=%.5f poor05=%.6f "
          "lmean=%.5f lsd=%.5f lmin=%.5f lmax=%.5f val6=%.5f valdev=%.5f "
          "vol=%.10e\n", lf, remesh, step, nt, amin, amax, sminang / nt,
          (double) small / nt, sq / nt, qmin, (double) poor / nt, m,
          sqrt (sl2 / ne - m * m), lo, hi, (double) six / np, dev / np, vol);
  fflush (stdout);
}


/* -------- timing a call -------- */

static int rank, npe;
static HmPart * P;
static Hmesh * M;

/* -------- the steady case: each call of each step, summed -------- */

enum { LAP_ADVECT, LAP_REF, LAP_SPLIT, LAP_COLLAPSE, LAP_FLIP, LAP_SMOOTH,
       LAP_PROJECT, LAP_SP, LAPS };
static const char * lap_name[LAPS] = { "advect", "ref", "split",
  "collapse", "flip", "smooth", "project", "smoothproject" };
static double lap_time[LAPS], lap_mpi[LAPS], lap_t0, lap_m0;
static int lap_used[LAPS];

static void lap_start (void)
{
  PMPI_Barrier (MPI_COMM_WORLD);
  lap_m0 = mpi_time;
  lap_t0 = now ();
}

/* the slowest process's time since lap_start (), and the mean time in
   MPI, added to call i's */
static void lap_stop (int i)
{
  double t = now () - lap_t0, m = mpi_time - lap_m0, tmax, msum;
  PMPI_Allreduce (&t, &tmax, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  PMPI_Allreduce (&m, &msum, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  int n;
  PMPI_Comm_size (MPI_COMM_WORLD, &n);
  lap_time[i] += tmax, lap_mpi[i] += msum / n, lap_used[i] = 1;
}

typedef struct {
  double t0, m0;
  long b0, n0, s0, edges, held;     /* owned and held edges at the start */
} Mark;

static long owned_edges (void)
{
  long n = 0;
  hm_foreach (M, 1, e)
    n += hm_part_owner (P, 1, e) == rank;
  return n;
}

/* the edge cut by pairs of ranks: the edges whose two points have
   owners i < j, each counted once (by the edge's owner); printed by rank
   0 as "npe= cut i= j= edges=", and the edges owned in all */
static void edge_cut (Hmesh * M)
{
  long * c = calloc ((size_t) npe * npe, sizeof (long)), * all = NULL;
  long own = 0, owns = 0;
  hm_foreach (M, 1, e) {
    if (hm_part_owner (P, 1, e) != rank)
      continue;
    own++;
    int a = hm_part_owner (P, 0, hm_vertex (M, 1, e, 0)),
      b = hm_part_owner (P, 0, hm_vertex (M, 1, e, 1));
    if (a != b && a >= 0 && b >= 0)
      c[a < b ? a * npe + b : b * npe + a]++;
  }
  if (rank == 0)
    all = calloc ((size_t) npe * npe, sizeof (long));
  PMPI_Reduce (c, all, npe * npe, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
  PMPI_Reduce (&own, &owns, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
  if (rank == 0) {
    printf ("npe=%d cut_edges_owned=%ld\n", npe, owns);
    for (int i = 0; i < npe; i++)
      for (int j = i + 1; j < npe; j++)
        printf ("npe=%d cut i=%d j=%d edges=%ld\n", npe, i, j,
                all[i * npe + j]);
  }
  free (c), free (all);
}

static void start (Mark * k)
{
  k->edges = owned_edges (), k->held = (long) hm_count (M, 1);
  MPI_Barrier (MPI_COMM_WORLD);
  k->m0 = mpi_time, k->b0 = mpi_bytes, k->n0 = mpi_msgs, k->s0 = mpi_sums;
  memset (tag_bytes, 0, sizeof (tag_bytes));
  memset (tag_msgs, 0, sizeof (tag_msgs));
  k->t0 = now ();
#ifdef BENCH_GPROF
  moncontrol (1);
#endif
}

static long owned_tops (void)
{
  long n = 0;
  hm_foreach (M, 2, t)
    n += hm_part_owner (P, 2, t) == rank;
  return n;
}

/* the slowest process's time, the MPI time (mean and max), the bytes and
   messages, the sums, the made count; the owned triangles (max/mean) */
static void stop (Mark * k, const char * name, long made)
{
  double t = now () - k->t0, m = mpi_time - k->m0;
#ifdef BENCH_GPROF
  moncontrol (0);
#endif
  long sums = mpi_sums - k->s0, own = owned_tops ();
  double v[4] = { t, m, (double) own, (double) hm_count (M, 2) }, mx[4],
    sm[4];
  long c[2] = { mpi_bytes - k->b0, mpi_msgs - k->n0 }, cs[2];
  /* the measuring calls are not counted */
  double m1 = mpi_time;
  long s1 = mpi_sums;
  PMPI_Allreduce (v, mx, 4, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  PMPI_Allreduce (v, sm, 4, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  PMPI_Allreduce (c, cs, 2, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  mpi_time = m1, mpi_sums = s1;
  if (rank == 0)
    printf ("npe=%d op=%s time=%.4f mpi_mean=%.4f mpi_max=%.4f "
            "made=%ld sums=%ld bytes=%ld msgs=%ld tops=%.0f "
            "imbalance=%.3f held=%.3f\n", npe, name, mx[0], sm[1] / npe,
            mx[1], made, sums, cs[0], cs[1], sm[2], mx[2] / (sm[2] / npe),
            sm[3] / sm[2]);
  /* the bytes and messages by tag, summed (an exchange's sizes and
     contents: tags t and t + 1) */
  long tb[NTAG], tm[NTAG];
  PMPI_Reduce (tag_bytes, tb, NTAG, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
  PMPI_Reduce (tag_msgs, tm, NTAG, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
  if (rank == 0) {
    printf ("npe=%d op=%s by_tag=", npe, name);
    int first = 1;
    for (int g = 0; g < NTAG; g++)
      if (tm[g]) {
        printf ("%s%d:%ld/%ld", first ? "" : ",", g, tb[g], tm[g]);
        first = 0;
      }
    printf ("\n");
  }
  /* each rank's owned and held edges at the start and its own count (the
     advection's and the refresh's are not ones), checked against the
     total */
  int counted = strcmp (name, "advect") && strcmp (name, "refresh");
  long mine[3] = { k->edges, k->held,
                   mine_count >= 0 ? mine_count : last_sum }, * all = NULL;
  mine_count = -1;
  if (rank == 0)
    all = malloc ((size_t) 3 * npe * sizeof (long));
  PMPI_Gather (mine, 3, MPI_LONG, all, 3, MPI_LONG, 0, MPI_COMM_WORLD);
  if (rank == 0) {
    long sum = 0;
    for (int i = 0; i < 3; i++) {
      printf ("npe=%d op=%s per_rank=%s ", npe, name,
              i == 0 ? "edges" : i == 1 ? "held" : "made");
      for (int r = 0; r < npe; r++)
        if (i < 2 || counted)
          printf ("%s%ld", r ? "," : "", all[3 * r + i]);
        else
          printf ("%s-", r ? "," : "");
      printf ("\n");
    }
    for (int r = 0; r < npe; r++)
      sum += all[3 * r + 2];
    if (counted && sum != made)
      printf ("npe=%d op=%s per_rank_check=FAILED (%ld, not %ld)\n", npe,
              name, sum, made);
    free (all);
  }
  fflush (stdout);
}

/* OpenMP's threads a process: 1 without -fopenmp */
static int bench_threads (void)
{
#ifdef _OPENMP
  return omp_get_max_threads ();
#else
  return 1;
#endif
}

int main (int argc, char ** argv)
{
  const char * s = getenv ("TRI");
  double tri = s ? atof (s) : 1e5;
  s = getenv ("DEPTH");
  int depth = s ? atoi (s) : 3;
#ifdef BENCH_GPROF
  moncontrol (0);                 /* the setup is not profiled */
#endif
  tree_replicated (depth, 4);
  rank = tree_rank (), npe = tree_npe ();
  refine_near (depth);
  double area = 4. * M_PI * R0 * R0;
  s = getenv ("STRONG");                /* the whole mesh fixed */
  int strong = s ? atoi (s) : 0;
  double L1 = sqrt (area / (0.433 * tri)),
    L = L1 / sqrt ((double) (strong > 0 ? strong : npe));
  double h = tree_get_size () / ((double) tree_get_block_m () *
                                 (double) (1L << depth));

  double t0 = now ();
  M = hmesh_new (2);
  if (hm_tree_from_function (M, shape) <= 0) {
    fprintf (stderr, "no interface\n");
    return 1;
  }
  long marching = (long) hm_count (M, 2);
  hm_remesh (M, 2. * L1, 2, 0, NULL);  /* one process's, on each alike */
  long even = (long) hm_count (M, 2);
  scalar c = scalar_new ();
  hm_vof (M, c);

  /* the leaves' weights: 1 and the mesh points in each */
  const TreeCaches * tc = tree_caches ();
  int nleaves = tc->nleaves;
  double * w = malloc ((size_t) nleaves * sizeof (double));
  for (int q = 0; q < nleaves; q++)
    w[q] = 1.;
  hm_foreach (M, 0, v) {
    double x[3] = { M->x[0][v], M->x[1][v], M->x[2][v] };
    uint32_t q = hm_tree_locate (M, x);
    if (q < (uint32_t) nleaves)
      w[q] += 1.;
  }
  if (tree_mpi_partition (w) != 0) {
    fprintf (stderr, "partition failed\n");
    return 1;
  }
  free (w);
  P = hm_part_new (M);
  if (!P || hm_part_distribute (P) != 0) {
    fprintf (stderr, "distribution failed\n");
    return 1;
  }
  hm_split_long (M, L);
  long own = owned_tops (), all;
  PMPI_Allreduce (&own, &all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0)
    printf ("npe=%d setup=%.2f depth=%d h=%.5f L=%.5f tri_per_process=%.0f "
            "strong=%d leaves=%d marching=%ld even=%ld tops=%ld "
            "threads=%d\n", npe, now () - t0, depth, h, L, tri, strong,
            nleaves, marching, even, all, bench_threads ());

  if (getenv ("STEADY")) {
    /* the steady case: remeshed to L' = 0.6 L first (three iterations),
       then STEADY steps of an advection and one remeshing iteration each
       at the same L', a quality line after each; LMIN_F the collapse
       bound over L' (0.8, or 2/3), NOREMESH=1 the advection alone */
    int steps = atoi (getenv ("STEADY"));
    double Lp = 0.6 * L;
    double lf = getenv ("LMIN_F") ? atof (getenv ("LMIN_F")) : 0.8;
    double lmin = lf * Lp, lmax = 4. / 3. * Lp, dt = 0.4 * h;
    int remesh = !getenv ("NOREMESH");
    int sp = getenv ("STEADY_SP") ? atoi (getenv ("STEADY_SP")) : 0;
    face_vector u;
    fill (u);
    for (int it = 0; it < 3; it++) {
      HmRef * R0 = hm_ref_new (M);
      hm_split_long (M, lmax);
      hm_collapse_short (M, lmin, lmax);
      hm_flip_valence (M, 1);
      hm_smooth (M, 0.5, NULL);
      hm_project (M, R0, NULL);
      hm_ref_free (R0);
    }
    hm_split_long (M, lmax);
    quality (M, Lp, -1, lf, remesh);
    long tot[3] = { 0, 0, 0 };
    double t1 = now ();
    for (int s = 0; s < steps; s++) {
      lap_start ();
      hm_part_advect (P, u, c, dt, u, s ? dt : 0.);
      lap_stop (LAP_ADVECT);
      if (remesh) {
        lap_start ();
        HmRef * R1 = hm_ref_new (M);
        lap_stop (LAP_REF);
        lap_start ();
        tot[0] += hm_split_long (M, lmax);
        lap_stop (LAP_SPLIT);
        lap_start ();
        tot[1] += hm_collapse_short (M, lmin, lmax);
        lap_stop (LAP_COLLAPSE);
        lap_start ();
        tot[2] += hm_flip_valence (M, 1);
        lap_stop (LAP_FLIP);
        if (sp) {                     /* one call, the colouring repaired */
          if (sp == 2)                /* or made again */
            memset (M->colour, HM_NO_COLOUR, hm_end (M, 0));
          PMPI_Barrier (MPI_COMM_WORLD);
          double t0 = now ();
          lap_start ();
          hm_smooth_project (M, 0.5, R1, NULL, NULL);
          lap_stop (LAP_SP);
          double t = now () - t0, tmax;
          PMPI_Allreduce (&t, &tmax, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
          if (rank == 0)
            printf ("step %d smoothproject time=%.4f recoloured=%ld "
                    "colours=%d rounds=%d\n", s, tmax, P->recoloured,
                    P->ncolour, P->colour_rounds);
        }
        else {
          lap_start ();
          hm_smooth (M, 0.5, NULL);
          lap_stop (LAP_SMOOTH);
          lap_start ();
          hm_project (M, R1, NULL);
          lap_stop (LAP_PROJECT);
        }
        hm_ref_free (R1);
      }
      quality (M, Lp, s, lf, remesh);
    }
    long bad = hm_check (M) != 0, all;
    PMPI_Allreduce (&bad, &all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0)
      printf ("steady lminf=%.4f steps=%d time=%.1f splits=%ld "
              "collapses=%ld flips=%ld check=%s\n", lf, steps, now () - t1,
              tot[0], tot[1], tot[2], all ? "FAILED" : "ok");
    double step = 0;
    for (int i = 0; i < LAPS; i++)
      step += lap_time[i];
    for (int i = 0; i < LAPS && rank == 0 && steps > 0; i++)
      if (lap_used[i])
        printf ("npe=%d steady op=%s steps=%d time=%.4f per_step=%.5f "
                "share=%.3f mpi_mean=%.4f\n", npe, lap_name[i], steps,
                lap_time[i], lap_time[i] / steps, lap_time[i] / step,
                lap_mpi[i]);
    hm_part_free (P);
    hmesh_free (M);
    scalar_free (c);
    return all != 0;
  }

  Mark k;
  face_vector uf;
  fill (uf);
  start (&k);
  long n = hm_part_advect (P, uf, c, 0.4 * h, uf, 0.);
  stop (&k, "advect", n);

  double l2 = 0.6 * L;
  edge_cut (M);                       /* at the start of the splits */
#ifdef BENCH_REMESH
  {
    int its = getenv ("REMESH_IT") ? atoi (getenv ("REMESH_IT")) : 1;
    int vol = getenv ("REMESH_VOL") ? atoi (getenv ("REMESH_VOL")) : 0;
    HmRemeshCounts rc;
    start (&k);
    n = hm_remesh (M, l2, its, vol, &rc);
    long ops = rc.split + rc.collapse + rc.flip + rc.smooth + rc.project;
    /* each process's operations by kind (counts->mine) */
    long km[5] = { rc.mine.split, rc.mine.collapse, rc.mine.flip,
                   rc.mine.smooth, rc.mine.project }, * ka = NULL;
    mine_count = km[0] + km[1] + km[2] + km[3] + km[4];
    stop (&k, vol ? "remeshvol" : "remesh", ops);
    if (rank == 0)                    /* after the timer */
      printf ("npe=%d remesh its=%d volume=%d left=%ld splits=%ld "
              "collapses=%ld flips=%ld smoothed=%ld projected=%ld "
              "unbalanced=%g\n", npe, its, vol, n, rc.split, rc.collapse,
              rc.flip, rc.smooth, rc.project, rc.unbalanced);
    if (rank == 0)
      ka = malloc ((size_t) 5 * npe * sizeof (long));
    PMPI_Gather (km, 5, MPI_LONG, ka, 5, MPI_LONG, 0, MPI_COMM_WORLD);
    if (rank == 0) {
      const char * kind[5] = { "split", "collapse", "flip", "smooth",
                               "project" };
      for (int i = 0; i < 5; i++) {
        printf ("npe=%d op=%s per_rank=%s ", npe, vol ? "remeshvol" :
                "remesh", kind[i]);
        for (int r = 0; r < npe; r++)
          printf ("%s%ld", r ? "," : "", ka[5 * r + i]);
        printf ("\n");
      }
      free (ka);
    }
    long bad = n < 0 || hm_check (M) != 0;
    PMPI_Allreduce (&bad, &all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0)
      printf ("npe=%d check=%s\n", npe, all ? "FAILED" : "ok");
    hm_part_free (P);
    hmesh_free (M);
    scalar_free (c);
    return all != 0;
  }
#endif
#ifdef BENCH_DEFERRED
  P->deferred = 1;
#endif
  start (&k);
  n = hm_split_long (M, 4. / 3. * l2);
  stop (&k, "split", n);

  start (&k);
  n = hm_collapse_short (M, 0.8 * l2, 4. / 3. * l2);
  stop (&k, "collapse", n);

  start (&k);
  n = hm_flip_valence (M, 1);
  stop (&k, "flip", n);
#ifdef BENCH_DEFERRED
  P->deferred = 0;
  start (&k);
  hm_part_set_owners (P);
  n = hm_part_refresh (P);
  stop (&k, "refresh", n);
#endif

  HmRef * R = hm_ref_new (M);
#ifdef BENCH_SMOOTH_PROJECT
  long projected = 0;
  start (&k);
  n = hm_smooth_project (M, 0.5, R, NULL, &projected);
  if (rank == 0)
    printf ("npe=%d smoothproject smoothed=%ld\n", npe, n);
  stop (&k, "smoothproject", projected);   /* the last sum: the
                                               projection's */
#else
  start (&k);
  n = hm_smooth (M, 0.5, NULL);
  stop (&k, "smooth", n);

  start (&k);
  n = hm_project (M, R, NULL);
  stop (&k, "project", n);
#endif
  hm_ref_free (R);

  long bad = hm_check (M) != 0;
  PMPI_Allreduce (&bad, &all, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0)
    printf ("npe=%d check=%s\n", npe, all ? "FAILED" : "ok");
  hm_part_free (P);
  hmesh_free (M);
  scalar_free (c);
  return all != 0;
}
