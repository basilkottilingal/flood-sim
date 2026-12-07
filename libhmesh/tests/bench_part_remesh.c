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
..
.. Each call is timed after a barrier, as the slowest process's time; the
.. MPI calls are intercepted (PMPI) for the time inside them (exchanges
.. waiting for the slowest peer included), the bytes and messages sent,
.. and the Allreduce calls (one a round, a few more a call); the
.. triangles held (owned and ghosts) over those owned, summed.
..
.. Strong scaling: STRONG=k fixes L = L1 / sqrt (k) on every npe, the
.. whole mesh of the weak run on k processes, shared by npe.
..
.. Built with -pg -DBENCH_GPROF, gprof samples the timed calls only
.. (moncontrol ()), not the setup that every process repeats.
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

#if CWRAP_DIMENSION != 3
# error "a surface: -dimension=3"
#endif
#define D 3

/* -------- the MPI calls, intercepted -------- */

static double mpi_time = 0.;
static long mpi_bytes = 0, mpi_msgs = 0, mpi_sums = 0;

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

/* -------- timing a call -------- */

static int rank, npe;
static HmPart * P;
static Hmesh * M;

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

static void start (Mark * k)
{
  k->edges = owned_edges (), k->held = (long) hm_count (M, 1);
  MPI_Barrier (MPI_COMM_WORLD);
  k->m0 = mpi_time, k->b0 = mpi_bytes, k->n0 = mpi_msgs, k->s0 = mpi_sums;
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
  /* each rank's owned and held edges at the start and its own count (the
     advection's is not one), checked against the total */
  long mine[3] = { k->edges, k->held, last_sum }, * all = NULL;
  if (rank == 0)
    all = malloc ((size_t) 3 * npe * sizeof (long));
  PMPI_Gather (mine, 3, MPI_LONG, all, 3, MPI_LONG, 0, MPI_COMM_WORLD);
  if (rank == 0) {
    long sum = 0;
    for (int i = 0; i < 3; i++) {
      printf ("npe=%d op=%s per_rank=%s ", npe, name,
              i == 0 ? "edges" : i == 1 ? "held" : "made");
      for (int r = 0; r < npe; r++)
        printf ("%s%ld", r ? "," : "", all[3 * r + i]);
      printf ("\n");
    }
    for (int r = 0; r < npe; r++)
      sum += all[3 * r + 2];
    if (strcmp (name, "advect") && sum != made)
      printf ("npe=%d op=%s per_rank_check=FAILED (%ld, not %ld)\n", npe,
              name, sum, made);
    free (all);
  }
  fflush (stdout);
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
            "strong=%d leaves=%d marching=%ld even=%ld tops=%ld\n", npe,
            now () - t0, depth, h, L, tri, strong, nleaves, marching, even,
            all);

  Mark k;
  face_vector uf;
  fill (uf);
  start (&k);
  long n = hm_part_advect (P, uf, c, 0.4 * h, uf, 0.);
  stop (&k, "advect", n);

  double l2 = 0.6 * L;
  start (&k);
  n = hm_split_long (M, 4. / 3. * l2);
  stop (&k, "split", n);

  start (&k);
  n = hm_collapse_short (M, 0.8 * l2, 4. / 3. * l2);
  stop (&k, "collapse", n);

  start (&k);
  n = hm_flip_valence (M, 1);
  stop (&k, "flip", n);

  HmRef * R = hm_ref_new (M);
  start (&k);
  n = hm_smooth (M, 0.5, NULL);
  stop (&k, "smooth", n);

  start (&k);
  n = hm_project (M, R, NULL);
  stop (&k, "project", n);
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
