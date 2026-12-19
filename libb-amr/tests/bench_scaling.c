/*
.. Strong and weak scaling of libb-amr alone, in 2D, the flood solver's
.. dimension (bench_scaling.sh runs it; doc/scaling/scaling.tex reads it).
..
.. The tree: blocks of 16^2 cells, uniform at MINLEVEL, adapted by
.. adapt_wavelet () to the front of a disc of radius 0.3,
..
..   f = tanh ((r - 0.3) / (4 Delta)),   Delta the finest cell, 1/2^(LEVEL+4)
..
.. so that the refined band is as many finest cells wide at every LEVEL:
.. the leaves near the front about double with each LEVEL (the weak runs
.. add one level each time the processes double). Four more scalars, h, u,
.. v and zb (smooth fields), are carried along: the state of a shallow
.. water solver.
..
.. The phases, each timed between two barriers (the time is the
.. slowest process's), each process's own time and its time in MPI kept:
..
..   ghosts   GREPS calls of ghosts_update (h, u, v, zb) (the first NSCAL
..            of them, default 4); again after
..            adapt (ghosts2), on the moved front's tree
..   adapt    STEPS calls of adapt_wavelet () on f, the disc's centre
..            moved by 4 finest cells along x each step (the fields set
..            between two barriers before each call, not timed: a
..            solver's work); every scalar is
..            prolonged, restricted and has its ghosts made at every node.
..            Split by the linker's --wrap (bench_scaling.sh) into the
..            ghosts (ghosts_update_list () inside it), the
..            refinements (tree_mpi_refine (), or tree_refine () on one
..            process), the merges (tree_mpi_coarsen (), or tree_coarsen
..            ()), the skeleton and plan again (tree_mpi_redistribute ()),
..            the repartitions (tree_mpi_repartition ()); the rest is the
..            flags (the wavelets) and adapt.c's own sums
..   repart   RREPS times two calls of tree_mpi_repartition (): the leaves
..            of y < 0.4 weighted 4 (x < 0.5, or any band in x, keeps
..            the cut on 2: the front is symmetric in y, so the curve's
..            first half weighs as its second), then all 1 again; the nodes sent
..            counted. Only on several processes
..   mg       the multigrid (liblinear-algebra, distributed): CYCLES (10)
..            V-cycles of a Poisson problem on the tree as it is; parts
..            mglevel (ghosts_update_level ()), mgprolong
..            (tree_prolong_level ()), mgrestrict (tree_restrict ())
..   output   RSREPS (3) calls of tree_output () of the 5 fields (MPI-IO)
..   restart  RSREPS calls of tree_restart () of that file: the tree made
..            again, distributed (part build: tree_mpi_build ()), the
..            fields read; it replaces the tree, so it comes last
..   pingpong the machine's alpha and beta: ranks r and r ^ 1 at once (all
..            pairs), PREPS round trips of each size, 64 B to 4 MB, by
..            MPI_Isend, MPI_Irecv, MPI_Waitall as the exchanges do; half a
..            round trip's time of the slowest pair. Only on an even
..            number of processes
..
.. MPI calls are intercepted (PMPI) for the time inside them, the bytes
.. and the messages sent (point to point; collectives counted apart).
.. tree_mpi_exchange () (the ghosts' exchange: packing, the messages,
.. unpacking) is timed too.
..
.. Environment: LEVEL (maxlevel, default 9), MINLEVEL (3), GREPS (50),
.. STEPS (20), RREPS (5), IMBALANCE (tree_mpi_imbalance_max, default 1),
.. CYCLES (10), RSREPS (3), BAMR_DIR (the file's directory: $TMPDIR or
.. /tmp). At the end each process's peak memory (VmHWM). For the profiles
.. (bench_profile.sh): BLOCKDEPTH (4: blocks of 16^2), NSCAL (4),
.. UNIFORM=1 (the tree uniform at LEVEL, no front: no adapt), PHASES (e.g.
.. "ghosts,adapt,mg,restart"; default all). Linked with tests/prof/prof.c,
.. the set-up is not counted and the reports not profiled.
..
.. Output: key=value lines, "op=NAME ..." the phase's totals, "op=NAME
.. per_rank=KEY a,b,..." a value of each process.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <mpi.h>
#include "tree-mpi.h"
#include "block-ghosts.h"
#include "adapt.h"
#include <sys/stat.h>
#include <unistd.h>
#include "tree-output.h"
#include "liblinear-algebra/multigrid.h"

#if CWRAP_DIMENSION != 2
# error "2D: -dimension=2"
#endif

scalar f, h, u, v, zb;

static int rank, npe;

/* the profiler (tests/prof/prof.c), when linked: weak, so that the bench
   builds without it */
#define NI __attribute__ ((no_instrument_function))
void prof_reset (void) __attribute__ ((weak));
void prof_pause (void) __attribute__ ((weak));
void prof_resume (void) __attribute__ ((weak));
NI static void pause_ (void) { if (prof_pause) prof_pause (); }
NI static void resume_ (void) { if (prof_resume) prof_resume (); }

static int BLOCKDEPTH = 4, NSCAL = 4;

/* the phases to run: PHASES, a list (default all) */
NI static int phase_on (const char * name)
{
  const char * s = getenv ("PHASES");
  if (!s || !*s)
    return 1;
  size_t n = strlen (name);
  for (const char * t = s; (t = strstr (t, name)); t += n)
    if ((t == s || t [-1] == ',') && (t [n] == ',' || t [n] == '\0'))
      return 1;
  return 0;
}

static double now (void)
{
  struct timespec t;
  clock_gettime (CLOCK_MONOTONIC, &t);
  return (double) t.tv_sec + 1e-9 * (double) t.tv_nsec;
}

static int env_int (const char * name, int def)
{
  const char * s = getenv (name);
  return s && *s ? atoi (s) : def;
}

/* -------- the MPI calls, intercepted -------- */

static double mpi_time = 0.;
static long mpi_bytes = 0, mpi_msgs = 0, mpi_colls = 0;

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

int MPI_Irecv (void * buf, int count, MPI_Datatype type, int src,
               int tag, MPI_Comm comm, MPI_Request * req)
{
  double t = now ();
  int r = PMPI_Irecv (buf, count, type, src, tag, comm, req);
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

int MPI_Allreduce (const void * a, void * b, int n, MPI_Datatype type,
                   MPI_Op op, MPI_Comm comm)
{
  double t = now ();
  int r = PMPI_Allreduce (a, b, n, type, op, comm);
  mpi_time += now () - t, mpi_colls++;
  return r;
}

int MPI_Allgather (const void * a, int n, MPI_Datatype ta, void * b, int m,
                   MPI_Datatype tb, MPI_Comm comm)
{
  double t = now ();
  int r = PMPI_Allgather (a, n, ta, b, m, tb, comm);
  mpi_time += now () - t, mpi_colls++;
  return r;
}

int MPI_Allgatherv (const void * a, int n, MPI_Datatype ta, void * b,
                    const int * m, const int * dis, MPI_Datatype tb,
                    MPI_Comm comm)
{
  double t = now ();
  int r = PMPI_Allgatherv (a, n, ta, b, m, dis, tb, comm);
  mpi_time += now () - t, mpi_colls++;
  return r;
}

int MPI_Exscan (const void * a, void * b, int n, MPI_Datatype type,
                MPI_Op op, MPI_Comm comm)
{
  double t = now ();
  int r = PMPI_Exscan (a, b, n, type, op, comm);
  mpi_time += now () - t, mpi_colls++;
  return r;
}

int MPI_Bcast (void * a, int n, MPI_Datatype type, int root, MPI_Comm comm)
{
  double t = now ();
  int r = PMPI_Bcast (a, n, type, root, comm);
  mpi_time += now () - t, mpi_colls++;
  return r;
}

/* -------- the library's steps, wrapped (ld --wrap) -------- */

enum { W_LEVELGHOSTS, W_REFINE, W_COARSEN, W_REDIST, W_REPART, W_EXCHANGE,
       W_BUILD, W_MGLEVEL, W_MGPROLONG, W_MGRESTRICT, W_N };
static const char * wname [W_N] = { "levelghosts", "refine", "coarsen",
                                    "redistribute", "repartition",
                                    "exchange", "build", "mglevel",
                                    "mgprolong", "mgrestrict" };
static double wtime [W_N], wmpi [W_N];
static long wcalls [W_N];

#define WRAP_BEGIN(k) double t_ = now (), m_ = mpi_time
#define WRAP_END(k) (wtime [k] += now () - t_, wmpi [k] += mpi_time - m_, \
                     wcalls [k]++)

/* adapt_wavelet ()'s ghosts: ghosts_update_scalars (1) before, now one
 * ghosts_update_list () for the scalars adapted on and one for the others;
 * counted only inside adapt_wavelet () (in_adapt), so the ghost phase's own
 * updates are not */
static int in_adapt;
void __real_ghosts_update_list (int n, const int * s, int parents);
void __wrap_ghosts_update_list (int n, const int * s, int parents)
{
  if (!in_adapt) {
    __real_ghosts_update_list (n, s, parents);
    return;
  }
  WRAP_BEGIN (W_LEVELGHOSTS);
  __real_ghosts_update_list (n, s, parents);
  WRAP_END (W_LEVELGHOSTS);
}

void __real_ghosts_update_scalars (int parents);
void __wrap_ghosts_update_scalars (int parents)
{
  WRAP_BEGIN (W_LEVELGHOSTS);
  __real_ghosts_update_scalars (parents);
  WRAP_END (W_LEVELGHOSTS);
}

int __real_tree_mpi_refine (int n, const Index * list);
int __wrap_tree_mpi_refine (int n, const Index * list)
{
  WRAP_BEGIN (W_REFINE);
  int r = __real_tree_mpi_refine (n, list);
  WRAP_END (W_REFINE);
  return r;
}

int __real_tree_refine (Index p);
int __wrap_tree_refine (Index p)
{
  WRAP_BEGIN (W_REFINE);
  int r = __real_tree_refine (p);
  WRAP_END (W_REFINE);
  return r;
}

int __real_tree_mpi_coarsen (int n, const Index * list);
int __wrap_tree_mpi_coarsen (int n, const Index * list)
{
  WRAP_BEGIN (W_COARSEN);
  int r = __real_tree_mpi_coarsen (n, list);
  WRAP_END (W_COARSEN);
  return r;
}

int __real_tree_coarsen (Index p);
int __wrap_tree_coarsen (Index p)
{
  WRAP_BEGIN (W_COARSEN);
  int r = __real_tree_coarsen (p);
  WRAP_END (W_COARSEN);
  return r;
}

void __real_tree_mpi_redistribute (void);
void __wrap_tree_mpi_redistribute (void)
{
  WRAP_BEGIN (W_REDIST);
  __real_tree_mpi_redistribute ();
  WRAP_END (W_REDIST);
}

static long repart_sent = 0;
int __real_tree_mpi_repartition (const double * weight);
int __wrap_tree_mpi_repartition (const double * weight)
{
  WRAP_BEGIN (W_REPART);
  int r = __real_tree_mpi_repartition (weight);
  WRAP_END (W_REPART);
  if (r > 0)
    repart_sent += r;
  return r;
}

void __real_tree_mpi_exchange (int parents, int kind, int level, int n,
                               const int * s);
void __wrap_tree_mpi_exchange (int parents, int kind, int level, int n,
                               const int * s)
{
  WRAP_BEGIN (W_EXCHANGE);
  __real_tree_mpi_exchange (parents, kind, level, n, s);
  WRAP_END (W_EXCHANGE);
}

/* the restart's tree: tree_mpi_build () (from tree_restart ()) */
long __real_tree_mpi_build (long n, const Index * leaves);
long __wrap_tree_mpi_build (long n, const Index * leaves)
{
  WRAP_BEGIN (W_BUILD);
  long r = __real_tree_mpi_build (n, leaves);
  WRAP_END (W_BUILD);
  return r;
}

/* the multigrid's steps (multigrid.c): a level's ghosts, a level from the
   one below, the restriction of the residual */
void __real_ghosts_update_level (int s, int l);
void __wrap_ghosts_update_level (int s, int l)
{
  WRAP_BEGIN (W_MGLEVEL);
  __real_ghosts_update_level (s, l);
  WRAP_END (W_MGLEVEL);
}

void __real_tree_prolong_level (int s, int l);
void __wrap_tree_prolong_level (int s, int l)
{
  WRAP_BEGIN (W_MGPROLONG);
  __real_tree_prolong_level (s, l);
  WRAP_END (W_MGPROLONG);
}

void __real_tree_restrict (int s);
void __wrap_tree_restrict (int s)
{
  WRAP_BEGIN (W_MGRESTRICT);
  __real_tree_restrict (s);
  WRAP_END (W_MGRESTRICT);
}

/* -------- the fields -------- */

static int LEVEL, MINLEVEL;
static double finest, cx;

static void fields (void)
{
  double eps = 4. * finest;
  foreach () {
    double r = sqrt ((x - cx) * (x - cx) + (y - 0.5) * (y - 0.5));
    f[] = tanh ((r - 0.3) / eps);
    zb[] = 0.1 * sin (2. * M_PI * x) * cos (2. * M_PI * y);
    h[] = 1. - zb[] + 0.01 * x;
    u[] = 0.5 + 0.1 * y;
    v[] = -0.2 * x * y;
  }
}

/* -------- reporting -------- */

/* time taken off the phases: the bench's own work inside a loop (the
   fields of adapt_phase ()), between barriers */
static double excluded = 0.;

typedef struct
{
  double t0, m0, w0 [W_N], wm0 [W_N], x0;
  long b0, n0, c0, wc0 [W_N];
} Mark;

NI static Mark mark (void)
{
  pause_ ();
  PMPI_Barrier (MPI_COMM_WORLD);
  Mark k = { now (), mpi_time, {0}, {0}, excluded, mpi_bytes, mpi_msgs,
             mpi_colls, {0} };
  memcpy (k.w0, wtime, sizeof wtime);
  memcpy (k.wm0, wmpi, sizeof wmpi);
  memcpy (k.wc0, wcalls, sizeof wcalls);
  resume_ ();
  return k;
}

/* a value of each process, gathered to rank 0 and printed */
NI static void per_rank (const char * op, const char * key, double x)
{
  double * all = malloc ((size_t) npe * sizeof (double));
  PMPI_Gather (&x, 1, MPI_DOUBLE, all, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  if (rank == 0) {
    printf ("op=%s per_rank=%s ", op, key);
    for (int r = 0; r < npe; r++)
      printf ("%s%.6g", r ? "," : "", all [r]);
    printf ("\n");
  }
  free (all);
}

NI static void sum_max (double x, double * sum, double * max)
{
  PMPI_Allreduce (&x, sum, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  PMPI_Allreduce (&x, max, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
}

/* the phase since k: its wall time (the slowest process), each
   process's own time, MPI time, bytes and messages, the wrapped steps */
NI static void report (const char * op, Mark k, int calls, double leaves,
                    const char * extra)
{
  double x = excluded - k.x0;
  double own = now () - k.t0 - x, m = mpi_time - k.m0;
  pause_ ();
  PMPI_Barrier (MPI_COMM_WORLD);
  double T = now () - k.t0 - x;
  double Tmax;
  PMPI_Allreduce (&T, &Tmax, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  double ms, mm, bs, bm, ns, nm, cs, cm, ls, lm;
  sum_max (m, &ms, &mm);
  sum_max ((double) (mpi_bytes - k.b0), &bs, &bm);
  sum_max ((double) (mpi_msgs - k.n0), &ns, &nm);
  sum_max ((double) (mpi_colls - k.c0), &cs, &cm);
  sum_max (leaves, &ls, &lm);
  if (rank == 0)
    printf ("npe=%d op=%s level=%d time=%.6f calls=%d mpi_mean=%.6f "
            "mpi_max=%.6f bytes=%.0f msgs=%.0f colls=%.0f leaves=%.1f "
            "leaves_max=%.1f%s%s\n", npe, op, LEVEL, Tmax, calls, ms / npe,
            mm, bs, ns, cm, ls, lm, extra ? " " : "", extra ? extra : "");
  per_rank (op, "own", own);
  per_rank (op, "mpi", m);
  per_rank (op, "leaves", leaves);
  per_rank (op, "bytes", (double) (mpi_bytes - k.b0));
  per_rank (op, "msgs", (double) (mpi_msgs - k.n0));
  for (int w = 0; w < W_N; w++) {
    double dt = wtime [w] - k.w0 [w], dm = wmpi [w] - k.wm0 [w];
    double dc = (double) (wcalls [w] - k.wc0 [w]), all;
    PMPI_Allreduce (&dc, &all, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    if (all == 0)
      continue;
    double ts, tm, ws, wm;
    sum_max (dt, &ts, &tm);
    sum_max (dm, &ws, &wm);
    if (rank == 0)
      printf ("op=%s part=%s time_mean=%.6f time_max=%.6f mpi_mean=%.6f "
              "mpi_max=%.6f calls=%.0f\n", op, wname [w], ts / npe, tm,
              ws / npe, wm, all / npe);
    per_rank (op, wname [w], dt);
  }
  resume_ ();
}

/* the peers of this process: from the plan */
static int peers (void)
{
  const TreeMpiPlan * p = tree_mpi_plan ();
  return p ? p->npeers : 0;
}

/* -------- the phases -------- */

static double owned (void)
{
  return (double) tree_caches ()->nowned;
}

static void adapt_to_front (int times)
{
  double max = 0.01;
  for (int i = 0; i < times; i++) {
    fields ();
    in_adapt = 1;
    adapt_wavelet (1, (int []) { f }, &max, MINLEVEL, LEVEL);
    in_adapt = 0;
  }
  fields ();
}

static void ghosts_phase (const char * op)
{
  int reps = env_int ("GREPS", 50);
  int list [4] = { h, u, v, zb };
  ghosts_update_list (NSCAL, list, 0);
  Mark k = mark ();
  for (int i = 0; i < reps; i++)
    ghosts_update_list (NSCAL, list, 0);
  char extra [64];
  double ps, pm;
  sum_max ((double) peers (), &ps, &pm);
  snprintf (extra, sizeof extra, "peers_mean=%.2f peers_max=%.0f",
            ps / npe, pm);
  report (op, k, reps, owned (), extra);
}

static void adapt_phase (void)
{
  int steps = env_int ("STEPS", 20);
  double max = 0.01, sum = 0;
  long refined = 0, coarsened = 0, parts = 0;
  long sent0 = repart_sent;
  Mark k = mark ();
  for (int i = 0; i < steps; i++) {
    cx += 4. * finest;
    /* the fields: the solver's work, not the adaptation's; not timed */
    PMPI_Barrier (MPI_COMM_WORLD);
    double t = now ();
    fields ();
    PMPI_Barrier (MPI_COMM_WORLD);
    excluded += now () - t;
    long c0 = wcalls [W_REPART];
    in_adapt = 1;
    AdaptStats st = adapt_wavelet (1, (int []) { f }, &max, MINLEVEL, LEVEL);
    in_adapt = 0;
    refined += st.refined, coarsened += st.coarsened;
    parts += wcalls [W_REPART] > c0;
    sum += owned ();
  }
  double sent = (double) (repart_sent - sent0), sall, smax;
  sum_max (sent, &sall, &smax);
  long pall;
  PMPI_Allreduce (&parts, &pall, 1, MPI_LONG, MPI_MAX, MPI_COMM_WORLD);
  char extra [160];
  snprintf (extra, sizeof extra, "refined=%ld coarsened=%ld "
            "repartitions=%ld sent=%.0f", refined, coarsened, pall, sall);
  report ("adapt", k, steps, sum / steps, extra);
  per_rank ("adapt", "sent", sent);
}

static void repart_phase (void)
{
  if (npe < 2)
    return;
  int reps = env_int ("RREPS", 5);
  long sent0 = repart_sent;
  Mark k = mark ();
  for (int i = 0; i < reps; i++) {
    const TreeCaches * tc = tree_caches ();
    double * w = malloc ((size_t) tc->nowned * sizeof (double) + 1);
    for (int q = 0; q < tc->nowned; q++) {
      Index p = tc->owned [q].p;
      double yc = (p.j + 0.5) / (double) (1 << p.level);
      w [q] = yc < 0.4 ? 4. : 1.;
    }
    tree_mpi_repartition (w);
    free (w);
    tree_mpi_repartition (NULL);
  }
  double sent = (double) (repart_sent - sent0), sall, smax;
  sum_max (sent, &sall, &smax);
  char extra [96];
  snprintf (extra, sizeof extra, "sent=%.0f sent_max=%.0f", sall, smax);
  report ("repart", k, 2 * reps, owned (), extra);
  per_rank ("repart", "sent", sent);
}

static void pingpong_phase (void)
{
  if (npe < 2 || npe % 2)
    return;
  int reps = env_int ("PREPS", 200), peer = rank ^ 1;
  size_t big = (size_t) 1 << 22;
  char * sb = calloc (big, 1), * rb = calloc (big, 1);
  for (size_t n = 64; n <= big; n *= 4) {
    int r = n >= ((size_t) 1 << 20) ? reps / 10 : reps;
    PMPI_Barrier (MPI_COMM_WORLD);
    double t = now ();
    for (int i = 0; i < r; i++) {
      MPI_Request q [2];
      PMPI_Irecv (rb, (int) n, MPI_BYTE, peer, 7, MPI_COMM_WORLD, &q [0]);
      PMPI_Isend (sb, (int) n, MPI_BYTE, peer, 7, MPI_COMM_WORLD, &q [1]);
      PMPI_Waitall (2, q, MPI_STATUSES_IGNORE);
    }
    t = (now () - t) / r;   /* both directions at once: a one-way time */
    double tm;
    PMPI_Allreduce (&t, &tm, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    if (rank == 0)
      printf ("npe=%d op=pingpong bytes=%zu time=%.9f reps=%d\n", npe, n,
              tm, r);
  }
  free (sb), free (rb);
}

/* the multigrid (liblinear-algebra's multigrid.c), on every process: a
.. Poisson problem on the tree as it is, b the Laplacian of a smooth field
.. of zero mean, walls of zero gradient, CYCLES (10) V-cycles timed (the
.. tolerance out of reach). Its steps the wrapped ones: mglevel (a level's
.. ghosts, exchanges included), mgprolong, mgrestrict */
scalar a, b;

static void mg_phase (void)
{
  int cycles = env_int ("CYCLES", 10);
  foreach () {
    a[] = 0.;
    b[] = cos (2. * M_PI * x) * cos (2. * M_PI * y);
  }
  MGParams p = { 0 };
  p.itermax = cycles, p.tolerance = 1e-30;
  Mark k = mark ();
  MGStats st = mg_poisson (a, b, p);
  double cells = owned () * (double) (1 << (dimension * BLOCKDEPTH));
  char extra [160];
  snprintf (extra, sizeof extra, "cycles=%d cells_mine=%.0f resb=%.3e "
            "resa=%.3e", st.i, cells, st.resb, st.resa);
  report ("mg", k, st.i, owned (), extra);
}

/* the restart: tree_output () of the 5 fields, then tree_restart () of
.. the file, RSREPS (3) times each; the file in BAMR_DIR (default $TMPDIR
.. or /tmp), removed after. The restart's parts: build (tree_mpi_build ()),
.. and the reads the rest. On a file system in memory (tmpfs) the times
.. are the code's and the memory's, not a disk's. */
static void restart_phase (void)
{
  int reps = env_int ("RSREPS", 3);
  const char * dir = getenv ("BAMR_DIR");
  if (!dir || !*dir)
    dir = getenv ("TMPDIR");
  if (!dir || !*dir)
    dir = "/tmp";
  /* one name a run: copies at once (the control runs) write apart */
  long id = (long) getpid ();
  PMPI_Bcast (&id, 1, MPI_LONG, 0, MPI_COMM_WORLD);
  char path [512];
  snprintf (path, sizeof path, "%s/bench-scaling-%ld.bamr", dir, id);
  scalar list [5] = { f, h, u, v, zb };
  Mark k = mark ();
  int ok = 0;
  for (int i = 0; i < reps; i++)
    ok |= tree_output (path, list, 5);
  struct stat st;
  double size = stat (path, &st) == 0 ? (double) st.st_size : 0;
  char extra [96];
  snprintf (extra, sizeof extra, "bytes_file=%.0f failed=%d", size, ok != 0);
  report ("output", k, reps, owned (), extra);
  k = mark ();
  ok = 0;
  for (int i = 0; i < reps; i++)
    ok |= tree_restart (path) != 5;
  snprintf (extra, sizeof extra, "bytes_file=%.0f failed=%d", size, ok != 0);
  report ("restart", k, reps, owned (), extra);
  PMPI_Barrier (MPI_COMM_WORLD);
  if (rank == 0)
    remove (path);
}

/* the peak memory of each process (VmHWM, kB) at the end */
static void memory_report (void)
{
  FILE * fp = fopen ("/proc/self/status", "r");
  double kb = 0;
  char line [256];
  while (fp && fgets (line, sizeof line, fp))
    if (!strncmp (line, "VmHWM:", 6))
      kb = atof (line + 6);
  if (fp)
    fclose (fp);
  per_rank ("memory", "peak_kB", kb);
}

/* PARENTS=1: the parents a ghost update restricts, and those a leaf reads:
.. a parent is read when a leaf of its level is beside it (3^dimension
.. stencil); its values come from its children, so its subtree's parents
.. too. Counted level by level, then the cells of the leaves' ghost bands
.. the read parents give (what a band-only restriction would make). */
typedef struct { int l, i, j; } Key3;
static Key3 * need;
static long nneed, cap;
static unsigned hash3 (int l, int i, int j, long n)
{
  return (unsigned) (((unsigned) l * 73856093u ^ (unsigned) i * 19349663u
                      ^ (unsigned) j * 83492791u) % (unsigned long) n);
}
static int need_has (int l, int i, int j)
{
  for (unsigned h = hash3 (l, i, j, cap); need [h].l >= 0; h = (h + 1) % cap)
    if (need [h].l == l && need [h].i == i && need [h].j == j)
      return 1;
  return 0;
}
static void need_add (int l, int i, int j)
{
  unsigned h = hash3 (l, i, j, cap);
  for (; need [h].l >= 0; h = (h + 1) % cap)
    if (need [h].l == l && need [h].i == i && need [h].j == j)
      return;
  need [h] = (Key3) { l, i, j };
  nneed++;
}
static void count_parents (void)
{
#if dimension == 2
  const TreeCaches * tc = tree_caches ();
  long np = tc->parent_first [tc->depth];
  cap = 4 * np + 16;
  need = malloc ((size_t) cap * sizeof (Key3));
  for (long k = 0; k < cap; k++)
    need [k].l = -1;
  long direct = 0, sub = 0, all = 0, sides = 0, corners = 0;
  for (int l = 0; l < tc->depth; l++) {
    long dl = 0, sl = 0, al = 0;
    for (int q = tc->parent_first [l]; q < tc->parent_first [l + 1]; q++) {
      Index p = tc->parents_by_level [q].p;
      int nb = 1 << l, beside = 0;
      for (int dj = -1; dj <= 1; dj++)
        for (int di = -1; di <= 1; di++) {
          Index b = p;
          b.i += di, b.j += dj;
          if ((di || dj) && b.i >= 0 && b.j >= 0 && b.i < nb && b.j < nb
              && index_is_allocated (b)
              && (index_node (b)->flags & BAMR_NODE_LEAF)) {
            beside = 1;
            if (l >= tree_get_depth_min ())
              *(di && dj ? &corners : &sides) += 1;
          }
        }
      int above = l > 0 && need_has (l - 1, p.i >> 1, p.j >> 1);
      al++;
      if (beside)
        dl++;
      if (beside || above) {
        sl++;
        need_add (l, p.i, p.j);
      }
    }
    if (al && l >= tree_get_depth_min ())
      printf ("op=parents level=%d parents=%ld beside_leaf=%ld "
              "with_subtrees=%ld\n", l, al, dl, sl);
    if (l >= tree_get_depth_min ())
      all += al, direct += dl, sub += sl;
  }
  printf ("op=parents total restricted=%ld beside_leaf=%ld with_subtrees=%ld "
          "leaves=%d sides=%ld corners=%ld\n", all, direct, sub, tc->nleaves,
          sides, corners);
  free (need);
#endif
}

int main (void)
{
  LEVEL = env_int ("LEVEL", 9);
  MINLEVEL = env_int ("MINLEVEL", 3);
  tree_mpi_imbalance_max = env_int ("IMBALANCE", 0) > 0
                           ? env_int ("IMBALANCE", 0) / 100. : 1.;
  BLOCKDEPTH = env_int ("BLOCKDEPTH", 4);
  NSCAL = env_int ("NSCAL", 4);
  int uniform = env_int ("UNIFORM", 0);
  finest = 1. / (double) (1L << (LEVEL + BLOCKDEPTH));
  cx = 0.45;
  tree_initial_depth (uniform ? LEVEL : MINLEVEL);
  tree (LEVEL, BLOCKDEPTH);
  MPI_Comm_rank (MPI_COMM_WORLD, &rank);
  MPI_Comm_size (MPI_COMM_WORLD, &npe);
  double t = now ();
  if (uniform)
    fields ();
  else
    adapt_to_front (LEVEL - MINLEVEL + 2);
  t = now () - t;
  double n = owned (), all;
  PMPI_Allreduce (&n, &all, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0)
    printf ("npe=%d op=setup level=%d minlevel=%d time=%.3f leaves=%.0f "
            "cells=%.0f blockdepth=%d nscal=%d uniform=%d\n", npe, LEVEL,
            MINLEVEL, t, all,
            all * (double) (1 << (dimension * BLOCKDEPTH)), BLOCKDEPTH,
            NSCAL, uniform);
  if (env_int ("PARENTS", 0))
    count_parents ();
  if (prof_reset)
    prof_reset ();   /* the set-up not counted */
  if (phase_on ("ghosts"))
    ghosts_phase ("ghosts");
  if (phase_on ("adapt") && !uniform)
    adapt_phase ();
  if (phase_on ("ghosts2") && !uniform)
    ghosts_phase ("ghosts2");   /* again, on the moved front's tree */
  if (phase_on ("repart"))
    repart_phase ();
  if (phase_on ("mg"))
    mg_phase ();
  if (phase_on ("restart"))
    restart_phase ();   /* last of the tree's: it replaces the tree */
  if (phase_on ("pingpong"))
    pingpong_phase ();
  memory_report ();
  return 0;
}
