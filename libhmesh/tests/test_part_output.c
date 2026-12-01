/*
.. A partitioned mesh to a .hmesh file and back: hm_output () and
.. hm_restart () (hmesh-output.h), collective as the mesh has a partition:
.. a circle (2D) or a sphere (3D) made on the whole tree, with a scalar on
.. points, a vector on the top level and int pairs on edges, each a
.. function of the simplex's positions (so alike on every process).
..   before the partition, the whole mesh on every process: hm_output ()
..   on the first process, file A, the reference written by one process
..   (checked by test_output.c); hm_output () with a partition on the tree
..   not yet partitioned (the first process writes it all): A's bytes
..   the tree partitioned, the mesh distributed: hm_output (), A's
..   bytes, on 1 to 4 processes; restarted: the held set (a point of no
..   simplex at the last key of the lower octant, the end of a run)
..   steps of hm_part_advect () (points change hands): hm_output (),
..   file C; one process keeps it (HM_OUT_REF), the others compare: the
..   same bytes whatever the number of processes
..   hm_restart () of C into a new mesh with a partition: the held set
..   against the one that wrote it, as sets of entries (each simplex's points'
..   positions in its order, its owner, its cofaces, its fields' bytes),
..   the owned counts, hm_check (); written again: C's bytes
..   a step of both, each with its own c: the held sets the same, c to
..   1e-13 (the restarted partition works: owners, cofaces, the map)
..   hm_restart () of the reference written by one process (HM_OUT_REF)
..   on several: the same held set
..   refused on every process, the mesh unchanged: another box, a point
..   index out of range in the middle of a level, a file cut short; a
..   field of the partition's to hm_output ()
.. Build with cwrap -DEULERIAN_LAGRANGIAN -D_MPI (tests/mpi-fork), run on
.. 1, 2, 3 ... processes (MPI_FORK_NP), one process first.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <unistd.h>
#include <mpi.h>

#include "tree.h"
#include "tree-mpi.h"
#include "block-ghosts.h"
#include "hmesh-mpi.h"
#include "hmesh-output.h"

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

static const double R0 = 0.31, C0[3] = { 0.47, 0.52, 0.49 };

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

/* -------- the fields: functions of the positions -------- */

typedef struct {
  int p, u, flag;
} Fields;

static void set_fields (Hmesh * M, const Fields * f)
{
  hm_foreach (M, 0, v)
    hm_val (M, f->p, 0)[v] = (HmReal) (M->x[0][v] - 2. * M->x[D - 1][v]);
  hm_foreach (M, D - 1, s) {
    double c[3];
    hm_centroid (M, D - 1, s, c);
    for (int d = 0; d < D; d++)
      hm_val (M, f->u, d)[s] = (HmReal) (c[d] * (d + 1));
  }
  hm_foreach (M, 1, e) {
    double c[3];
    hm_centroid (M, 1, e, c);
    int32_t * a = hm_field (M, f->flag, 0), * b = hm_field (M, f->flag, 1);
    a[e] = (int32_t) floor (c[0] * 1e6);
    b[e] = (int32_t) floor (c[D - 1] * 1e6);
  }
}

/* -------- files -------- */

static char dir[1024];

static void path_of (char * p, const char * name)
{
  snprintf (p, 1100, "%s/%s", dir, name);
}

typedef struct {
  unsigned char * b;
  size_t n;
} Bytes;

static Bytes slurp (const char * path)
{
  Bytes B = { NULL, 0 };
  FILE * fp = fopen (path, "rb");
  if (!fp)
    return B;
  fseek (fp, 0, SEEK_END);
  B.n = (size_t) ftell (fp);
  fseek (fp, 0, SEEK_SET);
  B.b = malloc (B.n + 64);
  if (fread (B.b, 1, B.n, fp) != B.n)
    B.n = 0;
  fclose (fp);
  return B;
}

static void spill (const char * path, const unsigned char * b, size_t n)
{
  FILE * fp = fopen (path, "wb");
  if (!fp || fwrite (b, 1, n, fp) != n)
    fprintf (stderr, "cannot write %s\n", path), exit (1);
  fclose (fp);
}

/* the same bytes, by every process's reading */
static int same_file (const char * a, const char * b)
{
  Bytes A = slurp (a), B = slurp (b);
  int same = A.b && B.b && A.n == B.n && !memcmp (A.b, B.b, A.n);
  free (A.b), free (B.b);
  return same;
}

static void barrier (void)
{
  int x = 0, y = 0;
  MPI_Allreduce (&x, &y, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
}

/* -------- held sets compared -------- */

typedef struct {
  size_t size;                   /* of a record */
  size_t n;
  unsigned char * r;
} Records;

static int rec_size;
static int rec_cmp (const void * a, const void * b)
{
  return memcmp (a, b, (size_t) rec_size);
}

/* each held k-simplex: its points' positions in its order, its owner, its
   cofaces (k < m), its fields' bytes; sorted */
static Records records (const HmPart * P, const Hmesh * M, int k,
                        const Fields * f)
{
  int m = M->dim;
  int fl[3] = { f->p, f->u, f->flag }, nfl = 0, mine[3];
  for (int j = 0; j < 3; j++)
    if (M->field[fl[j]].level == k)
      mine[nfl++] = fl[j];
  Records R;
  R.size = (size_t) (k + 1) * D * 8 + 8;
  for (int j = 0; j < nfl; j++)
    R.size += (size_t) M->field[mine[j]].ncomp * M->field[mine[j]].esize;
  R.n = hm_count (M, k);
  R.r = calloc (R.n + 1, R.size);
  size_t a = 0;
  hm_foreach (M, k, s) {
    unsigned char * e = R.r + R.size * a++, * q = e;
    for (int i = 0; i <= k; i++)
      for (int d = 0; d < D; d++) {
        double x = M->x[d][hm_vertex (M, k, s, i)];
        memcpy (q, &x, 8), q += 8;
      }
    int32_t o = (int32_t) hm_part_owner (P, k, s);
    uint32_t c = k < m ? hm_part_cofaces (P, k, s) : 0;
    memcpy (q, &o, 4), q += 4;
    memcpy (q, &c, 4), q += 4;
    for (int j = 0; j < nfl; j++) {
      const HmField * F = &M->field[mine[j]];
      for (int cc = 0; cc < F->ncomp; cc++) {
        memcpy (q, (const char *) F->data[cc] + F->esize * s, F->esize);
        q += F->esize;
      }
    }
  }
  rec_size = (int) R.size;
  qsort (R.r, R.n, R.size, rec_cmp);
  return R;
}

static void same_held (const HmPart * P, const Hmesh * M, const Fields * f,
                       const HmPart * Q, const Hmesh * N, const Fields * g,
                       const char * what)
{
  CHECK (hm_check (N) == 0, "%s: hm_check", what);
  for (int k = 0; k <= M->dim; k++) {
    Records A = records (P, M, k, f), B = records (Q, N, k, g);
    CHECK (A.n == B.n && A.size == B.size &&
           !memcmp (A.r, B.r, A.n * A.size), "%s: level %d: %zu and %zu "
           "held, not the same", what, k, A.n, B.n);
    CHECK (hm_part_owned (P, k) == hm_part_owned (Q, k),
           "%s: level %d: %u and %u owned", what, k, hm_part_owned (P, k),
           hm_part_owned (Q, k));
    free (A.r), free (B.r);
  }
}

/* a new mesh bound to the tree, its fields declared in another order and
   one more, its partition */
static Hmesh * target (Fields * g, HmPart ** Q)
{
  Hmesh * N = hmesh_new (D - 1);
  hm_tree_bind (N);
  hm_scalar_new (N, 0, "extra");
  g->flag = hm_field_new (N, 1, "flag", 2, 4);
  g->u = hm_vector_new (N, D - 1, "u");
  g->p = hm_scalar_new (N, 0, "p");
  *Q = hm_part_new (N);
  return N;
}

/* the file corrupted by the first process: refused on every one */
static void refused (HmPart * Q, Hmesh * N, const char * good, int what)
{
  char bad[1200];
  path_of (bad, "bad.hmesh");
  if (rank == 0) {
    Bytes B = slurp (good);
    uint32_t m = (uint32_t) N->dim, nf;
    memcpy (&nf, B.b + 24, 4);
    uint64_t N0;
    memcpy (&N0, B.b + 32, 8);
    if (what == 0) {                   /* another box */
      double h = 2.;
      memcpy (B.b + 88, &h, 8);
    }
    else if (what == 1) {              /* a point out of range, top level */
      size_t at = 104;
      for (uint32_t j = 0; j < nf; j++) {
        uint32_t len;
        memcpy (&len, B.b + at + 16, 4);
        at += 20 + len;
      }
      at = (at + 7) / 8 * 8 + D * ((8 * N0 + 7) / 8 * 8);
      for (uint32_t k = 1; k < m; k++) {
        uint64_t nk;
        memcpy (&nk, B.b + 32 + 8 * k, 8);
        at += (4 * (k + 1) * nk + 7) / 8 * 8;
      }
      uint64_t nm;
      memcpy (&nm, B.b + 32 + 8 * m, 8);
      uint32_t big = (uint32_t) N0 + 5;
      for (uint64_t s = 0; s < nm; s += nm / 7 + 1)   /* spread along */
        memcpy (B.b + at + 4 * (m + 1) * s + 4, &big, 4);
    }
    else
      B.n -= 9;                        /* cut short */
    spill (bad, B.b, B.n);
    free (B.b);
  }
  barrier ();
  unsigned gen = N->generation;
  uint32_t n0 = hm_count (N, 0);
  CHECK (hm_restart (N, bad) == -1, "corruption %d not refused", what);
  CHECK (N->generation == gen && hm_count (N, 0) == n0,
         "corruption %d: the mesh changed", what);
}

int main (void)
{
  int depth = D == 2 ? 4 : 2;
  tree_replicated (depth, 4);
  rank = tree_rank (), npe = tree_npe ();
  refine_near (depth);
  if (rank == 0) {
    const char * t = getenv ("TMPDIR");
    snprintf (dir, sizeof (dir), "%s/hm-part-output-XXXXXX", t ? t : "/tmp");
    if (!mkdtemp (dir))
      dir[0] = '\0';
  }
  MPI_Bcast (dir, (int) sizeof (dir), MPI_BYTE, 0, MPI_COMM_WORLD);
  if (!dir[0]) {
    fprintf (stderr, "no temporary directory\n");
    return 1;
  }
  char A[1200], B[1200], C[1200], E[1200];
  path_of (A, "a.hmesh"), path_of (B, "b.hmesh");
  path_of (C, "c.hmesh"), path_of (E, "e.hmesh");

  Hmesh * M = hmesh_new (D - 1);
  CHECK (hm_tree_from_function (M, shape) > 0, "the interface");
  /* a point of no simplex just below (1/2, 1/2, 1/2): its key the last of
     the lower octant, the last of a run of keys wherever a process's
     leaves end there */
  {
    double x[3];
    for (int d = 0; d < D; d++)
      x[d] = 0.5 - ldexp (1., -40);
    CHECK (hm_vertex_add (M, x) != HM_NONE, "the corner point");
  }
  Fields f;
  f.p = hm_scalar_new (M, 0, "p");
  f.u = hm_vector_new (M, D - 1, "u");
  f.flag = hm_field_new (M, 1, "flag", 2, 4);
  set_fields (M, &f);
  int fl[3] = { f.p, f.u, f.flag };
  scalar c = scalar_new ();
  hm_vof (M, c);

  /* the reference: the whole mesh, one process */
  if (rank == 0)
    CHECK (hm_output (M, A, fl, 3) == 0, "hm_output");
  barrier ();
  /* the tree not partitioned yet: the first process writes it all */
  HmPart * P = hm_part_new (M);
  CHECK (hm_output (M, B, fl, 3) == 0, "hm_output, replicated");
  CHECK (same_file (A, B), "replicated: not hm_output ()'s bytes");
  hm_part_free (P);

  /* partitioned */
  CHECK (tree_mpi_partition (NULL) == 0, "the tree partitioned");
  P = hm_part_new (M);
  CHECK (hm_part_distribute (P) == 0, "hm_part_distribute");
  CHECK (hm_output (M, B, fl, 3) == 0, "hm_output, distributed");
  CHECK (same_file (A, B), "distributed: not hm_output ()'s bytes");
  {
    /* restarted before any step: the corner point still there */
    Fields g0;
    HmPart * Q0;
    Hmesh * N0 = target (&g0, &Q0);
    CHECK (hm_restart (N0, B) == 3, "hm_restart, distributed");
    same_held (P, M, &f, Q0, N0, &g0, "restarted before the steps");
    hm_part_free (Q0), hmesh_free (N0);
  }
  int pfl[1] = { -1 };
  {
    /* the partition's own fields refused: find one by name */
    for (int g = 0; g < M->nfield; g++)
      if (M->field[g].level >= 0 && M->field[g].name &&
          !strcmp (M->field[g].name, "gid"))
        pfl[0] = g;
    CHECK (hm_output (M, E, pfl, 1) == -1, "the gids written");
  }

  /* steps: points change hands */
  face_vector uf;
  fill (uf);
  double hmin = tree_get_size () / ((double) tree_get_block_m () *
                                    (double) (1L << depth));
  double dt = 0.4 * hmin;
  int nsteps = D == 2 ? 8 : 3;
  for (int t = 0; t < nsteps; t++)
    CHECK (hm_part_advect (P, uf, c, dt, uf, t ? dt : 0.) >= 0, "step %d",
           t);
  CHECK (hm_output (M, C, fl, 3) == 0, "hm_output, moved");
  if (npe == 1) {
    /* one process: hm_output () of the same mesh, the same bytes */
    void * part = M->part;
    M->part = NULL;                    /* the whole mesh's path */
    CHECK (hm_output (M, E, fl, 3) == 0 && same_file (C, E),
           "moved: the partitioned path not the whole mesh's");
    M->part = part;
  }
  const char * ref = getenv ("HM_OUT_REF");
  if (ref && npe == 1) {
    Bytes R = slurp (C);
    spill (ref, R.b, R.n);
    free (R.b);
  }
  else if (ref)
    CHECK (same_file (ref, C), "moved: not the bytes of one process");

  /* the restart */
  Fields g;
  HmPart * Q;
  Hmesh * N = target (&g, &Q);
  CHECK (hm_restart (N, C) == 3, "hm_restart");
  same_held (P, M, &f, Q, N, &g, "restarted");
  int gl[3] = { g.p, g.u, g.flag };
  CHECK (hm_output (N, E, gl, 3) == 0 && same_file (C, E),
         "restarted, written again: not the same bytes");

  /* a step of both */
  scalar c2 = scalar_new ();
  foreach ()
    c2[] = c[];
  CHECK (hm_part_advect (P, uf, c, dt, uf, dt) >= 0, "a step");
  CHECK (hm_part_advect (Q, uf, c2, dt, uf, dt) >= 0, "a step, restarted");
  same_held (P, M, &f, Q, N, &g, "a step after");
  double off = 0.;
  foreach (reduction (max:off))
    off = fmax (off, fabs (c[] - c2[]));
  /* c to rounding: hm_part_advect () sums the cut cells' parts in the
     order of the ids, which within a bucket of the curve's order follow
     the mesh's history, not the file */
  CHECK (off <= 1e-13, "c after a step: %g", off);

  /* the file of one process, on several */
  if (ref && npe > 1) {
    Fields g3;
    HmPart * Q3;
    Hmesh * N3 = target (&g3, &Q3);
    CHECK (hm_restart (N3, ref) == 3, "restart of one process's file");
    /* against the restart of this run's own file, C (the same bytes) */
    HmPart * Q4;
    Fields g4;
    Hmesh * N4 = target (&g4, &Q4);
    CHECK (hm_restart (N4, C) == 3, "restart again");
    same_held (Q4, N4, &g4, Q3, N3, &g3, "one process's file");
    hm_part_free (Q3), hmesh_free (N3);
    hm_part_free (Q4), hmesh_free (N4);
  }

  /* refusals */
  for (int what = 0; what < 3; what++)
    refused (Q, N, C, what);

  /* owners not those of the positions: an owned point written far, into
     another process's keys (a corner owned elsewhere), without a step */
  if (npe > 1) {
    const TreePartition * T = tree_get_partition ();
    int moved = 0;
    hm_foreach (N, 0, v) {
      if (moved || hm_part_owner (Q, 0, v) != rank)
        continue;
      for (int corner = 0; corner < (1 << D) && !moved; corner++) {
        double x[3];
        for (int d = 0; d < D; d++)
          x[d] = tree_get_origin (d) + (corner >> d & 1 ? 0.999 : 0.001) *
            tree_get_size ();
        if (hm_part_point_owner (Q, x) != rank) {
          for (int d = 0; d < D; d++)
            hm_x (N, d)[v] = x[d];
          hm_touch (N);
          moved = 1;
        }
      }
    }
    (void) T;
    CHECK (hm_output (N, E, gl, 3) == -1, "stale owners written");
  }

  int fa = 0, nc = 0;
  MPI_Allreduce (&fails, &fa, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (&checks, &nc, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  long held = hm_count (M, D - 1), sum = 0;
  MPI_Allreduce (&held, &sum, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  barrier ();
  if (rank == 0) {
    char cmd[1200];
    snprintf (cmd, sizeof (cmd), "rm -rf '%s'", dir);
    if (system (cmd))
      fprintf (stderr, "%s left\n", dir);
    if (fa)
      printf ("%d of %d checks failed on %d processes\n", fa, nc, npe);
    else
      printf ("%d checks passed on %d processes: %ld top simplices held "
              "in all\n", nc, npe, sum);
  }
  hm_part_free (Q), hmesh_free (N);
  hm_part_free (P), hmesh_free (M);
  scalar_free (c), scalar_free (c2);
  return fa != 0;
}
