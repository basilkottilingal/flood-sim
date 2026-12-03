/*
.. A manifold and its fields to a .hmesh file, and back: see
.. hmesh-output.h; the pieces hmesh-mpi.c shares in hmesh-output-impl.h.
..
.. The header is written byte by byte, little-endian, not as a struct (no
.. padding to depend on); the arrays as they are in memory, the host
.. being little-endian. Each array is written by offsets, so that one
.. process or several write the same bytes.
..
.. The order. Points by their Morton key in the box (hmesh-morton.h: 52,
.. 32, 21 bits an axis in 1, 2, 3D), sorted by hm_sort_keys () (radix);
.. points of one key (one finest cell) by position, then by id (global id
.. under MPI). Each level's simplices by the tuple of their points' file
.. indices, sorted ascending: an LSD radix on 64-bit words (two indices a
.. word), the less significant word first. The lowest point of a simplex
.. comes first in its tuple, so the simplices a process owns (the min
.. rule) are one run, as are its points.
..
.. A restart checks that order (a file not in it is refused: the binary
.. searches of hmesh-mpi.c rely on it), every facet in the level below (a
.. binary search in that level, sorted already), the box, the fields, the
.. size, before it changes M: a check that fails leaves M as it was.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <unistd.h>

#include "hmesh.h"
#include "hmesh-morton.h"
#include "hmesh-output.h"

enum { VERSION = 1, MAXFIELDS = 4096, MAXNAME = 4096, MAXCOMP = 1 << 10,
       MAXESIZE = 1 << 16 };

#define HEAD 104                       /* the header's fixed part */

/* bytes at an offset, through stdio or MPI-IO: 0, or -1 */
typedef struct {
  int (* write) (void * ctx, uint64_t at, const void * buf, uint64_t n);
  int (* read) (void * ctx, uint64_t at, void * buf, uint64_t n);
  void * ctx;
  uint64_t size;                  /* the file's, reading */
} HmIo;

typedef struct {
  int        level, ncomp, real;
  uint32_t   esize;
  char     * name;
  uint64_t   at;                  /* its first component */
  int        to;                  /* M's field it fills, or -1 */
} HmFileField;

typedef struct {
  int           m, n, domain;
  uint64_t      N[HM_LEVELS];
  double        origin[3], size;
  HmFileField * field;
  uint64_t      H, x, v[HM_LEVELS], end;
} HmFileHead;

/* a piece of the file, in its order: points, simplices (their points as
   local ids, 0 ... np - 1), the matched fields' values */
typedef struct {
  uint64_t   np;
  double   * x[HM_DIMENSION];
  uint64_t * pidx;                /* the points' file indices */
  uint64_t   ns[HM_LEVELS];
  uint32_t * v[HM_LEVELS];        /* (k + 1) ns[k] local ids */
  uint32_t * fv[HM_LEVELS];       /* the same as file indices, for the
                                     checks (sorted tuples) */
  void  *** data;                 /* per file field, ncomp arrays */
} HmPiece;

static uint64_t pad8 (uint64_t n)
{
  return (n + 7) / 8 * 8;
}

static void put32 (unsigned char * p, uint32_t v)
{
  for (int b = 0; b < 4; b++)
    p[b] = (unsigned char) (v >> (8 * b));
}

static void put64 (unsigned char * p, uint64_t v)
{
  for (int b = 0; b < 8; b++)
    p[b] = (unsigned char) (v >> (8 * b));
}

static void put_double (unsigned char * p, double x)
{
  uint64_t v;
  memcpy (&v, &x, sizeof (v));
  put64 (p, v);
}

static uint32_t get32 (const unsigned char * p)
{
  return (uint32_t) p[0] | (uint32_t) p[1] << 8 | (uint32_t) p[2] << 16 |
    (uint32_t) p[3] << 24;
}

static uint64_t get64 (const unsigned char * p)
{
  return (uint64_t) get32 (p) | (uint64_t) get32 (p + 4) << 32;
}

static double get_double (const unsigned char * p)
{
  uint64_t v = get64 (p);
  double x;
  memcpy (&x, &v, sizeof (x));
  return x;
}

static int little_endian (void)
{
  const uint32_t probe = 1;
  return *(const unsigned char *) &probe == 1;
}

static void * grab (size_t n, size_t e)
{
  return calloc (n ? n : 1, e);
}

/* -------- the order -------- */

static int fields_ok (const Hmesh * M, const int * fields, int n)
{
  if (!M || n < 0 || n > MAXFIELDS || (n > 0 && !fields) ||
      !little_endian ())
    return 0;
  for (int j = 0; j < n; j++) {
    int f = fields[j];
    if (f < 0 || f >= M->nfield || M->field[f].level < 0 ||
        !M->field[f].name || !*M->field[f].name ||
        strlen (M->field[f].name) > MAXNAME ||
        M->field[f].ncomp > MAXCOMP || M->field[f].esize > MAXESIZE)
      return 0;
    for (int i = 0; i < j; i++)
      if (!strcmp (M->field[f].name, M->field[fields[i]].name))
        return 0;
  }
  return 1;
}

/* a before b among points of one key: by position, then tie */
static int point_before (const Hmesh * M, const uint64_t * tie, uint32_t a,
                         uint32_t b)
{
  for (int d = 0; d < HM_DIMENSION; d++)
    if (M->x[d][a] != M->x[d][b])
      return M->x[d][a] < M->x[d][b];
  return (tie ? tie[a] : a) < (tie ? tie[b] : b);
}

static void sort_points (const Hmesh * M, uint32_t * id, uint32_t n,
                         const double * o, double h, const uint64_t * tie)
{
  uint64_t * key = grab (n, sizeof (uint64_t));
  void * scratch = grab (hm_sort_scratch (n), 1);
  if (!key || !scratch) {
    fprintf (stderr, "hmesh-output: out of memory\n");
    abort ();
  }
  for (uint32_t a = 0; a < n; a++) {
    double x[HM_DIMENSION];
    for (int d = 0; d < HM_DIMENSION; d++)
      x[d] = M->x[d][id[a]];
    key[a] = hm_morton_key (x, o, h);
  }
  hm_sort_keys (key, id, n, 0, 64, scratch);
  /* the runs of one key, by insertion: a few points a finest cell */
  for (uint32_t a = 1; a < n; a++)
    if (key[a] == key[a - 1]) {
      uint32_t t = id[a], b = a;
      while (b > 0 && key[b - 1] == key[a] && point_before (M, tie, t,
                                                            id[b - 1])) {
        id[b] = id[b - 1];
        b--;
      }
      id[b] = t;
    }
  free (key), free (scratch);
}

/* the sorted tuple of index[] at the points of k-simplex s, padded */
static void tuple (const Hmesh * M, int k, uint32_t s, const uint32_t * index,
                   uint32_t * t)
{
  t[0] = t[1] = t[2] = t[3] = 0;
  for (int i = 0; i <= k; i++) {
    uint32_t u = index[hm_vertex (M, k, s, i)];
    int j = i;
    while (j > 0 && t[j - 1] > u) {
      t[j] = t[j - 1];
      j--;
    }
    t[j] = u;
  }
}

static int sort_simplices (const Hmesh * M, int k, uint32_t * id,
                           uint32_t n, const uint32_t * index)
{
  uint64_t * key = grab (n, sizeof (uint64_t));
  void * scratch = grab (hm_sort_scratch (n), 1);
  if (!key || !scratch) {
    fprintf (stderr, "hmesh-output: out of memory\n");
    abort ();
  }
  /* the words, least significant first: (t2, t3), then (t0, t1) */
  for (int w = k >= 2 ? 1 : 0; w >= 0; w--) {
    for (uint32_t a = 0; a < n; a++) {
      uint32_t t[4];
      tuple (M, k, id[a], index, t);
      key[a] = (uint64_t) t[2 * w] << 32 | t[2 * w + 1];
    }
    hm_sort_keys (key, id, n, 0, 64, scratch);
  }
  int bad = 0;
  uint32_t p[4], t[4];
  for (uint32_t a = 0; a < n && !bad; a++) {
    tuple (M, k, id[a], index, t);
    if (a)
      bad = memcmp (p, t, sizeof (t)) == 0;
    memcpy (p, t, sizeof (t));
  }
  free (key), free (scratch);
  return bad ? -1 : 0;
}

/* -------- the layout -------- */

static int layout (const Hmesh * M, const int * fields, int nf,
                   const uint64_t * N, HmFileHead * h)
{
  memset (h, 0, sizeof (HmFileHead));
  h->m = M->dim, h->n = nf, h->domain = 1;
  for (int k = 0; k < HM_LEVELS; k++)
    h->N[k] = k <= M->dim ? N[k] : 0;
  for (int d = 0; d < 3; d++)
    h->origin[d] = d < HM_DIMENSION ? M->origin[d] : 0.;
  h->size = M->size;
  h->field = grab ((size_t) nf, sizeof (HmFileField));
  if (!h->field)
    return -1;
  uint64_t at = HEAD;
  for (int j = 0; j < nf; j++)
    at += 20 + strlen (M->field[fields[j]].name);
  at = h->H = pad8 (at);
  h->x = at;
  at += (uint64_t) HM_DIMENSION * pad8 (8 * h->N[0]);
  for (int k = 1; k <= h->m; k++) {
    h->v[k] = at;
    at += pad8 (4 * (uint64_t) (k + 1) * h->N[k]);
  }
  for (int j = 0; j < nf; j++) {
    const HmField * F = &M->field[fields[j]];
    HmFileField * f = &h->field[j];
    f->level = F->level, f->ncomp = F->ncomp, f->real = F->real != 0;
    f->esize = (uint32_t) F->esize, f->to = fields[j], f->at = at;
    at += (uint64_t) f->ncomp * pad8 (f->esize * h->N[f->level]);
  }
  h->end = at;
  return 0;
}

static unsigned char * header_bytes (const Hmesh * M, const int * fields,
                                     int nf, const HmFileHead * h)
{
  unsigned char * p = grab (h->H, 1);
  if (!p)
    return NULL;
  memcpy (p, "HMESHMAN", 8);
  put32 (p + 8, VERSION);
  put32 (p + 12, 0x01020304u);
  put32 (p + 16, (uint32_t) HM_DIMENSION);
  put32 (p + 20, (uint32_t) h->m);
  put32 (p + 24, (uint32_t) nf);
  put32 (p + 28, (uint32_t) h->domain);
  for (int k = 0; k < HM_LEVELS; k++)
    put64 (p + 32 + 8 * k, h->N[k]);
  for (int d = 0; d < 3; d++)
    put_double (p + 64 + 8 * d, h->origin[d]);
  put_double (p + 88, h->size);
  uint64_t at = HEAD;
  for (int j = 0; j < nf; j++) {
    const HmField * F = &M->field[fields[j]];
    uint32_t len = (uint32_t) strlen (F->name);
    put32 (p + at, (uint32_t) F->level);
    put32 (p + at + 4, (uint32_t) F->ncomp);
    put32 (p + at + 8, (uint32_t) F->esize);
    put32 (p + at + 12, (uint32_t) (F->real != 0));
    put32 (p + at + 16, len);
    memcpy (p + at + 20, F->name, len);
    at += 20 + len;
  }
  return p;
}

static int write_runs (const Hmesh * M, const int * fields, int nf,
                       const HmFileHead * h, uint32_t * const * id,
                       const uint32_t * n, const uint64_t * first,
                       const uint32_t * index, HmIo * io)
{
  size_t big = 8;
  for (int k = 0; k <= h->m; k++) {
    size_t a = (size_t) n[k] * (k ? 4 * (size_t) (k + 1) : 8);
    big = a > big ? a : big;
  }
  for (int j = 0; j < nf; j++) {
    size_t a = (size_t) n[h->field[j].level] * h->field[j].esize;
    big = a > big ? a : big;
  }
  unsigned char * buf = malloc (big);
  if (!buf)
    return -1;
  int bad = 0;
  for (int d = 0; d < HM_DIMENSION && !bad; d++) {
    double * x = (double *) buf;
    for (uint32_t a = 0; a < n[0]; a++)
      x[a] = M->x[d][id[0][a]];
    bad = io->write (io->ctx, h->x + (uint64_t) d * pad8 (8 *
                     h->N[0]) + 8 * first[0], buf, 8 * (uint64_t) n[0]);
  }
  for (int k = 1; k <= h->m && !bad; k++) {
    uint32_t * w = (uint32_t *) buf;
    for (uint32_t a = 0; a < n[k]; a++)
      for (int i = 0; i <= k; i++)
        w[(uint32_t) (k + 1) * a + (uint32_t) i] =
          index[hm_vertex (M, k, id[k][a], i)];
    bad = io->write (io->ctx, h->v[k] + 4 * (uint64_t) (k + 1) * first[k],
                     buf, 4 * (uint64_t) (k + 1) * n[k]);
  }
  for (int j = 0; j < nf && !bad; j++) {
    const HmField * F = &M->field[fields[j]];
    int l = F->level;
    size_t e = F->esize;
    for (int c = 0; c < F->ncomp && !bad; c++) {
      for (uint32_t a = 0; a < n[l]; a++)
        memcpy (buf + e * a, (const char *) F->data[c] + e * id[l][a], e);
      bad = io->write (io->ctx, h->field[j].at + (uint64_t) c *
                       pad8 (e * h->N[l]) + e * first[l], buf,
                       e * n[l]);
    }
  }
  free (buf);
  return bad ? -1 : 0;
}

/* -------- a mesh whole on one process -------- */

static int stdio_write (void * ctx, uint64_t at, const void * buf,
                        uint64_t n)
{
  FILE * fp = ctx;
  if (!n)
    return 0;
  return fseeko (fp, (off_t) at, SEEK_SET) || fwrite (buf, 1, n, fp) != n ?
    -1 : 0;
}

static int stdio_read (void * ctx, uint64_t at, void * buf, uint64_t n)
{
  FILE * fp = ctx;
  if (!n)
    return 0;
  return fseeko (fp, (off_t) at, SEEK_SET) || fread (buf, 1, n, fp) != n ?
    -1 : 0;
}

/* name, with ".hmesh" added if its last component has no '.' */
static char * file_name (const char * name)
{
  const char * base = strrchr (name, '/');
  base = base ? base + 1 : name;
  int ext = strchr (base, '.') != NULL;
  size_t n = strlen (name);
  char * s = malloc (n + 7);
  if (!s)
    return NULL;
  memcpy (s, name, n);
  strcpy (s + n, ext ? "" : ".hmesh");
  return s;
}

static int whole_output (const Hmesh * M, const char * name,
                         const int * fields, int n)
{
  if (!name || !fields_ok (M, fields, n) || !M->domain)
    return -1;
  const int m = M->dim;
  uint32_t * id[HM_LEVELS] = { NULL }, cnt[HM_LEVELS] = { 0 };
  uint64_t N[HM_LEVELS] = { 0 }, first[HM_LEVELS] = { 0 };
  uint32_t * index = grab (hm_end (M, 0), sizeof (uint32_t));
  int bad = !index;
  for (int k = 0; k <= m && !bad; k++) {
    N[k] = cnt[k] = hm_count (M, k);
    if (!(id[k] = grab (cnt[k], sizeof (uint32_t)))) {
      bad = 1;
      break;
    }
    uint32_t a = 0;
    hm_foreach (M, k, s)
      id[k][a++] = s;
  }
  if (!bad) {
    sort_points (M, id[0], cnt[0], M->origin, M->size, NULL);
    for (uint32_t a = 0; a < cnt[0]; a++)
      index[id[0][a]] = a;
    for (int k = 1; k <= m && !bad; k++)
      bad = sort_simplices (M, k, id[k], cnt[k], index);
  }
  HmFileHead hd;
  memset (&hd, 0, sizeof (hd));
  unsigned char * head = NULL;
  char * path = file_name (name);
  FILE * fp = NULL;
  bad = bad || !path || layout (M, fields, n, N, &hd) ||
    !(head = header_bytes (M, fields, n, &hd)) ||
    !(fp = fopen (path, "wb"));
  if (!bad) {
    HmIo io = { .write = stdio_write, .ctx = fp };
    bad = io.write (io.ctx, 0, head, hd.H) ||
      write_runs (M, fields, n, &hd, id, cnt, first, index, &io) ||
      fflush (fp) || ftruncate (fileno (fp), (off_t) hd.end);
  }
  if (fp && fclose (fp))
    bad = 1;
  for (int k = 0; k <= m; k++)
    free (id[k]);
  free (index), free (head), free (path), free (hd.field);
  return bad ? -1 : 0;
}

/* -------- reading -------- */

static void head_free (HmFileHead * h)
{
  for (int j = 0; h->field && j < h->n; j++)
    free (h->field[j].name);
  free (h->field);
  h->field = NULL;
}

static int read_head (HmIo * io, const Hmesh * M, HmFileHead * h,
                       const int * skip, int nskip)
{
  memset (h, 0, sizeof (HmFileHead));
  unsigned char b[HEAD];
  if (!little_endian () || io->read (io->ctx, 0, b, HEAD) ||
      memcmp (b, "HMESHMAN", 8) || get32 (b + 8) != VERSION ||
      get32 (b + 12) != 0x01020304u || get32 (b + 16) != HM_DIMENSION ||
      get32 (b + 20) != (uint32_t) M->dim || get32 (b + 24) > MAXFIELDS ||
      get32 (b + 28) != 1 || get32 (b + 96) != 0)
    return -1;
  h->m = M->dim, h->n = (int) get32 (b + 24);
  h->domain = (int) get32 (b + 28);
  for (int k = 0; k < HM_LEVELS; k++) {
    h->N[k] = get64 (b + 32 + 8 * k);
    if (h->N[k] > HM_ID_MAX || (k > h->m && h->N[k]))
      return -1;
  }
  for (int d = 0; d < 3; d++)
    h->origin[d] = get_double (b + 64 + 8 * d);
  h->size = get_double (b + 88);
  if (!(h->size > 0.))
    return -1;
  if (!(h->field = grab ((size_t) h->n, sizeof (HmFileField))))
    return -1;
  uint64_t at = HEAD;
  for (int j = 0; j < h->n; j++) {
    HmFileField * f = &h->field[j];
    unsigned char e[20];
    f->to = -1;
    if (io->read (io->ctx, at, e, 20))
      return -1;
    uint32_t len = get32 (e + 16);
    f->level = (int) get32 (e), f->ncomp = (int) get32 (e + 4);
    f->esize = get32 (e + 8), f->real = (int) get32 (e + 12);
    if (get32 (e) > (uint32_t) h->m || get32 (e + 4) < 1 ||
        get32 (e + 4) > MAXCOMP || f->esize < 1 || f->esize > MAXESIZE ||
        get32 (e + 12) > 1 || (f->real && f->esize != 4 && f->esize != 8) ||
        len < 1 || len > MAXNAME || !(f->name = malloc (len + 1)) ||
        io->read (io->ctx, at + 20, f->name, len))
      return -1;
    f->name[len] = '\0';
    if (strlen (f->name) != len)
      return -1;
    for (int i = 0; i < j; i++)
      if (!strcmp (f->name, h->field[i].name))
        return -1;
    at += 20 + len;
  }
  /* the sections: the file's size exactly */
  at = h->H = pad8 (at);
  h->x = at;
  at += (uint64_t) HM_DIMENSION * pad8 (8 * h->N[0]);
  for (int k = 1; k <= h->m; k++) {
    h->v[k] = at;
    at += pad8 (4 * (uint64_t) (k + 1) * h->N[k]);
  }
  for (int j = 0; j < h->n; j++) {
    HmFileField * f = &h->field[j];
    f->at = at;
    at += (uint64_t) f->ncomp * pad8 (f->esize * h->N[f->level]);
    if (at > io->size)
      return -1;
  }
  if (at != io->size)
    return -1;
  h->end = at;
  /* M's fields named in the file (not those skipped): alike */
  for (int j = 0; j < h->n; j++) {
    HmFileField * f = &h->field[j];
    for (int g = 0; g < M->nfield && f->to < 0; g++) {
      const HmField * G = &M->field[g];
      int skipped = 0;
      for (int i = 0; i < nskip; i++)
        skipped |= skip[i] == g;
      if (!skipped && G->level >= 0 && G->name && !strcmp (G->name, f->name))
        f->to = g;
    }
    if (f->to < 0)
      continue;
    const HmField * G = &M->field[f->to];
    if (G->level != f->level || G->ncomp != f->ncomp ||
        !(G->esize == f->esize || (G->real && f->real)))
      return -1;
  }
  return 0;
}

#ifdef EULERIAN_LAGRANGIAN
/* the binary searches of a partitioned restart */

/* point i's key */
static int key_at (HmIo * io, const HmFileHead * h, uint64_t i,
                   const double * o, double s, uint64_t * key)
{
  double x[HM_DIMENSION];
  for (int d = 0; d < HM_DIMENSION; d++)
    if (io->read (io->ctx, h->x + (uint64_t) d * pad8 (8 * h->N[0])
                  + 8 * i, &x[d], 8))
      return -1;
  *key = hm_morton_key (x, o, s);
  return 0;
}

static uint64_t point_search (HmIo * io, const HmFileHead * h,
                               const double * o, double s, uint64_t key)
{
  uint64_t lo = 0, hi = h->N[0];
  while (lo < hi) {
    uint64_t c = lo + (hi - lo) / 2, kc;
    if (key_at (io, h, c, o, s, &kc))
      return UINT64_MAX;
    if (kc < key)
      lo = c + 1;
    else
      hi = c;
  }
  return lo;
}

static uint64_t simplex_search (HmIo * io, const HmFileHead * h, int k,
                                 uint64_t i)
{
  uint64_t lo = 0, hi = h->N[k];
  while (lo < hi) {
    uint64_t c = lo + (hi - lo) / 2;
    uint32_t v[4];
    if (io->read (io->ctx, h->v[k] + 4 * (uint64_t) (k + 1) * c, v,
                  4 * (uint64_t) (k + 1)))
      return UINT64_MAX;
    uint32_t low = v[0];
    for (int a = 1; a <= k; a++)
      low = v[a] < low ? v[a] : low;
    if (low < i)
      lo = c + 1;
    else
      hi = c;
  }
  return lo;
}
#endif

/* a sorted tuple, padded with UINT32_MAX */
typedef struct {
  uint32_t p[4];
} Key;

static int key_cmp (const void * a, const void * b)
{
  const uint32_t * u = ((const Key *) a)->p, * w = ((const Key *) b)->p;
  for (int i = 0; i < 4; i++)
    if (u[i] != w[i])
      return u[i] < w[i] ? -1 : 1;
  return 0;
}

static Key key_of (const uint32_t * v, int n)
{
  Key K = { { UINT32_MAX, UINT32_MAX, UINT32_MAX, UINT32_MAX } };
  for (int i = 0; i < n; i++) {
    int j = i;
    while (j > 0 && K.p[j - 1] > v[i]) {
      K.p[j] = K.p[j - 1];
      j--;
    }
    K.p[j] = v[i];
  }
  return K;
}

static int check_piece (const HmFileHead * h, const HmPiece * p,
                        const double * o, double s)
{
  /* points: inside the box, by key, then by position */
  Hmesh B = { .domain = 1, .size = s };
  for (int d = 0; d < HM_DIMENSION; d++)
    B.origin[d] = o[d];
  uint64_t prev = 0;
  for (uint64_t a = 0; a < p->np; a++) {
    double x[HM_DIMENSION];
    for (int d = 0; d < HM_DIMENSION; d++)
      x[d] = p->x[d][a];
    if (!hm_inside (&B, x))
      return -1;
    uint64_t key = hm_morton_key (x, o, s);
    if (a && key < prev)
      return -1;
    if (a && key == prev) {
      int d = 0;
      while (d < HM_DIMENSION && p->x[d][a] == p->x[d][a - 1])
        d++;
      if (d < HM_DIMENSION && p->x[d][a] < p->x[d][a - 1])
        return -1;
    }
    prev = key;
  }
  /* simplices: points in range and distinct, strictly along the order,
     every facet in the level below */
  Key * below = NULL;
  int bad = 0;
  for (int k = 1; k <= h->m && !bad; k++) {
    uint64_t n = p->ns[k];
    Key * key = grab ((size_t) n, sizeof (Key));
    if (!key) {
      bad = 1;
      break;
    }
    for (uint64_t a = 0; a < n && !bad; a++) {
      const uint32_t * w = p->fv[k] + (uint64_t) (k + 1) * a;
      for (int i = 0; i <= k; i++)
        bad |= w[i] >= h->N[0];
      key[a] = key_of (w, k + 1);
      for (int i = 0; i < k; i++)
        bad |= key[a].p[i] == key[a].p[i + 1];
      if (a)
        bad |= key_cmp (key + a - 1, key + a) >= 0;
      for (int i = 0; !bad && k >= 2 && i <= k; i++) {
        uint32_t u[3];
        for (int c = 0, e = 0; c <= k; c++)
          if (c != i)
            u[e++] = w[c];
        Key f = key_of (u, k);
        bad |= !bsearch (&f, below, (size_t) p->ns[k - 1], sizeof (Key),
                         key_cmp);
      }
    }
    free (below);
    below = key;
  }
  free (below);
  return bad ? -1 : 0;
}

static int read_fields (HmIo * io, const HmFileHead * h, HmPiece * p,
                         int level, const uint64_t * run, int nrun,
                         const char * keep)
{
  uint64_t n = level ? p->ns[level] : p->np;
  for (int j = 0; j < h->n; j++) {
    const HmFileField * f = &h->field[j];
    if (f->to < 0 || f->level != level)
      continue;
    if (!p->data[j] && !(p->data[j] = grab ((size_t) f->ncomp,
                                            sizeof (void *))))
      return -1;
    uint64_t col = pad8 (f->esize * h->N[level]);
    for (int c = 0; c < f->ncomp; c++) {
      char * to = p->data[j][c] = grab ((size_t) (n * f->esize), 1);
      if (!to)
        return -1;
      uint64_t got = 0, seen = 0;
      for (int r = 0; r < nrun; r++) {
        uint64_t s0 = run[2 * r], s1 = run[2 * r + 1];
        char * tmp = keep ? grab ((size_t) ((s1 - s0) * f->esize), 1) :
          to + got * f->esize;
        if (!tmp || io->read (io->ctx, f->at + (uint64_t) c * col +
                              s0 * f->esize, tmp, (s1 - s0) * f->esize)) {
          if (keep)
            free (tmp);
          return -1;
        }
        if (keep) {
          for (uint64_t s = 0; s < s1 - s0; s++)
            if (keep[seen + s] && got < n)
              memcpy (to + f->esize * got++, tmp + f->esize * s, f->esize);
          free (tmp);
        }
        else
          got += s1 - s0;
        seen += s1 - s0;
      }
      if (got != n)
        return -1;
    }
  }
  return 0;
}

static void piece_free (const HmFileHead * h, HmPiece * p)
{
  for (int d = 0; d < HM_DIMENSION; d++)
    free (p->x[d]);
  free (p->pidx);
  for (int k = 0; k < HM_LEVELS; k++)
    free (p->v[k]), free (p->fv[k]);
  for (int j = 0; p->data && j < h->n; j++) {
    for (int c = 0; p->data[j] && c < h->field[j].ncomp; c++)
      free (p->data[j][c]);
    free (p->data[j]);
  }
  free (p->data);
  memset (p, 0, sizeof (HmPiece));
}

/* every simplex removed, the ids from 0 again */
static void empty (Hmesh * M)
{
  for (int k = M->dim; k >= 0; k--)
    hm_foreach (M, k, s)
      hm_remove (M, k, s);
  hm_compact (M, NULL);
}

/* the field's values into M's, converted between float and double */
static void fill (Hmesh * M, const HmFileField * f, void * const * data,
                  uint64_t n)
{
  const HmField * G = &M->field[f->to];
  for (int c = 0; c < f->ncomp; c++) {
    void * to = G->data[c];
    if (G->esize == f->esize)
      memcpy (to, data[c], (size_t) (n * f->esize));
    else if (f->esize == 8)
      for (uint64_t s = 0; s < n; s++) {
        double y;
        memcpy (&y, (const char *) data[c] + 8 * s, 8);
        ((HmReal *) to)[s] = (HmReal) y;
      }
    else
      for (uint64_t s = 0; s < n; s++) {
        float y;
        memcpy (&y, (const char *) data[c] + 4 * s, 4);
        ((HmReal *) to)[s] = (HmReal) y;
      }
  }
}

static int build (Hmesh * M, const HmFileHead * h, const HmPiece * p)
{
  empty (M);
  if (hm_set_domain (M, h->origin, h->size))
    return -1;
#ifdef EULERIAN_LAGRANGIAN
  int no_check = M->no_edge_check;
  M->no_edge_check = 1;              /* the file's edges, as written */
#endif
  int bad = 0;
  for (uint64_t a = 0; !bad && a < p->np; a++) {
    double x[HM_DIMENSION];
    for (int d = 0; d < HM_DIMENSION; d++)
      x[d] = p->x[d][a];
    bad = hm_vertex_add (M, x) != (uint32_t) a;
  }
  for (int k = 1; !bad && k <= h->m; k++)
    for (uint64_t s = 0; !bad && s < p->ns[k]; s++)
      bad = hm_add (M, k, p->v[k] + (uint64_t) (k + 1) * s) != (uint32_t) s
        || hm_count (M, k) != (uint32_t) s + 1;
#ifdef EULERIAN_LAGRANGIAN
  M->no_edge_check = no_check;
#endif
  if (bad)
    return -1;
  for (int j = 0; j < h->n; j++)
    if (h->field[j].to >= 0)
      fill (M, &h->field[j], p->data[j],
            h->field[j].level ? p->ns[h->field[j].level] : p->np);
  return 0;
}

static int whole_restart (Hmesh * M, const char * path)
{
  if (!M || !path)
    return -1;
  FILE * fp = fopen (path, "rb");
  if (!fp)
    return -1;
  HmIo io = { .read = stdio_read, .ctx = fp };
  int bad = fseeko (fp, 0, SEEK_END);
  io.size = bad ? 0 : (uint64_t) ftello (fp);
  HmFileHead h;
  HmPiece p;
  memset (&h, 0, sizeof (h));
  memset (&p, 0, sizeof (p));
  bad = bad || read_head (&io, M, &h, NULL, 0);
  /* the whole file: points, simplices (their file indices are the local
     ids), fields */
  if (!bad) {
    p.np = h.N[0];
    for (int d = 0; d < HM_DIMENSION && !bad; d++)
      bad = !(p.x[d] = grab ((size_t) p.np, 8)) ||
        io.read (io.ctx, h.x + (uint64_t) d * pad8 (8 * h.N[0]),
                 p.x[d], 8 * p.np);
    for (int k = 1; k <= h.m && !bad; k++) {
      uint64_t a = (uint64_t) (k + 1) * h.N[k];
      p.ns[k] = h.N[k];
      bad = !(p.fv[k] = grab ((size_t) a, 4)) ||
        io.read (io.ctx, h.v[k], p.fv[k], 4 * a);
      p.v[k] = p.fv[k];
    }
  }
  double o[HM_DIMENSION], s = h.size;
  for (int d = 0; d < HM_DIMENSION; d++)
    o[d] = h.origin[d];
  bad = bad || check_piece (&h, &p, o, s);
  if (!bad) {
    bad = !(p.data = grab ((size_t) h.n, sizeof (void **)));
    for (int k = 0; k <= h.m && !bad; k++) {
      uint64_t run[2] = { 0, h.N[k] };
      bad = read_fields (&io, &h, &p, k, run, 1, NULL);
    }
  }
  fclose (fp);
  /* past this point M is replaced */
  int filled = 0;
  if (!bad)
    bad = build (M, &h, &p);
  for (int j = 0; !bad && j < h.n; j++)
    filled += h.field[j].to >= 0;
  for (int k = 1; k <= h.m; k++)
    p.v[k] = NULL;                     /* the same arrays as fv */
  piece_free (&h, &p);
  head_free (&h);
  return bad ? -1 : filled;
}

/* -------- a partitioned mesh (hmesh-mpi.h): collective -------- */

#ifdef EULERIAN_LAGRANGIAN

#include "tree.h"
#include "tree-mpi.h"
#include "hmesh-mpi-impl.h"
#ifdef _MPI
  #include <mpi.h>
#endif

/* the file every process opened */
typedef struct {
#ifdef _MPI
  MPI_File fh;
#else
  FILE * fp;
#endif
} PartFile;

#ifdef _MPI
static int part_write (void * ctx, uint64_t at, const void * buf,
                       uint64_t n)
{
  PartFile * f = ctx;
  const char * c = buf;
  while (n) {
    uint64_t chunk = n < (1u << 30) ? n : (1u << 30);
    MPI_Status st;
    if (MPI_File_write_at (f->fh, (MPI_Offset) at, c, (int) chunk, MPI_BYTE,
                           &st) != MPI_SUCCESS)
      return -1;
    c += chunk, at += chunk, n -= chunk;
  }
  return 0;
}

static int part_read (void * ctx, uint64_t at, void * buf, uint64_t n)
{
  PartFile * f = ctx;
  char * c = buf;
  while (n) {
    uint64_t chunk = n < (1u << 30) ? n : (1u << 30);
    MPI_Status st;
    if (MPI_File_read_at (f->fh, (MPI_Offset) at, c, (int) chunk, MPI_BYTE,
                          &st) != MPI_SUCCESS)
      return -1;
    c += chunk, at += chunk, n -= chunk;
  }
  return 0;
}
#endif

/* 1 if no process failed */
static int all_ok (int bad)
{
#ifdef _MPI
  int any = 0;
  bad = bad != 0;
  MPI_Allreduce (&bad, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  return !any;
#else
  return !bad;
#endif
}

static int file_open (HmIo * io, const char * path, int write)
{
  memset (io, 0, sizeof (HmIo));
  PartFile * F = calloc (1, sizeof (PartFile));
  int bad = !F;
#ifdef _MPI
  int opened = 0;
  if (!bad) {
    opened = MPI_File_open (MPI_COMM_WORLD, path, write ? MPI_MODE_CREATE |
                            MPI_MODE_WRONLY : MPI_MODE_RDONLY,
                            MPI_INFO_NULL, &F->fh) == MPI_SUCCESS;
    bad = !opened;
  }
  MPI_Offset size = 0;
  if (!bad && !write)
    bad = MPI_File_get_size (F->fh, &size) != MPI_SUCCESS;
  if (!all_ok (bad)) {
    if (opened)
      MPI_File_close (&F->fh);
    free (F);
    return -1;
  }
  io->write = part_write, io->read = part_read;
  io->size = (uint64_t) size;
#else
  if (!bad && !(F->fp = fopen (path, write ? "wb" : "rb")))
    bad = 1;
  if (!bad && !write)
    bad = fseeko (F->fp, 0, SEEK_END);
  if (bad) {
    if (F && F->fp)
      fclose (F->fp);
    free (F);
    return -1;
  }
  io->write = stdio_write, io->read = stdio_read;
  io->size = write ? 0 : (uint64_t) ftello (F->fp);
#endif
  io->ctx = F;
  return 0;
}

static int file_close (HmIo * io, uint64_t size)
{
  PartFile * F = io->ctx;
  int bad;
#ifdef _MPI
  bad = size != UINT64_MAX &&
    MPI_File_set_size (F->fh, (MPI_Offset) size) != MPI_SUCCESS;
  bad |= MPI_File_close (&F->fh) != MPI_SUCCESS;
#else
  bad = size != UINT64_MAX && (fflush (F->fp) ||
                               ftruncate (fileno (F->fp), (off_t) size));
  bad |= fclose (F->fp) != 0;
#endif
  free (F);
  io->ctx = NULL;
  return bad ? -1 : 0;
}

/* the count n over the processes: those before this one, and all */
static void scan (uint64_t n, uint64_t * before, uint64_t * total)
{
#ifdef _MPI
  unsigned long long a = n, b = 0, t = 0;
  MPI_Exscan (&a, &b, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (&a, &t, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM,
                 MPI_COMM_WORLD);
  *before = tree_rank () ? b : 0, *total = t;
#else
  *before = 0, *total = n;
#endif
}

/* bytes to each process: a growing buffer, read from at */
typedef struct {
  unsigned char * p;
  size_t n, cap, at;
} Buf;

static void buf_put (Buf * b, const void * x, size_t n)
{
  if (b->n + n > b->cap) {
    size_t cap = b->cap ? 2 * b->cap : 4096;
    while (cap < b->n + n)
      cap *= 2;
    unsigned char * q = realloc (b->p, cap);
    if (!q) {
      fprintf (stderr, "hmesh-output: out of memory\n");
      abort ();
    }
    b->p = q, b->cap = cap;
  }
  memcpy (b->p + b->n, x, n);
  b->n += n;
}

static void buf_get (Buf * b, void * x, size_t n)
{
  memcpy (x, b->p + b->at, n);
  b->at += n;
}

/* the peers: libb-amr's plan, the ranks of N () of this process's nodes
   (tree-mpi.h), sorted; none on one process or on a tree not partitioned.
   Every point a process holds is its own or a peer's (doc/hmesh.tex,
   proposition "locality"), so a peer is all a request needs */
static int peers (const int ** peer)
{
#ifdef _MPI
  const TreeMpiPlan * plan = tree_mpi_plan ();
  if (plan) {
    *peer = plan->peers;
    return plan->npeers;
  }
#endif
  *peer = NULL;
  return 0;
}

/* r's place among the peers, or -1 */
static int peer_slot (const int * peer, int np, int r)
{
  int lo = 0, hi = np;
  while (lo < hi) {
    int c = (lo + hi) / 2;
    if (peer[c] < r)
      lo = c + 1;
    else
      hi = c;
  }
  return lo < np && peer[lo] == r ? lo : -1;
}

/* send[i] to peer[i], recv[i] from it: the sizes, then the bytes, point to
   point (the relation is symmetric: every peer sends to this process, an
   empty message included) */
static void exchange (const int * peer, int np, Buf * send, Buf * recv,
                      int tag)
{
#ifdef _MPI
  uint64_t * ns = grab ((size_t) np, sizeof (uint64_t));
  uint64_t * nr = grab ((size_t) np, sizeof (uint64_t));
  MPI_Request * rq = grab (2 * (size_t) np, sizeof (MPI_Request));
  for (int i = 0; i < np; i++) {
    ns[i] = send[i].n;
    MPI_Irecv (&nr[i], 8, MPI_BYTE, peer[i], tag, MPI_COMM_WORLD, &rq[i]);
    MPI_Isend (&ns[i], 8, MPI_BYTE, peer[i], tag, MPI_COMM_WORLD,
               &rq[np + i]);
  }
  MPI_Waitall (2 * np, rq, MPI_STATUSES_IGNORE);
  int nq = 0;
  for (int i = 0; i < np; i++) {
    recv[i].n = recv[i].cap = (size_t) nr[i], recv[i].at = 0;
    recv[i].p = grab ((size_t) nr[i] + 1, 1);
    if (nr[i])
      MPI_Irecv (recv[i].p, (int) nr[i], MPI_BYTE, peer[i], tag + 1,
                 MPI_COMM_WORLD, &rq[nq++]);
    if (ns[i])
      MPI_Isend (send[i].p, (int) ns[i], MPI_BYTE, peer[i], tag + 1,
                 MPI_COMM_WORLD, &rq[nq++]);
  }
  MPI_Waitall (nq, rq, MPI_STATUSES_IGNORE);
  free (ns), free (nr), free (rq);
#else
  (void) peer, (void) np, (void) send, (void) recv, (void) tag;
#endif
}

/* the partition's fields (global ids, owners, cofaces): never in a file */
static int part_fields (const HmPart * P, int * f)
{
  int n = 0;
  f[n++] = P->gid;
  for (int k = 0; k <= P->M->dim; k++) {
    f[n++] = P->owner[k];
    if (P->nf[k] >= 0)
      f[n++] = P->nf[k];
  }
  return n;
}

/* a point's key (HM_MORTON_BITS an axis) to libb-amr's (tree_morton_key
   (), BAMR_MAX_DEPTH an axis): the low bits of each axis dropped. The
   partition's first keys are leaves' keys, so that a point is in a
   process's range by either key alike, and a range of tree keys is a
   range of point keys */
#define KEY_SHIFT (HM_DIMENSION * (HM_MORTON_BITS - BAMR_MAX_DEPTH))

/* the box of the keys: the tree's, which must be M's. 0, or -1 */
static int tree_box (const Hmesh * M, double * o, double * h)
{
  *h = tree_get_size ();
  int bad = !M->domain || M->size != *h;
  for (int d = 0; d < HM_DIMENSION; d++) {
    o[d] = tree_get_origin (d);
    bad |= M->origin[d] != o[d];
  }
  return bad ? -1 : 0;
}

/*
.. Each process writes what it owns: its points (checked against its key
.. range: hm_part_point_owner () of the position), sorted, placed by
.. MPI_Exscan; the indices of its simplices' points owned elsewhere, asked
.. of their owners by global id, its peers (one exchange with them, one
.. reply, point to point; no MPI_Alltoall); its simplices,
.. sorted, placed; then MPI-IO. On a tree not partitioned yet the first
.. process writes everything.
*/
static int part_output (HmPart * P, const char * name, const int * fields,
                        int n)
{
  Hmesh * M = P->M;
  int m = M->dim, rank = tree_rank ();
  double o[HM_DIMENSION], h = 1.;
  int bad = !name || !fields_ok (M, fields, n) || tree_box (M, o, &h);
  int pf[2 * HM_LEVELS + 1], npf = part_fields (P, pf);
  for (int j = 0; !bad && j < n; j++)
    for (int i = 0; i < npf; i++)
      bad |= fields[j] == pf[i];
  if (!all_ok (bad))
    return -1;
  const TreePartition * T = tree_get_partition ();
#define OWNED(k, s) (T ? hm_part_owner (P, k, s) == rank : rank == 0)

  /* the points this process owns, sorted, placed */
  uint32_t * id[HM_LEVELS] = { NULL }, cnt[HM_LEVELS] = { 0 };
  uint64_t first[HM_LEVELS] = { 0 }, N[HM_LEVELS] = { 0 };
  uint32_t end0 = hm_end (M, 0);
  uint32_t * index = grab (end0, sizeof (uint32_t));
  uint64_t * gid = grab (end0, sizeof (uint64_t));
  id[0] = grab (hm_count (M, 0), sizeof (uint32_t));
  if (!index || !gid || !id[0]) {
    fprintf (stderr, "hmesh-output: out of memory\n");
    abort ();
  }
  memset (index, 0xff, (size_t) end0 * sizeof (uint32_t));
  hm_foreach (M, 0, v) {
    gid[v] = hm_part_gid (P, v);
    if (!OWNED (0, v))
      continue;
    if (T) {
      double x[HM_DIMENSION];
      for (int d = 0; d < HM_DIMENSION; d++)
        x[d] = M->x[d][v];
      bad |= hm_part_point_owner (P, x) != rank;
    }
    id[0][cnt[0]++] = v;
  }
  sort_points (M, id[0], cnt[0], o, h, gid);
  scan (cnt[0], &first[0], &N[0]);
  bad |= N[0] > HM_ID_MAX;
  for (uint32_t a = 0; a < cnt[0]; a++)
    index[id[0][a]] = (uint32_t) (first[0] + a);

  /* the simplices it owns; their points owned elsewhere asked of their
     owners, all peers */
  const int * peer;
  int np = peers (&peer);
  Buf * send = grab ((size_t) np, sizeof (Buf));
  Buf * recv = grab ((size_t) np, sizeof (Buf));
  Buf * asked = grab ((size_t) np, sizeof (Buf));
  Buf * reply = grab ((size_t) np, sizeof (Buf));
  char * seen = grab (end0, 1);
  for (int k = 1; k <= m; k++) {
    id[k] = grab (hm_count (M, k), sizeof (uint32_t));
    hm_foreach (M, k, s) {
      if (!OWNED (k, s))
        continue;
      id[k][cnt[k]++] = s;
      for (int i = 0; i <= k; i++) {
        uint32_t v = hm_vertex (M, k, s, i);
        if (index[v] != HM_NONE || seen[v])
          continue;
        seen[v] = 1;
        int slot = T ? peer_slot (peer, np, hm_part_owner (P, 0, v)) : -1;
        if (slot < 0) {                /* not a peer's: a bug */
          bad = 1;
          continue;
        }
        buf_put (&send[slot], &gid[v], sizeof (uint64_t));
        buf_put (&asked[slot], &v, sizeof (uint32_t));
      }
    }
  }
  exchange (peer, np, send, recv, 600);
  for (int i = 0; i < np; i++) {
    while (recv[i].at < recv[i].n) {
      uint64_t g;
      buf_get (&recv[i], &g, sizeof (g));
      uint32_t u = hm_part_local (P, g);
      uint32_t x = u == HM_NONE ? HM_NONE : index[u];
      buf_put (&reply[i], &x, sizeof (x));
    }
    free (send[i].p), free (recv[i].p);
    send[i].p = recv[i].p = NULL;
  }
  exchange (peer, np, reply, recv, 610);
  for (int i = 0; i < np; i++) {
    if (recv[i].n != asked[i].n)
      bad = 1;
    while (!bad && recv[i].at < recv[i].n) {
      uint32_t x, v;
      buf_get (&recv[i], &x, sizeof (x));
      buf_get (&asked[i], &v, sizeof (v));
      bad |= x == HM_NONE;
      index[v] = x;
    }
    free (reply[i].p), free (recv[i].p), free (asked[i].p);
  }
  free (send), free (recv), free (reply), free (asked), free (seen);

  /* each level in the file's order; a simplex owned here has its lowest
     point here */
  for (int k = 1; k <= m; k++) {
    for (uint32_t a = 0; !bad && a < cnt[k]; a++) {
      uint32_t low = HM_NONE;
      for (int i = 0; i <= k; i++) {
        uint32_t t = index[hm_vertex (M, k, id[k][a], i)];
        bad |= t == HM_NONE;
        low = t < low ? t : low;
      }
      bad |= low < first[0] || low >= first[0] + cnt[0];
    }
    if (!bad)
      bad = sort_simplices (M, k, id[k], cnt[k], index);
    scan (cnt[k], &first[k], &N[k]);
  }
#undef OWNED

  /* the file: the header by the first process, the runs, the size */
  HmFileHead hd;
  memset (&hd, 0, sizeof (hd));
  unsigned char * head = NULL;
  char * path = file_name (name);
  bad |= !path || layout (M, fields, n, N, &hd) ||
    (rank == 0 && !(head = header_bytes (M, fields, n, &hd)));
  HmIo io;
  int opened = all_ok (bad) && !file_open (&io, path, 1);
  if (opened) {
    if (rank == 0)
      bad |= io.write (io.ctx, 0, head, hd.H);
    bad |= write_runs (M, fields, n, &hd, id, cnt, first, index, &io);
    bad |= file_close (&io, hd.end);
  }
  for (int k = 0; k <= m; k++)
    free (id[k]);
  free (index), free (gid), free (head), free (path), free (hd.field);
  return opened && all_ok (bad) ? 0 : -1;
}

/* -------- reading a partitioned mesh: each process its runs -------- */

/* the local id of file index i: the runs of points read, [run[2 r],
   run[2 r + 1]), from local base[r]; HM_NONE if not read */
static uint32_t local_of (const uint64_t * run, const uint64_t * base,
                          int nrun, uint64_t i)
{
  int lo = 0, hi = nrun;
  while (lo < hi) {
    int c = (lo + hi) / 2;
    if (run[2 * c + 1] <= i)
      lo = c + 1;
    else
      hi = c;
  }
  if (lo == nrun || i < run[2 * lo])
    return HM_NONE;
  return (uint32_t) (base[lo] + i - run[2 * lo]);
}

/* the runs of points this process reads: every point if the tree is not
   partitioned, else those in the keys of its leaves (its own and the
   layer about them), each run's ends by two binary searches. The number
   of runs, -1 if the file could not be read */
static int point_runs (HmIo * io, const HmFileHead * hd, const double * o,
                       double h, uint64_t ** out)
{
  const TreePartition * T = tree_get_partition ();
  const TreeCaches * tc = tree_caches ();
  int cap = T ? tc->nleaves + 1 : 1, n = 0;
  uint64_t * run = grab (2 * (size_t) cap, sizeof (uint64_t));
  *out = run;
  if (!T) {
    run[0] = 0, run[1] = hd->N[0];
    return hd->N[0] ? 1 : 0;
  }
  const uint64_t low = ((uint64_t) 1 << KEY_SHIFT) - 1;
  for (int q = 0; q < tc->nleaves; ) {
    /* the leaves next to each other along the curve: one range of keys */
    Index p = tc->leaves[q].p;
    uint64_t lo = tree_morton_key (p), hi;
    do {
      p = tc->leaves[q++].p;
      uint64_t k = tree_morton_key (p);
      uint64_t len = (uint64_t) 1 << (HM_DIMENSION *
                                      (BAMR_MAX_DEPTH - p.level));
      hi = (k + len - 1) << KEY_SHIFT | low;
    } while (q < tc->nleaves && hi != UINT64_MAX &&
             tree_morton_key (tc->leaves[q].p) << KEY_SHIFT == hi + 1);
    uint64_t i0 = point_search (io, hd, o, h, lo << KEY_SHIFT);
    uint64_t i1 = hi == UINT64_MAX ? hd->N[0] :
      point_search (io, hd, o, h, hi + 1);
    if (i0 == UINT64_MAX || i1 == UINT64_MAX)
      return -1;
    if (i1 <= i0)
      continue;
    if (n && run[2 * n - 1] == i0)
      run[2 * n - 1] = i1;
    else
      run[2 * n] = i0, run[2 * n + 1] = i1, n++;
  }
  return n;
}

static int part_restart (HmPart * P, const char * path)
{
  Hmesh * M = P->M;
  int m = M->dim;
  double o[3] = { 0, 0, 0 }, h = 1.;
  if (!all_ok (!path || tree_box (M, o, &h)))
    return -1;
  HmIo io;
  if (file_open (&io, path, 0))
    return -1;
  int pf[2 * HM_LEVELS + 1], npf = part_fields (P, pf);
  HmFileHead hd;
  HmPiece pc;
  memset (&pc, 0, sizeof (pc));
  int bad = read_head (&io, M, &hd, pf, npf);
  bad = bad || hd.size != h;
  for (int d = 0; !bad && d < HM_DIMENSION; d++)
    bad = hd.origin[d] != o[d];

  /* the points: the runs, read */
  uint64_t * run = NULL, * base = NULL;
  int nrun = bad ? 0 : point_runs (&io, &hd, o, h, &run);
  bad |= nrun < 0;
  nrun = nrun < 0 ? 0 : nrun;
  base = grab ((size_t) nrun + 1, sizeof (uint64_t));
  for (int r = 0; r < nrun; r++)
    base[r + 1] = base[r] + run[2 * r + 1] - run[2 * r];
  pc.np = base[nrun];
  pc.pidx = grab ((size_t) pc.np, sizeof (uint64_t));
  for (int d = 0; d < HM_DIMENSION; d++)
    pc.x[d] = grab ((size_t) pc.np, sizeof (double));
  for (int r = 0; r < nrun && !bad; r++) {
    for (uint64_t i = run[2 * r]; i < run[2 * r + 1]; i++)
      pc.pidx[base[r] + i - run[2 * r]] = i;
    for (int d = 0; d < HM_DIMENSION && !bad; d++)
      bad = io.read (io.ctx, hd.x + (uint64_t) d * pad8 (8 *
                     hd.N[0]) + 8 * run[2 * r], pc.x[d] + base[r],
                     8 * (run[2 * r + 1] - run[2 * r]));
  }
  pc.data = grab ((size_t) hd.n, sizeof (void **));
  bad = bad || read_fields (&io, &hd, &pc, 0, run, nrun, NULL);

  /* each level: the simplices whose lowest point is in a run (two binary
     searches a run), kept if all their points are */
  for (int k = 1; k <= m && !bad; k++) {
    uint64_t * srun = grab (2 * (size_t) nrun, sizeof (uint64_t)), all = 0;
    for (int r = 0; r < nrun && !bad; r++) {
      srun[2 * r] = simplex_search (&io, &hd, k, run[2 * r]);
      srun[2 * r + 1] = simplex_search (&io, &hd, k,
                                                run[2 * r + 1]);
      bad = srun[2 * r] == UINT64_MAX || srun[2 * r + 1] == UINT64_MAX ||
        srun[2 * r + 1] < srun[2 * r];
      all += bad ? 0 : srun[2 * r + 1] - srun[2 * r];
    }
    uint64_t a = (uint64_t) (k + 1);
    uint32_t * raw = grab ((size_t) (a * all), sizeof (uint32_t));
    char * keep = grab ((size_t) all, 1);
    pc.fv[k] = grab ((size_t) (a * all), sizeof (uint32_t));
    pc.v[k] = grab ((size_t) (a * all), sizeof (uint32_t));
    uint64_t got = 0, kept = 0;
    for (int r = 0; r < nrun && !bad; r++) {
      uint64_t ns = srun[2 * r + 1] - srun[2 * r];
      bad = io.read (io.ctx, hd.v[k] + 4 * a * srun[2 * r], raw + a * got,
                     4 * a * ns);
      got += ns;
    }
    for (uint64_t s = 0; s < all && !bad; s++) {
      uint32_t loc[4];
      int in = 1;
      for (uint64_t i = 0; i < a; i++) {
        bad |= raw[a * s + i] >= hd.N[0];    /* not dropped: refused */
        loc[i] = local_of (run, base, nrun, raw[a * s + i]);
        in &= loc[i] != HM_NONE;
      }
      keep[s] = (char) in;
      if (!in)
        continue;
      memcpy (pc.fv[k] + a * kept, raw + a * s, 4 * a);
      memcpy (pc.v[k] + a * kept, loc, 4 * a);
      kept++;
    }
    pc.ns[k] = kept;
    bad = bad || read_fields (&io, &hd, &pc, k, srun, nrun, keep);
    free (srun), free (raw), free (keep);
  }
  bad = bad || check_piece (&hd, &pc, o, h);
  file_close (&io, UINT64_MAX);
  if (!all_ok (bad)) {
    piece_free (&hd, &pc);
    head_free (&hd);
    free (run), free (base);
    return -1;
  }

  /* past this point M is replaced: the piece, then the global ids (the
     file's indices: rank 0's counter goes on from N_0), then the held
     set by hm_part_distribute () */
  bad = build (M, &hd, &pc);
  int filled = 0;
  for (int j = 0; j < hd.n; j++)
    filled += hd.field[j].to >= 0;
  if (!bad) {
    uint64_t * g = (uint64_t *) hm_field (M, P->gid, 0);
    for (uint64_t a = 0; a < pc.np; a++)
      g[a] = pc.pidx[a];
    P->counter = P->rank == 0 ? hd.N[0] : 0;
    if (tree_get_partition ())
      bad = hm_part_distribute (P);
    else {
      for (int k = 0; k <= m; k++)
        P->nowned[k] = hm_end (M, k);
      hm_part_hash_build (P);
    }
  }
  piece_free (&hd, &pc);
  head_free (&hd);
  free (run), free (base);
  return all_ok (bad) ? filled : -1;
}

#endif

/* -------- the API -------- */

int hm_output (const Hmesh * M, const char * name, const int * fields,
               int n)
{
#ifdef EULERIAN_LAGRANGIAN
  if (M && M->part)
    return part_output (M->part, name, fields, n);
#endif
  return whole_output (M, name, fields, n);
}

int hm_restart (Hmesh * M, const char * path)
{
#ifdef EULERIAN_LAGRANGIAN
  if (M && M->part)
    return part_restart (M->part, path);
#endif
  return whole_restart (M, path);
}
