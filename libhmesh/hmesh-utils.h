#ifndef _HMESH_UTILS_H_
#define _HMESH_UTILS_H_

  /*
  .. libhmesh's own helpers, shared by its .c files: not an API (no hm_
  .. prefix, nothing exported; every function static inline). Include it
  .. after the other headers: it defines D.
  ..
  .. Memory (out of memory: a message and abort (), never NULL):
  ..   grow (p, n, e)        realloc of p to n elements of e bytes (at
  ..                         least one)
  ..   grab (n, e)           calloc of n elements of e bytes (at least one)
  ..
  .. Lists of ids (Ids L = { NULL, 0, 0 }; free (L.v) when done):
  ..   ids_push (&L, x)      appends x
  ..   ids_has (&L, x)       1 if x is in L (a scan)
  ..   ids_push_new (&L, x)  appends x if not there
  ..
  .. Geometry, on 3 doubles (2D points have z = 0):
  ..   point_of (M, v, x)    point v's position into x [3], zero padded
  ..   sub3 (a, b, c)        c = a - b
  ..   dot3 (a, b)           a . b
  ..   cross3 (a, b, c)      c = a x b
  ..   norm3 (a)             |a|
  ..   dist3 (a, b)          |b - a|
  ..   normal3 (p0, p1, p2, n)  n = (p1 - p0) x (p2 - p0): not unit, twice
  ..                         the triangle's area long
  ..
  .. Partitions:
  ..   peer_slot (peer, np, r)  r's place in the sorted peer [np], or -1
  ..
  .. Threads (OpenMP; without -fopenmp, one thread, and every pragma is
  .. ignored):
  ..   hm_threads ()         the threads a parallel region may have
  ..   hm_thread ()          this thread's number, 0 ... hm_team () - 1
  ..   hm_team ()            the threads of the region it runs in
  ..   HM_PRAGMA (omp ...)   the pragma with OpenMP, nothing without (no
  ..                         warning for an unknown pragma), as libb-amr's
  ..                         BLOCK_PRAGMA
  ..
  .. Each is written once here as it was written in each file, the same
  .. operations in the same order: the results are the same bits.
  */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include "hmesh.h"

#ifndef D
# define D HM_DIMENSION
#endif

/* -------- threads -------- */

#ifdef _OPENMP
# define HM_PRAGMA(...) _Pragma (#__VA_ARGS__)
# include <omp.h>
static inline int hm_threads (void) { return omp_get_max_threads (); }
static inline int hm_thread (void) { return omp_get_thread_num (); }
static inline int hm_team (void) { return omp_get_num_threads (); }
#else
# define HM_PRAGMA(...)
static inline int hm_threads (void) { return 1; }
static inline int hm_thread (void) { return 0; }
static inline int hm_team (void) { return 1; }
#endif

/* -------- memory -------- */

static inline void * grow (void * p, size_t n, size_t e)
{
  void * q = realloc (p, (n ? n : 1) * e);
  if (!q) {
    fprintf (stderr, "hmesh: out of memory\n");
    abort ();
  }
  return q;
}

static inline void * grab (size_t n, size_t e)
{
  void * p = calloc (n ? n : 1, e);
  if (!p) {
    fprintf (stderr, "hmesh: out of memory\n");
    abort ();
  }
  return p;
}

/* -------- lists of ids -------- */

typedef struct {
  uint32_t * v;
  uint32_t   n, cap;
} Ids;

static inline void ids_push (Ids * L, uint32_t x)
{
  if (L->n == L->cap) {
    L->cap = L->cap ? 2 * L->cap : 16;
    L->v = grow (L->v, L->cap, sizeof (uint32_t));
  }
  L->v[L->n++] = x;
}

static inline int ids_has (const Ids * L, uint32_t x)
{
  for (uint32_t i = 0; i < L->n; i++)
    if (L->v[i] == x)
      return 1;
  return 0;
}

static inline void ids_push_new (Ids * L, uint32_t x)
{
  if (!ids_has (L, x))
    ids_push (L, x);
}

/* -------- geometry -------- */

static inline void point_of (const Hmesh * M, uint32_t v, double * x)
{
  for (int d = 0; d < 3; d++)
    x[d] = d < D ? M->x[d][v] : 0.;
}

static inline void sub3 (const double * a, const double * b, double * c)
{
  for (int d = 0; d < 3; d++)
    c[d] = a[d] - b[d];
}

static inline double dot3 (const double * a, const double * b)
{
  return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

static inline void cross3 (const double * a, const double * b, double * c)
{
  c[0] = a[1]*b[2] - a[2]*b[1];
  c[1] = a[2]*b[0] - a[0]*b[2];
  c[2] = a[0]*b[1] - a[1]*b[0];
}

static inline double norm3 (const double * a)
{
  return sqrt (a[0]*a[0] + a[1]*a[1] + a[2]*a[2]);
}

static inline double dist3 (const double * a, const double * b)
{
  double l = 0;
  for (int d = 0; d < 3; d++)
    l += (b[d] - a[d])*(b[d] - a[d]);
  return sqrt (l);
}

static inline void normal3 (const double * p0, const double * p1,
                            const double * p2, double * n)
{
  double u[3], w[3];
  for (int d = 0; d < 3; d++)
    u[d] = p1[d] - p0[d], w[d] = p2[d] - p0[d];
  n[0] = u[1]*w[2] - u[2]*w[1];
  n[1] = u[2]*w[0] - u[0]*w[2];
  n[2] = u[0]*w[1] - u[1]*w[0];
}

/* -------- partitions -------- */

static inline int peer_slot (const int * peer, int np, int r)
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

#endif
