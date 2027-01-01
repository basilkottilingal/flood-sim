#ifndef _HMESH_IMPLICIT_IMPL_H_
#define _HMESH_IMPLICIT_IMPL_H_

  /*
  .. What the two generators share (hmesh-implicit.c, the Kuhn simplices;
  .. hmesh-march.c, the cubes of a process's leaves), internal: include it
  .. after hmesh-implicit.h and hmesh-utils.h.
  ..
  ..   eval (f, x)                 f at the point x
  ..   map_find (&m, key, insert)  the slot of key in the map m (zeroed to
  ..                               start), made with 0 in it if insert;
  ..                               NULL if absent. It holds until the next
  ..                               insertion
  ..   root (f, xa, xb, fa, fb)    f's root on the segment xa xb, in [0, 1]
  */

#include <string.h>

static inline double eval (HmFunction f, const double * x)
{
#if D == 1
  return f (x[0]);
#elif D == 2
  return f (x[0], x[1]);
#else
  return f (x[0], x[1], x[2]);
#endif
}

/* -------- the points already made, by lattice edge or node -------- */

typedef struct {
  uint64_t * key;             /* key + 1, 0 empty */
  uint32_t * id;
  size_t     cap, n;
} Map;

static inline uint32_t * map_find (Map * m, uint64_t key, int insert)
{
  if (insert && 2 * (m->n + 1) > m->cap) {
    size_t cap = m->cap ? 2 * m->cap : 1024;
    uint64_t * k = calloc (cap, sizeof (uint64_t));
    uint32_t * v = malloc (cap * sizeof (uint32_t));
    if (!k || !v) {
      fprintf (stderr, "hmesh: out of memory\n");
      abort ();
    }
    for (size_t i = 0; i < m->cap; i++)
      if (m->key[i]) {
        size_t j = (m->key[i] * 0x9E3779B97F4A7C15ull) & (cap - 1);
        while (k[j])
          j = (j + 1) & (cap - 1);
        k[j] = m->key[i], v[j] = m->id[i];
      }
    free (m->key), free (m->id);
    m->key = k, m->id = v, m->cap = cap;
  }
  if (!m->cap)
    return NULL;
  uint64_t k1 = key + 1;
  size_t j = (k1 * 0x9E3779B97F4A7C15ull) & (m->cap - 1);
  while (m->key[j] && m->key[j] != k1)
    j = (j + 1) & (m->cap - 1);
  if (m->key[j])
    return &m->id[j];
  if (!insert)
    return NULL;
  m->key[j] = k1;
  m->id[j] = 0;                        /* not made yet: ids are stored + 1 */
  m->n++;
  return &m->id[j];
}

/*
.. The root of f on the segment from xa to xb, fa and fb of opposite signs
.. (neither 0): regula falsi with the Illinois halving, to round-off
*/
static inline double root (HmFunction f, const double * xa, const double * xb,
                    double fa, double fb)
{
  double t0 = 0, t1 = 1, g0 = fa, g1 = fb, t = 0.5, x[3];
  int side = 0;
  for (int it = 0; it < 100; it++) {
    t = (t0 * g1 - t1 * g0) / (g1 - g0);
    if (!(t > t0 && t < t1))
      t = 0.5 * (t0 + t1);
    for (int d = 0; d < D; d++)
      x[d] = xa[d] + t * (xb[d] - xa[d]);
    double g = eval (f, x);
    if (g == 0)
      break;
    if ((g > 0) == (g1 > 0)) {
      t1 = t, g1 = g;
      if (side == -1)
        g0 *= 0.5;
      side = -1;
    }
    else {
      t0 = t, g0 = g;
      if (side == 1)
        g1 *= 0.5;
      side = 1;
    }
    if (t1 - t0 <= 1e-15)
      break;
  }
  return t;
}

#endif
