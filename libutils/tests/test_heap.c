/*
.. heap.h against a brute force: a plain array of the same pairs, whose
.. least pair (the least key, then the smaller id) is found by a scan.
.. Random pushes and pops interleaved, keys from a small set (ties often)
.. or from a wide one, the same pair pushed twice, 0. and -0., infinities;
.. every pop must give the reference's pair, bit for bit. Then a million
.. pairs pushed and popped in sorted order; heap_top, heap_clear,
.. heap_free, and pops of an empty heap.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "heap.h"

static int fails = 0;
static long checks = 0;

#define CHECK(c, ...) do {                            \
    checks++;                                         \
    if (!(c)) {                                       \
      fprintf (stderr, "%s:%d: ", __FILE__, __LINE__); \
      fprintf (stderr, __VA_ARGS__);                  \
      fputc ('\n', stderr);                           \
      if (++fails > 20)                               \
        exit (1);                                     \
    }                                                 \
  } while (0)

static uint64_t state = 0x9e3779b97f4a7c15ULL;

static uint64_t next (void)       /* splitmix64 */
{
  uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

typedef struct {
  double * key;
  uint32_t * id;
  size_t n, cap;
} Ref;

static void ref_push (Ref * R, double key, uint32_t id)
{
  if (R->n == R->cap) {
    R->cap = R->cap ? 2 * R->cap : 64;
    R->key = realloc (R->key, R->cap * sizeof (double));
    R->id = realloc (R->id, R->cap * sizeof (uint32_t));
    if (!R->key || !R->id)
      abort ();
  }
  R->key[R->n] = key, R->id[R->n] = id, R->n++;
}

static void ref_pop (Ref * R, double * key, uint32_t * id)
{
  size_t b = 0;
  for (size_t i = 1; i < R->n; i++)
    if (R->key[i] < R->key[b] ||
        (R->key[i] == R->key[b] && R->id[i] < R->id[b]))
      b = i;
  *key = R->key[b], *id = R->id[b];
  R->n--;
  R->key[b] = R->key[R->n], R->id[b] = R->id[R->n];
}

static int same_bits (double a, double b)
{
  return memcmp (&a, &b, sizeof (double)) == 0;
}

/* nops operations, pushes with probability push (out of 100); keys from
   nkeys values (0: any double in [-1e6, 1e6]) */
static void random_run (long nops, int push, int nkeys)
{
  Heap H = HEAP_EMPTY;
  Ref R = { NULL, NULL, 0, 0 };
  static const double special[] = { 0., -0., INFINITY, -INFINITY, 1e-300 };
  for (long t = 0; t < nops; t++) {
    if (R.n == 0 || (int) (next () % 100) < push) {
      double key;
      if (nkeys == 0)
        key = ((double) (next () >> 11) / 9007199254740992.) * 2e6 - 1e6;
      else if (next () % 50 == 0)
        key = special[next () % 5];
      else
        key = (double) (next () % (uint64_t) nkeys);
      uint32_t id = (uint32_t) (next () % 1000);
      int twice = next () % 20 == 0;
      for (int k = 0; k <= twice; k++) {
        CHECK (heap_push (&H, key, id) == 0, "push refused");
        ref_push (&R, key, id);
      }
    }
    else {
      double k1, k2, kt;
      uint32_t i1, i2, it;
      CHECK (heap_top (&H, &kt, &it) == 0, "top of a full heap");
      CHECK (heap_pop (&H, &k1, &i1) == 0, "pop of a full heap");
      ref_pop (&R, &k2, &i2);
      /* 0. and -0. are equal keys: either may come out, the id decides */
      CHECK ((k1 == k2 && i1 == i2) && (same_bits (k1, k2) || k1 == 0.),
             "op %ld: popped (%g, %u), expected (%g, %u)", t, k1, i1, k2,
             i2);
      CHECK (kt == k1 && it == i1, "top was not the pop");
    }
    CHECK (heap_size (&H) == R.n, "size %u, expected %zu", heap_size (&H),
           R.n);
  }
  while (R.n) {
    double k1, k2;
    uint32_t i1, i2;
    CHECK (heap_pop (&H, &k1, &i1) == 0, "pop while draining");
    ref_pop (&R, &k2, &i2);
    CHECK (k1 == k2 && i1 == i2, "draining: (%g, %u), expected (%g, %u)",
           k1, i1, k2, i2);
  }
  CHECK (heap_size (&H) == 0, "empty after draining");
  heap_free (&H);
  free (R.key), free (R.id);
}

int main (void)
{
  /* empty */
  Heap H = HEAP_EMPTY;
  double k = 7.;
  uint32_t id = 7;
  CHECK (heap_pop (&H, &k, &id) == -1 && k == 7. && id == 7,
         "pop of an empty heap");
  CHECK (heap_top (&H, &k, &id) == -1, "top of an empty heap");
  heap_free (&H);
  heap_free (&H);                      /* twice: harmless */

  /* random runs against the reference */
  random_run (200000, 60, 8);           /* many ties */
  random_run (200000, 55, 0);           /* few ties */
  random_run (100000, 90, 3);           /* grows, many ties, duplicates */
  random_run (100000, 50, 1);           /* every key equal: by id alone */

  /* a million pairs, out in order; then cleared and used again */
  long n = 1000000;
  for (int pass = 0; pass < 2; pass++) {
    for (long i = 0; i < n; i++)
      CHECK (heap_push (&H, (double) (next () % 100000),
                        (uint32_t) (next () % 4000000000u)) == 0,
             "push %ld", i);
    double last = -INFINITY;
    uint32_t lastid = 0;
    int ordered = 1;
    for (long i = 0; i < n / 2; i++) {
      heap_pop (&H, &k, &id);
      ordered &= k > last || (k == last && id >= lastid);
      last = k, lastid = id;
    }
    CHECK (ordered, "a million: not in order");
    CHECK (heap_size (&H) == (uint32_t) (n - n / 2), "half left");
    heap_clear (&H);
    CHECK (heap_size (&H) == 0 && H.cap >= (uint32_t) n,
           "cleared, memory kept");
  }
  heap_free (&H);
  CHECK (H.a == NULL && H.n == 0 && H.cap == 0, "freed");

  if (fails)
    printf ("%d of %ld checks failed\n", fails, checks);
  else
    printf ("%ld checks passed\n", checks);
  return fails != 0;
}
