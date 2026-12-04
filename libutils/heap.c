/* heap.h: a 4-ary min-heap of (key, id) pairs, the least key first, ties
   by the smaller id */

#include <stdlib.h>
#include "heap.h"

/* u comes before w */
static int before (const HeapPair * u, const HeapPair * w)
{
  return u->key < w->key || (u->key == w->key && u->id < w->id);
}

int heap_push (Heap * H, double key, uint32_t id)
{
  if (H->n == H->cap) {
    uint32_t cap = H->cap ? 2 * H->cap : 1024;
    if (cap <= H->cap)
      return -1;                       /* past 2^32 pairs */
    HeapPair * a = realloc (H->a, (size_t) cap * sizeof (HeapPair));
    if (!a)
      return -1;
    H->a = a, H->cap = cap;
  }
  HeapPair p;
  p.key = key, p.id = id;
  uint32_t i = H->n++;
  while (i > 0) {                      /* the hole up while p comes first */
    uint32_t up = (i - 1) / 4;
    if (!before (&p, &H->a[up]))
      break;
    H->a[i] = H->a[up];
    i = up;
  }
  H->a[i] = p;
  return 0;
}

int heap_top (const Heap * H, double * key, uint32_t * id)
{
  if (!H->n)
    return -1;
  *key = H->a[0].key, *id = H->a[0].id;
  return 0;
}

int heap_pop (Heap * H, double * key, uint32_t * id)
{
  if (!H->n)
    return -1;
  *key = H->a[0].key, *id = H->a[0].id;
  if (--H->n == 0)
    return 0;
  HeapPair p = H->a[H->n];             /* the last, from the top down */
  uint32_t i = 0, n = H->n;
  for (;;) {
    uint32_t c = 4 * i + 1;
    if (c >= n || c < i)               /* no child (or past 2^32) */
      break;
    uint32_t best = c, end = c + 4 < n ? c + 4 : n;
    for (uint32_t j = c + 1; j < end; j++)
      if (before (&H->a[j], &H->a[best]))
        best = j;
    if (!before (&H->a[best], &p))
      break;
    H->a[i] = H->a[best];
    i = best;
  }
  H->a[i] = p;
  return 0;
}

void heap_clear (Heap * H)
{
  H->n = 0;
}

void heap_free (Heap * H)
{
  free (H->a);
  H->a = NULL, H->n = H->cap = 0;
}
