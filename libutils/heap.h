#ifndef _HEAP_H_
#define _HEAP_H_

  /*
  .. A priority queue of (key, id) pairs: the least key first, and of two
  .. equal keys the smaller id. That is a total order on the pairs, so the
  .. order of the pops depends on what was pushed, never on how: two heaps
  .. given the same pairs, in any order, pop them in the same order. The
  .. same pair may be pushed twice; it is then popped twice.
  ..
  ..   Heap H = HEAP_EMPTY;    an empty heap (or memset to 0)
  ..   heap_push (&H, key, id) adds the pair: 0, or -1 if memory ran out
  ..                           (the heap unchanged)
  ..   heap_pop (&H, &key, &id) takes the least pair out: 0, or -1 if the
  ..                           heap is empty (key and id left alone)
  ..   heap_top (&H, &key, &id) reads it, leaving it in: 0, or -1
  ..   heap_size (&H)          the pairs in it
  ..   heap_clear (&H)         empties it, keeping its memory
  ..   heap_free (&H)          frees its memory; it is empty again
  ..
  .. Keys are doubles, not NaN (a NaN key breaks the order); ids are
  .. uint32_t. For the greatest first, push -key.
  ..
  .. How. A 4-ary heap in one array of pairs (16 bytes each): the children
  .. of slot i are 4i + 1 ... 4i + 4, its parent (i - 1) / 4. Half the depth
  .. of a binary heap, and the four children of a slot side by side (64
  .. bytes, over two cache lines at most); a pair is sifted by moving the
  .. others into the hole, not by swaps. Push and pop: O(log n). The array doubles when full (1024
  .. pairs first) and is never shrunk but by heap_free ().
  ..
  .. Used by libhmesh's remeshing loops (hmesh-remesh.c): the edges, the
  .. longest or the shortest first.
  ..
  .. Not here (a future option): an indexed heap, each id's slot kept, so
  .. that a pair is updated or deleted in place; a user now pushes the new
  .. pair and drops the stale ones as they come out (lazy deletion).
  */

#include <stdint.h>

typedef struct {
  double   key;
  uint32_t id;
} HeapPair;

typedef struct {
  HeapPair * a;
  uint32_t   n, cap;
} Heap;

#define HEAP_EMPTY { NULL, 0, 0 }

int  heap_push  (Heap * H, double key, uint32_t id);
int  heap_pop   (Heap * H, double * key, uint32_t * id);
int  heap_top   (const Heap * H, double * key, uint32_t * id);
void heap_clear (Heap * H);
void heap_free  (Heap * H);

static inline uint32_t heap_size (const Heap * H)
{
  return H->n;
}

#endif
