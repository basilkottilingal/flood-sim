/*
.. A function profiler for the benchmarks, without perf or valgrind: gcc's
.. -finstrument-functions calls __cyg_profile_func_enter () and _exit ()
.. around every function compiled with it (inlined ones too). Here each
.. call's time is read from the TSC (rdtsc), and kept by function:
..
..   calls, inclusive cycles (the outermost call only, for recursion),
..   exclusive cycles (inclusive less the children's)
..
.. and by edge (caller, callee): calls and the callee's inclusive cycles.
.. The profiler's own cost is measured at the start (PROF_CALIBRATE enter
.. and exit pairs, the median of several rounds) and taken off every call
.. and from its callers for the calls below it. Single thread.
..
.. Each process writes, at exit, $PROF_OUT.<rank> (default prof.<rank>),
.. the rank from Open MPI's environment (0 without): a header with the TSC
.. rate, then "n id parent addr calls incl excl" lines, a node each,
.. addresses as the binary has them (link with -no-pie);
.. doc/scaling/profile.py names them (nm).
..
.. prof_reset () forgets what was counted (the set-up), prof_pause () and
.. prof_resume () stop and restart the counting: what is outside the
.. phases to profile.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <x86intrin.h>

#define NI __attribute__ ((no_instrument_function))

enum { NNODE = 1 << 17, DEPTH = 4096 };

/* a node of the calling-context tree: a function reached by one path */
typedef struct
{
  uintptr_t fn;
  int parent;                   /* its caller's node, -1 at the top */
  uint64_t calls, incl, excl;   /* incl: outermost calls of fn only */
} Node;
typedef struct
{
  int node;
  uint64_t t0, calls0, child;   /* start, calls counted then, children's */
  int recursive;
} Frame;

static Node nodes [NNODE];
static int nnodes = 0;
static int hash [2 * NNODE];    /* (parent, fn) to node + 1; 0 empty */
static Frame stack [DEPTH];
static int top = 0, paused = 0, lost = 0;
static uint64_t ncalls = 0;           /* every call counted so far */
static double over_full = 0;          /* cycles a call adds to its caller */

NI static int node_of (int parent, uintptr_t fn)
{
  uint32_t h = (uint32_t) (((fn >> 4) * 2654435761u)
                          ^ ((uint32_t) (parent + 1) * 40503u));
  h &= 2 * NNODE - 1;
  while (hash [h]) {
    Node * n = &nodes [hash [h] - 1];
    if (n->fn == fn && n->parent == parent)
      return hash [h] - 1;
    h = (h + 1) & (2 * NNODE - 1);
  }
  if (nnodes == NNODE)
    return -1;
  nodes [nnodes] = (Node) { fn, parent, 0, 0, 0 };
  hash [h] = ++nnodes;
  return nnodes - 1;
}

NI void __cyg_profile_func_enter (void * fn, void * site)
{
  (void) site;
  if (paused)
    return;
  if (top >= DEPTH) {
    lost++;
    return;
  }
  int parent = top ? stack [top - 1].node : -1;
  int k = node_of (parent, (uintptr_t) fn);
  if (k < 0) {
    lost++;
    k = parent >= 0 ? parent : 0;
  }
  Frame * f = &stack [top++];
  f->node = k, f->calls0 = ncalls++, f->child = 0, f->recursive = 0;
  for (int i = 0; i < top - 1; i++)
    if (nodes [stack [i].node].fn == (uintptr_t) fn) {
      f->recursive = 1;
      break;
    }
  f->t0 = __rdtsc ();
}

NI void __cyg_profile_func_exit (void * fn, void * site)
{
  uint64_t t = __rdtsc ();
  (void) fn, (void) site;
  if (paused || top == 0)
    return;
  Frame * f = &stack [--top];
  /* the calls below this one, and their cost to it */
  double below = (double) (ncalls - f->calls0 - 1);
  double incl = (double) (t - f->t0) - below * over_full;
  if (incl < 0)
    incl = 0;
  Node * n = &nodes [f->node];
  n->calls++;
  if (!f->recursive)
    n->incl += (uint64_t) incl;
  double ex = incl - (double) f->child;
  n->excl += ex > 0 ? (uint64_t) ex : 0;
  if (top > 0)
    stack [top - 1].child += (uint64_t) incl;
}

NI void prof_pause (void) { paused = 1; }
NI void prof_resume (void) { paused = 0; }

NI void prof_reset (void)
{
  for (int i = 0; i < nnodes; i++)
    nodes [i].calls = nodes [i].incl = nodes [i].excl = 0;
  for (int i = 0; i < top; i++)
    stack [i].child = 0, stack [i].t0 = __rdtsc (), stack [i].calls0 = ncalls;
}

NI static double now (void)
{
  struct timespec t;
  clock_gettime (CLOCK_MONOTONIC, &t);
  return (double) t.tv_sec + 1e-9 * (double) t.tv_nsec;
}

static double t_start;
static uint64_t c_start;

NI static int cmp_double (const void * a, const void * b)
{
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

/* the cost of a call to its caller: an enter and an exit with nothing
   between, nested in a frame, the median of rounds */
NI static void calibrate (void)
{
  int n = getenv ("PROF_CALIBRATE") ? atoi (getenv ("PROF_CALIBRATE"))
                                    : 200000;
  double r [9];
  void * outer = (void *) (uintptr_t) 0x10, * inner = (void *) (uintptr_t) 0x20;
  for (int k = 0; k < 9; k++) {
    uint64_t t0 = __rdtsc ();
    __cyg_profile_func_enter (outer, NULL);
    for (int i = 0; i < n; i++) {
      __cyg_profile_func_enter (inner, NULL);
      __cyg_profile_func_exit (inner, NULL);
    }
    __cyg_profile_func_exit (outer, NULL);
    r [k] = (double) (__rdtsc () - t0) / n;
  }
  qsort (r, 9, sizeof (double), cmp_double);
  over_full = r [4];
  memset (nodes, 0, sizeof nodes);
  memset (hash, 0, sizeof hash);
  nnodes = 0, ncalls = 0;
}

__attribute__ ((constructor)) NI static void prof_start (void)
{
  calibrate ();
  t_start = now (), c_start = __rdtsc ();
}

__attribute__ ((destructor)) NI static void prof_write (void)
{
  double hz = (double) (__rdtsc () - c_start) / (now () - t_start);
  const char * r = getenv ("OMPI_COMM_WORLD_RANK");
  const char * base = getenv ("PROF_OUT") ? getenv ("PROF_OUT") : "prof";
  char path [4096];
  snprintf (path, sizeof path, "%s.%s", base, r ? r : "0");
  FILE * fp = fopen (path, "w");
  if (!fp)
    return;
  fprintf (fp, "hz %.0f\noverhead %.1f\nlost %d\n", hz, over_full, lost);
  for (int i = 0; i < nnodes; i++)
    fprintf (fp, "n %d %d %lx %lu %lu %lu\n", i, nodes [i].parent,
             (unsigned long) nodes [i].fn, (unsigned long) nodes [i].calls,
             (unsigned long) nodes [i].incl, (unsigned long) nodes [i].excl);
  fclose (fp);
}
