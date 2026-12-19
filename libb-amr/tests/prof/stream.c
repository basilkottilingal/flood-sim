/*
.. The machine's memory bandwidth, as STREAM measures it (McCalpin):
.. copy (a = b) and triad (a = b + q c) over three arrays of N doubles
.. (default 8 M: 64 MB each, far beyond the caches), each kernel REPS times
.. (10), the best time kept. Bytes counted as STREAM does: 16 N for copy,
.. 24 N for triad (no write-allocate). Run several copies at once, pinned,
.. for the bandwidth shared by the cores:
..   gcc -O2 -march=native -o stream stream.c
..   ./stream [N] [REPS]
.. Prints "copy=GB/s triad=GB/s".
*/
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double now (void)
{
  struct timespec t;
  clock_gettime (CLOCK_MONOTONIC, &t);
  return (double) t.tv_sec + 1e-9 * (double) t.tv_nsec;
}

int main (int argc, char ** argv)
{
  long n = argc > 1 ? atol (argv [1]) : 8L << 20;
  int reps = argc > 2 ? atoi (argv [2]) : 10;
  double * a = malloc (n * sizeof (double)), * b = malloc (n * sizeof (double));
  double * c = malloc (n * sizeof (double)), q = 3.;
  if (!a || !b || !c)
    return 1;
  for (long i = 0; i < n; i++)
    a [i] = 1., b [i] = 2., c [i] = 0.5;
  double bc = 1e30, bt = 1e30;
  for (int r = 0; r < reps; r++) {
    double t = now ();
    for (long i = 0; i < n; i++)
      a [i] = b [i];
    t = now () - t;
    if (t < bc)
      bc = t;
    t = now ();
    for (long i = 0; i < n; i++)
      a [i] = b [i] + q * c [i];
    t = now () - t;
    if (t < bt)
      bt = t;
  }
  printf ("copy=%.2f triad=%.2f check=%g\n", 16e-9 * n / bc, 24e-9 * n / bt,
          a [n / 2]);
  free (a), free (b), free (c);
  return 0;
}
