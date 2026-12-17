/* smooth-model.c: the area-weighted centroid step on a square grid of
   right triangles, boundary fixed; the rates and passes of doc/remesh.tex,
   "Passes as pseudo-time steps". gcc -O2 smooth-model.c -lm; ./a.out 0.5 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int n, N, NT, (* T)[3];
static double * W0, * A0;
static void areas (const double (* P)[2], double * A, double * W)
{
  for (int v = 0; v < N; v++) W[v] = 0;
  for (int t = 0; t < NT; t++) {
    const double * a = P[T[t][0]], * b = P[T[t][1]], * c = P[T[t][2]];
    A[t] = 0.5 * fabs ((b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]));
    for (int k = 0; k < 3; k++) W[T[t][k]] += A[t];
  }
}
static int inside (int v) { int i = v % (n + 1), j = v / (n + 1); return i > 0 && i < n && j > 0 && j < n; }
/* one step; frozen: weights from A0/W0, applied to P (a perturbation) */
static void step (double (* P)[2], double lam, int frozen)
{
  double (* S)[2] = calloc (N, sizeof (*S)), * A = malloc (NT * sizeof (double)), * W = malloc (N * sizeof (double));
  if (frozen) for (int t = 0; t < NT; t++) A[t] = A0[t]; else areas ((const double (*)[2]) P, A, W);
  if (frozen) for (int v = 0; v < N; v++) W[v] = W0[v];
  for (int t = 0; t < NT; t++)
    for (int k = 0; k < 3; k++)
      for (int d = 0; d < 2; d++)
        S[T[t][k]][d] += A[t] * (P[T[t][0]][d] + P[T[t][1]][d] + P[T[t][2]][d]) / 3;
  for (int v = 0; v < N; v++)
    if (inside (v))
      for (int d = 0; d < 2; d++)
        P[v][d] += lam * (S[v][d] / W[v] - P[v][d]);
  free (S), free (A), free (W);
}
int main (int argc, char ** argv)
{
  double lam = atof (argv[1]);
  int ns[] = { 8, 16, 32, 64 };
  srand (1);
  for (int in = 0; in < 4; in++) {
    n = ns[in], N = (n + 1) * (n + 1), NT = 2 * n * n;
    T = malloc (NT * sizeof (*T));
    int t = 0;
    for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) {
      int a = j*(n+1)+i, b = a+1, c = a+n+1, d = c+1;
      T[t][0]=a,T[t][1]=b,T[t][2]=d,t++; T[t][0]=a,T[t][1]=d,T[t][2]=c,t++;
    }
    double (* P0)[2] = malloc (N * sizeof (*P0)), (* P)[2] = malloc (N * sizeof (*P));
    for (int v = 0; v < N; v++) P0[v][0] = v % (n + 1), P0[v][1] = v / (n + 1);
    A0 = malloc (NT * sizeof (double)), W0 = malloc (N * sizeof (double));
    areas ((const double (*)[2]) P0, A0, W0);
    /* frozen rho: power iteration on a perturbation (boundary 0) */
    for (int v = 0; v < N; v++) for (int d = 0; d < 2; d++) P[v][d] = inside (v) ? rand () / (double) RAND_MAX - 0.5 : 0;
    double rho = 0;
    for (int it = 0; it < 200000; it++) {
      double e0 = 0, e1 = 0;
      for (int v = 0; v < N; v++) e0 += P[v][0]*P[v][0] + P[v][1]*P[v][1];
      step (P, lam, 1);
      for (int v = 0; v < N; v++) e1 += P[v][0]*P[v][0] + P[v][1]*P[v][1];
      double r = sqrt (e1 / e0);
      for (int v = 0; v < N; v++) P[v][0] /= sqrt (e1), P[v][1] /= sqrt (e1);
      if (fabs (r - rho) < 1e-13) { rho = r; break; }
      rho = r;
    }
    /* the real map from a small random perturbation */
    for (int v = 0; v < N; v++) for (int d = 0; d < 2; d++) P[v][d] = P0[v][d] + (inside (v) ? 1e-3 * (rand () / (double) RAND_MAX - 0.5) : 0);
    double e0 = 0; for (int v = 0; v < N; v++) for (int d = 0; d < 2; d++) e0 = fmax (e0, fabs (P[v][d] - P0[v][d]));
    int k2 = -1, k6 = -1, k = 0; double e = e0, eprev[1000]; 
    while (k < 200000) {
      step (P, lam, 0); k++;
      e = 0; for (int v = 0; v < N; v++) for (int d = 0; d < 2; d++) e = fmax (e, fabs (P[v][d] - P0[v][d]));
      eprev[k % 1000] = e;
      if (k2 < 0 && e < 1e-2 * e0) k2 = k;
      if (k6 < 0 && e < 1e-6 * e0) { k6 = k; break; }
    }
    double meas = pow (e / eprev[(k - 200) % 1000], 1. / 200);
    /* large perturbation (0.3 of a cell) */
    for (int v = 0; v < N; v++) { P[v][0] = P0[v][0] + (inside (v) ? 0.3 * sin (7.1*(v%(n+1)) + 3.3*(v/(n+1))) : 0); P[v][1] = P0[v][1] + (inside (v) ? 0.3 * cos (5.7*(v%(n+1)) - 2.9*(v/(n+1))) : 0); }
    double E0 = 0.3; int K2 = -1, K6 = -1;
    for (int kk = 1; kk < 200000; kk++) {
      step (P, lam, 0);
      double E = 0; for (int v = 0; v < N; v++) for (int d = 0; d < 2; d++) E = fmax (E, fabs (P[v][d] - P0[v][d]));
      if (K2 < 0 && E < 1e-2 * E0) K2 = kk;
      if (E < 1e-6 * E0) { K6 = kk; break; }
    }
    /* checkerboard (shortest wavelength) */
    for (int v = 0; v < N; v++) { P[v][0] = P0[v][0] + (inside (v) ? 1e-3 * (((v%(n+1)) + v/(n+1)) % 2 ? 1 : -1) : 0); P[v][1] = P0[v][1]; }
    for (int kk = 0; kk < 5; kk++) step (P, lam, 0);
    double ec = 0; for (int v = 0; v < N; v++) for (int d = 0; d < 2; d++) ec = fmax (ec, fabs (P[v][d] - P0[v][d]));
    double pred = 1 - (2./3) * lam * (1 - cos (M_PI / n));   /* see the doc */
    printf ("n %2d lam %.2f  frozen rho %.6f  1-rho %.3e  measured %.6f  passes 1e-2 %5d 1e-6 %6d | large 1e-2 %5d 1e-6 %6d | chk factor %.3f | (1-rho) n^2 %.3f\n",
            n, lam, rho, 1 - rho, meas, k2, k6, K2, K6, pow (ec / 1e-3, 0.2), (1 - rho) * n * n);
    (void) pred;
    free (T), free (P0), free (P), free (A0), free (W0);
  }
}
