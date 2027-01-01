/*
.. A rasteriser for the remeshing video (remesh_video.py): triangles with
.. a depth buffer, their edges and corners painted on them, so that a line
.. or a disc is hidden with its triangle. Plain C, built as a shared
.. library.
..
.. raster (w, h, ss, n, T, rgb): n triangles into rgb [3 w h], which holds
.. the background; ss x ss samples a pixel. Lengths in pixels.
*/

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

typedef struct {
  float p[3][3];                      /* the corners: x, y (down), depth
                                         (the least in front) */
  float shade[3];                     /* the light at each */
  float fill[3];                      /* colours in 0 ... 255 */
  float width[3], line[3][3];         /* edge j, opposite corner j */
  float radius[3], disc[3][3];        /* the corners' discs, */
  float ring[3], rim[3][3];           /* and the ring about each */
} Tri;

static float edge (const float * a, const float * b, float x, float y)
{
  return (b[0] - a[0]) * (y - a[1]) - (b[1] - a[1]) * (x - a[0]);
}

static void paint (const Tri * t, const float * l, const float * d,
                   float x, float y, float * c)
{
  float s = l[0] * t->shade[0] + l[1] * t->shade[1] + l[2] * t->shade[2];
  for (int i = 0; i < 3; i++)
    c[i] = t->fill[i] * s;
  float best = 0.f;                   /* the widest line here wins */
  for (int j = 0; j < 3; j++)
    if (d[j] < 0.5f * t->width[j] && t->width[j] > best) {
      best = t->width[j];
      for (int i = 0; i < 3; i++)
        c[i] = t->line[j][i];
    }
  for (int j = 0; j < 3; j++) {
    float dx = x - t->p[j][0], dy = y - t->p[j][1];
    float r2 = dx * dx + dy * dy, r = t->radius[j], q = r + t->ring[j];
    if (r2 < q * q) {
      const float * from = r2 < r * r ? t->disc[j] : t->rim[j];
      for (int i = 0; i < 3; i++)
        c[i] = from[i];
      return;
    }
  }
}

int raster (int w, int h, int ss, int n, const Tri * T, uint8_t * rgb)
{
  int W = w * ss, H = h * ss;
  size_t N = (size_t) W * (size_t) H;
  float * z = malloc (N * sizeof (float));
  float * c = malloc (3 * N * sizeof (float));
  if (!z || !c) {
    free (z), free (c);
    return -1;
  }
  for (size_t i = 0; i < N; i++)
    z[i] = INFINITY;
  for (int i = 0; i < n; i++) {
    const Tri * t = &T[i];
    const float * a = t->p[0], * b = t->p[1], * e = t->p[2];
    float area = edge (a, b, e[0], e[1]);
    if (fabsf (area) < 1e-9f)
      continue;
    float len[3] = { hypotf (e[0] - b[0], e[1] - b[1]),
                     hypotf (a[0] - e[0], a[1] - e[1]),
                     hypotf (b[0] - a[0], b[1] - a[1]) };
    float x0 = fminf (a[0], fminf (b[0], e[0])),
      x1 = fmaxf (a[0], fmaxf (b[0], e[0])),
      y0 = fminf (a[1], fminf (b[1], e[1])),
      y1 = fmaxf (a[1], fmaxf (b[1], e[1]));
    int i0 = (int) fmaxf (0.f, floorf (x0 * ss)),
      i1 = (int) fminf (W - 1.f, ceilf (x1 * ss)),
      j0 = (int) fmaxf (0.f, floorf (y0 * ss)),
      j1 = (int) fminf (H - 1.f, ceilf (y1 * ss));
    for (int j = j0; j <= j1; j++)
      for (int k = i0; k <= i1; k++) {
        float x = (k + 0.5f) / ss, y = (j + 0.5f) / ss;
        float l[3] = { edge (b, e, x, y) / area, edge (e, a, x, y) / area,
                       edge (a, b, x, y) / area };
        if (l[0] < 0.f || l[1] < 0.f || l[2] < 0.f)
          continue;
        float depth = l[0] * a[2] + l[1] * b[2] + l[2] * e[2];
        size_t at = (size_t) j * (size_t) W + (size_t) k;
        if (depth >= z[at])
          continue;
        z[at] = depth;
        float d[3];                   /* the distances to the edges */
        for (int m = 0; m < 3; m++)
          d[m] = l[m] * fabsf (area) / (len[m] > 0.f ? len[m] : 1.f);
        paint (t, l, d, x, y, &c[3 * at]);
      }
  }
  for (int j = 0; j < h; j++)
    for (int i = 0; i < w; i++) {
      uint8_t * o = &rgb[3 * ((size_t) j * (size_t) w + (size_t) i)];
      float s[3] = { 0.f, 0.f, 0.f };
      for (int v = 0; v < ss; v++)
        for (int u = 0; u < ss; u++) {
          size_t at = (size_t) (j * ss + v) * (size_t) W +
            (size_t) (i * ss + u);
          for (int m = 0; m < 3; m++)
            s[m] += z[at] < INFINITY ? c[3 * at + m] : o[m];
        }
      for (int m = 0; m < 3; m++) {
        float q = s[m] / (ss * ss) + 0.5f;
        o[m] = (uint8_t) (q > 255.f ? 255.f : q);
      }
    }
  free (z), free (c);
  return 0;
}
