/*
.. The pieces of an interface in a cube: see hmesh-cubes.h, and the
.. algorithm "CubeTable" in doc/hmesh.tex.
..
.. On each face, a segment goes round each run of in corners. In 3D the
.. segments of the six faces join into loops, each cut into triangles.
*/

#include <assert.h>
#include <string.h>

#include "hmesh-cubes.h"

#if HM_DIMENSION > 1

#define D     HM_DIMENSION
#define NONE  (-1)

/* the edge between the corners a and b */
static int edge_of (const HmCubeTable * T, int a, int b)
{
  for (int e = 0; e < HM_CUBE_EDGES; e++)
    if (T->corner[e] == (a & b) && (1 << T->axis[e]) == (a ^ b))
      return e;
  assert (0);
  return NONE;
}

/* the runs of in corners round a face, c its corners counterclockwise: the
   edge that enters run r and the edge that leaves it. Their number */
static int face_runs (const HmCubeTable * T, const int * c, int S,
                      int * enter, int * leave)
{
  int n = 0;
  for (int i = 0; i < 4; i++) {
    int before = c[(i + 3) % 4];
    if (!(S >> c[i] & 1) || (S >> before & 1))
      continue;
    int j = i;
    while (S >> c[(j + 1) % 4] & 1)
      j++;
    enter[n] = edge_of (T, before, c[i]);
    leave[n++] = edge_of (T, c[j % 4], c[(j + 1) % 4]);
  }
  return n;
}

#if D == 2

static void cube_case (HmCubeTable * T, int S)
{
  static const int c[4] = { 0, 1, 3, 2 };
  int enter[2], leave[2], n = face_runs (T, c, S, enter, leave);
  for (int r = 0; r < n; r++) {
    T->piece[S][r][0] = (uint8_t) leave[r];
    T->piece[S][r][1] = (uint8_t) enter[r];
  }
  T->n[S] = (uint8_t) n;
  T->thin[S] = n > 1;
}

#else

/* the corners of the face on side t of axis k, counterclockwise from
   outside the cube */
static void face_corners (int k, int t, int * c)
{
  int u = 1 << (k + 1) % 3, v = 1 << (k + 2) % 3;
  int o[4] = { 0, u, u | v, v };
  for (int i = 0; i < 4; i++)
    c[i] = o[t ? i : 3 - i] | t << k;
}

/* the faces edge e is on, a bit each: 2 k + t */
static int faces_of (const HmCubeTable * T, int e)
{
  int f = 0;
  for (int k = 0; k < 3; k++)
    if (k != T->axis[e])
      f |= 1 << (2 * k + (T->corner[e] >> k & 1));
  return f;
}

/* l[i] and l[j], i < j, may be joined: neighbours on the loop, or on no
   common face */
static int may_join (const HmCubeTable * T, const int * l, int n, int i, int j)
{
  return j == i + 1 || j - i == n - 1 ||
    !(faces_of (T, l[i]) & faces_of (T, l[j]));
}

/* the part l[i] ... l[j] of the loop, closed by l[j] l[i], cut into
   triangles, appended to case S: 0, or -1 and nothing appended */
static int cut (HmCubeTable * T, int S, const int * l, int n, int i, int j)
{
  if (j == i + 1)
    return 0;
  uint8_t n0 = T->n[S];
  for (int k = i + 1; k < j; k++) {
    if (!may_join (T, l, n, i, k) || !may_join (T, l, n, k, j))
      continue;
    if (cut (T, S, l, n, i, k) == 0) {
      assert (T->n[S] < HM_CUBE_PIECES);
      uint8_t * p = T->piece[S][T->n[S]++];
      p[0] = (uint8_t) l[i], p[1] = (uint8_t) l[k], p[2] = (uint8_t) l[j];
      if (cut (T, S, l, n, k, j) == 0)
        return 0;
    }
    T->n[S] = n0;
  }
  return -1;
}

static void cube_case (HmCubeTable * T, int S)
{
  int next[HM_CUBE_EDGES], loops = 0;
  for (int e = 0; e < HM_CUBE_EDGES; e++)
    next[e] = NONE;
  for (int f = 0; f < 6; f++) {
    int c[4], enter[2], leave[2];
    face_corners (f / 2, f % 2, c);
    int n = face_runs (T, c, S, enter, leave);
    for (int r = 0; r < n; r++) {
      assert (next[enter[r]] == NONE);
      next[enter[r]] = leave[r];
    }
    if (n > 1)
      T->thin[S] = 1;
  }
  for (int e0 = 0; e0 < HM_CUBE_EDGES; e0++) {
    int l[HM_CUBE_EDGES], n = 0;
    for (int e = e0; next[e] != NONE; ) {
      int e1 = next[e];
      l[n++] = e;
      next[e] = NONE;
      e = e1;
    }
    if (!n)
      continue;
    int failed = cut (T, S, l, n, 0, n - 1);
    assert (!failed);
    (void) failed;
    loops++;
  }
  if (loops > 1)
    T->thin[S] = 1;
}

#endif

void hm_cube_table (HmCubeTable * T)
{
  memset (T, 0, sizeof (HmCubeTable));
  int e = 0;
  for (int d = 0; d < D; d++)
    for (int a = 0; a < 1 << D; a++)
      if (!(a >> d & 1)) {
        T->corner[e] = (uint8_t) a;
        T->axis[e++] = (uint8_t) d;
      }
  for (int S = 0; S < HM_CUBE_CASES; S++)
    cube_case (T, S);
}

#endif
