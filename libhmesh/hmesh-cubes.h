#ifndef _HMESH_CUBES_H_
#define _HMESH_CUBES_H_

  /*
  .. The pieces of an interface in a cube (marching cubes), 2D and 3D
  .. ----------------------------------------------------------------
  ..
  .. A lattice cube (a square in 2D) has each corner in the phase or out of
  .. it. Each of its edges with one end in and one out carries a point of the
  .. interface; the table gives the simplices that join these points,
  .. triangles in 3D and segments in 2D, for every case of the corners. Only
  .. the signs enter, so two processes that march the same cube make the same
  .. pieces in the same order (doc/hmesh.tex, "The pieces in a cube").
  ..
  .. Numbers:
  ..   corner a   0 ... 2^D - 1, bit d its coordinate along axis d
  ..   case S     bit a set if corner a is in
  ..   edge e     from corner T->corner[e] along axis T->axis[e], ordered by
  ..              axis, then by corner: 12 in 3D, 4 in 2D
  ..
  .. The table T, filled by hm_cube_table (&T), the same at every call:
  ..   T.n[S]            the pieces of case S: at most 5 in 3D, 2 in 2D
  ..   T.piece[S][i][j]  the edge that carries vertex j of piece i; the
  ..                     normal points out of the phase, as hm_vof () wants
  ..   T.thin[S]         1 if the cube has a face with its in corners
  ..                     opposite (ambiguous), or two loops or more: the
  ..                     phase, or the gap in it, is about a cube thin there
  ..
  .. The rules:
  ..   - on an ambiguous face the in corners are kept apart, each cut off by
  ..     its own segment: two cubes read the same four signs, and agree
  ..   - no two points of one face of the cube are joined but by the segments
  ..     of that face: a diagonal there might be drawn by both cubes, an edge
  ..     with four triangles
  .. So the pieces of a lattice fit together: every facet has two, with
  .. opposite signs, but on the lattice's boundary.
  */

  #include <stdint.h>
  #include "hmesh.h"

  #if HM_DIMENSION > 1

  #define HM_CUBE_CASES   (1 << (1 << HM_DIMENSION))     /* 16, 256 */
  #define HM_CUBE_EDGES   (HM_DIMENSION == 2 ? 4 : 12)
  #define HM_CUBE_PIECES  (HM_DIMENSION == 2 ? 2 : 5)    /* the most a case */

  typedef struct {
    uint8_t corner[HM_CUBE_EDGES], axis[HM_CUBE_EDGES];
    uint8_t n[HM_CUBE_CASES], thin[HM_CUBE_CASES];
    uint8_t piece[HM_CUBE_CASES][HM_CUBE_PIECES][HM_DIMENSION];
  } HmCubeTable;

  void hm_cube_table (HmCubeTable * T);

  #endif

#endif
