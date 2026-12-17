#ifndef _HMESH_REMESH_IMPL_H_
#define _HMESH_REMESH_IMPL_H_

  /*
  .. Remeshing's single operations, internal: one edge at a time, on one
  .. process. The loops of hmesh-remesh.h are made of them; the tests
  .. call them alone. Their rules are in hmesh-remesh.h ("Split",
  .. "Collapse", "Flip", "The volume").
  ..
  ..   hm_split (M, e, x)            e split at x (the midpoint if NULL):
  ..                                 the new point, or HM_NONE
  ..   hm_collapse (M, e, x, lmax)   e shrunk to one point at x (the
  ..                                 midpoint if NULL): the point kept, or
  ..                                 HM_NONE
  ..   hm_flip (M, e)                e flipped: the new edge, or HM_NONE
  ..   hm_collapse_point (M, e, x)   the point to collapse e to that keeps
  ..                                 the volume; -1 where there is none
  ..
  .. On a partitioned mesh the first three refuse (HM_NONE, nothing
  .. changed): only the rounds of the loops tell every owner.
  */

  #include "hmesh-remesh.h"

  uint32_t hm_split (Hmesh * M, uint32_t e, const double * x);
  uint32_t hm_collapse (Hmesh * M, uint32_t e, const double * x,
                        double lmax);
  uint32_t hm_flip (Hmesh * M, uint32_t e);
  int      hm_collapse_point (const Hmesh * M, uint32_t e, double * x);

#endif
