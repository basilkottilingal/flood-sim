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
  ..
  .. The rounds watched (-DHM_REMESH_TRACE, a partitioned mesh): the
  .. program defines hm_remesh_trace (), called on every process at the
  .. same places, to read the mesh and change nothing (tools/remesh-video):
  ..
  ..   hm_remesh_trace (P, stage, round, after, k, cand, win)
  ..     "split", "collapse", "flip"  twice a round: after = 0, this
  ..                              process's candidates and winners (edges,
  ..                              k = 1) before the changes; after = 1,
  ..                              the changes made (cand, win NULL)
  ..     "colour"                 after = 0 once, the points to colour
  ..                              (k = 0); after = 1 each round, win the
  ..                              points coloured by it
  ..     "smooth", "project"      once a round, win the points moved
  ..     "refresh"                the held sets rebuilt, a stage's end
  ..
  .. Between two rounds the simplices each process owns are the whole
  .. mesh, each once. Without the flag the calls compile to nothing.
  ..
  .. The projection onto any target: hm_project () onto a reference mesh,
  .. hm_project_function () (hmesh-march.h) onto f = 0.
  ..
  ..   hm_project_to (M, T, keep, off)   each point not kept moved to
  ..                                 T.of (ctx, x, faces, to), faces those
  ..                                 of the box it is on
  ..                                 (hm_domain_faces ()); left where it is
  ..                                 if of returns not 0. Points on the
  ..                                 box's faces only if T.walls. The moves,
  ..                                 *off (may be NULL) the points left: no
  ..                                 target, or the move refused; over every
  ..                                 process, -1 on a fault
  ..   hm_remesh_to (M, L, iterations, T, volume, last, counts)
  ..                                 hm_remesh ()'s loop, projecting onto T;
  ..                                 with last, once more after the last
  ..                                 splits, counts->off the points left.
  ..                                 With volume T is a reference mesh (ctx
  ..                                 an HmRef). Returns as hm_remesh ()
  .. T.of is called on OpenMP threads, and by the point's owner: it must
  .. depend on nothing but its arguments.
  */

  #include "hmesh-remesh.h"

  uint32_t hm_split (Hmesh * M, uint32_t e, const double * x);
  uint32_t hm_collapse (Hmesh * M, uint32_t e, const double * x,
                        double lmax);
  uint32_t hm_flip (Hmesh * M, uint32_t e);
  int      hm_collapse_point (const Hmesh * M, uint32_t e, double * x);

  typedef struct {
    int (* of) (const void * ctx, const double * x, int faces, double * to);
    const void * ctx;
    int walls;                         /* the points on the box's too */
  } HmTarget;
  long     hm_project_to (Hmesh * M, HmTarget T, const unsigned char * keep,
                          long * off);
  long     hm_remesh_to (Hmesh * M, double L, int iterations, HmTarget T,
                         int volume, int last, HmRemeshCounts * counts);

  #if defined (HM_REMESH_TRACE) && defined (EULERIAN_LAGRANGIAN)
    #include "hmesh-mpi.h"
    #include "hmesh-utils.h"
    void   hm_remesh_trace (HmPart * P, const char * stage, int round,
                            int after, int k, const Ids * cand,
                            const Ids * win);
  #endif

#endif
