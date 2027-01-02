#ifndef _HMESH_MARCH_H_
#define _HMESH_MARCH_H_

  /*
  .. The interface from a function, each process its part
  .. ----------------------------------------------------
  ..
  .. hm_tree_march (M, f, lipschitz, &key): the interface f = 0 (f < 0 in
  .. the phase, hmesh-implicit.h) near this process's leaves, by marching
  .. cubes (hmesh-cubes.h), added to M, which must be empty, m = D - 1, and
  .. is then bound to the tree. Collective (doc/hmesh.tex, "The interface
  .. from a function, in parallel").
  ..
  .. The lattice is one for every process and every leaf: hm_tree_lattice_
  .. side () cubes a side (hmesh-tree.h), half the finest cell wide, eta.
  .. Process r marches the cubes of its own leaves and a band around them:
  .. those within h + eta of one of its leaves, h the cell size of the leaf
  .. the cube is in. That holds every simplex hm_part_distribute ()
  .. (hmesh-mpi.h) would keep on r, and every coface of each. So simplices
  .. near a cut are made by several processes, alike:
  ..
  ..   - a point is on a lattice edge (i, d), from node i along axis d, and
  ..     key[v] = D sum_a i_a (n + 1)^a + d names it on every process
  ..   - its position, from f on that edge alone, has the same bits. It is
  ..     kept HM_MARCH_TAU of the edge away from the edge's ends: no two
  ..     points coincide, even where f = 0 at a node
  ..   - a triangle's points are in the table's order, and an edge goes
  ..     from its lower key to its higher
  ..
  .. The points have no global ids yet: hm_part_from_function () (below)
  .. gives them.
  ..
  .. lipschitz: a bound on how fast f changes, |f (x) - f (y)| <= lipschitz
  .. |x - y| (1 for a distance, or the least of several). With it, blocks
  .. of cubes too far from f = 0 to hold a zero are skipped after one
  .. evaluation at their centre. 0: no bound known, every cube is marched.
  .. A bound too small would lose pieces of the interface: the march is
  .. refused if f is seen to change faster, from one block's centre to the
  .. next one's or along an edge the interface crosses. That is no proof
  .. that the bound is right.
  ..
  .. key: malloc'd, one a point of M by its id; the caller frees it. NULL if
  .. not wanted.
  ..
  .. Returns the simplices of level m made here (0 where no interface
  .. passes), or -1 on every process if one of them failed: M not empty,
  .. bound < 0, a lattice too fine for the keys (2^20 cubes a side in 3D,
  .. 2^30 in 2D), the bound contradicted; M is then to be freed.
  */

  /*
  .. hm_part_from_function (M, f, lipschitz): the same, and the partition
  .. of it (hmesh-mpi.h), with -DEULERIAN_LAGRANGIAN. Collective, on the
  .. tree as it is partitioned, in place of a whole mesh on every process
  .. then hm_part_new () and hm_part_distribute ():
  ..   - each process marches its part
  ..   - hm_part_distribute () sets the owners and the cofaces and keeps
  ..     the held set; the keys are the global ids meanwhile
  ..   - each owner numbers its points, in the order of their ids, and sends
  ..     the numbers by key, in one exchange, to the peers that may hold
  ..     them
  .. Every point then has one global id everywhere, and the mesh moves, is
  .. remeshed and written as any partitioned one. The volume fractions are
  .. not made (G5): hm_part_advect () with HM_NO_VOF.
  ..
  .. NULL on every process if one of them failed: what hm_tree_march ()
  .. refuses, a tree on several processes not partitioned, a point left
  .. without a global id (a bug); M is then to be freed. A process no
  .. interface comes near holds an empty mesh: no failure.
  */

  /*
  .. hm_project_function (M, f, keep, &off): every point of M moved onto
  .. f = 0, after a remeshing took it off (a split's midpoint, a collapse,
  .. the smoothing). As hm_project () (hmesh-remesh.h), but with no
  .. reference mesh: a point's target comes from f and its own position,
  .. the same on every process. Collective; M is bound to the tree, and
  .. partitioned or not (doc/hmesh.tex, "Onto f = 0").
  ..
  ..   - the line through the point along grad f, by central differences of
  ..     1e-3 eta; on it the first change of sign of f; there the root. If
  ..     there is none (a crease), again from the best point of the line,
  ..     three lines at most
  ..   - never farther than HM_ONTO_REACH eta (a quarter of the finest cell)
  ..     an axis from where it was
  ..   - a point on faces of the box stays on them, its coordinates across
  ..     them unchanged; it does not go onto another face (an edge of the
  ..     box that f = 0 runs along): left off
  ..   - keep (may be NULL): the points with keep[v] stay
  ..
  .. Returns the points moved, and in off (may be NULL) those left off f =
  .. 0: no root within reach, no slope, or the move refused (out of the box,
  .. an edge past its cells); over every process. -1 if M is not bound to a
  .. tree, or on a fault. Called again at once it moves none of the points
  .. it put on f = 0.
  ..
  .. f is called on OpenMP threads, inside the box only, 7 to 11 times a
  .. point: it must depend on nothing but its arguments (no static state).
  .. Not to be called on a mesh just marched, if f = 0 passes through nodes:
  .. points HM_MARCH_TAU eta apart may turn a triangle over; collapse first.
  */

  /*
  .. hm_remesh_function (M, L, iterations, f, counts): the remeshing of an
  .. interface made from f. hm_remesh ()'s loop (hmesh-remesh.h: splits
  .. above 4L/3, collapses below HM_REMESH_LMIN L, flips, smoothing), its
  .. projection hm_project_function ()'s: no reference mesh, the volume not
  .. kept, as f tells where the surface is. After the last splits it
  .. projects once more, so that their midpoints are on f = 0 too. Collective;
  .. M bound to the tree, partitioned or not (not the same mesh then, as
  .. with hm_remesh ()); f as for hm_project_function ().
  ..
  .. For a marched mesh L = 1.4 eta (0.7 of the finest cell) and three
  .. iterations: about half of the triangles go, and the smallest
  .. angle, near 0 before, is 18 to 28 degrees after, but at the walls.
  ..
  .. Returns the edges left above 4L/3 (the last projection may stretch one
  .. a little), or -1: M not bound, L <= 0, or a fault. counts (may be NULL)
  .. as hm_remesh ()'s, and off: the points left off f = 0 at the end.
  ..
  .. The limit: an edge with an end on the surface's boundary is never
  .. collapsed, so slivers of the march stay along the box's faces.
  */

  #include "hmesh.h"
  #include "hmesh-tree.h"
  #include "hmesh-remesh.h"

  #define HM_MARCH_TAU   1e-3
  #define HM_ONTO_REACH  0.5

  #if HM_DIMENSION > 1
  long hm_tree_march (Hmesh * M, HmFunction f, double lipschitz,
                      uint64_t ** key);
  long hm_project_function (Hmesh * M, HmFunction f,
                            const unsigned char * keep, long * off);
  long hm_remesh_function (Hmesh * M, double L, int iterations,
                           HmFunction f, HmRemeshCounts * counts);

  #ifdef EULERIAN_LAGRANGIAN
  #include "hmesh-mpi.h"
  HmPart * hm_part_from_function (Hmesh * M, HmFunction f,
                                  double lipschitz);
  #endif
  #endif

#endif
