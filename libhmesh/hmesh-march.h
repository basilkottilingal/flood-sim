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
  .. The global ids are still to be given (G2).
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

  #include "hmesh.h"
  #include "hmesh-tree.h"

  #define HM_MARCH_TAU 1e-3

  #if HM_DIMENSION > 1
  long hm_tree_march (Hmesh * M, HmFunction f, double lipschitz,
                      uint64_t ** key);
  #endif

#endif
