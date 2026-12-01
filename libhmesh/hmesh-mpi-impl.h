#ifndef _HMESH_MPI_IMPL_H_
#define _HMESH_MPI_IMPL_H_

  /*
  .. The partition's state, for hmesh-mpi.c and hmesh-output.c (the file
  .. of a partitioned mesh: hm_output (), hm_restart ()). Not an API.
  ..
  ..   hm_part_hash_build (P)   the map from global ids to local ids made
  ..                            again from the points' global ids
  */

  #include "hmesh-mpi.h"

  #ifdef EULERIAN_LAGRANGIAN

  struct HmPart {
    Hmesh  * M;
    int      rank, npe;
    int      gid;                    /* field: level 0, uint64_t */
    int      owner[HM_LEVELS];       /* fields: int32_t a simplex */
    int      nf[HM_LEVELS];          /* fields, k < m: uint32_t */
    uint32_t nowned[HM_LEVELS];
    uint64_t counter;                /* the next point made here */
    uint64_t * K;                    /* the partition's first keys at the
                                        last refresh: a change of them is a
                                        repartition */
    /* global id -> local id: open addressing, UINT64_MAX empty */
    uint64_t * hkey;
    uint32_t * hval;
    uint32_t   hcap;
  };

  void hm_part_hash_build (HmPart * P);

  #endif
#endif
