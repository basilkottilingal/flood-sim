#ifndef _HMESH_MPI_IMPL_H_
#define _HMESH_MPI_IMPL_H_

  /*
  .. The partition's state, for hmesh-mpi.c and hmesh-output.c (the file
  .. of a partitioned mesh: hm_output (), hm_restart ()). Not an API.
  ..
  ..   hm_part_hash_build (P)   the map from global ids to local ids made
  ..                            again from the points' global ids
  ..   the rest (below)         what the rounds of remeshing need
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
    /* global id -> local id: open addressing, UINT64_MAX empty, one slot
       a global id; a slot outlives its point (dropped, its id reused):
       hm_part_local checks the point, and the slots used (hused, stale
       ones too) decide the rebuild */
    uint64_t * hkey;
    uint32_t * hval;
    uint32_t   hcap, hused;
    /* 1: the calls that keep every held set A (splits, collapses, flips)
       end with hm_part_compact, not the refresh; their caller refreshes
       once after them */
    int        deferred;
    /* the last hm_smooth_project (): the colours and the points coloured
       (repaired), over every process; for tests and benchmarks */
    int        ncolour, colour_rounds;  /* rounds of the least colour */
    long       recoloured;
    long       mine, mine_smooth;  /* this process's count so far, added
                                      to by every loop; the smoothing's
                                      share of the last smooth+project */
  };

  void hm_part_hash_build (HmPart * P);

  /* the rounds of remeshing (hmesh-remesh.c) use these of hmesh-mpi.c:
     a growing buffer of bytes, read from at; the peers of libb-amr's plan
     and an exchange with them (sizes, then bytes, point to point); a sum
     over the processes; the owners by the min rule (S3); a simplex with
     its faces as entries, and their insertion (faces first, the sender's
     orientation, points added with their global ids); the refresh (owners
     recount n_f, send each simplex to the peers that must hold it; the
     rest dropped; owned first again, S5 and S6) */
  typedef struct {
    unsigned char * p;
    size_t n, cap, at;
  } HmBuf;

  void hm_part_put (HmBuf * b, const void * x, size_t n);
  void hm_part_get (HmBuf * b, void * x, size_t n);
  int  hm_part_peers (const int ** peers);
  void hm_part_exchange (int np, const int * peers, HmBuf * send,
                         HmBuf * recv, int tag);
  long hm_part_reduce_sum (long x);
  long hm_part_reduce_max (long x);
  double hm_part_reduce_sum_double (double x);
  void hm_part_set_owners (HmPart * P);
  void hm_part_put_closure (const HmPart * P, HmBuf * b, int k,
                            uint32_t s);
  int  hm_part_insert (HmPart * P, int nb, HmBuf * recv);
  /* the point of global id g at x: moved there, or added with g */
  uint32_t hm_part_point_add (HmPart * P, uint64_t g, const double * x);
  /* point s, its global id set, into the map from global ids */
  void hm_part_hash_put (HmPart * P, uint32_t s);
  /* the owned simplices first, in the curve's order, and the id map
     rebuilt: the refresh without its box tests and coface counts */
  int  hm_part_compact (HmPart * P);
  /* the peers a box narrower than the leaves it meets reaches (its
     corners), bit i for peers[i]; a leaf's own box needs the walk:
     hm_part_leaf_reach () (memo from hm_part_leaf_memo (), or NULL) */
  uint64_t hm_part_box_reach (const HmPart * P, int np, const int * peers,
                              const double * lo, const double * hi);
  uint64_t hm_part_leaf_reach (const HmPart * P, int np, const int * peers,
                               uint32_t q, uint64_t * memo);
  uint64_t * hm_part_leaf_memo (void);
  int  hm_part_refresh (HmPart * P);
  /* 1 if the box [lo, hi] meets one of rank's leaves, by its corners'
     owners: for a box narrower than the leaves it meets (a grown box),
     not a leaf's own box (hm_part_leaf_reach ()) */
  int  hm_part_box_meets_rank (const HmPart * P, int rank,
                               const double * lo, const double * hi);

  #endif
#endif
