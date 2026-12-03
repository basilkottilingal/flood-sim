#ifndef _HMESH_OUTPUT_H_
#define _HMESH_OUTPUT_H_

  /*
  .. A manifold and its fields written to a file, .hmesh: every point's
  .. position, every simplex of every level as its points in its own
  .. orientation, and, for each field given, every simplex's values,
  .. exactly (the bytes as they are); and read back for a restart. The
  .. companion of libb-amr's .bamr (tree-output.h): a program that restarts
  .. calls tree_restart (), then hm_restart ().
  ..
  .. hm_output (M, name, fields, n): writes M with the fields fields[0 ...
  .. n - 1] (ids from hm_field_new (), hm_scalar_new (), hm_vector_new ())
  .. to name, with ".hmesh" added when name has no extension. M itself is
  .. not changed. M must have a box (hm_set_domain (), hm_clip (), or
  .. bound to the tree): the keys of the order below are in it. 0, or -1:
  .. M without a box, n < 0, fields NULL with n > 0, a field not in use, a
  .. field with no name, two with one name, a host not little-endian, the
  .. file not written (then it may be left partly written).
  ..
  .. The order of the file, the same whatever the ids and whatever the
  .. number of processes:
  ..
  ..   points      by their Morton key in M's box (hmesh-morton.h: 52, 32,
  ..               21 bits an axis in 1, 2, 3D), sorted by radix; points
  ..               of one key by position, then by id (global id under
  ..               MPI)
  ..   simplices   each level by the tuple of its simplices' points' file
  ..               indices sorted ascending; each simplex written in its
  ..               own orientation
  ..
  .. so that a process of libb-amr's partition owns one run of the points
  .. (its key range) and one run of each level (the simplices whose lowest
  .. point it owns: the min rule), found in the file by binary searches.
  ..
  .. hm_restart (M, path): M made again from a .hmesh file, and its fields
  .. filled. The program makes its manifold and fields as ever (manifold
  .. (dim), hm_scalar_new (), ...), then calls it:
  ..
  ..   1. the file read and checked, before anything changes: the header
  ..      (version, byte order, codec 0), the dimension D and the
  ..      manifold's m M's, the size the sections need, a box; the points
  ..      inside the file's box and in the order above; each
  ..      simplex's points in range and distinct, each level strictly in
  ..      the order above (no simplex twice), every facet of every simplex
  ..      in the level below; each field of the file whose name one of
  ..      M's fields has: the same level, the same number of components,
  ..      the same size of an element, or both real (HmReal: then
  ..      converted)
  ..   2. M emptied, then made again: the file's box (hm_set_domain ()),
  ..      the points, then each level, lowest first, by hm_add ()
  ..      in the file's orientation, so that every face keeps its own;
  ..      the ids are the file's, 0 ... N_k - 1. With
  ..      -DEULERIAN_LAGRANGIAN the edges are not checked: count them
  ..      with hm_long_edges () if the cells changed
  ..   3. each of M's fields named in the file gets its values, the
  ..      others are zero; fields of the file M does not have are left
  ..
  .. The number of fields filled, or -1, M then as it was: a file that
  .. cannot be read or fails a check of step 1. What the file does not
  .. hold: the order of the twin cycles (made again by the additions: at
  .. a junction, or below the top level, it may differ from the writer's),
  .. the edges' bound (hm_set_cell_size ()), global ids, the caches of
  .. other layers (they see the new generation), the time and the step.
  ..
  .. A partitioned mesh (-DEULERIAN_LAGRANGIAN, M->part set by
  .. hm_part_new (), hmesh-mpi.h): both are collective, and the tree's box
  .. must be the mesh's (the keys are in it).
  ..
  ..   hm_output ()   each process writes what it owns at its place: its
  ..                  points, checked against its key range (owners out of
  ..                  date: -1), sorted, placed by MPI_Exscan; the indices
  ..                  of its simplices' points owned elsewhere asked of
  ..                  their owners by global id: its peers in libb-amr's
  ..                  plan (doc/hmesh.tex, proposition "locality"), point
  ..                  to point, no MPI_Alltoall; its
  ..                  simplices (min rule), sorted, placed; MPI-IO. The
  ..                  same bytes as from one process. The partition's own
  ..                  fields (global ids, owners, cofaces) are refused. On
  ..                  a tree not partitioned yet, the first process writes
  ..                  everything
  ..   hm_restart ()  on any number of processes, the tree as the program
  ..                  made it (tree_restart (), partitioned), M bound to it
  ..                  (hm_tree_bind ()) and its partition made (hm_part_new
  ..                  (M)): each process merges its leaves (its own and the
  ..                  layer about them) into runs of keys, finds each run's
  ..                  first and last point by binary searches in the file
  ..                  (a probe reads one point and takes its key), reads
  ..                  them; then, each level, the simplices whose lowest
  ..                  point it read (two binary searches a run), kept if all
  ..                  their points were read, and their fields; checks what
  ..                  it read as above, on every process before M changes;
  ..                  makes M from it, the global ids the file's indices
  ..                  (the first process's counter going on from N_0); then
  ..                  hm_part_distribute (): owners, cofaces, the held set.
  ..                  Edges shorter than the cells keep every held simplex
  ..                  and its cofaces within what was read (the layer is a
  ..                  leaf, at least 16 cells, deep). -1 on every process
  ..                  if a check failed (M as it was) or the distribution
  ..                  did (M replaced)
  ..
  .. Without a partition neither is collective: hm_output () writes a mesh
  .. whole on the calling process (under MPI, call it on one), and any
  .. process may call hm_restart ().
  ..
  .. The file, little-endian (the host must be: -1 otherwise):
  ..
  ..   offset  size     what
  ..   0       8        "HMESHMAN"
  ..   8       4        version (1)
  ..   12      4        0x01020304, read as written: the byte order
  ..   16      4        D, the euclidean dimension (1, 2, 3)
  ..   20      4        m, the manifold's (0 ... D)
  ..   24      4        n, the fields
  ..   28      4        1: the points have a box (hm_set_domain ()); a file
  ..                    of 0 is refused
  ..   32      32       N_0 ... N_3, the simplices of each level (u64; 0
  ..                    past m): N_0 the points
  ..   64      24       the box's origin x0, y0, z0 (doubles; 0 past D)
  ..   88      8        its size h0 (a double)
  ..   96      4        codec: 0, none (the field left for compression)
  ..   100     4        0 (reserved)
  ..   104              the fields: n of (u32 level, u32 components, u32
  ..                    size of an element in bytes, u32 real (1 for
  ..                    HmReal values, then the size is 8 or 4), u32 length,
  ..                    the name's bytes, no NUL), then zeros to a multiple
  ..                    of 8: H bytes in all from offset 0
  ..   H                the arrays, one after the other, each from a
  ..                    multiple of 8 (zeros between), in the order above:
  ..                      the points' x, then y, then z: D arrays of N_0
  ..                      doubles
  ..                      level k = 1 ... m: N_k (k + 1) u32, simplex by
  ..                      simplex its points v0 ... vk (indices of the
  ..                      points above), in its orientation
  ..                      field f = 0 ... n - 1, component c = 0 ... : N_l
  ..                      elements, l the field's level
  ..
  .. libhmesh/tools/hmesh.py reads it in Python (the standard library
  .. alone).
  */

  #include "hmesh.h"

  int hm_output (const Hmesh * M, const char * name, const int * fields,
                 int n);
  int hm_restart (Hmesh * M, const char * path);

#endif
