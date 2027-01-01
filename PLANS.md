# Plans left: libhmesh and libb-amr

2027-01-01. Pulled from both READMEs, `libhmesh/doc/remesh.tex`,
`libhmesh/doc/gpu-plan.md` and session notes. Nothing here has a deadline.

## libhmesh

**Main plans**

| Plan | Done | Left |
|---|---|---|
| GPU advection (`doc/gpu-plan.md`) | M0, baseline | M1 kernel on the host, M2 OpenMP target, M3 CUDA, M4 measurements, M5 documents. Stretch: M6 point cache in CUDA, M7 cut cells on the device |
| MPI + OpenMP (`remesh.tex` §10.3) | H0, H1, H2, H6, threaded moves and binning | H3 batch layer, H4 rounds on threads, H5 threads in the partitioned rounds |
| Parallel mesh generation (below) | the one-process generator (`hm_tree_from_function ()`); partitioned remeshing; G0 to G2 (`hm_part_from_function ()`) | G3 to G6 |

- **GPU:** M0 caps the gain from a displacement kernel at 1.12x a step in
  2D and 1.18x in 3D. A larger gain needs M7.
- **OpenMP:** pure MPI still wins on 8 cores (3.37 against 1.83 for 1x8).

**Parallel mesh generation from an implicit function** (agreed
2027-01-01; algorithms in `doc/hmesh.tex`, "The interface from a function,
in parallel"; G0 to G2 built, no code yet for the rest). Today every process evaluates f over
the whole domain at half the finest cell and holds the whole mesh until it
is distributed: at depth 10 in 3D, some 3.5e13 evaluations. Instead, each
process makes its own part:

- **G0, the lattice:** one spacing everywhere, half the finest cell, from
  the depth over all processes. Done 2027-01-01, in
  `hm_tree_from_function ()` too.
- **G1, the points:** each process marches the lattice cubes (squares in
  2D) in its own leaves, and a band around them. Points lie on the cubes'
  edges, as the signs at the corners tell (a table of 256 cases). Blocks
  far from f = 0 are skipped if the caller bounds f's slope. Done
  2027-01-01, `hm_tree_march ()`.
- **G2, the connection:** a point is known by its lattice edge, so two
  processes name and place a shared one alike. Owners by the min rule;
  the owner gives the global id, sent to the neighbours in one exchange.
  Done 2027-01-02, `hm_part_from_function ()`.
- **G3, projection onto f = 0:** Newton steps along grad f, limited to a
  part of a cell; no reference mesh.
- **G4, remeshing:** `hm_remesh ()` with G3 as its projection, the volume
  not kept.
- **G5, c:** cut cells exact; in the others the sign of f at the centre, so
  that no flood fill crosses the processes.
- **G6, warnings:** features too small for the lattice, counted and
  reported. Also facing sheets joined by mistake, possible when they are
  less than sqrt (D) of a lattice cube apart: a simplex whose points have
  opposing gradients of f.

Tests: the same mesh bit for bit on any number of processes, before and
after the remeshing; closed (Euler characteristic); points on f = 0; memory
and time a process against the number of processes.

**Faults to fix**

- Exact key ties (coincident points): splits may never end, and two
  conflicting flips or collapses may both win. The choice of remedy is
  postponed.
- `c` in a cell the interface has left is not assured at a level jump, or
  if the remeshing takes the surface far (nothing bounds it).
- `hm_tree_from_function ()` doesn't scale; `hm_part_from_function ()` does
  not hold the whole mesh, but makes no `c` yet (G5). Neither warns about
  features too small for the grid (G6).
- libb-amr, distributed tree: `ghosts_update_level (s, l)` can leave stale
  values in a leaf's corner ghosts (past a sibling and out of the family),
  for cell scalars too. Such a tree's exchange sends whole parents as
  coarse sources, and `unpack ()` (`tree-mpi.c`) takes their ghosts as
  valid, which that update did not make; they land in the frame siblings
  share. `ghosts_update ()` and `ghosts_update_levels ()` are right.
  `test_reflux.c` leaves those cells out. Multigrid reads them where they
  are a received coarse leaf's face ghosts too (the prolongation at a
  jump): on one of 15 trees in 3D, on 4 and 6 processes, not one process's
  bits, the residual off by 4e-10 of itself; none of 29 in 2D. Remedy,
  tried on a copy: in that update keep only the interior of a parent
  received from the level below. Seen 2027-01, not fixed.
- After a remeshing in 3D, the direction of a few edges depends on the
  number of processes, however the mesh was made; points and triangles do
  not. So the `.hmesh` file differs by those, and a field on edges with a
  sign (a flux) would be read the wrong way there. The marched mesh has one
  rule for it (from the lower key); the remeshing has none.

**Later**

- **Partitioned remeshing:** expose the deferred refresh, refresh by
  changes, more winners a round, load balance by mesh edges.
- **Advection:** cost items A-E.
- **Remeshing:** boundaries, junctions and sharp features.
- **Curvature-based or anisotropic remeshing:** short edges where the
  surface bends, long ones where it is flat (or along the flat direction),
  in place of one length L everywhere. It needs the upper bound on edge
  lengths (hmax) relaxed. Today every edge must be shorter than its cells
  (`-DEULERIAN_LAGRANGIAN`), which these rely on:
  - the checks in `hm_add ()`, `hm_vertex_move ()` and `hm_check ()`;
  - the partitioned mesh: the ghosts held, and the peers near a point
    (boxes under 4 cells wide);
  - `hm_restart ()`, which reads one layer of leaves about its own.
- **Other:** periodic boxes, local re-clipping, `.hmesh` compression,
  quality statistics under MPI.

## libb-amr

**MPI**

- Run on several nodes; libvof under MPI.
- Fewer exchange rounds, and computation overlapping them.
- Partition by edge cut.
- Topology-aware MPI (9 items; measure first).
- A tighter cap on `tree_mpi_refine ()`'s rounds (small).

**Numerics**

- Periodic boundaries.
- `@refine` apart from prolongation: matters for the flood model when `zb`
  is reread from the DEM.
- Solenoidal refinement of face velocities; proper face and vertex boundary
  conditions.
- Cheaper face ghost update and a flux-form smoother (the multigrid
  speed-up, awaiting a decision).

**Speed and memory**

- Compile-time block size (awaiting a go).
- Allocation: hot free list, huge pages, Morton-ordered slabs.
- Level index: cursors, compact nodes.
- Near-linear dependency closure.

**Output:** time and step in `.bamr`, face and vertex scalars, compression,
VTK converter.

## Suggested order

1. Parallel mesh generation, then key ties.
2. Periodic boundaries and `@refine`, which the flood solver is likely to
   need.
3. H3, which GPU remeshing shares; H4 and H5 only if many-core nodes become
   the target.
4. GPU M1 to M5: at most 1.18x a step until M7.

Some lists are out of date: `CLAUDE.md` still has remeshing and MPI as not
done, and libb-amr's "Not done yet" item 7 says libhmesh has no MPI design
and there is no restart.
