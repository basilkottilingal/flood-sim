# Plans left: libhmesh and libb-amr

2027-01-01. Pulled from both READMEs, `libhmesh/doc/remesh.tex`,
`libhmesh/doc/gpu-plan.md` and session notes. Nothing here has a deadline.

## libhmesh

**Main plans**

| Plan | Done | Left |
|---|---|---|
| GPU advection (`doc/gpu-plan.md`) | M0, baseline | M1 kernel on the host, M2 OpenMP target, M3 CUDA, M4 measurements, M5 documents. Stretch: M6 point cache in CUDA, M7 cut cells on the device |
| MPI + OpenMP (`remesh.tex` §10.3) | H0, H1, H2, H6, threaded moves and binning | H3 batch layer, H4 rounds on threads, H5 threads in the partitioned rounds |

- **GPU:** M0 caps the gain from a displacement kernel at 1.12x a step in
  2D and 1.18x in 3D. A larger gain needs M7.
- **OpenMP:** pure MPI still wins on 8 cores (3.37 against 1.83 for 1x8).

**Faults to fix**

- Exact key ties (coincident points): splits may never end, and two
  conflicting flips or collapses may both win. The choice of remedy is
  postponed.
- `manifold_advect ()` can give a wrong `c` in a cell the interface has
  left.
- `hm_tree_from_function ()` on a distributed tree can make different
  meshes on different processes. It also doesn't scale, and doesn't warn
  about features too small for the grid.

**Later**

- **Partitioned remeshing:** expose the deferred refresh, refresh by
  changes, more winners a round, load balance by mesh edges.
- **Advection:** cost items A-E.
- **Remeshing:** boundaries, junctions and sharp features; remeshing after
  `hm_tree_from_function ()`.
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

1. Key ties, then the two `c` and initialisation faults.
2. Periodic boundaries and `@refine`, which the flood solver is likely to
   need.
3. H3, which GPU remeshing shares; H4 and H5 only if many-core nodes become
   the target.
4. GPU M1 to M5: at most 1.18x a step until M7.

Some lists are out of date: `CLAUDE.md` still has remeshing and MPI as not
done, and libb-amr's "Not done yet" item 7 says libhmesh has no MPI design
and there is no restart.
