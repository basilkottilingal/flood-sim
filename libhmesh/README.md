# libhmesh

A simplicial manifold of dimension `m` immersed in `R^D`, `0 <= m <= D <= 3`
(`D` cwrap's `-dimension=`): points, a curve (a river network), a surface, a
volume. A half-edge mesh, generalised to every level of the complex, with
fields on every level stored as a structure of arrays.

A longer description, with figures and the plans to come, is
`doc/hmesh.tex` (`make` in `doc/` for `hmesh.pdf`).

```c
manifold (2);                          /* hmesh: a surface in R^D */
uint32_t a = hm_vertex_add (hmesh, xa), b = ..., c = ...;
uint32_t t = hm_add (hmesh, 2, (uint32_t []) { a, b, c });
int depth = hm_scalar_new (hmesh, 2, "h");     /* on triangles */
int flux  = hm_scalar_new (hmesh, 1, "q");     /* on edges */
hm_foreach (hmesh, 2, s)
  hm_val (hmesh, depth, 0)[s] = ...;
```

## The model

**Levels.** Level `k`, `0 <= k <= m`, holds the k-simplices. Every face of
every simplex is stored once, at its own level, with its own id: a
triangle's three edges are level 1 simplices, so that each level carries
its own scalars and vectors (depths on triangles, fluxes on edges, heights
on points).

**Halves.** A k-simplex `s = (v0 ... vk)`, `k >= 1`, has `k + 1` halves,
`h = (k + 1) s + i`, one for each facet: the facet opposite `vi`. Each half
has

| | |
|---|---|
| `hm_half_vertex ()` | `vi`, the vertex opposite its facet |
| `hm_half_facet ()` | the facet's id, at level `k - 1` |
| `hm_half_sign ()` | the incidence number: +1 if the orientation `s` induces on the facet, `(-1)^i (v0 ... vi ... vk without vi)`, is the facet's own |
| `hm_half_next ()` | `i + 1 mod k + 1`, computed, not stored |
| `hm_half_twin ()` | the next half, of another k-simplex, on the same facet |

So every simplex but a point has a twin and a next:

| k | halves | twin cycles about |
|---|---|---|
| 1 | 2 half-points (edge ends) | a point: the edges at it |
| 2 | 3 half-edges | an edge: the triangles on it |
| 3 | 4 half-faces | a triangle: the tetrahedra on it |

**Twins are cycles.** At level `m`, inside the manifold, a facet has two
halves and twin is the half-edge mesh's twin: `twin (twin (h)) == h`, the
neighbour across, of the opposite sign when the orientation is consistent.
On a boundary the cycle is `h` alone (`hm_half_boundary ()`). Where more than
two meet, as at a confluence of three river branches, the cycle holds them
all, so a junction needs no special case. Below level `m` a cycle holds
every coface, in no particular order: the edges at a point of a surface.

For a triangle the halves are the half-edges of a half-edge mesh: half `i`
goes from `v(i+1)` to `v(i+2)` (`hm_half_origin ()`), and
`twin (next (next (h)))` turns about the origin of `h`.

**Uses.** A (k-1)-simplex keeps one half on it at level `k`, `hm_use ()`,
the entry into its cycle: `hm_use (M, 0, v)` starts the walk through the
edges at the point `v`.

**Signs.** The signs are the boundary operator: `d (v0, v1) = v1 - v0`, and
`d d = 0` at every level (tested). A flux on an edge, added to a triangle
with `hm_half_sign ()`, is a conservative divergence on any orientation of
the edges.

## Storage: fast push and remove anywhere

Per level, a structure of arrays: vertices, twins and facets at
`[(k + 1) s + i]` (the facet's sign in its top bit), one use per simplex
below the top level, the points' coordinates `x[0], x[1], x[2]`, and each
component of each field an array of its own. Ids are 32 bit.

- **Push.** An id from the stack of freed ids, the last freed first (its
  memory is still in cache), else the end of the arrays, which double as
  they fill. A new simplex's field values are zero.
- **Remove, anywhere.** Its bit is cleared and its id pushed on the stack,
  in O(1). Its halves leave their facets' cycles, which costs the length of
  each cycle.
- **Ids are stable** until `hm_compact ()`: twins, facets, uses and any id
  held outside the mesh stay valid through any sequence of additions and
  removals (a flip, a split, a collapse).
- **Iteration.** `hm_foreach (M, k, s)` visits the ids in use, in order,
  skipping holes 64 at a time (a bit per id). `hm_dense ()` says there are
  no holes, so that a plain loop over `0 ... hm_count () - 1` will do (for
  SIMD).
- **Compaction.** `hm_compact (M, remap)` moves every level's simplices down
  to `0 ... n - 1` in the order of their ids, and every reference follows.
  `remap[k]`, if asked for, maps old ids to new, for links held outside the
  mesh (to blocks of the tree, to ranks).

`hm_find (M, k, v)` finds a simplex from its vertices, in any order, with no
hash table: the k-simplices on the facet `v[1] ... v[k]` are its use's
cycle, and the one sought is the one whose half there is opposite `v[0]`.
`hm_add ()` finds or makes each face this way, so a mesh is built from its
top simplices alone.

## API

| | |
|---|---|
| `manifold (dim)`, `manifold_free ()` | the program's manifold, `hmesh`; -1 unless `0 <= dim <= D` |
| `hmesh_new (dim)`, `hmesh_free (M)` | the same, for a mesh of one's own |
| `hm_vertex_add (M, x)` | a point at `x` (D coordinates) |
| `hm_add (M, k, v)` | the k-simplex `v[0] ... v[k]`, its faces found or made, each new face in the orientation its first coface induces; the one already there if any, with its own orientation; `HM_NONE` for a vertex repeated or not in use, or `k > m` |
| `hm_find (M, k, v)` | the k-simplex of vertices `v`, any order, or `HM_NONE` |
| `hm_remove (M, k, s)` | `s` alone; -1 while a (k+1)-simplex has it as a face |
| `hm_remove_closure (M, k, s)` | `s`, and every face of it that nothing else uses, points included |
| `hm_compact (M, remap)` | no holes; `remap` may be `NULL` |
| `hm_field_new (M, k, name, ncomp, esize)` | a field on level `k`: `ncomp` arrays of `esize` byte elements |
| `hm_scalar_new`, `hm_vector_new` | `HmReal` fields of 1 and D components (`HmReal` is double, or float with `-DBAMR_SINGLE`, as libb-amr's `Real`) |
| `hm_field (M, f, c)`, `hm_val (M, f, c)` | component `c`'s array, `void *` or `HmReal *`; it moves when its level grows |
| `hm_x (M, d)` | the points' coordinate `d` |
| `hm_measure`, `hm_volume_signed`, `hm_centroid` | length, area or volume (a Gram determinant, any `k <= D`), signed when `k = m = D`, centroid |
| `hm_check (M)` | every invariant, O(size), for tests |
| `hm_set_domain (M, origin, size)` | the box `[origin, origin + size]^D` (closed) the points must stay in; -1 if a point is outside already |
| `hm_vertex_move (M, v, x)`, `hm_touch (M)` | a checked move; after writing `hm_x ()` directly |
| `hm_compact_order (M, order, remap)` | the compaction, each level in a given order |
| `hm_clip (M, origin, size)`, `hm_tree_clip (M)` | the mesh cut to the box, which then holds |
| `hm_domain_faces (M, k, s)`, `hm_half_on_domain (M, k, h)` | the faces of the box a simplex, or a boundary half's facet, lies on |
| `hm_vof (M, c)` | the volume fraction of every leaf cell in the scalar `c` (`m = D - 1`) |
| `hm_check_function (M, f, lipschitz, &report)` | the features of `f` too small for the lattice: sheets joined, pieces lost (`hmesh-march.h`) |
| `hm_vof_function (M, f, c)` | the same for a mesh made from `f`, partitioned or not, no message; the cells where the two disagree |
| `manifold_advect (M, uf, c, dt, uf_prev, dt_prev)` | the points moved by a face velocity, `c` updated near the interface; no `c` with `HM_NO_VOF` |
| `hm_vof_mark (M)`, `hm_vof_update (M, K, c)`, `hm_vof_mark_free (K)` | `c` updated once after any change of the mesh: marked before, updated after |
| `hm_tree_locate (M, x)`, `hm_tree_cell_size (M, x)` | the leaf at a point, and its cell size |
| `hm_from_function (M, f, lo, size, n)`, `hm_tree_from_function (M, f)` | the interface f = 0 of `f (x, y)` or `f (x, y, z)`; the second collective |
| `hm_set_cell_size`, `hm_edge_fits`, `hm_long_edges` | with `-DEULERIAN_LAGRANGIAN`: edges shorter than the cells |
| `hm_vof_box`, `hm_vof_face`, `hm_vof_inside` | one cell's fraction, one face's, and the side of the closest element |
| `hm_morton_key (x, origin, size)`, `hm_morton_cell (ijk, level)` | a point's Morton key, a node's first key |
| `hm_shape (M, k, s, &q)` | a k-simplex's measure, edges, edge ratio, aspect ratio, radius ratio, smallest and largest angle (`hmesh-quality.h`) |
| `hm_quality (M, &Q)`, `hm_quality_print (fp, &Q)` | min, mean, max and their ids of every measure over the mesh, and a table of them |
| `hm_split_long (M, lmax)`, `hm_collapse_short (M, lmin, lmax)` | every edge above `lmax` split, the longest first; every edge below `lmin` collapsed where allowed, the shortest first; the number made (`hmesh-remesh.h`) |
| `hm_flip_valence (M, sweeps)` | sweeps flipping inside edges of flat convex quads toward valence 6 (4 on a boundary) |
| `hm_smooth (M, lambda, keep)` | one Jacobi pass of tangential smoothing; the points moved |
| `hm_ref_new (S)`, `hm_ref_free (R)`, `hm_ref_closest (R, x, q)`, `hm_project (M, R, keep)` | a reference surface (a copy of `S`'s top simplices, binned), the closest point on it, every point of `M` moved there |
| `hm_smooth_project (M, lambda, R, keep, projected)` | `hm_smooth ()` then `hm_project ()`; partitioned: one colouring for both and one refresh, at the end (`lambda <= 3/4` on a surface, `1/2` on a curve; else the two calls) |
| `hm_remesh (M, L, iterations, volume, counts)` | split, collapse, flip, smooth, project, `iterations` times, then split: every edge within `4L/3`; the edges left above; with `volume`, every step keeping the enclosed volume; partitioned too (collective, the same on any number of processes) |
| `hm_volume_gradient (M, v, g)` | the volume's change for a move of `v`, exactly `g . delta` |
| internal (`hmesh-remesh-impl.h`): `hm_split (M, e, x)`, `hm_collapse (M, e, x, lmax)`, `hm_flip (M, e)`, `hm_collapse_point (M, e, x)` | one edge on one process: split at `x`, collapsed to `x`, flipped (`HM_NONE`: nothing changed; refused on a partitioned mesh); the collapse point that keeps the volume. The loops are made of them; the tests call them alone |
| `hm_part_new (M)`, `hm_part_distribute (P)` | the partitioned mesh: global ids, owners, each process's held set (`hmesh-mpi.h`, `-DEULERIAN_LAGRANGIAN`, `-D_MPI`) |
| `hm_part_advect (P, uf, c, dt, uf_prev, dt_prev)` | a step on the partitioned mesh: owned points moved, positions exchanged, owners, migration, refresh, c |
| `hm_part_tree_changed (P)` | after an adaptation (a refresh) or a repartition (carriers, stars, refresh) |
| `hm_part_owner`, `_owned`, `_gid`, `_local`, `_cofaces`, `_half_cut`, `_box_meets`, `_point_owner` | a held simplex's owner, owned first, global and local ids, cofaces in the whole mesh, cut halves |
| `hm_advect_begin`, `_move`, `_end`, `_status`, `_free` | `manifold_advect ()` in three steps, for chosen points |
| `hm_sort_keys (key, id, n, lo, hi, scratch)` | keys by bits `lo ... hi - 1`, ids along, stable; scratch of `hm_sort_scratch (n)` bytes, nothing allocated |
| `hm_simplex_keys (M, k, pkey, key, id)` | every k-simplex in use with the smallest of its points' keys, the key that orders it along the curve |
| `hm_tree_compact_order (M, order, remap)` | `hm_compact_order ()` with the tree's cache kept up to date (the new ids put in it) |
| `hm_output (M, name, fields, n)` | the mesh and the fields `fields[0 ... n - 1]` to a `.hmesh` file, in Morton order in its box (`hmesh-output.h`); 0 or -1 (no box among the refusals). Collective if `M` has a partition (`hm_part_new ()`): the same bytes on any number of processes |
| `hm_restart (M, path)` | `M` made again from a `.hmesh` file, its fields filled by name; the number filled, or -1 with `M` as it was. Collective if `M` has a partition: each process reads only its runs, found by binary searches |

The library and the program must agree on `D`: a program built with
another dimension does not link (`hmesh_dimension_is_D`).

## Crossing the box (hmesh-clip.c)

A manifold built larger than the domain is cut to it:
`hm_clip (M, origin, size)`, or `hm_tree_clip (M)` for the tree's domain.
Build the mesh with its points anywhere, clip, and the box then holds
(`hm_set_domain ()`). For points that moved out, write them through `hm_x ()`
and clip again.

- **One plane at a time** (Sutherland and Hodgman, on the complex). A point
  within `HM_CLIP_SNAP` (1e-10) of the box's size from the plane is moved
  onto it, so no sliver is made. The others are in or out.
- **One new point an edge.** Each edge that crosses gets one point where it
  crosses. The edge is stored once, so every simplex on it shares the point
  and the cut mesh stays conforming.
- **The part inside of each simplex across the plane**, maximal ones only
  (the top level, and lower ones that are the face of nothing):
  - a segment: its end out moved to the cut;
  - a triangle or quadrangle: the fan from its lowest point;
  - a polyhedron: the cone from its lowest point to the fans of the faces it
    is not on.

  Both sides of a shared face choose by the same global ids, so they agree
  (Dompierre et al.). No point is added inside.
- **What lies out goes**, with the faces nothing uses then.
- **Orientation kept.** Each new simplex has the sign of the determinant of
  its points' barycentric coordinates in the simplex it comes from.
- **Fields.** A new point's HmReal values are interpolated along its edge
  (exact for linear fields). A new maximal simplex takes the values of the
  one it comes from. Other new faces are zero.

**Twin and next on the box.** A half whose facet is on the box is a
boundary half: `twin (h) == h`, and `next` is as ever. `hm_half_on_domain
(M, k, h)` tells it from the manifold's own boundary by the faces of the box
its facet lies on, as a mask: bit `2 d` the lower face along `d`, `2 d + 1`
the upper. `hm_domain_faces (M, k, s)` gives the same for any simplex. The
cut points lie on the faces exactly (the coordinate is the plane's), so
these tests are exact.

Tested (`tests/test_clip.c`), each against what the cut must give exactly:

| case | result |
|---|---|
| a straight curve | its length inside, its two ends on x = 0 and x = 1 |
| a circle crossing every side of the square | four arcs, eight ends on the box, Euler 4 |
| a rotated triangulation covering the square | area 1, boundary all on the box, of length 4 |
| one half out | area 1/4, boundary 1 on the box and 1 off |
| a tilted plane in the cube, cut by its sides and by z = 0, 1 | area 2/3 sqrt (13/4) |
| a rotated cube of tetrahedra covering the cube | volume 1, boundary 6, on all six faces |

Every case also checks the invariants, orientations, Euler characteristic,
`d d = 0`, the twins' signs, and the fields. The suite also covers snapping,
isolated points and a dangling edge, and clipping twice. Two bugs made on
purpose are caught: fans not from the lowest point (the cube's cut faces
stop matching) and no orientation fix.

## From a function: the interface f = 0 (hmesh-implicit.h)

`hm_from_function (M, f, lo, size, n)` adds the interface `f = 0` to M,
sampled on a lattice of n cells a side over the box. The function is
`f (x, y)` in 2D and `f (x, y, z)` in 3D, with `f < 0` inside the phase and
`f > 0` outside. `hm_tree_from_function (M, f)` does the same over the
tree's domain, on a lattice of half its finest cell, then binds the mesh.

```c
double ball (double x, double y, double z)
{ return sqrt (sq (x - 0.5) + sq (y - 0.5) + sq (z - 0.5)) - 0.3; }

Hmesh * M = hmesh_new (2);
hm_tree_from_function (M, ball);   /* then hm_vof (M, c), ... */
```

- **Marching simplices.** Each lattice cell is split along its main diagonal
  the same way everywhere: two triangles in 2D, six Kuhn tetrahedra in 3D.
  Neighbours split shared faces alike, so the interface is conforming, and
  no case is ambiguous (marching squares and marching cubes have ambiguous
  ones).
- **One point per lattice edge** that changes sign (`f <= 0` counts as in),
  shared by every simplex on that edge. It is the root of f along the edge,
  by Illinois regula falsi to round-off. A root exactly at a node is that
  node's point, and the flat simplices it would make are skipped.
- **Orientation.** Normals point toward `f > 0`, out of the phase, as
  `hm_vof ()` expects.
- **Edges shorter than the cells.** An interface edge lies in one lattice
  simplex, so it is at most `sqrt (2) h` in 2D and `sqrt (3) h` in 3D. With
  `h` half the finest cell, the tree version keeps every edge shorter than
  its cell (`-DEULERIAN_LAGRANGIAN`).
- **Where the phase reaches the box**, the interface ends on its faces, as
  after `hm_clip ()`.
- **Limits.** Features smaller than `h` can be missed, with no warning
  yet (see "Next", "The interface from a function under MPI"). f is evaluated
  `(n + 1)^D` times, one layer of nodes at a time.

Tested (`tests/test_implicit.c`, 2D and 3D):

| case | result |
|---|---|
| every point | on f = 0 to 1e-12 |
| circle; two circles; sphere; torus; two spheres | closed, Euler 0, 0, 2, 0, 4 |
| every normal | along grad f |
| enclosed area (circle), volume (sphere) | second order: 2.09, 2.00 |
| a line, a plane through lattice nodes | no flat simplex, length or area exact (1e-13) |
| a water surface reaching the box | every open half on its faces |
| on a refined tree | longest edge 0.55 (2D), 0.86 (3D) of its cell; `hm_vof ()` total equals the enclosed volume to 1e-15 |

Two bugs made on purpose are caught: no orientation fix, and points not
shared between neighbouring simplices.

**Under MPI.** `hm_tree_from_function ()` is collective: every process
makes the same whole mesh, on a replicated tree or a distributed one, its
lattice from the finest level over all of them. Then `hm_part_new ()` and
`hm_part_distribute ()` keep each process's part (global ids from point ids:
right only because the meshes are the same). Tested
(`tests/test_part_implicit.c`, 2D and 3D, 1-4 processes): a tree fine in one
corner, the last process holding level 2 at most, the finest 5 (2D) or 3
(3D): the mesh of the whole tree on each, bit for bit, every simplex owned
once. With the depth held in place of the finest, as before, the test fails:
648 segments in place of 5174. It does not scale yet: see "Next", "The
interface from a function under MPI".

## The pieces in a cube (hmesh-cubes.h)

`hm_cube_table (&T)` fills the table of marching cubes (squares in 2D): for
each case of a cube's corners, in or out of the phase, the triangles that
join the points on its edges. `hm_tree_march ()` (next section) uses it;
`hm_from_function ()` still marches Kuhn simplices.

| | 2D | 3D |
|---|---|---|
| cases | 16 | 256 |
| pieces, all cases; the most in one | 16; 2 | 820; 5 |
| thin (an ambiguous face, or two loops) | 2 | 128 |

Two rules make neighbouring cubes fit: on an ambiguous face the in corners
are kept apart, and no diagonal lies on a face of the cube. The algorithm is
in `doc/hmesh.tex`, "The pieces in a cube".

Tested (`tests/test_cubes.c`, 2D and 3D, double and float):

| case | result |
|---|---|
| every case, from its signs alone | the right points, each side of a face right, no diagonal on a face, normals out |
| random signs, every case met | 19368 segments, 25220 triangles: closed, `hm_check ()`, one fan round every point |
| circle, sphere (radius 0.3, 40 cubes a side) | Euler 0, 2; area 0.9985, volume 0.9958 of the exact, second order |

The sphere has 2714 points, where the Kuhn simplices give 8134. Bugs made on
purpose are caught: a plain fan, normals reversed, the in corners joined on
half of the faces (3D) or on the square (2D), thin cases not marked.

## From a function, each process its part (hmesh-march.h)

`hm_tree_march (M, f, lipschitz, &key)` marches the cubes of this process's
leaves and a band around them, on the one lattice of all the processes, and
makes the interface there in `M` (empty before). Collective.
`hm_part_from_function (M, f, lipschitz)` calls it and makes the partition
(`hmesh-mpi.h`) of what it made, with `-DEULERIAN_LAGRANGIAN`:

```c
Hmesh * M = hmesh_new (D - 1);
HmPart * P = hm_part_from_function (M, f, 1.);   /* f a distance */
if (!P) ...                                      /* NULL on every process */
hm_part_advect (P, uf, HM_NO_VOF, dt, uf, 0.);
```

- **Shared points.** A point is named by its lattice edge, `key[v]`, and its
  position comes from f on that edge alone: processes that both make it have
  the same key and the same bits.
- **The band**: the cubes within `h + eta` of an own leaf (`h` the cell of
  the leaf the cube is in, `eta` the lattice's). It holds all that
  `hm_part_distribute ()` would keep here, with every coface.
- **Skipping.** `lipschitz` bounds the slope of f (1 for a distance): blocks
  too far from f = 0 are skipped after one evaluation. With 0 every cube is
  marched. A bound seen to be too small is refused, on every process; that it
  is not seen to be proves nothing.
- **Global ids.** The keys serve as ids while `hm_part_distribute ()` finds
  the owners and the held sets; then each owner numbers its points and sends
  the numbers by key, in one exchange.
- **Back onto f = 0** (G3): `hm_project_function (M, f, keep, &off)` puts
  the points a remeshing moved off the surface back on it, from f alone, no
  reference mesh: a search along grad f for a change of sign, then the root.
  At most a quarter of the finest cell an axis. Points on the box's faces
  slide along them. Returns the points moved; `off` counts those left off f
  = 0 (beyond reach, in a crease, the move refused). f is called on OpenMP
  threads, 7 to 11 times a point: no static state in it. Partitioned or
  not.
- **Remeshed** (G4): `hm_remesh_function (M, L, iterations, f, &counts)` is
  `hm_remesh ()`'s loop with that projection, and once more after the last
  splits. For a marched mesh L = 1.4 eta (0.7 of the finest cell) and three
  iterations. Returns the edges left above 4L/3; `counts.off`, the points
  left off f = 0.
- **Collapses at the walls** (G4b), in `hm_remesh ()` and every collapse: an
  inner point merges onto a wall's, which stays in its place; two points of
  a wall along it, to their midpoint or to the corner; an edge across the
  surface is refused. With the volume kept the point slides along its wall.
  A closed surface off the walls is remeshed bit for bit as before.
  `hm_remesh ()` projects no wall point, so a curved contact line loses the
  edge's sagitta at each merge; `hm_remesh_function ()` puts them back.
- **Volume fractions** (G5): `hm_vof_function (M, f, c)` (`hmesh-vof.h`),
  before the first step: the exact fraction in the cut cells, the sign of f
  at the centre in the others. Each process fills its own cells and sends
  nothing. Returns the cells of this process where the mesh just beyond a
  face contradicts f; 0 is no proof that the mesh is right. Then
  `hm_vof_mark ()` and `hm_vof_update ()` keep c.
- **Limits.** n below 2^20 cubes a side in 3D (depth 14 with blocks of 16).
  Features thinner than `eta` may be missed, and two facing sheets less
  than `sqrt (D) eta` apart (3D: 0.87 of the finest cell) may be joined: the
  mesh is still closed and passes `hm_check ()`, but its shape is wrong.
  Seen for flat films up to 1.3 `eta` thick, for gaps between two phases
  up to 0.9 `eta` (`doc/hmesh.tex`, "What the lattice misses"). The
  cure is a finer grid there.
- **The check** (G6): `hm_check_function (M, f, lipschitz, &report)`, after
  the march, looks for both: `stitched`, the simplices with opposed slopes of
  f at two points; `missed`, the lattice's cubes where f changes sign between
  the nodes and no simplex is near (-1, not looked at, with no bound on f's
  slope). Each with its first place, the same on any number of processes. It
  changes nothing and prints nothing. None is stitched on a smooth surface
  whose radius, and half its distance to the next sheet, is above 1.23 `eta`
  (2D: `eta`); each missed one is a true loss. What it cannot tell:
  - **nothing found is no proof.** A drop or a hole below 0.44 `eta` in
    radius (2D: 0.36) can be lost with no warning: of drops of 0.3 `eta`, 5
    in 24 were, of 0.1 `eta`, 23 in 24;
  - **a sharp edge is counted.** An edge of the phase sharper than a right
    angle is reported as stitched, even if it is wanted;
  - **with no bound on f's slope** (`lipschitz` 0) lost pieces are not looked
    for: `missed` is -1, and the return value counts the stitched only.

Tested (`tests/test_part_implicit.c`, 2D and 3D, 1-4 processes, leaves of
levels 1 to 5 in 2D, 1 to 3 in 3D):

| case | result |
|---|---|
| a ball, a wave, a plane, a drop on the whole tree | every cube of the lattice tried one by one: the same pieces; Euler characteristic |
| each process's part | the cubes of the definition, tried one by one: the same pieces, the same bits |
| what `hm_part_distribute ()` keeps of the whole mesh | all there, with all its cofaces |
| with the bound | the same mesh |
| planes through the nodes | no two points alike |
| a bound too small, a mesh not empty, a tree not partitioned | refused on every process |
| `hm_part_from_function ()` against the whole mesh on every process, distributed | the same held simplices, orientations, owners, cofaces |
| global ids | each point one everywhere, each id one point |
| the `.hmesh` file, as made | the same bytes on 1-4 processes |
| the ball after a step, splits and a remeshing | the same as the other way, and as one process's but for the directions of some edges (3D) |
| a drop most processes never see | empty parts, no error |

| evaluations of f, one process | no bound | with it |
|---|---|---|
| circle, n = 1024: 1636 segments | 1193591 | 23470 |
| sphere, n = 256: 98792 triangles | 20413340 | 747410 |

Bugs made on purpose are caught: a band without `eta`, no band, own leaves
about a halo leaf missed, points not kept off the nodes, edge directions by
the order of marching, a skip twice too eager, the bound not checked; ids
not sent far enough, a peer left out, the counter or the id map not set.

`hm_project_function ()` (`tests/test_onto.c`, 2D and 3D, 1-4 processes, and
OpenMP threads): a marched interface collapsed, split and smoothed, then put
back.

| case | result |
|---|---|
| a ball (f a distance, its square's, its cube), two balls joined, a wave reaching the walls | every point on f = 0, by the test's own gradient; no triangle against the slope; again: nothing moves |
| a plane through the nodes and along edges of the box | the same, but the last point of each wall (2 in 2D, 258 of 65952 in 3D), counted in `off` |
| points on the walls | still on them |
| on 1-4 processes, 1-4 threads; partitioned or not | the same bits |
| 3000 loose points, half by a box's edges | none left off (190 in 2D, 251 in 3D with one line of search) |
| a surface 0.3 eta away; 1 eta away | every point reaches it; none moves, all counted |

Nine bugs made on purpose are caught: no limit, walls not held or skipped,
the slope's sign, no root found, one line only, f called outside the box,
no test for a point there already, one step taken for the root.

`hm_remesh_function ()` (`tests/test_onto.c` too), L = 1.4 eta, three
iterations, 3D, one process's mesh:

| interface | edges marched | after | smallest angle (degrees), no point on a wall | short edges there |
|---|---|---|---|---|
| a ball | 22242 | 11541 | 0.1, then 27.6 | 63 |
| a ball, a level finer | 89010 | 46026 | 0.0, then 21.6 | 441 |
| two balls joined | 17142 | 8826 | 0.1, then 29.4 | 44 |
| a wave reaching the walls | 18823 | 11776 | 0.4, then 31.9 | 27 |
| a small drop | 2316 | 1155 | 0.1, then 32.0 | 5 |

| case | result |
|---|---|
| all of these, 2D and 3D | points on f = 0 or counted in `off`; no triangle against the slope; the same Euler characteristic; no edge above 4L/3 but those returned |
| the ball's volume, eta and eta / 2 | the error 3.98 times smaller (2D and 3D) |
| on 1-4 processes | the same points and triangles, bit for bit |
| no iteration, L = 0.5 eta: the last splits alone | their midpoints on f = 0, on the walls too |
| `hm_remesh ()` before and after it shares the loop | the same bits, with the volume kept or not, partitioned or not |

`hm_vof_function ()` (`tests/test_part_implicit.c`, 1-4 processes):

| case | result |
|---|---|
| a ball, a wave to the walls, a drop, marched, against `hm_vof ()` of the whole mesh | equal to 1e-13 |
| remeshed; then a step, `c` updated | f's sign in every cell not cut; equal to `hm_vof ()` to 1e-13 |
| all in the phase; all out of it | 1; 0 (`hm_vof ()` leaves both at 0) |
| on 1-4 processes | the same cells of 0 and 1, the same count, the volume to 1e-13 |
| the ball's function with its sign turned | the cells counted one by one by every element: 34 (2D), 608 (3D) |

Seven bugs made on purpose are caught (the sign turned, a cell only touched
taken for cut, a leaf left out, the axis not turned, no neighbour in another
leaf (3D), no count, boxes of a whole cell: the count then depends on the
partition); f at a corner of the cell instead of its centre changes nothing,
as a cell not cut has one phase.

`hm_check_function ()` (`tests/test_part_implicit.c`, 1-4 processes):

| case | result |
|---|---|
| a ball, a wave, a film 2 `eta` thick, marched and remeshed | nothing found |
| a film 0.3 `eta` thick: the triangles with points on both its sheets | 515 (2D), 10175 (3D), all counted |
| a film 0.1 `eta` thick: every cube of the lattice tried, no bound used | 405 missed (2D), 693 (3D), the same |
| 16 drops and holes, radius 0.45 `eta` | 5 lost (2D), 10 (3D), all reported, at their place; the others' stitched pieces as by the exact normals |
| 1-4 processes; the whole mesh or a partitioned one | the same counts and places |
| a bound that f contradicts; M not bound | refused on every process |

Eleven bugs made on purpose are caught (cubes beside the surface counted, too
few neighbours looked at, cubes skipped too soon, middles left out, two wrong
limits on the cosine, a pair of points left out (3D), a simplex or a cube
counted by several processes, twice over on a tree not partitioned, the
first place mixed from two).

Collapses at the walls (`tests/test_remesh.c`, one process, 2D and 3D;
`tests/test_onto.c`, 1-4 processes), a wave that reaches the walls, 3D,
`hm_remesh ()`, three iterations:

| | marched | without the rule | with it | with it, volume kept |
|---|---|---|---|---|
| smallest angle (degrees) | 0.4 | 0.9 | 28.2 | 28.2 |
| points on walls | 320 | 320 | 240 | 241 |
| edges below 2L/3 | | 166 | 46 | 43 |
| the volume, by another integral | | 5.8e-7 off | 5.7e-7 off | 6.9e-17 off |

| case | result |
|---|---|
| onto a wall, onto a corner, along a wall | the point where it should be, exactly |
| across, from wall to wall, a surface's own open edge, a triangle alone, a point off the wall | refused, the mesh unchanged |
| a curve by its ends | the same, down to one segment |
| a surface or a curve that only touches a wall | its points merge at the midpoint, as anywhere inside |
| the volume point, steep by the wall | refused beyond half the edge |
| on 1-4 processes, the held sets checked each round | the same points and triangles, bit for bit |
| closed surfaces | the same bits as before the rule, 1 and 3 processes |

Eight bugs made on purpose are caught (the midpoint instead of the wall's
point, on a partition too; an edge across; an open edge; a point off the
wall; no slide along the wall; a slide too far; a point that touches a
wall taken for one of its contact line); three more change nothing,
as a second test refuses the same collapse.

Seven bugs made on purpose in `hm_remesh_function ()` are caught: no last
projection (on a partition
only, too), the walls skipped, `off` or the shares not set, collapses at half
the length, a mesh not in the tree accepted.

## Edges shorter than the cells (-DEULERIAN_LAGRANGIAN)

A computation that couples the manifold with the grid needs every edge
shorter than the cells it lies in. Then a simplex touches only the cell its
centroid is in and the cells next to it.

Build with `-DEULERIAN_LAGRANGIAN`, the library and the program alike: they
do not link otherwise, as the flag changes `Hmesh`. With a cell size given
(`hm_set_cell_size ()`, or the tree's leaf cell at a point, set by
`hm_tree_bind ()` and `hm_tree_clip ()`), an edge from a to b fits if
`|b - a| < HM_EDGE_FACTOR min (cell (a), cell (b))`. `HM_EDGE_FACTOR` is 1
unless defined.

| | with the flag and a cell size |
|---|---|
| `hm_add ()` | refuses a simplex with an edge that does not fit, before it makes anything |
| `hm_vertex_move ()` | refuses a move that stretches an edge at the point |
| `hm_check ()` | fails on an edge that does not fit |
| `hm_long_edges ()` | counts them: after a refinement shrinks the cells, or a clip |
| `hm_clip ()` | makes every piece whatever its edges (count them after) |

Tested (`test_tree.c` with the flag, 1D-3D):
- 0.6 of a cell fits and 1.2 does not;
- a triangle with one long edge is refused, with nothing made;
- an edge across a level jump, 1.5 of the fine cell, is refused;
- a move to 1.2 of a cell is refused and the point stays;
- a refinement leaves edges too long, which `hm_long_edges ()` counts and
  `hm_check ()` reports;
- a clip keeps its long piece.

Removing the check from `hm_add ()` is caught.

## Volume fractions (hmesh-vof.h)

`hm_vof (M, c)` fills a libb-amr scalar with the fraction of each leaf cell
inside the region the manifold bounds. This is Front2VOF (J. Pan et al.,
Exact computation of the color function for triangular element
interfaces, Int. J. Numer. Meth. Fluids 98, 1181-1194, 2026), written once
for a curve in 2D and a surface in 3D. It means something only for
`m = D - 1`, so it returns -1 otherwise.

**Conventions.** The normals point out of the phase:
- 2D: an edge `(v0, v1)` has the normal `(t_y, -t_x)`, so the curve runs
  counterclockwise about the phase;
- 3D: a triangle has the normal `(v1 - v0) x (v2 - v0)`, so its points run
  counterclockwise seen from outside.

For the other phase, take `1 - c`. The manifold must close the phase: a
closed curve or surface, or one cut to the domain by `hm_clip ()`, in which
case the phase may lie along the domain's boundary, as water does along the
bottom.

**One cell** (`hm_vof_box`). By the divergence theorem with
`F = (x - lo_x) e_x`, the volume is the sum over the pieces of `A_x (c_x - lo_x)`,
plus `h` times the area on the face `x = lo_x + h`. That area is the same
identity one dimension down (from the traces on the face), and then a length
on one edge (from the crossings on it).

- **Clipping** (the paper's Algorithms 1 and 2). Each element is clipped to
  the box axis by axis. A point within `HM_VOF_EPS` (1e-12 of the cell) of a
  face is moved onto it and flagged, so the tests "on a face" are on bits.
- **Double counting.** Pieces lying on a face, traces on an edge of the
  face, and crossings at a corner are each left out.
- **What the pieces cannot tell.** On an edge, the state of its corner is
  exact: it is the side the last crossing that does not cancel leaves.
  Above that, a face or edge that no piece reached is wholly in the phase or
  out of it (the paper's `F_v`), and the sum of the pieces' normals along the
  axis tells which: negative, in; positive, out; zero (a drop or a bubble),
  the sign of the volume's sum. Compared with the sizes summed, so a cut
  corner of any width is right (`doc/hmesh.tex`, "The face no element
  reaches").
- **Unknown cells.** A cell with no piece strictly inside is "unknown":
  its fraction is 0 or 1.

**On the tree.**
1. Each element goes to the leaves its bounding box meets. The box is halved
   until each part's corners fall in one leaf, located by binary search on
   the leaves' Morton keys.
2. Within a leaf, each element goes to the cells its box meets.
3. Each cell with elements gets `hm_vof_box ()`.
4. An unknown cell takes the state of a face it shares with a cut cell. That
   face is crossed by no element, so its exact measure (`hm_vof_face ()`) is
   0 or 1. At a level jump, only the unknown cell's part of the face is
   measured. If no element reaches the face, the sums of the normals over
   the cut cell tell its state, as for `F_v` above.
5. The state then spreads from cell to cell, across leaves and levels, by a
   breadth-first walk.

Steps 4 and 5 replace the paper's Algorithm 4 (the side of the closest
element) on the grid, and need no search for the closest element. That
algorithm is kept as `hm_vof_inside ()`, using the closest point rather than
the centroid, for the face only if those sums are 0. Until 2027-01-02 it was
used as soon as no element reached the face: at a sharp tip several elements
are equally close, and the one chosen could give the wrong side, which then
spread over the grid. Cells that no cut cell reaches are set to 0
and counted in the return value.

Tested (`tests/test_vof.c`, 2D and 3D, double and float):

| case | checked against | error, double |
|---|---|---|
| one cell cut by a large element in the plane `m . x = alpha` (the paper's 3.1): `m` along one, two or three axes, both normals, `alpha` from 0 to 1 and through the corners | the fraction under a plane, exactly | 6e-16 |
| a slab between two parallel elements (3.2) | the difference of two | 6e-16 |
| one corner cut off at widths 0.1 to 1e-10, every corner, both normals; a drop and a bubble of these sizes inside | the simplex's volume, or 1 less it | 1.1e-16 |
| 2D: a 97-gon, the same reversed, a seven-armed star, a water line cut to the domain, on a tree refined over half the domain | the region's polygon clipped to each cell | 2e-13 a cell, totals 2e-16 |
| 3D: a tilted plane with triangles larger than the cells, cut to the domain | the plane formula in each cell | 7e-15 a cell |
| 3D: an octahedron | its tetrahedra cut to each cell by `hm_clip ()` | 5e-15 a cell |
| 3D: a sphere of 2208 triangles | its volume by the divergence theorem | 2e-16 total |
| 400 slivers (a triangle, a tetrahedron) a cell or two long, from scratch | their area or volume; no full cell away from them | none wrong; before: 2 in 2D, 256 in 3D |
| the same after a move (`hm_vof_mark ()`, `hm_vof_update ()`) | the same | none wrong; before: 1 in 3D |
| no manifold | every cell left at 0 and counted | |

Bugs made on purpose, all caught: no `F_v` wrap, the corner rule of an edge
inverted, no spreading into full and empty cells; the normals' sign
inverted, no volume's sign where they cancel (the bubbles), and a fixed
1e-13 for the wrap, as until 2027-01-01: a full cell with a corner thinner
than 1e-4 (3D) cut off got 0, and `manifold_advect ()` kept it.

## Advection (manifold_advect, hmesh-vof.h)

```c
hm_tree_from_function (M, f);          /* or any mesh bound to the tree */
hm_vof (M, c);                         /* once, to initialize c */
...
int r = manifold_advect (M, uf, c, dt, uf_prev, dt_prev);
```

The points are moved by the face velocity `uf`, and `c` is brought up to
date from its old values. The return value is -1 if the step was refused
(nothing changed), -2 if it cannot run, and otherwise the number of edges
now longer than their cells, to remesh before the next step.

**The velocity at a point.**
- Each component is read from its faces: linear along its own axis, between
  the cell centres along the others. This is multilinear, and exact for a
  linear field.
- It is read in the block of the point's leaf, ghosts updated first.
- The leaf comes from the point cache: the radix-sorted points walked
  together with the Morton-ordered leaves, with no search.
- The block comes from the leaf's node, and the cell by `block_at ()`, with
  no lookup in the level index (`memindex.h`, `nano-vdb.h`).

**Time integration.**
- First order (`dt_prev <= 0`): `x += dt u (x)`.
- Second order: the midpoint rule, with the velocity extrapolated to
  `t + dt/2`: `u' = (1 + dt/(2 dt_prev)) u - dt/(2 dt_prev) u_prev`, then
  `x' = x + dt/2 u' (x)` and `x += dt u' (x')`.
- Adams-Bashforth from the two fields would read `u_prev` where the point is
  now, not where it was. For a steady flow that is `u` again, which is first
  order.
- The midpoint's velocity is read in the point's own leaf, its ghost cells
  if the midpoint is outside it (a quarter of a cell at most): local under
  MPI, where a finer neighbour of another process is not held.

**Points on the box** move along it. A point that would leave the box stops
on it.

**CFL.** The step is refused if a point would move `HM_ADVECT_CFL` (0.5) or
more of the cell it leaves or of the one it enters. Then the interface never
crosses a cell in one step, and `c` changes only near it:

| cells | new c |
|---|---|
| cut after the move | exact (F2V) |
| cut before and not now | the state of a face shared with a cut cell (0 or 1: no element crosses it), by the elements that meet it or come within a quarter of a cell; where none tells, the phase its centre had before |
| every other cell | neither read nor written |

The face check makes the update right however the interface left a cell,
including from both sides at once (a thread widening, a film). So does the
centre: an interface that passed it and moved less than half a cell is still
in the cell.

**Without `c`.** `HM_NO_VOF` in the place of `c` skips all of it: nothing is
binned to the cells, no fraction computed.

**Once a step, after the remeshing too.** `hm_remesh ()` moves the surface a
little and knows no `c`. Mark before, update after both:

```c
HmVofMark * K = hm_vof_mark (M);       /* c right for the mesh as it is */
manifold_advect (M, uf, HM_NO_VOF, dt, uf_prev, dt_prev);
hm_remesh (M, L, 1, 0, NULL);
hm_vof_update (M, K, c);               /* c right again; K freed */
```

- The mark holds the phase of the centre of each cell the interface cuts, in
  a list, not a scalar. It is made afresh each step.
- The update returns -1, `c` not written, if the tree changed in between:
  adapt or repartition before the mark or after the update.
- The move and the remeshing together must keep the surface within half a
  cell. The CFL check bounds the move alone; take 0.4 of a cell or less, to
  leave the remeshing 0.1. Nothing checks the remeshing.
- The same on a partitioned mesh, with `hm_part_advect ()`: no message added.
- The algorithms and the proof: `doc/hmesh.tex`, 9.4.

The cost is the interface's, not the grid's. `c` is written in place and its
ghosts marked stale. If the tree adapted in between, `c` must have been
prolonged with bulk cells kept at exactly 0 or 1.

Tested (`tests/test_advect.c`, 2D and 3D, double and float):

| case | result |
|---|---|
| one step of a translation, rotation and stretch | every point moved by `dt u (x)`, to 1e-16; c equal to `hm_vof ()` of the moved mesh |
| 40 steps (6 in 3D) on a tree with level jumps | c equal to `hm_vof ()` after every step |
| steady rotation, a quarter turn in 48 and 96 steps | order 1.01 first order, 2.00 second order |
| a rotation speeding up (1 + t) | 1.01, 2.00 |
| a thread in one cell column (c = 0.4), widened by 0.35 of a cell on both sides | the column 1, from its neighbours' faces |
| a translation along the walls | the points on y = 0, 1 stay on them |
| 0.6 of a cell in one step | refused: no point moved, c unchanged |
| a far cell set to 0.25 | still 0.25: neither read nor written |
| stretched until edges outgrow their cells | the count returned is the count |
| simplices of 1e-4 to 1 times 1.5 cells, each alone, the phase it or the rest, and a ball: marked, then the mesh taken out of the box | each of the 8870 cells cut gets the phase its centre had, by the winding number of the mesh |
| a ball of 0.3 of a cell grown past its cell, and a hole | 1 and 0 (c was 0.28 and 0.72 in 2D), c equal to `hm_vof ()` |
| `HM_NO_VOF` | the same points bit for bit, c not written |
| the tree changed between mark and update | refused, c not written |
| `tests/test_vof_step.c`: mark, move, remesh, update, 40 steps (8 in 3D) | c equal to `hm_vof ()` after every step; to 3e-16 of one process's on 2, 3, 4, a repartition halfway |

Bugs made on purpose, all caught:
- no face check, rounding only: the thread's column comes out 0;
- the cells the interface left not updated: c is off by 0.03 after one step;
- the face interpolation shifted by half a cell: the points are off by
  4e-5;
- the centre's phase inverted, its sub-boxes not mirrored, or the old c
  rounded in its place: the centres' test;
- no check that the tree is the mark's.

## In the tree (hmesh-tree.h)

The manifold inside libb-amr's tree, after `hm_tree_clip ()` if it
crossed the domain's boundary.

- **The box.** `hm_tree_bind (M)` takes the tree's domain from
  `tree_get_origin ()` and `tree_get_size ()` (libb-amr unchanged), and from
  then on a point outside it is refused, by `hm_vertex_add ()` and
  `hm_vertex_move ()`; `hm_check ()` finds one written outside through
  `hm_x ()`. If the domain moves (`tree_shift_resize ()`), the next cache
  binds again, and fails if that leaves a point outside.
- **The keys.** 64 bit Morton keys, x in the lowest bit as in
  `index_child ()`, so that sorted keys run along `tree_caches ()->leaves`.
  52 bits an axis in 1D, 32 in 2D, 21 in 3D (`hmesh-morton.h`). The tree
  must not be deeper than the keys can tell its cells apart:
  `tree_get_depth_max () + log2 (block_m) <= bits`, so 17 with blocks of 16
  in 3D, checked by `hm_tree_bind ()` and the cache.
- **The cache.** `hm_tree_cache (M)` gives the points sorted along the curve
  (`order[]`, `key[]`), each point's leaf (`leaf_of[]`, an index into
  `tree_caches ()->leaves`, so its block and its `pid`), each leaf's range of
  points (`start[]`, `stop[]`, `hm_foreach_leaf_point ()`), the points in no
  leaf, and the duplicates (two points closer than `size / 2^bits` on every
  axis). One walk along the leaves and the sorted points together; no point
  located by descending the tree. It is made again only when
  `tree_generation` or the mesh's generation (points added, removed, moved,
  renumbered) changed.
- **The sort.** To the tree's finest cells only (`D (depth_max + log2 m)`
  bits, 11 a radix pass), as that is all the leaves and cells need. It
  starts from the last order: nothing to do if no point changed its cell,
  insertion if a few did, else radix. It allocates nothing: the cache
  keeps the scratch (`hm_sort_scratch (n)` bytes) and grows it with the
  points.
- **The imaginary tree** with at most one point a leaf is the sorted keys:
  the smallest cell about a point holding no other is set by the longest
  common prefix of its key with its neighbours'. Nothing more is stored.
- **Memory order.** `hm_compact_morton (M, remap)` renumbers every level
  along the curve (points by their whole keys, a k-simplex by the
  smallest of its points' keys, `hm_simplex_keys ()`), so that a leaf's
  points are the ids `start[q] ... stop[q] - 1` and their fields are read
  in memory order. `hm_tree_compact_order (M, order, remap)` compacts in
  any order and keeps the cache: if it was up to date, the new ids are
  put in it (`order[]`, `leaf_of[]`; keys and ranges stay), and the next
  `hm_tree_cache ()` sorts nothing.

The cache's cost, 2^20 points in about as many cells (a uniform tree,
blocks of 16), -O2, a loaded laptop, ns a point:

| | 1D | 2D | 3D |
|---|---|---|---|
| from nothing | 52 | 64 | 70 |
| after every point moved 1e-5, ids in no order | 46 | 59 | 52 |
| after `hm_compact_morton ()`, nothing moved | 27 | 42 | 47 |
| after `hm_compact_morton ()`, every point moved | 43 | 54 | 67 |

For comparison, a step of libvof's advection is 30-60 ns a cell (2D), and
a curve or surface in the domain has far fewer points than the grid has
cells: rebuilding the cache at every step is cheap. Most of its time is
memory traffic, not the sort itself: computing the keys (about 10 ns a
point), the radix passes (about 4 ns a point each, 2 to 6 of them), and
the walk.

### On the GPU: set aside

An OpenMP offload of the sort and of the whole cache (`-DHM_GPU`: the
coordinates and the order kept on the device, the keys, the sort and the
leaves' ranges made there, the host below a number of points) is on the
branch `worktree-hmesh-gpu`, tested bit for bit against the host. It is
not in main: on an RTX A3000 Laptop GPU its radix ran at about 5% of the
device's bandwidth (a thread a chunk of 256 keys: too few threads, each
waiting on memory), the cache was 1.3 to 1.6 times one host thread at
2^20 points and slower below 3.5e5, and while the advection and the
volume fractions run on the host, the copies alone (about 4.6 ns a point
a step) cost about what a threaded host cache would. The topology changes
to come (remeshing, MPI partitions) are host work. The branch's README and
commit messages keep the design, the tests and the measurements.

## The partitioned mesh (hmesh-mpi.h)

Each process holds the simplices near its part of libb-amr's distributed
tree. The design is in `doc/hmesh.tex`, "Partitioned hmesh: design"; three
of its stages are done.

- **Identity and owners (stage 1).** Every point has a global id, `(r0 <<
  44) | counter`. A point's owner is the owner of its leaf, from libb-amr's
  partition by the key of the deepest node at the point (no libb-amr
  change); a simplex's owner is the smallest of its points' (the min
  rule).
- **Held sets (stage 1).** Process r holds the closure of the simplices it
  owns and of those whose box, grown by half the largest cell at their
  points, meets one of its leaves. The box test reads the owners of the
  box's 2^D corners in the partition's keys (below, "box tests by
  corners"), and the refresh tests the maximal simplices only (the tops
  and any simplex with no coface, as a lone point), their closure giving
  the rest. Each simplex below the
  top keeps its coface count in the whole mesh, so halves cut by the
  partition are known (`hm_part_half_cut ()`). Storage owned first, each
  level along the curve: a simplex goes with its lowest point. libb-amr
  gives each process a range of keys, so that point is in a leaf of the
  simplex's owner, and the owned simplices are one run along the curve.
  Every step, a counting sort: a point's rank is its place in the tree's
  cache (sorted to the finest cells), a simplex goes to the bucket of its
  point of lowest rank, and the buckets are taken from the owned points'
  run (ranks `[a, b)`), then below it, then above: owned ids, then the
  ghosts below and above, in one scatter, no keys. Two passes over each
  level and one over the points; by keys (`hm_simplex_keys ()`, a radix
  sort) only if the cache cannot be made.
- **A step (stage 2),** `hm_part_advect ()`: each process moves the points
  it owns (`hm_advect_begin ()` with a mask; the CFL refusal reduced over
  the processes), sends the new positions, exact, to the peers whose
  leaves touch the old leaf, recomputes owners, sends fields to new owners,
  then refreshes: each owner sends each simplex to the peers that must
  hold it, as global ids in its orientation, with fields and coface
  counts; receivers add level by level (faces first, edges not checked:
  the move stretches them) and drop what they neither own nor were sent.
  Then c, written in the process's own leaves only. The midpoint's
  velocity (second order) is read in the point's own leaf, its ghosts
  if outside: a finer neighbour of another process is not here (libb-amr
  sends its parent), and so it is done on one process too.
- **The tree changed (stage 3),** `hm_part_tree_changed ()`: an adaptation
  keeps the partition's keys, so one refresh; a repartition changes them:
  owners from the new keys, each simplex sent with its closure by the old
  owner of its carrier to its new owner, each maximal simplex to the peers
  its box reaches, then the refresh. R2's pairs come from the old and new
  first keys with no message: a process sends only to the ranks whose new
  key interval meets its old one and receives only from those whose old
  interval meets its new one (two runs of ranks, by binary search; at
  most 2P - 1 pairs in all), sizes first, then the bytes
  (`exchange_pairs ()`; doc, proposition "R2's pairs from the keys").
  `MPI_Alltoall` only if no partition was kept at the last refresh.
- **Messages** go point to point between peers (libb-amr's plan), sizes
  first, as byte buffers: one entry format for every simplex (level,
  global ids, a point's position, the coface count, the fields).

Tested (`tests/test_part.c`, 2D circle of 2168 edges and 3D sphere of
177552 triangles, 1 to 4 processes forked by libb-amr's
`tests/mpi-fork`, ASan and UBSan):

| case | against | result |
|---|---|---|
| point owners | the leaf box holding each point, every process's boxes gathered | equal |
| held sets, level by level | brute force: box tests on the gathered leaf boxes, then the closure; compared as global-id tuples | equal on 1-4 processes |
| owners, owned first, coface counts, the id map, cut halves, every held point in a leaf here | the whole mesh | equal |
| each simplex's point of smallest key in its owner's leaves; owned ids, then the ghosts', along the curve | the gathered leaf boxes; keys made again | yes, after distribute, each tree change, the steps |
| every simplex owned once over the processes | | yes |
| 24 steps (2D), 4 (3D), second order, a rotation (3D: a shear and a vertical part, to cross the first cut) | one process's run (a reference file): positions bit for bit, owned simplices, c | equal; c to 1e-13 |
| held sets after the steps | brute force again | equal; 25 to 1060 points changed hands |
| families merged under the mesh, then a repartition (the keys checked changed), halfway through the steps | brute force on the whole mesh gathered from its owners; the steps after them against one process's | equal; positions bit for bit |
| ghosts held | | 1.01-1.03 a simplex (2D), 1.03-1.09 (3D) |

Bugs made on purpose (one line each), each caught on 3 processes: the max
rule for the min, a point's owner rounded, no margin, no closure, the
Morton walk stopped at the root, coface counts after removal, ghosts first,
the map not made again, cut halves by `<=`; positions not applied, owners
not recomputed, masks not closed under faces, no grown box, no sweep,
ghosts in another orientation, coface counts not recomputed, no
compaction, ghost points moved too; no carriers, no stars, no refresh after
an adaptation, the old owners from the new keys; a simplex keyed by the
largest of its points' keys, or by one point's, the owned run not sorted
(curve order, 11 or 12 of 300 checks), `reached ()` by `&&` (held sets),
`put ()` sized without the new bytes (ASan), `ijk_of ()` with j from i
(positions), `hm_tree_compact_order ()` with the ids not put in the cache
or `leaf_of[]` not made again (`test_tree.c`, 2 and 1 checks; ASan here);
in the counting sort, the bucket of the highest rank (24 of 312 checks),
the run's first rank taken as below it (ASan), the ghosts below not
shifted (held sets, 31 of 138), the owned count one bucket on (20 of
312). Not checked: the order within a bucket (simplices sharing their
lowest point), which nothing relies on. R2's pairs (`exchange_pairs ()`)
wrong on purpose (only the first rank of a run, the first skipped, the
senders found as the receivers, the old interval empty): each caught on 3
and 4 processes as a message out of turn (`tests/mpi-fork` checks every
tag and size; a real MPI would wait). The test's repartition sends from
rank 1 to rank 3 and from rank 0 to ranks 1 to 3, but never outside the
new peers (a small mesh: every process is a peer of the others), so the
pairs' reach beyond the peers is proved (doc), not tested. The keys' sort in `hm_compact_morton ()` left out is caught
by `test_tree.c`.

**Box tests by corners** (2026-12-16; `doc/remesh.tex`, "Corner probes").
A leaf wider than a box on every axis and meeting it holds one of the
box's 2^D corners, and a grown box is narrower than 2 eta while the leaves
it meets are 8 eta wide at least (16 cells, one level finer at most). So
the processes a box meets are its corners' owners, `2^D` key lookups
(`corner_owners ()`), every peer at once (`hm_part_box_reach ()`), in
place of a walk of the Morton tree from the root for each peer. The box
is closed: at a corner on a cell face, `lo` takes the lower cell and `hi`
the upper, so a leaf that only touches the box is met, as the walk has
it. Every grown box uses it: the refresh's masks, the rounds' holders
(`top_holders_h ()`), the tags' nearby peers (`near_peers ()`, one
corner pass for every peer, none for a point whose leaf touches no
peer's leaf), `box_meets_rank ()` (collapses, `reached
()`, a repartition's maximal simplices). A leaf's own box does not: it
is as wide as the leaves beside it, so a face neighbour of another
process can fall between its corners. The step's position sends, the
moves of smoothing and projection and the skip in `near_peers ()` test
the leaf a point is in, by the walk (`hm_part_leaf_reach ()`), once a leaf a call (a
memo). The refresh tests the maximal simplices only: the tops, and a
simplex below the top with no coface held (at its owner, which holds the
star, none in the mesh). Under `-DHM_REMESH_CHECK` every box is also
walked, and a difference aborts.

| case | against | result |
|---|---|---|
| every box test, `-DHM_REMESH_CHECK` (the remesh tests of `run.sh`, 2D and 3D, 1-4 processes) | the walk from the root, every process | equal |
| each leaf's touching peers (`hm_part_leaf_reach ()`), `test_part.c` on 1-4 and 8 processes (2D), after the distribution, an adaptation and a repartition | the owners of the gathered leaf boxes its closed box touches | equal |
| the partitioned remesh, 2D and 3D, 5-8 processes, with the walk's check | one process's meshes | equal |
| the full suite (`sh tests/run.sh`) | | 102 runs, all passed |
| the partitioned remesh, 2D and 3D, 1-4 processes | one process's meshes, bit for bit; the held sets after every round | equal |
| the output test's held sets after a restart | the restart's own box tests, simplex by simplex | equal (first failed: a lone point, held by its own box but a face of no top; hence the maximal simplices) |

Bugs made on purpose (one line each, 3 processes; the remesh test against
one process's meshes, the output test, both without and with the walk's
check):

| break | remesh, no walk | output, no walk | with the walk |
|---|---|---|---|
| `lo` takes the upper cell at a tie | 2D 9, 3D 12 lines, aborted | 68, 71 lines | aborts |
| `hi` takes the lower cell at a tie | 2D 8, 3D 12 lines, aborted | 69, 70 lines | aborts |
| one corner not probed | passes | passes | aborts (2D remesh and output) |
| the rounds' holders without the reach | 2D 12 checks, 68 lines; 3D 436 lines | passes (no rounds) | caught |
| tops only, no lone simplices | passes (none in the mesh) | 2 checks, 2D and 3D | caught |
| the refresh without the owner bit | passes | passes | passes: redundant (doc, "the held sets from the tops") |
| no early return for a box off the domain | passes | passes | passes: no box lies off the domain |
| a leaf's own box by its corners (as first built) | passes | passes | passes (the remesh tests never meet such a leaf); `test_part.c`'s leaf check: 6 of 440 checks on 4 processes, 21 of 880 on 8 |

A corner not probed is caught only by the walk's check: the meshes and
partitions of the tests rarely put a leaf at one corner of a box alone.
The suite's remesh tests build with `-DHM_REMESH_CHECK`, so it runs there.

A leaf's own box by its corners was the first version, for every caller.
On 8 processes in 2D, 1 to 4 leaves a process got the wrong peers (a
face neighbour of another process missed), and no test saw it: the walk's
check never met those leaves with a moved point, and the meshes,
positions and held sets came out right as the missed peer never needed
the message. The leaf check in `test_part.c` (every leaf here against
the gathered boxes) catches it, on 4 processes already; the suite runs
`test_part.c` on 8 processes too (2D).

Measured (the strong problem, 1.3 million triangles, as built before and
with corners, three runs each, the median; `doc/remesh.tex`, "Corner
probes"): the refresh's masks 0.378 to 0.047 s on 8 processes, the
refresh 0.469 to 0.112, the flip call 0.77 to 0.39, the six calls 10.17
to 7.95 s (speedup 2.74 to 3.51); one process unchanged.

The order per step, 3D, one process (88778 points, 177552 triangles;
-O2, means of 4 steps, a loaded machine): `compact_owned ()` was 11.7 ms
(owned first in the order of the ids), 19.2 ms with radix sorts by keys,
23.3 ms with the cache's keys (its sort of the points moved in), and is
17.0 ms with the counting sort; a step 250, 264, 270 and 259 ms. Of
the 17 ms: the cache's sort of the points 3.3, the counting sort 3.0,
`hm_compact_order ()` 6.6-9.8 (it was 7.2-9.3: halves and uses rebuilt
with k a constant, a third less; a level that stays the same kept, so a
call with nothing moved falls from 7 ms to 1; 4 and 8 byte copies for the
fields, no gain: memory bound), the gid map 1.0. A step by stage: S1's
velocities 87.5 ms, S6's volume fractions 125.5, the refresh with the
compaction 25.2, the rest 6. The notes, and what was not done, in the doc
("The cost of a step").

Not tested: a refresh with edges stretched past their cells (a smooth flow
under the CFL limit cannot stretch them so far in one step); nor the
count of owned simplices with a point in no leaf here, `hm_part_distribute
()` returning -1 (a count dropped on purpose passes).

**Waiting for decisions:**

- **c from scratch** on several processes (the distributed flood fill) is
  not done for a mesh of any origin; for one made from a function,
  `hm_vof_function ()`.

## Remeshing (hmesh-remesh.h)

Edge split and collapse, one thread, for curves and surfaces in any D,
the loops that make every edge long or short enough, the flip toward
even valences, tangential smoothing, the projection onto a reference
surface, and the remeshing loop of them all, `hm_remesh ()`. The design, and
what threads, a GPU and MPI add: `doc/remesh.tex`.

- **Split** `hm_split (M, e, x)`: a point `p` at `x` (the midpoint if
  `NULL`); `e = (a, b)` becomes `(a, p)` and `(p, b)`; each triangle
  `(a, b, c)` on `e` becomes `(a, p, c)` and `(p, b, c)` in its
  orientation: a boundary edge (one triangle) and a junction (three or
  more) alike. At the midpoint the surface is unchanged (no area or
  volume moves, `c` unchanged). Refused, nothing changed, if `x` is off
  the box, a child would turn (normal more than `HM_REMESH_TURN`, 60
  degrees, from its parent's), or a new edge does not fit its cells
  (not tested by `hm_split_long ()`, which is there to split long edges).
- **Collapse** `hm_collapse (M, e, x, lmax)`: `b` goes, `a` stays with its
  id, moved to `x`; the simplices at `b` are made again on `a`, the
  triangles on `e` vanish. Allowed only inside the surface (two triangles
  on every edge at `a` and `b`; a curve, two edges at each), with the
  link condition (the only common neighbours of `a` and `b` the two
  opposite `e`), `c` and `d` keeping three edges, `a` three, no triangle
  turning, no edge at `a` above `lmax`, every edge fitting its cells.
- **How.** Every test first, then: the fields of what goes read (a freed
  id may come back at once), removals top down, `hm_add ()` for what is
  made (faces found or made), the fields of everything made written (a
  reused id holds stale bytes). No search for the split's faces beyond
  `hm_add ()`'s own.
- **Fields.** A new point's `HmReal` fields interpolated along `e`, the
  others the nearer end's; a triangle's children and an edge's halves
  copy it; an edge made at `p` zeros; on a collapse, `a`'s fields
  interpolated, an edge `(b, u)` made again as `(a, u)` keeps its own.
- **Loops**, in a fixed order (by length, then edge id): the result is a
  function of the mesh. `hm_split_long` ends with every edge within
  `lmax` (no split makes an edge longer than its triangle's longest);
  `hm_collapse_short` makes no edge above `lmax`. A refused edge is not
  tried again by the same call.
- **The loops' queue**: `libutils/heap.h`, a 4-ary min-heap of (key, edge
  id) pairs packed in one array, ties by the smaller id. Lazy: nothing
  leaves it but by a pop; a popped edge that is dead, or whose length is
  no longer its key, is dropped (its new length was pushed when a split or
  collapse made or moved its point). On the 491 thousand triangles of a
  jittered sphere, the collapses' pops fell by a third when a redundant
  push of the changed edges was dropped; the loops are 1 to 5 % faster
  than with the binary heap before (2.36 s for 459 thousand splits, 10.1
  s for 581 thousand collapses), the meshes bit for bit the same. The
  heap is a small share: a collapse's 17 us go to its tests and remaking.
- **Flip** `hm_flip (M, e)` (surfaces): `(p, q, c)`, `(q, p, d)` become
  `(p, d, c)`, `(q, c, d)`; `e` goes, `(c, d)` comes with `e`'s fields.
  Refused unless the two triangles are coherent, `c` and `d` differ and
  are not joined, `p` and `q` keep three edges (two on a boundary), the
  quad is nearly flat (`HM_FLIP_PLANAR`, 20 degrees) and convex (no new
  triangle turns), `(c, d)` fits its cells. `hm_flip_valence (M, sweeps)`
  sweeps the edges in id order, flipping where the sum of `(valence -
  target)^2` of the four points falls (target 6 inside, 4 on a
  boundary), never at a junction.
- **Smoothing** `hm_smooth (M, lambda, keep)`: one Jacobi pass, each
  point moved by `lambda` toward the area-weighted centroid of its
  triangles in its tangent plane, `x + lambda (I - n n^T)(g - x)`; a
  curve's point along its neighbours' chord. Boundary, junction and kept
  points stay, so does a point whose move would turn a triangle; the
  moves go through `hm_vertex_move ()` (box, cells). Alone, it drifts off
  a curved surface (ten passes leave a sphere of edges `L` by about
  `L^2 / 4`): the projection puts the points back.
- **Projection.** `hm_ref_new (S)` copies `S`'s segments or triangles (the
  mesh may change after) and bins them in a uniform grid of cells as large
  as the largest element, sorted by cell. `hm_ref_closest (R, x, q)`
  searches the cells about `x`'s ring by ring until the nearest found is
  nearer than the ring, or the rings cover the reference: exact. On each
  triangle, its Voronoi regions (Ericson). `hm_project (M, R, keep)` moves
  every point not kept to its closest point, through `hm_vertex_move ()`.
- **The loop** `hm_remesh (M, L, iterations, counts)` (Botsch and
  Kobbelt): a reference of the mesh as it is, then each iteration splits
  above `4L/3`, collapses below `HM_REMESH_LMIN L` (no edge above `4L/3`
  made), flips toward valence 6, smooths once, projects; then the splits
  once more, so that on return every edge is within `4L/3` (the edges
  left above are returned: 0 unless a split was refused). `counts` gets
  the operations. `hm_project` keeps the points on the box's faces where
  they are (a clipped surface stays on the box).
- **Two bands**, chosen where the library is built (`HM_REMESH_LMIN` in
  hmesh-remesh.h):
  - wide `[2L/3, 4L/3]`, the default: a band of ratio two, so a split's
    halves are never collapsed; for a mesh remeshed every step
    (multiphase flow, front tracking);
  - tight `[4L/5, 4L/3]` (`-DHM_REMESH_LMIN=0.8`), Botsch and Kobbelt's:
    more uniform lengths, more operations a mesh; for scaling tests.
    A split of an edge in `(4L/3, 8L/5)` makes halves below `4L/5`, and
    the collapse's `4L/3` does not stop them (doc/remesh.tex, "Why 4/3
    and 4/5").

  | 3D ellipsoid, `L = 0.15`, 3 iterations | wide | tight |
  |---|---|---|
  | splits | 1056 | 1113 |
  | collapses | 373 | 555 |
  | flips | 662 | 633 |
  | points | 1085 | 960 |
  | off the surface before | 7.0e-3 | 1.1e-2 |
  | smallest angle | 25.3 | 24.9 |

  `tests/test_remesh.c` checks either (95 % of the edges above 0.75 of
  the lower end). The bench (`tests/bench_part_remesh.c`) passes its
  lengths itself: the tight band.

  Measured on the bench's mesh (doc/remesh.tex, "The steady case,
  measured"), 200 steps of an advection and one remeshing iteration
  each: the wide band collapses almost no split halves (97, against
  3379), makes 42 % fewer collapses and 28 % fewer splits, but keeps 19 %
  more edges, so a step took 14 % longer. In both bands nearly every
  split's spoke is collapsed in the same step: the flow makes thin
  triangles, whose split leaves a short height. No band avoids that.
- **The volume** (`m = D - 1`: a surface in 3D, a curve in 2D). The
  enclosed volume (area) is linear in each point: moving `v` by `delta`
  changes it by `g_v . delta` exactly (`hm_volume_gradient`). So every
  step can keep it exactly, each within its own neighbourhood: splits at
  midpoints (nothing changes); collapses at `hm_collapse_point` (the
  midpoint moved along the change's gradient, Lindstrom and Turk); each
  flip's change (the tetrahedron) given back by `c`, else `d`, along its
  gradient, the flip undone if neither can; smoothing moves each point in
  the plane of its gradient as it is when the move is made (always, for
  `m = D - 1`); the projection's changes shared equally by each point and
  its neighbours, each giving its share back along its gradient.
  `hm_remesh (M, L, iterations, 1, counts)` does all of it;
  `counts.unbalanced` is what a refused give-back left (0). A point giving
  back its own projection change would undo the projection's normal part
  entirely: exact volume and points exactly on the reference cannot both
  hold, so the points end within a local average of it.

Tested (`tests/test_remesh.c`, 1D to 3D, double and float, and with
`-DEULERIAN_LAGRANGIAN`, ASan and UBSan, no warning):

| case | against | result |
|---|---|---|
| split: a pair of triangles, a boundary edge, a junction of three, a curve | counts and the Euler characteristic by the formulas, `hm_check ()`, the orientation coherent (each directed edge once, from the tuples), the area or volume, the midpoint, the curve's direction | equal; area to 1e-15 |
| split fields | a linear point field at the midpoint, a triangle's area carried to its children (twice theirs), an edge's tag to its halves, zeros on the new edges | yes |
| split refused: off the box, a child turned | every level and coordinate, bit for bit | unchanged |
| splits of edges longer than their cells (`-DEULERIAN_LAGRANGIAN`): a triangle with two (1.05, 1.02, 0.6 cells), one whose medians do not fit (1.9, 1.5, 1.5) | `hm_split_long`: every edge within `lmax`, `hm_check ()`, the area (2D); `hm_split` of the second refused, bit for bit | yes |
| collapse: a grid's inside edge, an octahedron, a curve, a loop of four | counts, Euler, `hm_check`, orientation, the midpoint, the planar area kept (2D) | yes |
| collapse fields | the point's linear field, each `(b, u)`'s tag on `(a, u)` | yes |
| collapse refused: a boundary edge, an edge at the boundary (no box), a turn, `lmax`, a tetrahedron (every edge), a triangular bipyramid's equator, a tube of rings of three, a loop of three, a curve's end, new edges not fitting their cells | bit for bit | unchanged |
| the loops: an icosahedron split to `lmax` 0.3 (390 splits), onto the sphere, split again, collapsed below 0.18 (62) | every edge within `lmax`; volume kept by the splits to 1e-13; Euler 2; no triangle turned in | yes |
| flip: a pair, then back; refused on a boundary edge, a concave quad, a fold, a tetrahedron, a squashed tetrahedron, onto an edge of another triangle | counts, Euler, orientation, the edge `c d` and its field, the area (2D); refusals bit for bit | yes |
| `hm_flip_valence`: a grid with diagonals turned; the sphere | the energy counted by the test from the tuples; converged: every inside edge whose flip would lower it tried by `hm_flip` (and undone) | grid: below the perturbed energy, none left; sphere 1050 to 102 (160 flips) |
| smoothing: a grid's inside points pushed, a kept point; a point whose full move would turn two triangles; a straight curve, an arc; the sphere | the smallest angle (22 to 38-39 degrees), the area (2D) and the border and kept point bit for bit; nothing moved; spacing within 1% (curve), 5% (arc) and within `L^2 / 6` of the circle; the sphere's smallest angle 13.7 to 34.2, within `L^2 / 3` of it, volume within 1% | yes |
| smoothing with cells just above the longest edge (`-DEULERIAN_LAGRANGIAN`) | no edge past its cell | yes |
| the closest point: a triangle (tilted in 3D), a segment, a flat triangle, 200-300 points about each | the nearest of a fine sampling (120-400 a side) | never farther, never nearer by more than the sampling |
| the closest point on a sphere's mesh (2208 triangles), points near and three radii out | the nearest vertex of all; the answer on some triangle (its plane, its barycentric coordinates); the distance of the nearest triangle of all, by the test's own way (the plane's foot, else the nearest side) | yes, to 1e-12 |
| projection: a mesh onto itself; smoothing's drift (7.4e-3) back; a kept point | distance to the reference | nothing moved; below 1e-14; kept bit for bit |
| `hm_remesh`: an ellipsoid (the sphere stretched 1.6), `L` 0.15, 3 iterations | edges within `4L/3`, Euler 2, orientation, the volume, the distance to the surface before, the smallest angle, edges above `0.6 L` | 1113 splits, 555 collapses, 633 flips; volume 0.5% off; 1.1e-2 off the surface; smallest angle 18.5 to 24.9; 99.3% |
| `hm_remesh`: a planar grid (2D), a circle of uneven points | the area and border exactly; edges in the band, on the polygon before | yes |
| projection: a grid in the box onto a lifted (3D) or shrunk (2D) copy | the points on the faces bit for bit, the others moved | yes |
| the volume's gradient: moves of one point of a sphere (a circle) | the change of the volume (area) measured by the test | `g . delta` to 1e-14 (1e-15) |
| collapses at `hm_collapse_point`: 12 on a sphere, 6 on a circle; at the midpoint | the volume (area) | kept to 1e-14 (1e-15); changed at midpoints |
| smoothing, ten passes on a sphere | the volume | kept to 1e-14 (was 0.46% off) |
| `hm_remesh` with the volume kept: the ellipsoid, a circle | volume, `unbalanced`, edges, distance to the surface, angles | 8.4e-15 off (was 0.5%), 0, within `4L/3`, 7.4e-3 off the surface (was 1.1e-2), 23.7 degrees |
| no volume: a planar surface in 2D, a boundary edge and point | `-1` | yes |

Bugs made on purpose (one line each), every one caught: a child in the
wrong orientation (6 to 8 checks), the halves' fields zeroed, the new
point's fields copied from `a`, no turn test on a split, the link
condition removed (the tube), the valence tests removed (the
tetrahedron), no turn test on a collapse, no inside test, the remade
edges' fields zeroed, no `lmax`, no new edges pushed in the split loop
(3D), a loop of three collapsed, no cell-fit test (the move refused:
aborts), `a`'s fields copied; a flipped triangle in the wrong
orientation, no fold test (3D), no convexity test, no "`c d` joined"
test (the triangle elsewhere), the energy's sign, the new edge's fields
zeroed, the normal kept in smoothing (3D), the border smoothed, `keep`
ignored, no turn test in smoothing, a curve's point moved to its
neighbours' midpoint (the arc); in the closest point, a wrong side region
or vertex region (57 to 104 of 300 points), the rings stopped at the
first (3D), no rings along z (3D, which hung before the rings were
bounded by the reference's cells); `keep` ignored in projection; no last
splits, no projection, the bounds swapped, no smoothing in the loop. Not
caught: the flat triangle's fallback removed (for three points on a line
Ericson's regions already give the nearest side; the fallback stays as a
guard); the volume's gradient of the wrong sign or factor (3D), the
collapse point's offset of the wrong sign, the triangles on `e` taken in
the collapse point's gradient, a flip's change given back of the wrong
sign or not at all, smoothing without its move taken again, the
projection's change given back by each point alone (the points then end
1.1e-2 off the surface: caught by a bound of 0.05 of an edge, which the
shares keep at 7.4e-3), the projection's changes not given back, the
box's faces projected; in the faster sweep, the valences not kept up to
date after a flip, boundary points taken as inside (the converged test:
3 flips left); in the faster search, the current shell skipped, the
outside of the cells taken a cell too far, a box test that skips too
much, the hash looked up without probing, elements binned by a wrong
box (the last two hang in 3D: `tests/run.sh` has no timeout). Two checks are redundant inside a
manifold: a third common neighbour is refused both one by one and by
the count, and `c` of valence 3 implies a third common neighbour (so the
link condition refuses it too); kept as guards. So are a flip's two:
inside a manifold, `c` and `d` can be joined only when `p` or `q` is an
inside point of valence 3, which the valence test refuses too.

Cost (`-O2`, 3D, a loaded machine): the icosahedron split to `lmax`
0.03, 58237 splits at 917 ns each, then 25147 collapses at 6.0 us; to
0.01, 326920 splits at 1357 ns, 50389 collapses at 14.6 us. A collapse
reads both stars whole (its tests), so it costs some ten splits. Then
`hm_flip_valence`: 4938 flips in 17.5 ms on 33102 points, 153249 in
0.44 s on 276543 (was 143 ms and 3.1 s: each point's valence and kind
counted once a sweep by one pass over the edges, then kept up to date by
the flips, not counted again for every edge); smoothing 1.1 to 1.8 us a
point a pass. A reference of 58249 points' triangles in 41 ms; a
projection 0.45 us a point (was 6.5 us: the point's own cell first, then
shells of cells, stopping once the nearest is nearer than the outside of
the cells seen; a cell's elements found by a hash table, not a binary
search; an element whose box is no nearer than the best passed over).
`hm_remesh` of an ellipsoid, 3 iterations from 4976 points (`L` 0.04):
0.16 s (was 0.59 s), with the volume kept 0.39 s (was 0.83 s); the
volume to 1.0e-14 against 3.1e-4. The results are bit for bit the
same as before these speed-ups (a hash of every simplex and coordinate
after the sweeps and after `hm_remesh`, the volume kept or not).

Not yet: points on a junction, a feature or a boundary off the walls
collapsed onto them, points on the walls smoothed or projected by
`hm_remesh ()`, the rounds for threads, a GPU and MPI (a flip's give-back reaches `c`'s and
`d`'s stars: its region for conflicts grows to them).

A future option for the loops' queue: an **indexed heap** (each edge's
slot kept, so an entry is updated or deleted in place, O(log n)): no dead
or stale entries, the pops as many as the edges tried (435 thousand
instead of 3.2 million on the benchmark's setup), the order and so the
meshes the same with ties by id. Not done: the heap is a small share of a
loop now (a collapse's 17 us go to its tests and remaking).

### On a partitioned mesh: rounds (written so far: splits, smoothing, projection, flips, collapses)

With a partition (`hm_part_new ()` sets `M->part`) the same calls are
collective and run in **rounds**, the same on any number of processes and
on one (the design: `doc/hmesh.tex`, "Remeshing in rounds";
`doc/remesh.tex`, "Batches of collapses without races"). Written: `hm_split_long ()`, `hm_smooth ()`,
`hm_project ()`, `hm_flip_valence ()`, `hm_collapse_short ()`. Not yet,
refused on a partitioned mesh (-1 or `HM_NONE`, nothing changed):
`hm_remesh ()`, and one process's `hm_split ()`, `hm_collapse ()`,
`hm_flip ()`. The code as built, step by step, its messages and waits:
`doc/remesh.tex`, part "Many processes".

**The held sets kept.** Every held set is the one the refresh would make
(`A`: the tops with a point owned here, or whose box grown by half the
largest cell at their points meets a leaf here, closed under faces), and
every copy is current, at the start and the end of each round of splits,
flips and collapses: each change goes, as a record to replay, to the
peers whose `A` holds an old or a new top, with the closures of the new
tops they lacked; each receiver drops, at the changed points, what left
its `A`. `-DHM_REMESH_CHECK` checks it after each round (the test builds
with it). So the refresh is needed after these calls only for what the
rounds do not keep: the coface counts and the owned simplices first; an
internal switch (`P->deferred`) ends them with the compaction alone, and
one refresh comes before the moves or the advection.

A round of splits (since 2026-12-15, by records):

| step | what | messages |
|---|---|---|
| 1 | each process takes the long edges it owns (the min rule), from a list kept from round to round, not refused before | |
| A | those near the cut announced to the owners of their regions' points | peers, global ids |
| 2 | an edge wins if no candidate on one of its triangles comes first | |
| 3 | each process splits its winners; a new point named by its counter, put in the id map | |
| B | a record (the global ids of `a`, `b`, `p`) to the holders of the old triangles; closures only where `p`'s cell is larger than every cell at an old triangle and a new one enters an `A` | peers |
| 4 | the records replayed (the same bits: the midpoint, the fields between `a`'s and `b`'s), the closures inserted; owners at the new points, drops; another round while any process has a candidate | a sum |

The new point needs no owner of its own for the round: its owner by
position holds both old triangles already (the triangles' grown boxes
contain it).

- **The key** that orders candidates: the length class (two a factor of
  two, the longer first), then a hash of the edge's points' positions,
  then the positions. Not the global ids: a new point's carries the rank
  that made it, so an order by ids would change with the number of
  processes. An exact tie (two edges on the same two positions) waits.
- **Disjoint regions**: two winners never share a triangle, so the round's
  splits commute. A process remembers the triangles it removed; if an
  update from another removes one of them, two winners overlapped (a bug):
  `hm_split_long ()` returns -1 on every process.
- **Why to the owners**: a triangle on a split edge may be owned by a lower
  rank than the edge (`ϱ(t) ≤ ϱ(e)`); split by the edge's owner alone, its
  owner would send it back at the next refresh.
- **The id map**: global to local ids, open addressing; a dropped
  point's slot stays until the next rebuild, so a lookup checks that the
  point found is alive and carries the global id (before 2026-12-15 it did
  not: a freed local id taken by a new point received a dropped point's
  tags; the refresh's rebuild after each call hid it until the refresh was
  deferred).

**Smoothing and projection.** Each process takes the targets of the
points it owns from the positions as they are (smoothing's Jacobi step;
the projection's closest point on a reference each process builds from
what it holds). The moves are made in rounds of points no two of which
are neighbours: a point moves when its key (a hash of its position) is
below every candidate neighbour's, the candidates announced to the owners
of the neighbours. Each move is taken again just before it, as on one
process (smoothing: in the plane of the volume's gradient at that moment,
so the volume is kept exactly; only for a point with a neighbour moved
earlier in the call, as without one it changes nothing, and on the star
its target gathered and sorted, kept per point), then made by
`hm_vertex_move ()`; its new
position goes to the peers whose leaves touch its old leaf, as in S2: its
new owner is among them, and so are the owners of its neighbours, who
move next to it (a neighbour is less than a stretched edge away, so its
leaf touches the point's: lemma "span"). Then owners and a refresh.

**Smoothing and projection, one colouring** (`hm_smooth_project ()`,
`doc/remesh.tex` section "One colouring for smoothing and projection").
The two passes move points and change no edge, so a colouring of the
point graph schedules both. `part_colour ()` colours every point by
Jones and Plassmann's order of keys, the least colour no neighbour
holds, each new colour sent to the owners of the point's neighbours;
both passes then move colour by colour, with no candidates sent and no
sum a round. There is no refresh between them: a smoothed point stays
inside the grown boxes of its triangles as held at the last refresh (a
move below half a cell, `lambda <= 3/4` on a surface, `1/2` on a curve),
so its new owner holds its star; a point that changed owner takes its
colour from the round its position arrived in. With
`-DHM_REMESH_CHECK` the colouring is checked proper and each projected
point's star held by its owner. Measured with the smoothing's rounds as
colours (the first version, 20 rounds): 2.63 to 2.21 s on 1 process,
0.70 to 0.53 s on 8, 43 to 23 sums, 88.9 to 82.4 MB on 8.

**`hm_remesh ()` on a partitioned mesh.** The loop of the partitioned
calls: splits, collapses, flips, then `hm_smooth_project ()` (one
colouring), `iterations` times, then splits; the same on any number of
processes, bit for bit. With `volume`:

- collapses at `hm_collapse_point ()`, its sums now in a canonical
  order (by positions);
- each flip's change (the tetrahedron of its quad) shared among the
  quad's points inside the surface, each projected point's change
  (`g . delta` at its move) among it and its neighbours off the box's
  faces;
- the shares sent to the points' owners (message 770) and summed there in
  the order of their sources' positions, into a field `hm_remesh owe`
  made for the call (so it moves and is renumbered with the point);
- after the flips, and after the projection, each owner moves its points
  along their gradients by what they owe, in rounds (`part_moves ()`: a
  round's points share no triangle, so the changes add exactly); the
  smoothing keeps the volume itself, so it runs alone between them.

A flip is never undone, unlike one process's `hm_remesh ()`: the flip's
give back is made later, and if it is refused (a turn, the box) the
volume goes to `counts->unbalanced`; then `V after = V before +
unbalanced` to rounding (its last bits may depend on the number of
processes). The debt never crosses a smoothing: a smoothed point may
change owner, and the new owner's copy would be stale.

The counts are summed over the processes; `counts->mine` holds this
process's share of each kind (`split`, `collapse`, `flip`, `smooth`,
`project`: the operations its rounds made, the give-backs' moves not
counted), the totals on one process. Each loop adds its own count to
`P->mine` before its last sum; `hm_remesh ()` takes the differences.

| tested (`test_part_remesh.c`, 2D and 3D, 1-4 processes) | result |
|---|---|
| `hm_remesh (M, L, 2, 0)`: the mesh against one process's | bit for bit |
| `hm_remesh (M, L, 2, 1)`: the mesh against one process's | bit for bit |
| the volume, `|V after - V before - unbalanced| / V` | 3.7e-16 (2D), 5e-14 (3D) |
| `counts->mine`, each kind summed over the processes | the total, none below 0 |

The single operations (`hm_split`, `hm_collapse`, `hm_flip`,
`hm_collapse_point`) are internal now (`hmesh-remesh-impl.h`): one edge
on one process; on a partitioned mesh they refuse.

**The colouring kept** (`M->colour`, `doc/remesh.tex` propositions
"damage" and "repair"). A point's colour is one byte beside its
position, `HM_NO_COLOUR` (255) for a new point, permuted by the
compaction and sent with the point in every partition entry; it is not
a field, so splits do not interpolate it, and a collapse's merged point
drops it. At the start of `hm_smooth_project ()` `part_colour ()`
repairs it: a point with a neighbour of its colour and a smaller key
drops its colour, the drops are sent once to the owners of its
neighbours (message 760), then the uncoloured points take the least
free colour in Jones and Plassmann rounds (750). The first call colours
everything. The result is proper, at most the largest valence + 1
colours, the same on any number of processes.

| tested (`test_part_remesh.c`, 2D and 3D, 1-4 processes, bit for bit) | result |
|---|---|
| first call: every point coloured, no edge with one colour at both ends | 3 colours (2D), 7 (3D) |
| again after the flips and collapses: at most one point recoloured an operation | 2,422 for 2,464 (2D); 56,709 for 247,205 (3D) |
| colours at most the largest valence + 1, every time | yes |
| every held point: its owner's colour, after each call | yes |

Breaks caught: no drop (3D, 4 runs; a curve has no flips), received
drops ignored (3, not bit for bit), colours not permuted by the
compaction (8), a received point's colour not read (6, by the held
colour check only).

- **Canonical sums**: the centroid, normal and volume gradient sum over a
  point's triangles; in the order of its twin cycles they depend on the
  ids and the history, which differ between processes, and the last bits
  with them. The triangles are summed in a canonical order (sorted by
  their points' positions). On a curve the sums are symmetric in their
  two terms: the 2D test passed without it, the 3D one did not.
- **Closest-point ties**: a point projecting onto an edge shared by two
  triangles is as near to both; which is seen first depended on the bins
  of each process's reference. Of two as near, the smaller position wins,
  and no candidate as near as the best is passed over.

**Flips** (`hm_flip_valence ()`, surfaces). A flip changes the valences
of its quad's four points, so two flips conflict if their quads share a
point (not only a triangle): each flip of a round then sees valences no
other flip changes, lowers the sum of `(valence - target)^2`, and the
rounds end. The decider holds the **four stars** whole (its end's, those
within half a cell of it, the others pushed by their owners at the
round's start), so the valences and the test that `c` and `d` are not
joined are its own, exact. The winners by **tags on the points**
(`doc/remesh.tex`, "Flips with four stars"): each point the least key of
the candidates at it, sent to the owners of the edges of its star; a flip
wins if it holds its four points' tags. The key: a hash of the edge's
points' positions. Each candidate's test is kept until a point of its
quad changes. A refused flip is not tried again by the call; `sweeps`
caps the rounds at `4 sweeps`. The changes go to the holders of an old or
a new triangle.

**Collapses** (`hm_collapse_short ()`). The one-process tests read both
ends' stars and the edges at the opposite points `c`, `d` (the link
condition, valences, no turn, lengths after); the decider owns one end
and holds its star whole, and the stars within half a cell of it (the
push condition); the owners of the others **push** them at the round's
start (since 2026-12-15; before, the decider fetched them). Two collapses conflict if
their regions `N[a] ∪ N[b]` share a point (distance two in
`doc/remesh.tex`): tags on those points as for the flips, the key
the length class (the shorter first) and a hash of the positions. A
winner sends a record (the global ids of `a` and `b`, `a`'s new position
and fields, the opposite points) to the holders of a top at `a` or `b`,
who replay it, and closures where a new top enters an `A`. The least
candidate of all always wins, so the rounds end. A collapse rebuilds
`a`'s fields between `a`'s and `b`'s, the partition's global id among
them: the rounds put `a`'s id back (found by the test: a receiver's
entries named a dead point); a split's replay does the same for `p`. Each
candidate's test is kept until a point of its region changes, and the
short edges are a list made once (a collapse makes no edge shorter).

**Tested** (`test_part_remesh.c`, 2D and 3D, 1 to 4 processes, ASan and
UBSan): a circle or a sphere made on the whole tree, a field linear in
position on the points; the tree partitioned, the mesh distributed; split
to 0.6 of the mean edge length, a step of `hm_part_advect ()`, split again,
smoothed (`hm_smooth (M, 0.5, NULL)`), projected onto the mesh as it was
before the smoothing; flipped (3D); collapsed below `0.8 L` with `lmax`
`4L/3` (`L` the mean length).

| Check | How |
|---|---|
| the count | the same on every process |
| edges longer than their cells | the first splits with cells of 1.01 `lmax`: none left, and the rows below |
| the result | every owned edge within `lmax`; `hm_check ()`; the linear field exact at the new midpoints (1e-12) |
| one process | the whole mesh gathered: every point's position and every top as its points' positions, bit for bit those of one process |
| held sets | by brute force from the gathered mesh and leaf boxes: each point's owner by its box, each simplex's by the min rule, held if owned or its box grown by half the largest cell meets a leaf here, closed under faces; the sets, the owners, the coface counts |
| after a step | the held sets again; the second splits compared again |
| smoothing | three passes; points must change hands (318 in 3D on 3 processes); the same count, one process's mesh bit for bit, the held sets, the enclosed volume (an area in 2D) kept to 1e-12 |
| projection | the same count, one process's mesh bit for bit, the held sets |
| flips (3D) | `hm_flip_valence (M, 10)`: the same count (138040), one process's mesh bit for bit, the held sets, the sum of `(valence - 6)^2` down (663740 to 71482) |
| closest-point ties | (3D, before the partition) two references of the same triangles in opposite orders, queried just off every shared edge along the mean normal: the same bits |
| collapses again | below `L`, `lmax` `2L` (3D 94056): as above; without the star reset it fails on 3 processes |
| collapses | 2D 439, 3D 15257: the same count, one process's mesh bit for bit, the held sets, no more edges above `4L/3` than before |
| refusals | `hm_remesh ()`, one process's split |
| held sets, every round | `-DHM_REMESH_CHECK`: at the start of each split, flip and collapse call and after each round, every held set is `A` and every copy is current (the owner's, bit for bit) |
| refreshes deferred | `-DTEST_DEFERRED`, 2D and 3D on 3 processes: the splits, flips and collapses end with the compaction alone, a refresh before the step, the moves and the valence energy; the same counts, one process's meshes after the moves and the last collapses |

The cut is checked to be real (two processes or more own top simplices,
some straddle): in 3D the tree is two levels deep with a smaller sphere,
as a tree of one level is one family of leaves, which the partition never
cuts (the first version of the test ran every process's mesh on one
process, and saw nothing). Sizes: 2D 8878 edges after the splits; 3D
379828 triangles, about 30 s a run under the sanitizers.

**Weak scaling** (before the box tests by corners; `tests/bench_part_remesh.sh`, real MPI, `-O2`; tables,
plot and profile in `doc/remesh.tex`, "Weak scaling, measured"): about
300 thousand triangles a process on 1, 2, 4, 8 processes of a laptop i9.
The efficiency on 8 is 0.45 for a step, 0.17 to 0.37 a remeshing call
(by the time an operation made); 11 to 19 % of the time in MPI, 5 % more
triangles held than owned, the balance within 17 %: the rest is
computation that grows with the peers, mostly the box tests of the
refresh and of the tags (a tree walk for each simplex and peer), and the
collapses' candidates tested again every round.

**Strong scaling** (`STRONG=4 CONTROL=0 sh tests/bench_part_remesh.sh`,
then `python3 tests/bench_part_remesh.py <dir> strong`; tables and plot
in `doc/remesh.tex`, "Strong scaling, measured"): the weak run's mesh on
4 processes, 1.30 million triangles, fixed, on 1, 2, 4, 8 processes. The
same operations made on every number of processes. Speedup on 8: 4.1 for
the collapses (80 % of the time), 1.5 to 2.2 for the others, 1.0 for the
flips; 3.2 for all six calls (efficiency 0.40). The Karp-Flatt serial
fraction stays about the same on 2, 4 and 8 (0.21 for all six): a fixed
share of each call that does not shrink, not an overhead that grows.
Profiled (gprof of the timed calls only, `-DBENCH_GPROF`): 59 % of the
time beyond perfect scaling on 8 is the box tests (`box_meets_rank`, a
tree walk from the root for each held simplex and peer: the refresh
that ends every call, and the tags), 34 million a process; a process holds
`n / npe` simplices but has more peers, so the refresh does not get
cheaper. Per rank, the operations follow the edges owned (about 15
splits, 17 collapses, 6.6 flips a hundred edges); the partition leaves
one process of 8 at +17 % (families of leaves never cut), which alone
caps the efficiency at 0.85.

**Both runs again** (2026-12-15, after the collapses without a fetch, the
flips with four stars and the splits by records; `doc/remesh.tex`, "Both
runs again"): strong, the six calls 28.0 / 18.4 / 13.0 / 10.4 s on 1 / 2
/ 4 / 8 processes against 39.2 / 23.6 / 15.9 / 12.3 before (the
collapses 25 to 35 % faster; speedup on 8 now 2.69, as one process
gained most). Weak, the split, collapse and flip calls: efficiency on 8
0.34, 0.39 with the refresh deferred (`EXTRA=-DBENCH_DEFERRED sh
tests/bench_part_remesh.sh`); the collapses send 16 to 19 times fewer
bytes but scale as before (0.42 to 0.45 on 8).

**Both runs with box tests by corners** (2026-12-16; `doc/remesh.tex`,
"Both runs with box tests by corners"): strong, the six calls 27.96 /
17.37 / 11.07 / 7.92 s on 1 / 2 / 4 / 8 processes (speedup on 8 2.69 to
3.53, the overhead beyond T(1)/npe 6.90 to 4.42 s); the flip and split
calls on 8 twice as fast (0.80 to 0.38, 1.16 to 0.55 s), the collapses 6
% (5.82 to 5.47), one process unchanged. Weak, the three calls'
efficiency on 8 0.34 to 0.41; the deferred refresh alone 1.01 to 0.26 s
on 8, so deferring saves 0.48 s there instead of 2.13. The collapses are
now 83 % of the three on 8 and what remains to scale.

**Both runs with the leaf boxes walked and the nearby peers by corners**
(2026-12-16, later; `doc/remesh.tex`, section 13.8): the leaf-box fix
and `near_peers ()` by one corner pass. Strong, the six calls 27.78 /
17.00 / 10.18 / 6.43 s (speedup on 8 3.53 to 4.32, efficiency 0.54); the
overhead beyond T(1)/npe 3.11 / 3.24 / 2.95 s on 2 / 4 / 8, no longer
growing with npe (4.42 on 8 before). The collapses on 8 5.47 to 4.25 s;
the step, smoothing and projection on 8 0.56 to 0.47, 0.56 to 0.46,
0.40 to 0.31 s, as the memoised walk runs once a leaf where the corners
ran once a point and a peer. Weak, the three calls' efficiency on 8 0.41
to 0.47, the collapses' 0.44 to 0.53; the split and flip calls (0.25,
0.21) now scale worst. Same operations on every npe, so the same meshes.

**The collapse call, profiled again** (2026-12-17; `doc/remesh.tex`,
chapter 15) with the nearby peers by one corner pass and the points
inside skipped: 20.38 / 11.71 / 6.91 / 4.27 s on 1 / 2 / 4 / 8
(speedup 4.78, 3.74 before). The nearby peers 0.46 / 0.38 / 0.25 s
(1.30 on 8 with a pass a peer). The skip passes over 57 % of the tagged
points on 2 but 4 % on 8: a leaf is 16 cells, and on 8 nearly every
leaf the surface crosses touches another process's. Checked under
`-DHM_REMESH_CHECK` (a skipped point's corner pass must find no peer);
breaks: skipping every point fails the 2D and 3D meshes and aborts the
check, skipping leaves with one peer fails in 2D. The overhead on 8,
1.72 s, is now the work slower per operation (0.65), the waits (0.49),
the nearby peers (0.25), the holders (0.22), the refresh (0.10).

**Deliberate bugs** (one line each, in a copy; splits, flips and
collapses on 3 processes, with the held sets checked after every round:
the faults and failed checks reported; the moves on 1 / 3 processes;
"crash": a sanitizer or the MPI stand-in stopped):

| call | bug | 2D | 3D |
|---|---|---|---|
| splits | records to nobody | 4 faults | 7 |
|  | records not to the old holders | 4 | 6 |
|  | owners of the new tops not set | passes (a curve) | 47 checks |
|  | no drop | 6 checks | 6 checks |
|  | the long list not updated | 12 checks | 13 checks |
|  | new point not in the id map | 12 | 368 |
|  | replayed global id not set | 63 checks | 6 |
|  | no closures; not to the new holders; new tops never tested | passes | passes (never arises) |
|  | owners of received points not computed | passes | passes (not a fault) |
| moves | not to the old leaf's peers | 0 / crash | 0 / crash |
|  | neighbours together | 0 / 3 | 0 / 7 |
|  | smoothing sums not canonical | 0 / 0 (a curve) | 0 / 4 |
|  | closest: ties not broken | 0 / 0 | 0 / 0 (never decides) |
|  | no gradient plane | 1 / 3 | 1 / 5 |
|  | no refresh after | 0 / 15 | 0 / 5326 |
| flips | no closures of the new triangles | -- | 4485 checks |
|  | no touched points in the records | -- | 115 |
|  | owners of received points not set | -- | 70 |
|  | kept results never forgotten | -- | 35 |
|  | no tags sent | -- | 85 checks |
|  | no pushes; removals not to the new or old holders; no drop | -- | passes (rare: holders differ in 1 flip of 20000) |
| collapses | no closures | 8 | 225 |
|  | no drop after the replay | passes | 221 |
|  | no owners after the replay | passes | 101 |
|  | records to nobody | 39 | 72 |
|  | short list not updated | passes | 2 checks |
|  | kept results never forgotten | 2 checks | another mesh (1 process) |
|  | no pushes; pushed not dropped; tag radius without `lmin` | passes | passes (none pushed) |

Not caught, and why: a split needs closures or its new triangles' own
holders only when the new point's cell is larger than every cell at the
old triangle, which never happens on these meshes (an edge shorter than
its cells can only cut the corner of a coarser leaf). Without the owners
computed for received points, every process copies the same owner for
the new point from its ends' fields, and the call's end sets the
geometric ones again. Pushes never happen here (edges are shorter than
half a cell). The moves: the closest-point tie rule decides nothing on
these meshes. A curve's 2D runs rarely meet
competition across the cut: the 3D runs are the test.

## Mesh quality (hmesh-quality.h)

Shape measures of each simplex, and their statistics over the mesh: to
choose what remeshing splits or collapses, to watch a mesh as it moves, and
because the calculus on the mesh (cotan weights, curvature) goes wrong on
bad triangles and uneven edges.

```c
HmQuality Q;
hm_quality (M, &Q);
hm_quality_print (stdout, &Q);
if (Q.aspect.max > 5.)
  ...  /* Q.aspect.argmax: the worst simplex */
```

Each ratio is 1 for the regular simplex and grows as the shape worsens
(Verdict, Frey and George):

| measure | triangle | tetrahedron |
|---|---|---|
| edge ratio | `l_max / l_min` | the same |
| aspect ratio | `l_max / (2 sqrt 3 r)`, `r = 2 A / P` | `l_max / (2 sqrt 6 r)`, `r = 3 V / S` |
| radius ratio | `R / (2 r)`, `R = a b c / (4 A)` | `R / (3 r)`, R from the products of opposite edges |
| angles (degrees) | interior: smallest, largest (60 regular) | dihedral: smallest, largest (70.53 regular) |

`hm_quality ()` gives, for each measure, an `HmStat`: `min`, `mean`,
`max`, `n`, and `argmin`, `argmax`, the ids of the simplices (or edges, or
points) that have them:

- **Top simplices** (`m >= 2`): measure, edge ratio, aspect, radius ratio,
  smallest and largest angle. A simplex whose measure is below `1e-12
  l_max^k` is degenerate: its ratios are infinite, it is counted in
  `degenerate` and left out of the ratios' statistics.
- **Curves** (`m = 1`), at each point with two edges: the longer edge over
  the shorter, and the turning angle (0 straight).
- **Every mesh:** the edges' lengths, the valence of each point, and with
  `-DEULERIAN_LAGRANGIAN` and a cell size set, each edge over its cells
  (below 1 if it fits).

Areas, volumes and the sines of angles come from cross products of the
points padded to three coordinates, so they hold in 1, 2 and 3D, and the
angles (by `atan2`) are accurate near 0 and 180. Plain C on `hmesh.h`.

Tested (`tests/test_quality.c`, 1-3D, double and float, also with
`-DEULERIAN_LAGRANGIAN`, ASan and UBSan; 14 to 83 checks):

| case | against |
|---|---|
| equilateral, right isosceles, obtuse triangles | closed forms: area, ratios ((1 + sqrt 2) / sqrt 3, (1 + sqrt 2) / 2), angles to 1e-13 |
| regular and corner tetrahedra | closed forms: volume, ratios ((1 + sqrt 3) / 2, from the circumcentre (1/2, 1/2, 1/2)), dihedral 70.53, 54.74 and 90 |
| 1000 random triangles, 1000 random tetrahedra | the radius ratio from the circumcentre solved as a linear system; dihedral angles from the faces' outward normals; angles summing to 180 |
| two triangles; a fan of six; a chain 0 1 3 6; a hexagon | min, mean, max and their ids; valences 6 and 3; edge ratios 2 and 1.5 at the points; turning 60 |
| a triangle turned, moved and scaled by 250 (3D) | the same ratios and angles, area times 250^2 |
| flat triangle, flat tetrahedron | infinite ratios, counted, left out |
| a cell size of 2 (EL) | edge / cell 0.75 |
| refusals | a dead id, `k > m`, `k = 0`, no mesh |

Bugs made on purpose, each caught (checks failed in 1D, 2D, 3D):

| Bug | 1D | 2D | 3D |
|---|---|---|---|
| aspect: `4 sqrt 2` for `4 sqrt 3` | | 6 | 6 |
| radius ratio: no perimeter | | 4 | 5 |
| tetrahedron's R: a sign | | | 3 |
| dihedral against the wrong vector | | | 5 |
| a triangle's angle repeated | | 2 | 2 |
| degenerate simplices not left out | | 2 | 3 |
| mean over n + 1 | 3 | 6 | 6 |
| valence: one end only | 3 | 9 | 9 |
| turning: the interior angle | 1 | 3 | 3 |
| a curve point's second neighbour lost | crash | crash | crash |

## Output and restart: the .hmesh file (hmesh-output.h)

The manifold's companion of libb-amr's `.bamr` (`tree-output.h`): the mesh
and chosen fields to a file, exactly, and back. A program that restarts
calls `tree_restart ()`, then `hm_restart ()`. These two are the whole
API: a mesh with a partition is written and read by them too.

```c
int fl[2] = { depth, flux };
hm_output (hmesh, "step-120", fl, 2);          /* step-120.hmesh */
...
manifold (2);                                  /* as ever */
int depth = hm_scalar_new (hmesh, 2, "h"), flux = hm_scalar_new (hmesh, 1, "q");
hm_restart (hmesh, "step-120.hmesh");          /* 2: both filled */
```

**The file.** Little-endian: a header of 104 bytes (`"HMESHMAN"`,
version, byte order, D, m, the number of fields, a box flag (always 1), `N_0 ... N_3`,
the box's origin and size, a codec field, 0), each field's level,
components, element size, a real flag and its name, then arrays each from
a multiple of 8: the points' x, y, z (doubles), each level's simplices as
their points' indices in their own orientation (`u32`), each field's
components. The layout, offset by offset, is in `hmesh-output.h`;
`tools/hmesh.py` reads it with the standard library (`--verify` checks the
size, the order, the indices, the facets, the box).

**The order.** The file's order is the mesh's, not its ids':

| | sorted by |
|---|---|
| points | the Morton key in the mesh's box (`hm_morton_key ()`: 52, 32, 21 bits an axis in 1, 2, 3D), by `hm_sort_keys ()` (LSD radix, 11 bits a pass); one key (one finest cell): by position, then id (global id under MPI) |
| each level | the tuple of its simplices' points' file indices, sorted ascending: a radix on 64-bit words of two indices, the less significant word first; each simplex written in its own orientation |

libb-amr's keys are the same keys with the low `20 - b` bits of each axis
dropped (`BAMR_MAX_DEPTH` is 20), and the partition's first keys are
leaves' keys: a process's points are one run of the file. A simplex's
lowest point comes first in its tuple, and its owner is that point's (the
min rule): a process's simplices of a level are one run too. Both runs are
found by binary searches, without reading the rest.

A restart gives the file's ids (0 ... N_k - 1 in that order), so writing a
restarted mesh gives the same bytes.

**Orientation.** Every level is written, not only the top one, each simplex
in its own orientation: a restart adds the levels lowest first, so a face
keeps its orientation even where it is not the one its first coface would
induce, and a flux on an edge keeps its sign. Not written: the order of
the twin cycles (made again by the additions; at a junction or below the
top level it may differ), the edges' bound, global ids, the time and the
step.

**A box is required.** The keys are in the mesh's box (`hm_set_domain ()`,
`hm_clip ()`, or the tree's after `hm_tree_bind ()`): `hm_output ()`
refuses a mesh without one, and a restart a file without one.

**Restart.** The whole file is read and checked before `M` changes:
header, D, m, the exact size, a box, points inside it and in the order
above, each level strictly in the order above (so no simplex twice), each
simplex's points in range and distinct, every facet in the level below (a
binary search in that level, sorted already), each of `M`'s fields named in
the file of the same level, components and element size, or both real
(`HmReal`: then converted between float and double). A check that fails
returns -1 with `M` untouched (its generation too). Then `M` is emptied
and made again by `hm_vertex_add ()` and `hm_add ()`, with
`-DEULERIAN_LAGRANGIAN` the edges not checked (the file's, as written:
`hm_long_edges ()` counts them), the checks on again after. `M`'s fields
not in the file are zero; fields of the file `M` lacks are left.

**MPI.** A mesh with a partition (`hm_part_new (M)` sets `M->part`, and
`hm_part_free ()` clears it) makes both calls collective; without one,
neither is (a mesh whole on one process). Everything is in
`hmesh-output.c`; it reads the partition's state through a private header,
`hmesh-mpi-impl.h` (`struct HmPart`, `hm_part_hash_build ()`), not an API.

- `hm_output ()` writes the same bytes as from one process of the whole
  mesh, whatever the number of processes.
  Each process sorts the points it owns (checked against its key range:
  owners out of date are refused), places them by `MPI_Exscan`, asks the
  owners of its simplices' other points for their file indices (by global
  id, from its peers only: libb-amr's plan, point to point, no
  `MPI_Alltoall`), sorts the simplices it owns, places them, and writes
  its runs by MPI-IO; the first process writes the header. On a tree not
  partitioned yet, the first process writes everything.
- `hm_restart ()`, on any number of processes (the program makes the tree,
  `tree_restart ()`, binds the manifold, makes its partition, then calls
  it):
  each process merges its leaves (its own and the layer about them) into
  runs of keys, finds each run's first and last point by binary searches
  in the file (a probe reads one point and takes its key), reads them,
  then for each level the simplices whose lowest point is in a run (two
  binary searches a run), kept if all their points were read, and their
  fields. What it read is checked as above on every process before `M`
  changes. Then `M` is made from it, the global ids are the file's
  indices (the first process's counter goes on from `N_0`), and
  `hm_part_distribute ()` sets the owners, the cofaces, the held set and
  the order. The read set holds every held simplex with its cofaces
  because edges are shorter than the cells and the layer is a leaf (at
  least 16 cells) deep.

Measured (3D test sphere, a depth-2 tree, 88778 points, 4 processes):
each process read 67-76 % of the points, in 6 or 7 runs (one process:
100 %, one run). The layer of whole leaves is most of a tree this shallow;
see Next.

**Tested, one process** (`test_output.c`, 1-3D, double, float,
`-DEULERIAN_LAGRANGIAN`, ASan and UBSan): for every m from 0 to D, meshes
made with and without a box (`hm_output ()` refuses a mesh without one;
the test then gives it its box), with and without holes (junk simplices added and
removed between), with faces of their own orientation and faces of none,
points at the same position, three points of one finest cell added out
of their order by position, and the empty mesh; the test asserts its own
premises (holes at the levels, faces whose use has sign -1). Fields: an
`HmReal` scalar on points, a vector on the top level, pairs of `int32` on
edges, 3-byte elements on points, a field not written.

| Check | How |
|---|---|
| the writer | the test's own order (a Morton key bit by bit, `qsort` of the points and of the sorted tuples) and its own reader: header, layout, padding zero, every point, every simplex's points in order, every field's bytes |
| the restart | into a mesh holding another mesh and its fields in another order: counts, dense ids, positions bit for bit, each simplex's points in order, each half's facet id and sign, the fields byte for byte, a field not in the file zero, `hm_check ()` |
| written again | the same bytes |
| the other precision | the file rewritten by the test with real fields of 8 bytes as 4 (or 4 as 8), restarted: each value `(HmReal) (float) x` (double) or `x` (float) |
| refusals | 22 corruptions (magic, version, byte order, D, m, codec, a byte short, 8 long, `N_0`, box flag of 2, of 0, a point past the box keeping the order, a point out of range and a facet missing keeping the order, a point repeated, a simplex twice, a field's level, a real of 3 bytes, two names alike, points out of order, two points of one key out of order, simplices out of order): -1, the generation the same, the mesh written again the same bytes; a field of another shape, level, size; a manifold of another m |
| `hm_output` refusals | no box, `n < 0`, no list, no mesh, no name, a field twice, a field unnamed, named `""`, two named alike, freed, out of range; a directory not there; `.hmesh` added, an extension kept |
| long edges | a restart into a mesh with cells of `1e-3`: not refused, every edge counted by `hm_long_edges ()`, `hm_add ()` refusing a long edge after |

Checks: 3353 (1D), 7887 (2D), 51687 (3D) in double. With
`-DEULERIAN_LAGRANGIAN`, `hmesh-output.c` holds the partitioned paths: that
run links the tree and `hmesh-mpi.c`, with libb-amr's warning flags.

Deliberate bugs in `hmesh-output.c`, one line each, each caught (checks
failed; 2D and 3D double, 2D float, 2D `-DEULERIAN_LAGRANGIAN`):

| Bug | 2D | 3D | 2D float | 2D EL |
|---|---|---|---|---|
| points not sorted | 2470 | 17541 | 2470 | 2470 |
| ties not by position | 172 | 230 | 172 | 172 |
| simplices: one radix word | 50 | 3637 | 50 | 50 |
| read: key order unchecked | 36 | 48 | 36 | 36 |
| read: position order unchecked | 36 | 48 | 36 | 36 |
| read: simplex order unchecked | 32 | 48 | 32 | 32 |
| read: no facet check | 12 | 24 | 12 | 12 |
| read: no repeated point check | 8 | 8 | 8 | 8 |
| read: no range check | 8 | 8 | 8 | 8 |
| read: no box check | 24 | 32 | 24 | 24 |
| write: fields unpadded | 16 | 24 | 16 | 16 |
| write: fields not in order | 3462 | 15756 | 3462 | 3462 |
| conversion branches swapped | ASan | ASan | 678 | ASan |
| components not compared | 12 | 16 | 12 | 12 |
| size not exact | 24 | 32 | 24 | 24 |
| edges checked in a restart | 0 | 0 | 0 | 16 |
| ids not reset | 14 | 22 | 14 | 14 |
| write: a mesh without a box | 6 | 8 | 6 | 6 |
| read: a file without a box | 24 | 32 | 24 | 24 |
| the top level alone added | 8 | 16 | 8 | 12 |

The edge check exists only with `-DEULERIAN_LAGRANGIAN`, where it is
caught; "ASan": the swapped conversion reads past its buffer.

**Tested, MPI** (`test_part_output.c`, 2D and 3D on 1 to 4 processes of
libb-amr's forked stand-in, ASan and UBSan): a circle or a sphere with a
scalar on points, a vector on the top level and `int32` pairs on edges,
each a function of positions.

| Check | How |
|---|---|
| replicated | `hm_output ()` with a partition, the tree not partitioned yet: the bytes of `hm_output ()` of the whole mesh on one process |
| distributed | after `hm_part_distribute ()`: the same bytes |
| after steps | 8 (2D) or 3 (3D) steps of `hm_part_advect ()`, points changing hands: the bytes of one process's run (and, on one process, of `hm_output ()`) |
| restart | into a new mesh (other field order, one more field): the held set as sorted records (positions of each simplex's points in its order, owner, cofaces, fields' bytes), the owned counts, `hm_check ()`; written again: the same bytes |
| a step after | both meshes stepped: the held sets the same, `c` to `1e-13` (`hm_part_advect ()` sums cut cells in id order, which the file does not hold) |
| across processes | the file of one process restarted on 2, 3, 4: the held set of the run's own file |
| refusals | another box, point indices out of range along the top level, a file cut short: -1 on every process, the mesh's generation and counts the same; a partition's field written; owners out of date (a point moved into another process's keys) |

Deliberate bugs in the partitioned paths of `hmesh-output.c`, each caught
on 3 processes (checks failed; on one process most cannot show; "abort":
the forked stand-in stops on a message never sent):

| Bug | 2D, 1 | 2D, 3 | 3D, 1 | 3D, 3 |
|---|---|---|---|---|
| restart: key shift one bit more | 16 | 57 | 0 | 51 |
| write: owners not checked | 0 | 3 | 0 | 3 |
| write: every request to the first peer | 0 | abort | - | - |
| write: a ghost point one place off | 0 | 36 | 0 | 96 |
| write: every run at 0 | 0 | 62 | 0 | 96 |
| restart: a run one key short | 0 | 4 | 0 | 4 |
| restart: no range check | 2 | 6 | 2 | 6 |
| restart: gids local | 0 | 24 | 0 | 30 |
| restart: not distributed | 6 | 41 | 10 | 63 |
| restart: the layer not read | 0 | 36 | 0 | 53 |

## The program's calls (nothing in the library makes them)

34 of libhmesh's 107 public functions have no caller inside the library,
only in the tests (a scan of the headers against the library's `.c` files,
2026-12-01). Most are tools a program uses as it likes; some are calls it
**owes**: nothing makes them for it, and forgetting one goes unnoticed.

**Calls the program owes**, in the order of a run:

| Call | When | If forgotten |
|---|---|---|
| `manifold (dim)` ... `manifold_free ()` | first and last (or `hmesh_new`, `hmesh_free` for a mesh of one's own) | no mesh; a leak |
| `hm_tree_from_function (M, f)` or `hm_tree_clip (M)` | to make the mesh in the tree, or cut one made elsewhere to its box; both bind it (`hm_tree_bind ()`) | no box: `hm_output ()` refuses, `manifold_advect ()` cannot run (-2) |
| `hm_vof (M, c)` | once, before the first step: `c` from scratch | `manifold_advect ()` updates a `c` that is not this mesh's: wrong fractions, silently |
| `manifold_advect (M, uf, c, dt, uf_prev, dt_prev)` | each step, one process | (the step) |
| `hm_vof_mark (M)` before the step, `hm_vof_update (M, K, c)` after `hm_remesh ()` | each step that remeshes, if `c` is wanted; `HM_NO_VOF` given to the step | `c` is the mesh's before the remeshing: a cell it leaves keeps an old fraction, silently |
| `hm_remesh (M, L, ...)` (or `hm_split_long`, `hm_collapse_short`, `hm_flip_valence`, `hm_smooth`, `hm_project` by hand) | after every step: an edge may come out of a step longer than its cell, and the next step assumes none is | the next steps run with edges longer than their cells, which `c`'s update assumes away (an element then reaches cells beyond its neighbours): `manifold_advect ()` only reports them, in its return value |
| `hm_part_new (M)`, then `hm_part_distribute (P)` ... `hm_part_free (P)` | after `tree_mpi_partition ()`; the new sets `M->part` | no partition: each process keeps the whole mesh; `hm_output ()` and `hm_restart ()` stay one-process |
| `hm_part_advect (P, uf, c, dt, uf_prev, dt_prev)` | each step, on every process (collective) | (the step) |
| **`hm_part_tree_changed (P)`** | after every `adapt_wavelet ()`, `tree_mpi_refine ()`, `tree_mpi_coarsen ()`, `tree_mpi_repartition ()`, on every process | **owners, ghosts and margins still those of the old leaves: wrong held sets and wrong owners, silently**. libb-amr cannot call back into libhmesh. A guard is proposed, not made: `HmPart` keeping `tree_generation` at each refresh, the partitioned entry points comparing it |
| `hm_output (M, ...)` / `hm_restart (M, path)` | to write, to restart (after `tree_restart ()`, binding, `hm_part_new ()`) | (no file) |
| `hm_compact_morton (M, remap)` | when wanted: ids along the curve, for memory locality | nothing wrong; slower loops |

**Diagnostics**, for tests and debugging, O(size), not for every step:
`hm_check (M)` (every invariant), `hm_long_edges (M)` (edges longer than
their cells), `hm_quality (M, &Q)` and `hm_quality_print (fp, &Q)`,
`hm_part_owned (P, k)`, `hm_part_cofaces (P, k, f)`,
`hm_part_half_cut (P, k, h)`, `hm_dense (M, k)`.

**Accessors and helpers**, no obligation: `hm_val`, `hm_x`,
`hm_half_sign`, `hm_half_vertex`, `hm_half_origin`, `hm_half_on_domain`,
`hm_centroid`, `hm_volume_signed`, `hm_scalar_new`, `hm_vector_new`.

A run on one process:

```c
tree (depth, blockdepth);           /* libb-amr */
manifold (D - 1);
hm_tree_from_function (hmesh, f);   /* bound to the tree */
hm_vof (hmesh, c);
for (step ...) {
  HmVofMark * K = hm_vof_mark (hmesh);
  if (manifold_advect (hmesh, uf, HM_NO_VOF, dt, uf_prev, dt_prev) < 0)
    break;                          /* refused: dt too long */
  hm_remesh (hmesh, L, 3, 1, NULL);
  hm_vof_update (hmesh, K, c);      /* c for the mesh moved and remeshed */
  if (adapt) adapt_wavelet (...);   /* one process: nothing to tell */
}
hm_output (hmesh, "end", fields, n);
manifold_free ();
```

On several (`-DEULERIAN_LAGRANGIAN -D_MPI`):

```c
tree_replicated (depth, blockdepth); /* the mesh made on the whole tree */
manifold (D - 1);
hm_tree_from_function (hmesh, f);
hm_vof (hmesh, c);
tree_mpi_partition (NULL);
HmPart * P = hm_part_new (hmesh);
hm_part_distribute (P);
for (step ...) {
  HmVofMark * K = hm_vof_mark (hmesh);
  if (hm_part_advect (P, uf, HM_NO_VOF, dt, uf_prev, dt_prev) < 0)
    break;
  hm_remesh (hmesh, L, 3, 1, NULL); /* collective */
  hm_vof_update (hmesh, K, c);
  if (adapt) {
    adapt_wavelet (...);
    hm_part_tree_changed (P);       /* owed: nothing else makes it */
  }
}
hm_output (hmesh, "end", fields, n);  /* collective */
hm_part_free (P);
manifold_free ();
```

A restart replaces the making of the mesh: `tree (...)`,
`tree_restart (path)`, `manifold (D - 1)`, `hm_tree_bind (hmesh)`, the
fields, `hm_part_new (hmesh)`, `hm_restart (hmesh, path)`.

## Tests

```sh
sh tests/run.sh            # 1-3D, double and float, ASan and UBSan, then -O2
QUICK=1 sh tests/run.sh    # without the -O2 runs
```

- **Counters.** `generation` changes on any change of the points;
  `points_generation` only on adds (`hm_vertex_add ()`), removals
  (`hm_remove ()`, `hm_remove_closure ()`) and renumbering
  (`hm_compact ()`), not on moves, `hm_touch ()`, the box, or edges added
  and removed. Each bump dropped (add, remove, compact), and one added to
  a move, is caught.
- **Pool.** Ids reused, the last freed first. Holes skipped in order.
  Compaction's map, with the coordinates moved along.
- **Meshes.** A curve with a junction (three edges at a point, the sum of
  the signs at each point), a triangulated square, flat in 2D and tilted in
  3D, an octahedron, and a cube of 6 n^3 Kuhn tetrahedra. For each: counts,
  Euler characteristic, the twin cycles (two of opposite signs inside, one on
  the boundary: 4n edges, 12 n^2 faces), `d d = 0`, length, area and
  volume, and the one-ring of a point by `twin (next (next (h)))`.
- **Churn.** Half the top simplices out at random, with their closure or
  with their unused faces down to the edges, then back in. Invariants after
  each stage, counts and Euler characteristic as before, fields on every
  level still the measures of their simplices, then the same after
  compaction.
- **Compaction with fields of 1, 2, 3, 4, 8, 12 and 16 bytes** on every
  level, each byte a hash of the simplex's points' positions: every level
  shuffled, the identity, the top level alone, the points alone;
  invariants, Euler characteristic, every byte. Bugs made on purpose:
  8-byte entries copied as 4 (about 615 checks), halves kept when only
  the points moved (the points-alone case only), uses kept when their
  cofaces moved (top alone and points alone), level 2 relinked as level 1
  (ASan).
- **Refusals.** And `hm_check ()` finding eight kinds of corruption.
- **In the tree** (`test_tree.c`, linked with libb-amr). A tree refined
  over half its domain, the domain moved and resized: points outside, NaN,
  on the upper faces and the corners; a tree too deep for the keys (3D);
  each point in the one leaf whose box holds it, by brute force (a face
  shared by two leaves to the upper one), the ranges, the keys, the
  duplicate found; again after the points moved, were written through
  `hm_x ()`, were removed and added, after the tree was refined, after the
  domain moved from under a point and back; `hm_compact_morton ()`, every
  level k >= 1 along the curve by the smallest key of its points, the keys
  made again from the positions; `hm_tree_compact_order ()` reversing every
  level, the cache marked up to date and checked by brute force. A
  cache made wrong on purpose (one leaf off) is caught.
- **The sort** (`test_sort.c`). Against `qsort` by the field then by the
  position (the one stable order), the keys and ids `hm_sort_keys ()`
  gives, bit for bit: random 64 bit
  keys (bits above `hi` set), all equal, sorted, reversed, nearly sorted,
  a few moved far (insertion gives up), five distinct fields, the lowest
  digit only; 12 sizes from 0 to 65537; 7 ranges of bits (whole keys,
  cells of 2^10 and 2^4, odd ranges). 672 checks, scratch of exactly
  `hm_sort_scratch (n)` bytes filled with garbage, 1-3D, ASan and UBSan.
  Deliberate bugs, each caught (checks failed of 672):

  | Bug | Fails |
  |---|---|
  | radix: inclusive prefix sum | crash |
  | radix: a pass skipped on half the keys | 99 |
  | radix: no narrow last digit | 138 |
  | radix: odd passes not copied back | 242 |
  | insertion: unstable (`>=`) | 35 |
  | insertion: the key lost on giving up | 22 |
  | descents: bits above `hi` counted | 6 |

Measured at -O2 on a loaded laptop (taking out a random simplex and adding
it back; the time is dominated by memory misses at random ids, not by the
pool):

| | per out and in |
|---|---|
| a point, 2^20 of them, with a scalar and a vector | 70-170 ns |
| an edge of a curve of 2^17 | 90 ns |
| a triangle of 131072 (256^2 squares) | 0.5-0.9 us |
| a tetrahedron of 82944 (24^3 cubes) | 1.2-1.4 us |

A triangle or a tetrahedron costs more because `hm_add ()` finds each face
through the cycles at its vertices, and each step of a cycle lands somewhere
else in memory.

## Next

- **`c` after the remeshing, its limit.** `hm_vof_update ()` is right if the
  move and the remeshing together keep the surface within half a cell;
  nothing measures how far `hm_remesh ()` takes it. At a level jump the
  centre is not assured, and a cell with no cut neighbour may be wrong.
- **The mark's cost** is not measured; the table of `manifold_advect ()`'s
  phases is from before it.
- **Remeshing a partitioned mesh, the rest** (splits, flips, collapses
  and the moves are built; decided: one API, the same as one process bit
  for bit, candidates announced, keys of length classes and position
  hashes):
  - one refresh for a sequence of calls: the splits, flips and collapses
    keep the held sets, and an internal switch (`P->deferred`) ends them
    with the compaction alone (9.05 against 9.99 s for the three on 4
    processes, 13.8 against 15.8 on 8); how to expose it is open (a
    switch in the API, or `hm_remesh ()` doing it);
  - the moves keeping the held sets too, so their refresh can wait;
  - a refresh by changes: after calls that keep the held sets, only the
    coface counts at faces whose points were all touched change; their
    owners could send those alone (`doc/remesh.tex`, "When the rounds
    keep the held sets"), not every held simplex;
  - a test where a split's new point lands in a coarser leaf than its
    triangle's points (closures; never met so far).
- **A restart's reads.** `hm_restart ()` of a partitioned mesh reads the points of whole
  leaves of the layer about a process's own; a few cells would do (edges
  are shorter than the cells). Runs of keys of the layer leaves' children
  next to the own leaves, to the depth of a few cells, would cut what is
  read on shallow trees. A key array in the file would make each probe of
  the binary searches one read of 8 bytes, not D.
- **New points' global ids after a restart.** The first process's
  counter goes on from `N_0`; no partitioned code makes points yet, so
  this is untested.
- **Compression** (the codec field, as in `.bamr`).
- **Advection's cost (S1 and S6, 87% of a step).** Measured by part (3D,
  one process): `grid_bin ()` twice 32% (all 8 corners of each element's
  box located, though 96% of the elements lie in one leaf), the cut cells'
  exact fractions 27% (each element clipped by every face, though a third
  lie inside the cell; 44 elements a cut cell: the test's mesh is fine
  against the grid), the points' velocities 17%, the edges against their
  cells 6%, the candidate cells 3%. The plan, each bit for bit: A, one
  leaf by the first point's when the box fits in it; B, clip only the
  faces an element crosses; C, one stencil a position for `uf` and
  `uf_prev`, the block pointers once; D, a cell size a point, not two
  searches an edge; E, a bit a cell for the candidates. Estimates and
  tests in the doc (future plans, "Advection's cost").
- **Threads.** The cache on every core (OpenMP: the keys, the radix's
  counts and scatter by blocks, the walk by leaves): one thread is
  latency bound (54 ns a point in 2D), the memory gives about 20 GB/s
  here (`STREAM`-like triad, saturated at 2 threads).
- **The GPU.** Set aside on `worktree-hmesh-gpu` (see "On the GPU: set
  aside"); worth taking up again only with the solver on the device.
- **Periodic boxes.** The boundary halves on a face linked to those on the
  opposite one. Their facets are distinct simplices, a translation apart,
  so the twin cycle, which joins the halves of one facet, would need an
  identification of the two.
- **Clipping as points move.** Today the whole mesh is clipped again. Only
  the simplices near the box need to be.
- **The interface from a function under MPI** (`hmesh-implicit.c`,
  `hm_tree_from_function`). Two faults, not yet fixed:
  - it does not scale: every process evaluates f on the whole domain at
    half the finest cell, `(n + 1)^D` nodes (in 3D at depth 10 with
    blocks of 16: `n = 32768`, some 3.5e13 evaluations), and holds the
    whole mesh until it is distributed;
  - no warning when the surface has features at or below the grid's
    resolution, `O(1) h_min`: a drop, a bubble or a film thinner than
    the lattice's `h = h_min / 2` falls between nodes and is missed, or
    is made with too few points to resolve, and nothing says so. To do:
    while marching, count the cells whose corners all have one sign but
    whose smallest `|f|` is below `sqrt (D) h` (for an f that grows at
    most like the distance, `|grad f| <= 1`, a zero may lie inside such
    a cell); count, too, the pieces of the interface whose extent (the
    box of their points) is below a few `h_min`, and the lattice edges
    whose ends have one sign while a finer sampling along them finds the
    sign change (an even number of crossings, all missed). Report the
    counts and the first places, and warn (or refuse, as an option)
    where they are not zero. For an f that is no distance, the threshold
    needs its Lipschitz constant, given or estimated from the nodes.

  The parallel version is designed (`doc/hmesh.tex`, "The interface from a
  function, in parallel"; steps G0 to G6 in `PLANS.md`). G0 is done: one
  lattice, from the finest level over all processes. Before, each took the
  depth it held, and on a distributed tree made its own mesh
  (`tests/test_part_implicit.c`). G1 to G6 too:
  `hm_part_from_function ()`, `hm_project_function ()`,
  `hm_remesh_function ()`, `hm_vof_function ()`, `hm_check_function ()`, each
  process its own part.
- **The interface from a function, remeshed to the grid's band** (with
  `-DEULERIAN_LAGRANGIAN`). The marched mesh keeps the upper end of the
  band (E) of doc/hmesh.tex already: an edge lies in one lattice simplex
  of `h = h_min / 2`, so it is at most `0.71 h_min` (2D), `0.87 h_min`
  (3D), within `4L/3 = 0.93 h_min` (`L = 0.7 h_min`). Not the lower end,
  `HM_REMESH_LMIN L = 0.47 h_min` (`0.56` tight): where f = 0 passes
  near a lattice node its edges and triangles are tiny or slivers, far
  below it. So
  `hm_tree_from_function` should end with `hm_remesh (M, 0.7 h_min,
  iterations, volume, counts)` (doc/remesh.tex), mostly collapses and
  flips: every edge in the band where a collapse is allowed, the
  shapes and valences evened. Two choices to make:
  - the projection: onto f = 0 itself rather than a reference mesh, as f
    is at hand: a few Newton steps `x <- x - f grad f / |grad f|^2`
    (grad f by differences if not given), so the points end on the true
    surface, not on the lattice's chords;
  - the volume: kept as the marched mesh's (`volume` set, exact to
    rounding), or left to the projection onto f = 0 (nearer the true
    volume, the chords' error gone, not kept exactly).

  Under MPI it is the same whole-mesh path as above until the parallel
  version exists; after `hm_part_distribute` the distributed remeshing
  of doc/remesh.tex ("Collapses across processes: other ways") would take over.
- **The partitioned mesh.** The distributed flood fill for c (see
  "Waiting for decisions").
- **Order.** The halves' vertices, twins and facets could be interleaved
  into one record, if cycle walks are where the time goes.
- **Topological operations.** Split, collapse, flip, smoothing,
  projection, the loop and the volume kept are done, on one process and
  in rounds on a partitioned mesh ("Remeshing"); next the rounds of
  `doc/remesh.tex` for threads and a GPU.
- **Quality under MPI.** The statistics of the owned simplices, reduced
  over the processes (min, max, sums and counts; argmin and argmax as
  global ids).
- **Ordered cycles.** The cofaces about an edge of a volume, or about a
  point of a surface, sorted by angle.
- **cwrap grammar.** Scalars and vectors on levels, and loops over
  simplices and halves.
