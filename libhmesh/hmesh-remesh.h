#ifndef _HMESH_REMESH_H_
#define _HMESH_REMESH_H_

  /*
  .. Remeshing, one thread: an edge split, an edge collapse, the loops
  .. that make every edge long or short enough, the flip toward even
  .. valences, tangential smoothing, the projection onto a reference
  .. surface, and the remeshing loop of them all. For curves (m = 1) and
  .. surfaces (m = 2), in any D >= m. The design, and what threads, a GPU
  .. and MPI add, in doc/remesh.tex.
  ..
  .. The single operations (Split, Collapse, Flip below, and
  .. hm_collapse_point ()) are internal, in hmesh-remesh-impl.h: one edge
  .. on one process. Their rules are given here, as the loops follow them.
  ..
  .. Split. hm_split (M, e, x): a new point p at x (the midpoint if x is
  .. NULL); the edge e = (a, b) becomes (a, p) and (p, b); each triangle
  .. (a, b, c) on e becomes (a, p, c) and (p, b, c), in its orientation. A
  .. boundary edge (one triangle) and a junction (three or more) are split
  .. alike, every triangle on e at once. At the midpoint the surface is
  .. unchanged: no area, no volume moves. Refused (HM_NONE, nothing
  .. changed) if e is not in use, if x is outside the box, if a new
  .. triangle would turn (its normal more than HM_REMESH_TURN from its
  .. parent's), or, with -DEULERIAN_LAGRANGIAN, if a new edge does not fit
  .. its cells. Returns p.
  ..
  .. Collapse. hm_collapse (M, e, x, lmax): the edge e = (a, b) shrunk to
  .. one point at x (the midpoint if x is NULL). b goes; a stays, with its
  .. id, moved to x; every simplex at b is made again on a; the triangles on
  .. e vanish. Returns a, or HM_NONE (nothing changed) unless all of:
  ..   a surface: e has two triangles and every edge at a and at b has two
  ..              (a and b inside the surface, no boundary, no junction);
  ..              the link condition, the only points next to both a and
  ..              b are the two opposite e (c and d); c and d keep three
  ..              edges or more, a keeps three or more
  ..   a curve:   a and b have two edges each; their other neighbours are
  ..              different and not already joined to a
  ..   at a wall  (a mesh in a box, hm_set_domain ()) a or b on the
  ..              surface's boundary, all boundary edges at it on faces of
  ..              the box: an inner point goes onto the wall's, which stays
  ..              in its place; two points of a wall, e a boundary edge, to
  ..              the midpoint, or to the one on more faces (a corner).
  ..              Refused if e crosses the surface, or the point would
  ..              leave a face; x, if given, must be on the faces. c and d
  ..              on the boundary, and a, keep two edges or more. A curve's
  ..              end likewise (doc/hmesh.tex, "At the walls")
  ..   both:      no triangle turns (normals as for a split), no new or
  ..              moved edge at a longer than lmax (lmax <= 0: no bound),
  ..              each fits its cells (-DEULERIAN_LAGRANGIAN), x in the
  ..              box
  .. The link condition keeps the surface a manifold of the same topology
  .. (Dey, Edelsbrunner, Guha, Nekhayev); the tetrahedron's surface, where
  .. it would not, is refused (c of valence 3).
  ..
  .. Fields. A new point's HmReal fields (hm_scalar_new, hm_vector_new) are
  .. interpolated along e (the point's parameter on it, projected and
  .. clamped); its other fields are the nearer end's. A triangle's children
  .. and an edge's two halves copy their parent's fields; an edge made at p
  .. (p, c) has zeros. A collapse keeps a's fields interpolated the same
  .. way, and an edge (b, u) made again as (a, u) keeps its fields, unless
  .. (a, u) was there (then its own).
  ..
  .. The loops, in a fixed order (by length, then edge id): the result
  .. depends on the mesh alone.
  ..   hm_split_long (M, lmax)      every edge longer than lmax split at
  ..                                its midpoint, the longest first: no
  ..                                split makes an edge longer than its
  ..                                triangle's longest, so they end with
  ..                                every edge within lmax (those refused
  ..                                left). The cells are not tested here
  ..                                (-DEULERIAN_LAGRANGIAN): edges longer
  ..                                than them are what it splits. The
  ..                                number of splits
  ..   hm_collapse_short (M, lmin, lmax)
  ..                                every edge shorter than lmin collapsed
  ..                                to its midpoint, the shortest first,
  ..                                where hm_collapse () allows it (no edge
  ..                                above lmax made). The number of
  ..                                collapses
  .. A refused edge is not tried again by the same call.
  ..
  .. Flip (surfaces). hm_flip (M, e): the two triangles (p, q, c) and
  .. (q, p, d) on e become (p, d, c) and (q, c, d), in their orientation;
  .. e goes, (c, d) comes, with e's fields (the triangles keep theirs, the
  .. first's to the first). Returns the new edge, or HM_NONE (nothing
  .. changed) unless: e has two coherent triangles; c and d differ and are
  .. not joined; p and q keep three edges inside the surface, two on its
  .. boundary; the quad is nearly flat (its two normals within
  .. HM_FLIP_PLANAR, 20 degrees: a flip across a crease changes the shape);
  .. neither new triangle turns from the quad's normal (so the quad is
  .. convex); (c, d) fits its cells.
  ..
  ..   hm_flip_valence (M, sweeps)  sweeps over the edges in the order of
  ..                                their ids, each flipped where it
  ..                                lowers the sum of (valence - target)^2
  ..                                of its four points, target 6 inside, 4
  ..                                on the boundary, never at a junction;
  ..                                until a sweep flips nothing, or sweeps
  ..                                of them. The number of flips
  ..
  .. Smoothing. hm_smooth (M, lambda, keep): one Jacobi pass (every new
  .. position from the old ones), each point moved by lambda toward the
  .. area-weighted centroid of its triangles, in its tangent plane (the
  .. area-weighted normal taken out): x + lambda (I - n n^T)(g - x); a
  .. curve's point toward its neighbours' midpoint, along their chord. Not
  .. moved: points on a boundary or a junction, a curve's ends, points with
  .. keep[v] (keep may be NULL), and a point whose move would turn one of
  .. its triangles (the others where they were). The moves are then made
  .. in the order of the ids, each through hm_vertex_move () (refused off
  .. the box, or with an edge not fitting its cells: that point stays).
  .. Tangential moves change the enclosed volume at second order only.
  .. The number of points moved; hm_project () puts them back on the
  .. surface.
  ..
  .. Projection. A reference surface, the segments or triangles of a mesh
  .. as they were (their own copy: the mesh may change after), binned in
  .. a uniform grid of cells as large as its largest element, sorted by
  .. cell. The closest point of the reference to x: the cells about x's,
  .. ring by ring, until the nearest found is nearer than the ring (no
  .. farther element is left unseen); on each element exactly, a triangle
  .. by its Voronoi regions (Ericson), a flat one by its sides.
  ..
  ..   hm_ref_new (S)             the reference: S's top simplices (m = 1
  ..                              or 2); NULL otherwise
  ..   hm_ref_free (R)
  ..   hm_ref_closest (R, x, q)   q the closest point to x (D doubles); -1
  ..                              if R is empty
  ..   hm_project (M, R, keep)    every point of M not kept, and not on a
  ..                              face of the box (hm_domain_faces ()),
  ..                              moved to its closest point of R, through
  ..                              hm_vertex_move () (refused off the box or
  ..                              past a cell: it stays). The points moved
  ..   hm_smooth_project (M, lambda, R, keep, projected)
  ..                              hm_smooth (), then hm_project (): the
  ..                              smoothing's moves, *projected (if not
  ..                              NULL) the projection's. On a partitioned
  ..                              mesh one colouring for both (the
  ..                              smoothing's rounds, replayed) and no
  ..                              refresh between them, for lambda <= 3/4
  ..                              (a surface) or 1/2 (a curve); else the two
  ..                              calls
  ..
  .. The volume. A surface in 3D, or a curve in 2D (m = D - 1), encloses a
  .. volume (an area): V = 1/6 sum det [x0, x1, x2] over the triangles
  .. (1/2 sum (x_i y_j - x_j y_i) over the edges i -> j). Each point is in
  .. each of its triangles once, so V is linear in one point: moving v by
  .. delta changes V by g_v . delta exactly, g_v = 1/6 sum (a - v) x (b - v)
  .. over its triangles (v, a, b) (1/2 (y_n - y_p, x_p - x_n) on a curve).
  ..
  ..   hm_volume_gradient (M, v, g)  g_v, for a point inside the surface
  ..                              (its star closed) or of the curve (one
  ..                              edge in, one out); -1 otherwise, or if m
  ..                              is not D - 1
  ..   hm_collapse_point (M, e, x)   the point to collapse e to that keeps
  ..                              the volume: the change is linear in it,
  ..                              so the midpoint moved along the change's
  ..                              gradient (Lindstrom and Turk); give it to
  ..                              hm_collapse (). -1 where there is no
  ..                              volume, or a or b is neither inside
  ..                              nor at a wall. At a wall the volume is
  ..                              the one between the surface and the
  ..                              box, and the point slides along the
  ..                              wall: -1 if farther than half of e
  ..
  .. hm_smooth () moves a point that has a gradient in the plane of its
  .. gradient at the moment the move is made (its neighbours moved before
  .. it): each move, so the pass, keeps the volume exactly.
  ..
  .. The loop (Botsch and Kobbelt). hm_remesh (M, L, iterations, volume,
  .. counts):
  .. a reference of M as it is, then iterations of
  ..   hm_split_long (M, 4L/3),
  ..   hm_collapse_short (M, HM_REMESH_LMIN L, 4L/3) (2L/3, or 4L/5),
  ..   hm_flip_valence (M, 10), hm_smooth (M, 0.5, NULL),
  ..   hm_project (M, R, NULL)
  .. and the splits once more (smoothing and projection may stretch an
  .. edge): on return every edge is within 4L/3 unless a split was
  .. refused. Returns the edges left above 4L/3 (0), or -1 (m not 1 or 2,
  .. or L <= 0); counts (may be NULL) the operations made. Points on a
  .. boundary or a junction keep their place through the smoothing, not
  .. the projection (those on the box's faces through both).
  ..
  .. With volume (where m = D - 1), every step keeps the volume, each
  .. within its own neighbourhood, exactly: splits at midpoints (the
  .. surface unchanged); collapses at hm_collapse_point (); each flip's
  .. change (the tetrahedron p q c d) given back by c, else d, along its
  .. gradient, the flip undone if neither can (the same triangles and
  .. fields, their ids perhaps exchanged); smoothing as above; the
  .. projection's changes, each shared equally by the point and its
  .. neighbours that have a gradient, given back by each along its
  .. gradient. Exact volume and points exactly on the reference cannot
  .. both hold: the points end within the local average of the projection
  .. of the reference. counts->unbalanced is the volume a refused give
  .. back left (0 unless a move was refused).
  ..
  .. A partitioned mesh (-DEULERIAN_LAGRANGIAN, M->part set by hm_part_new
  .. (), hmesh-mpi.h): the same calls, collective, in rounds (doc/hmesh.tex,
  .. "Remeshing in rounds"): every loop, and hm_remesh (). A round of
  .. splits: each
  .. process takes the long edges it owns (the min rule); announces those
  .. near the cut to the owners of their regions' points (peers); an edge
  .. wins if no candidate on a triangle of its own comes first, by a key of
  .. its length class (two a factor of two, the longer first), then a hash
  .. of its points' positions, then the positions (not the global ids: new
  .. points' carry the deciding rank); the winners' regions are disjoint;
  .. each process splits its winners and sends what went (global ids) and
  .. what came (entries with their faces) to the owners of the regions'
  .. points and of the new points, who make the same change; owners again;
  .. until no process has a candidate. Then one refresh (owners recount n_f
  .. and send each simplex to the peers that must hold it). The result, by
  .. positions, is that of one process, bit for bit, whatever the number of
  .. processes. Returns the splits over every process, the same on each, or
  .. -1 on every process if two winners were found to overlap (a bug).
  ..
  .. hm_smooth () and hm_project () on a partitioned mesh: each process
  .. takes the targets of the points it owns from the positions as they are
  .. (smoothing's Jacobi step; the closest point of the reference, built by
  .. each process from what it holds); the moves are made in rounds of
  .. points no two of which are neighbours (a point moves when its key, a
  .. hash of its position, is below every candidate neighbour's, announced
  .. across the cut), each taken again just before it as on one process
  .. (smoothing: in the plane of the volume's gradient, so the volume is
  .. kept exactly); the new positions to the peers whose leaves touch the
  .. old leaf (the neighbours' owners among them); then owners and a
  .. refresh. Sums over a point's triangles run in a canonical order (by
  .. positions), and the closest point breaks ties by position, so that
  .. the bits do not depend on a process's history. The moves over every
  .. process.
  ..
  .. hm_flip_valence () on a partitioned mesh: rounds of flips whose quads
  .. share no point, by tags on the points (each the least key of the
  .. candidates at it, taken with the peers touching its leaf); the
  .. valences and kinds sent by the points' owners, again after each round.
  ..
  .. hm_collapse_short () on a partitioned mesh: rounds; each round the
  .. stars of a candidate's ends and opposite points, not owned here, are
  .. fetched from their owners, then the one-process tests; two collapses
  .. conflict if N[a] u N[b] of one meets the other's, decided by tags on
  .. those points, the shorter first; the changes to the owners of those
  .. points and of the midpoint.
  ..
  .. hm_remesh () on a partitioned mesh: the same loop of the partitioned
  .. calls, the same on any number of processes (not the same as one
  .. process without a partition: the smoothing and projection are one
  .. hm_smooth_project (), and the volume is kept another way). With
  .. volume: collapses at hm_collapse_point () (its sums in a canonical
  .. order); each flip's change shared among its quad's points inside the
  .. surface, each projected point's change among it and its neighbours
  .. off the box's faces; the shares sent to the points' owners and summed
  .. there in the order of their sources' positions, into a field "hm_remesh
  .. owe" made for the call; after the flips, and after the projection,
  .. each owner moves its points along their gradients by what they owe,
  .. in rounds (a round's points share no triangle, so the changes add
  .. exactly). A flip is never undone: a give back refused (a turn, the
  .. box) goes to counts->unbalanced, so V after = V before + unbalanced,
  .. to rounding. unbalanced is summed over the processes, its last bits
  .. may depend on their number. The counts are summed over the
  .. processes; counts->mine holds this process's share of each (the
  .. operations its rounds made; the give backs' moves not counted), the
  .. same as the totals on one process. The single operations (hm_split (),
  .. hm_collapse (), hm_flip (), internal) refuse a partitioned mesh
  .. (HM_NONE, nothing changed): only rounds tell every owner.
  ..
  .. Ids: new simplices take freed ids first (as hm_add ()); compact after
  .. a remeshing (hm_compact (), or the partition's own order). Plain C on
  .. hmesh.h, built as the library is.
  */

  #include "hmesh.h"

  /* the largest angle between a new triangle's normal and its parent's,
     as its cosine (60 degrees) */
  #ifndef HM_REMESH_TURN
    #define HM_REMESH_TURN 0.5
  #endif
  /* the largest angle between the two normals of a quad to flip, as its
     cosine (20 degrees) */
  #ifndef HM_FLIP_PLANAR
    #define HM_FLIP_PLANAR 0.9396926207859084
  #endif
  /* hm_remesh ()'s collapse bound, a fraction of L: the wide band
     [2L/3, 4L/3] by default (a split's halves are never collapsed: for
     a mesh remeshed every step, as in multiphase flow); 0.8 gives Botsch
     and Kobbelt's tight band [4L/5, 4L/3] (more uniform lengths, more
     operations: for scaling tests). Set where the library is built */
  #ifndef HM_REMESH_LMIN
    #define HM_REMESH_LMIN (2. / 3.)
  #endif

  long     hm_split_long (Hmesh * M, double lmax);
  long     hm_collapse_short (Hmesh * M, double lmin, double lmax);
  long     hm_flip_valence (Hmesh * M, int sweeps);
  long     hm_smooth (Hmesh * M, double lambda, const unsigned char * keep);

  typedef struct HmRef HmRef;
  HmRef *  hm_ref_new (const Hmesh * S);
  void     hm_ref_free (HmRef * R);
  int      hm_ref_closest (const HmRef * R, const double * x, double * q);
  long     hm_project (Hmesh * M, const HmRef * R,
                       const unsigned char * keep);
  long     hm_smooth_project (Hmesh * M, double lambda, const HmRef * R,
                              const unsigned char * keep, long * projected);

  typedef struct {
    long   split, collapse, flip, smooth, project;   /* all processes */
    double unbalanced;                 /* volume not given back */
    long   off;                        /* hm_remesh_function () (hmesh-
                                          march.h): points left off f = 0 */
    struct {                           /* this process's share: the */
      long split, collapse, flip, smooth, project;   /* owner's ops */
    } mine;
  } HmRemeshCounts;
  long     hm_remesh (Hmesh * M, double L, int iterations, int volume,
                      HmRemeshCounts * counts);
  int      hm_volume_gradient (const Hmesh * M, uint32_t v, double * g);

#endif
